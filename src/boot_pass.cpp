// In-memory population pass of the bootstrap (backends "cpu" and "gpu").
//
// Raster covariates are 32-bit floats: the population is held once in RAM as a row-major
// float matrix and the forests are packed into 8-byte nodes. Split values (doubles) are
// rounded down to the largest float not above them, so that x > split has the same outcome
// for every float x: predictions are bit-identical to those in double precision. Covariates
// that are not exactly representable are detected when the population is loaded (the engine
// then uses the streaming code of predict_forest.cpp).
//
// Predictions come from the CPU (std::threads) or from a GPU (OpenCL, see gpu_opencl.h).
// Sums per cell are accumulated per chunk of rows and the chunks added in order, as in the
// streaming code: results depend neither on the number of threads nor on the backend.

#include <Rcpp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <thread>
#include <vector>
#include "gpu_opencl.h"

using namespace Rcpp;

namespace {

struct PopF32 {
  std::size_t n;
  std::size_t p;
  std::vector<float> x;  // row-major
};

struct NodeF32 {
  float split;        // +Inf for terminal nodes
  uint32_t var_left;  // covariate index (8 bits) and tree-local left child (24 bits)
};

struct ForestF32 {
  std::vector<NodeF32> nodes;
  std::vector<double> pred;
  std::vector<int> start;
  std::vector<int> depth;
};

// Runs f(0), ..., f(ntask - 1) on nt threads, handing the tasks out one at a time. f must not
// call the R API nor throw: an exception inside a thread would terminate the R session.
template <class F>
void parallel_tasks(int nt, std::size_t ntask, F f) {
  std::atomic<std::size_t> next(0);
  auto work = [&]() {
    for (;;) {
      const std::size_t i = next.fetch_add(1);
      if (i >= ntask) break;
      f(i);
    }
  };
  nt = (int)std::min<std::size_t>((std::size_t)std::max(1, nt), ntask);
  std::vector<std::thread> pool;
  for (int k = 1; k < nt; ++k) pool.emplace_back(work);
  work();
  for (auto& th : pool) th.join();
}

inline float float_floor(double s) {
  float f = (float)s;
  if ((double)f > s) f = std::nextafter(f, -std::numeric_limits<float>::infinity());
  return f;
}

// sum over trees of the predictions of nb rows (row-major, p columns)
void predict_block(const ForestF32& f, const float* x, std::size_t p, std::size_t nb, double* out) {
  const std::size_t lane = 16;  // rows traversed in lockstep
  const float INF = std::numeric_limits<float>::infinity();
  uint32_t cur[lane];
  std::fill(out, out + nb, 0.0);
  for (std::size_t t = 0; t < f.start.size(); ++t) {
    const NodeF32* tr = f.nodes.data() + f.start[t];
    const double* pv = f.pred.data() + f.start[t];
    const int depth = f.depth[t];
    for (std::size_t g = 0; g < nb; g += lane) {
      const std::size_t ng = std::min(lane, nb - g);
      const float* xr = x + g * p;
      for (std::size_t k = 0; k < ng; ++k) cur[k] = 0;
      if (ng == lane) {
        // terminal nodes point to themselves: extra steps are harmless, so that the check
        // for completion is needed only now and then
        for (int d = 0; d < depth; ++d) {
          for (std::size_t k = 0; k < lane; ++k) {
            const NodeF32 nd = tr[cur[k]];
            cur[k] = (nd.var_left & 0xFFFFFFu) + (xr[k * p + (nd.var_left >> 24)] > nd.split);
          }
          if (d > 10 && d % 3 == 0) {
            int open = 0;
            for (std::size_t k = 0; k < lane; ++k) open += (tr[cur[k]].split != INF);
            if (open == 0) break;
          }
        }
      } else {
        for (std::size_t k = 0; k < ng; ++k) {
          while (tr[cur[k]].split != INF) {
            const NodeF32 nd = tr[cur[k]];
            cur[k] = (nd.var_left & 0xFFFFFFu) + (xr[k * p + (nd.var_left >> 24)] > nd.split);
          }
        }
      }
      for (std::size_t k = 0; k < ng; ++k) out[g + k] += pv[cur[k]];
    }
  }
}

// Inverse Box-Cox transformation. Same function as bc_inv() in R/boxcox.R: any change must be
// made in both places.
inline double bc_inv(double t, double lambda, double shift) {
  if (lambda == 0.0) return std::exp(t) - shift;
  const double b = lambda * t + 1.0;
  return (b > 0.0 ? std::pow(b, 1.0 / lambda) : 0.0) - shift;
}

saegpu::Gpu gpu;

inline void gpu_predict(const ForestF32& f, double* out) {
  gpu.predict(f.nodes.data(), f.pred.data(), f.start.data(), f.start.size(), f.nodes.size(), out);
}

// rows of a window when the population goes through the GPU one window after the other
inline std::size_t gpu_window(std::size_t n, std::size_t p) {
  const std::size_t cap = gpu.capacity_rows(p);
  if (cap == 0) stop("The memory of the GPU is too small for this population.");
  return std::min(n, cap);
}

}  // namespace

// [[Rcpp::export(rng = false)]]
SEXP cpp_pop_create(double n, int p) {
  PopF32* pop = new PopF32;
  pop->n = (std::size_t)n;
  pop->p = (std::size_t)p;
  pop->x.resize(pop->n * pop->p);
  return XPtr<PopF32>(pop, true);
}

// Changes the number of rows of the population (its memory is kept when it suffices): one
// object serves all the chunks of a population that is not held in RAM.
// [[Rcpp::export(rng = false)]]
void cpp_pop_resize(SEXP pop_ptr, double n) {
  XPtr<PopF32> pop(pop_ptr);
  pop->n = (std::size_t)n;
  if (pop->x.size() < pop->n * pop->p) pop->x.resize(pop->n * pop->p);
}

// Copies x into the rows starting at row0 (0-based); returns the number of values that are
// not exactly representable as float.
// [[Rcpp::export(rng = false)]]
double cpp_pop_fill(SEXP pop_ptr, double row0, const NumericMatrix& x, int num_threads) {
  XPtr<PopF32> pop(pop_ptr);
  const std::size_t n = x.nrow(), p = pop->p, r0 = (std::size_t)row0;
  if ((std::size_t)x.ncol() != p || r0 + n > pop->n) stop("Population chunk of the wrong size.");
  const double* X = x.begin();
  float* P = pop->x.data() + r0 * p;
  const std::size_t block = 4096;
  std::atomic<std::size_t> bad(0);
  parallel_tasks(num_threads, (n + block - 1) / block, [&](std::size_t b) {
    const std::size_t i0 = b * block, i1 = std::min(n, i0 + block);
    std::size_t nbad = 0;
    for (std::size_t j = 0; j < p; ++j) {
      const double* col = X + j * n;
      for (std::size_t i = i0; i < i1; ++i) {
        const float v = (float)col[i];
        nbad += ((double)v != col[i]);
        P[i * p + j] = v;
      }
    }
    bad += nbad;
  });
  return (double)bad.load();
}

// Packs a flat forest; NULL if it does not fit in the compact nodes (more than 255
// covariates or 2^24 nodes per tree).
// [[Rcpp::export(rng = false)]]
SEXP cpp_forest_pack(const IntegerVector& var, const NumericVector& val, const IntegerVector& left,
                     const IntegerVector& right, const IntegerVector& tree_start,
                     const IntegerVector& tree_depth, int p) {
  const std::size_t ntree = tree_start.size(), nnode = var.size();
  if (p > 255) return R_NilValue;
  XPtr<ForestF32> f(new ForestF32, true);
  f->nodes.resize(nnode);
  f->pred.assign(val.begin(), val.end());
  f->start.assign(tree_start.begin(), tree_start.end());
  f->depth.assign(tree_depth.begin(), tree_depth.end());
  for (std::size_t t = 0; t < ntree; ++t) {
    const std::size_t off = tree_start[t];
    const std::size_t end = (t + 1 < ntree) ? (std::size_t)tree_start[t + 1] : nnode;
    if (end - off > 0xFFFFFFu) return R_NilValue;
    for (std::size_t i = off; i < end; ++i) {
      if (left[i] == 0 && right[i] == 0) {
        f->nodes[i].split = std::numeric_limits<float>::infinity();
        f->nodes[i].var_left = (uint32_t)(i - off);
      } else {
        if (right[i] != left[i] + 1) stop("Unexpected ranger forest layout (right child != left child + 1).");
        if (var[i] < 0 || var[i] >= p) stop("Split variable index out of range.");
        f->nodes[i].split = float_floor(val[i]);
        f->nodes[i].var_left = ((uint32_t)var[i] << 24) | (uint32_t)left[i];
      }
    }
  }
  return f;
}

// Predictions of one forest for the whole population.
// [[Rcpp::export(rng = false)]]
NumericVector cpp_pop_predict(SEXP pop_ptr, SEXP forest_ptr, int num_threads, int use_gpu = 0,
                              int block_rows = 4096) {
  XPtr<PopF32> pop(pop_ptr);
  XPtr<ForestF32> f(forest_ptr);
  NumericVector out = no_init(pop->n);
  double* O = out.begin();
  if (use_gpu) {
    try {
      if (use_gpu == 1) {
        gpu_predict(*f, O);
      } else {
        const std::size_t win = gpu_window(pop->n, pop->p);
        for (std::size_t off = 0; off < pop->n; off += win) {
          gpu.load(pop->x.data() + off * pop->p, std::min(win, pop->n - off), pop->p);
          gpu_predict(*f, O + off);
        }
      }
    } catch (const std::exception& e) {
      stop("GPU prediction failed: %s", e.what());
    }
    const double ntree = (double)f->start.size();
    for (std::size_t i = 0; i < pop->n; ++i) O[i] /= ntree;
    return out;
  }
  const std::size_t n = pop->n, p = pop->p, block = std::max(16, block_rows);
  const double nt = (double)f->start.size();
  parallel_tasks(num_threads, (n + block - 1) / block, [&](std::size_t b) {
    const std::size_t i0 = b * block, nb = std::min(n, i0 + block) - i0;
    predict_block(*f, pop->x.data() + i0 * p, p, nb, O + i0);
    for (std::size_t i = i0; i < i0 + nb; ++i) O[i] /= nt;
  });
  return out;
}

// Cell sums of the (back-transformed) predictions of several forests over the population:
// matrix ncell x forests. bt: one list (u, tab, t0, dt) per forest as for cpp_bt_sum(), or an
// empty list without transformation. use_gpu: 0 CPU; 1 GPU, with the population already on the
// device (cpp_gpu_load); 2 GPU, with the population loaded here one window of rows after the
// other, each predicted by all the forests (population larger than the memory of the device, or
// a chunk of a population that is not held in RAM).
// [[Rcpp::export(rng = false)]]
List cpp_boot_pass(SEXP pop_ptr, const List& forests, const IntegerVector& dom, const IntegerVector& cell,
                   int ncell, const List& bt, const IntegerVector& k_dom, double chunk_rows,
                   int num_threads, int use_gpu = 0, int block_rows = 4096) {
  XPtr<PopF32> pop(pop_ptr);
  const std::size_t n = pop->n, p = pop->p, nf = forests.size();
  if (use_gpu == 1 && gpu.loaded_rows() != n) stop("The population is not on the GPU.");
  if ((std::size_t)dom.size() != n || (std::size_t)cell.size() != n) stop("dom and cell must have the population length.");
  const bool transform = bt.size() > 0;
  const std::size_t chunk = (std::size_t)std::max(1.0, chunk_rows), nchunk = (n + chunk - 1) / chunk;
  const std::size_t block = std::max(16, block_rows), nblock = (n + block - 1) / block;

  std::vector<const ForestF32*> F(nf);
  std::vector<const double*> U(nf, nullptr), TAB(nf, nullptr);
  std::vector<double> T0(nf, 0.0), DT(nf, 1.0);
  int ng = 0;
  for (std::size_t j = 0; j < nf; ++j) {
    F[j] = XPtr<ForestF32>(as<SEXP>(forests[j])).get();
    if (transform) {
      List b = bt[j];
      NumericVector u = b["u"];
      NumericMatrix tab = b["tab"];
      U[j] = u.begin();
      TAB[j] = tab.begin();
      ng = tab.nrow();
      T0[j] = as<double>(b["t0"]);
      DT[j] = as<double>(b["dt"]);
    }
  }
  const int* DOM = dom.begin();
  const int* CELL = cell.begin();
  const int* KD = k_dom.begin();

  std::vector<double> pred(n * nf);
  std::vector<double> part((std::size_t)ncell * nchunk * nf, 0.0);
  std::atomic<std::size_t> clamped(0);

  // cell sums of forest j over one chunk of rows
  auto sum_chunk = [&](std::size_t j, std::size_t c) {
    const double* P = pred.data() + j * n;
    double* S = part.data() + (j * nchunk + c) * (std::size_t)ncell;
    const std::size_t i1 = std::min(n, (c + 1) * chunk);
    if (!transform) {
      for (std::size_t i = c * chunk; i < i1; ++i) S[CELL[i] - 1] += P[i];
      return;
    }
    const double xmax = (double)(ng - 1) - 1e-9;
    std::size_t ncl = 0;
    for (std::size_t i = c * chunk; i < i1; ++i) {
      const int d = DOM[i] - 1;
      const double* tab = TAB[j] + (std::size_t)(KD[d] - 1) * ng;
      double x = (P[i] + U[j][d] - T0[j]) / DT[j];
      if (x < 0.0) { x = 0.0; ++ncl; } else if (x > xmax) { x = xmax; ++ncl; }
      const int g = (int)x;
      const double w = x - g;
      S[CELL[i] - 1] += tab[g] * (1.0 - w) + tab[g + 1] * w;
    }
    clamped += ncl;
  };

  if (use_gpu == 2) {
    std::string error;
    try {
      const std::size_t win = gpu_window(n, p);
      for (std::size_t off = 0; off < n; off += win) {
        gpu.load(pop->x.data() + off * p, std::min(win, n - off), p);
        for (std::size_t j = 0; j < nf; ++j) gpu_predict(*F[j], pred.data() + j * n + off);
      }
    } catch (const std::exception& e) {
      error = e.what();
    }
    if (!error.empty()) stop("GPU prediction failed: %s", error.c_str());
    parallel_tasks(num_threads, nf * nchunk, [&](std::size_t k) {
      const std::size_t j = k / nchunk, c = k % nchunk, i1 = std::min(n, (c + 1) * chunk);
      double* O = pred.data() + j * n;
      const double ntree = (double)F[j]->start.size();
      for (std::size_t i = c * chunk; i < i1; ++i) O[i] /= ntree;
      sum_chunk(j, c);
    });
  } else if (use_gpu) {
    // the GPU works on forest j while the CPU threads sum forest j - 1
    std::thread summing;
    std::string error;
    for (std::size_t j = 0; j < nf && error.empty(); ++j) {
      double* O = pred.data() + j * n;
      try {
        gpu_predict(*F[j], O);
      } catch (const std::exception& e) {
        error = e.what();
      }
      if (summing.joinable()) summing.join();
      if (error.empty()) {
        summing = std::thread([&, j, O]() {
          const double ntree = (double)F[j]->start.size();
          parallel_tasks(num_threads, nchunk, [&](std::size_t c) {
            const std::size_t i1 = std::min(n, (c + 1) * chunk);
            for (std::size_t i = c * chunk; i < i1; ++i) O[i] /= ntree;
            sum_chunk(j, c);
          });
        });
      }
    }
    if (summing.joinable()) summing.join();
    if (!error.empty()) stop("GPU prediction failed: %s", error.c_str());
  } else {
    parallel_tasks(num_threads, nf * nblock, [&](std::size_t task) {
      const std::size_t j = task / nblock, i0 = (task % nblock) * block;
      const std::size_t nb = std::min(n, i0 + block) - i0;
      double* O = pred.data() + j * n + i0;
      predict_block(*F[j], pop->x.data() + i0 * p, p, nb, O);
      const double nt = (double)F[j]->start.size();
      for (std::size_t i = 0; i < nb; ++i) O[i] /= nt;
    });
    parallel_tasks(num_threads, nf * nchunk, [&](std::size_t k) { sum_chunk(k / nchunk, k % nchunk); });
  }

  NumericMatrix S(ncell, nf);
  for (std::size_t j = 0; j < nf; ++j) {
    double* Sj = S.begin() + j * (std::size_t)ncell;
    for (std::size_t c = 0; c < nchunk; ++c) {
      const double* q = part.data() + (j * nchunk + c) * (std::size_t)ncell;
      for (int i = 0; i < ncell; ++i) Sj[i] += q[i];
    }
  }
  return List::create(Named("sum") = S, Named("clamped") = (double)clamped.load());
}

// One replicate of a bootstrap population under the Box-Cox transformation: as
// cpp_boot_errors(), but E holds the sums per cell of the values on the original scale,
// Tinv(base[i] + u_dom[d] + e), and e_sel stays on the transformed scale. The errors are drawn
// serially, from the same random stream as cpp_boot_errors(); the back-transformation of the
// units, the expensive part, is multi-threaded. Uses 8 bytes per population unit.
// [[Rcpp::export]]
List cpp_boot_errors_bc(const IntegerVector& dom, const IntegerVector& cell, int ncell,
                        const IntegerVector& offset, const IntegerVector& K, const NumericVector& pool,
                        const IntegerVector& sel, const NumericVector& base, const NumericVector& u_dom,
                        double bc_lambda, double bc_shift, int num_threads) {
  const std::size_t n = dom.size(), ns = sel.size();
  if ((std::size_t)cell.size() != n || (std::size_t)base.size() != n) stop("dom, cell and base must have the same length.");
  if (u_dom.size() < K.size()) stop("u_dom must have one value per domain.");
  NumericVector E(ncell), esel(ns);
  const int *DOM = dom.begin(), *OFF = offset.begin(), *KK = K.begin(), *CELL = cell.begin();
  const double *POOL = pool.begin(), *BASE = base.begin(), *UD = u_dom.begin();
  std::vector<double> e(n);
  for (std::size_t i = 0; i < n; ++i) {
    const int d = DOM[i] - 1;
    e[i] = POOL[OFF[d] + (int)R_unif_index((double)KK[d])];
  }
  for (std::size_t j = 0; j < ns; ++j) {
    if (sel[j] < 1 || (std::size_t)sel[j] > n) stop("sel must be within 1..length(dom).");
    esel[j] = e[sel[j] - 1];
  }
  const std::size_t block = 16384;
  double* V = e.data();
  parallel_tasks(num_threads, (n + block - 1) / block, [&](std::size_t b) {
    const std::size_t i1 = std::min(n, (b + 1) * block);
    for (std::size_t i = b * block; i < i1; ++i) V[i] = bc_inv(BASE[i] + UD[DOM[i] - 1] + V[i], bc_lambda, bc_shift);
  });
  for (std::size_t i = 0; i < n; ++i) E[CELL[i] - 1] += V[i];
  return List::create(Named("E") = E, Named("e_sel") = esel);
}

// Opens a GPU (compiles the kernel); returns its name, memory (bytes, as used by the package),
// the rows of p covariates it can hold and whether it shares the memory of the host.
// [[Rcpp::export(rng = false)]]
List cpp_gpu_open(int device = 0, int p = 1) {
  try {
    gpu.open(device);
  } catch (const std::exception& e) {
    gpu.close();
    stop("%s", e.what());
  }
  return List::create(Named("name") = gpu.info(), Named("memory") = gpu.memory(),
                      Named("capacity_rows") = (double)gpu.capacity_rows((std::size_t)std::max(1, p)),
                      Named("unified") = gpu.unified());
}

// Copies the population to the GPU if it fits in its memory (TRUE); otherwise nothing is done
// (FALSE) and the population has to go through the device in windows (use_gpu = 2).
// [[Rcpp::export(rng = false)]]
bool cpp_gpu_load(SEXP pop_ptr) {
  XPtr<PopF32> pop(pop_ptr);
  if (!gpu.is_open()) stop("The GPU is not open.");
  if (pop->n > gpu.capacity_rows(pop->p)) return false;
  try {
    gpu.load(pop->x.data(), pop->n, pop->p);
  } catch (const std::exception& e) {
    stop("%s", e.what());
  }
  return true;
}

// [[Rcpp::export(rng = false)]]
void cpp_gpu_close() { gpu.close(); }
