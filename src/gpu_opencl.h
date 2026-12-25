// Minimal OpenCL backend for forest prediction on a GPU.
//
// The OpenCL library (installed with the GPU driver) is opened at run time and the kernel
// is compiled by the driver: no toolkit is needed to install or use the package, and
// machines without a GPU are not affected. Every row walks its trees one after the other at
// its own pace, adding the leaf values in the order of the trees in double precision:
// the sums are bit-identical to those of the CPU.

#ifndef SAE_GPU_OPENCL_H
#define SAE_GPU_OPENCL_H

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <cstdlib>
#include <vector>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#define SAE_CL_CALL __stdcall
#else
#include <dlfcn.h>
#define SAE_CL_CALL
#endif

namespace saegpu {

// the few OpenCL 1.2 declarations needed
typedef int32_t cl_int;
typedef uint32_t cl_uint;
typedef uint64_t cl_ulong;
typedef void* cl_handle;
const cl_ulong DEVICE_TYPE_GPU = 1 << 2;
const cl_uint DEVICE_NAME = 0x102B, DEVICE_GLOBAL_MEM_SIZE = 0x101F, DEVICE_MAX_MEM_ALLOC_SIZE = 0x1010,
              DEVICE_DOUBLE_FP_CONFIG = 0x1032, DEVICE_HOST_UNIFIED_MEMORY = 0x1035, PROGRAM_BUILD_LOG = 0x1183;
const cl_ulong MEM_WRITE_ONLY = 1 << 1, MEM_READ_ONLY = 1 << 2;

struct Api {
  cl_int(SAE_CL_CALL* GetPlatformIDs)(cl_uint, cl_handle*, cl_uint*);
  cl_int(SAE_CL_CALL* GetDeviceIDs)(cl_handle, cl_ulong, cl_uint, cl_handle*, cl_uint*);
  cl_int(SAE_CL_CALL* GetDeviceInfo)(cl_handle, cl_uint, size_t, void*, size_t*);
  cl_handle(SAE_CL_CALL* CreateContext)(const intptr_t*, cl_uint, const cl_handle*, void*, void*, cl_int*);
  cl_handle(SAE_CL_CALL* CreateCommandQueue)(cl_handle, cl_handle, cl_ulong, cl_int*);
  cl_handle(SAE_CL_CALL* CreateProgramWithSource)(cl_handle, cl_uint, const char**, const size_t*, cl_int*);
  cl_int(SAE_CL_CALL* BuildProgram)(cl_handle, cl_uint, const cl_handle*, const char*, void*, void*);
  cl_int(SAE_CL_CALL* GetProgramBuildInfo)(cl_handle, cl_handle, cl_uint, size_t, void*, size_t*);
  cl_handle(SAE_CL_CALL* CreateKernel)(cl_handle, const char*, cl_int*);
  cl_handle(SAE_CL_CALL* CreateBuffer)(cl_handle, cl_ulong, size_t, void*, cl_int*);
  cl_int(SAE_CL_CALL* EnqueueWriteBuffer)(cl_handle, cl_handle, cl_uint, size_t, size_t, const void*, cl_uint, const void*, void*);
  cl_int(SAE_CL_CALL* EnqueueReadBuffer)(cl_handle, cl_handle, cl_uint, size_t, size_t, void*, cl_uint, const void*, void*);
  cl_int(SAE_CL_CALL* SetKernelArg)(cl_handle, cl_uint, size_t, const void*);
  cl_int(SAE_CL_CALL* EnqueueNDRangeKernel)(cl_handle, cl_handle, cl_uint, const size_t*, const size_t*, const size_t*, cl_uint, const void*, void*);
  cl_int(SAE_CL_CALL* Finish)(cl_handle);
  cl_int(SAE_CL_CALL* ReleaseMemObject)(cl_handle);
  cl_int(SAE_CL_CALL* ReleaseKernel)(cl_handle);
  cl_int(SAE_CL_CALL* ReleaseProgram)(cl_handle);
  cl_int(SAE_CL_CALL* ReleaseCommandQueue)(cl_handle);
  cl_int(SAE_CL_CALL* ReleaseContext)(cl_handle);
};

static const char* KERNEL_SRC = R"CLC(
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#pragma OPENCL FP_CONTRACT OFF
__kernel void predict(__global const float* restrict x, __global const uint2* restrict nodes,
                      __global const double* restrict pred, __global const int* restrict start,
                      const int ntree, const int p, __global double* restrict out) {
  /* x and out refer to one block of rows of the population */
  const size_t row = get_global_id(0);
  __global const float* xr = x + row * (size_t)p;
  double sum = 0.0;
  int t = 0;
  uint base = (uint)start[0], cur = 0;
  while (t < ntree) {
    const uint2 nd = nodes[base + cur];
    if (nd.x == 0x7F800000u) {      /* +Inf: terminal node */
      sum += pred[base + cur];
      ++t;
      base = t < ntree ? (uint)start[t] : 0u;
      cur = 0;
    } else {
      cur = (nd.y & 0xFFFFFFu) + (xr[nd.y >> 24] > as_float(nd.x) ? 1u : 0u);
    }
  }
  out[row] = sum;
}
)CLC";

// The GPU holds a window of rows of the population: all of it when it fits in the memory of the
// device (loaded once), otherwise one window after the other (see cpp_boot_pass). A window is
// stored in blocks of whole rows, because one buffer cannot exceed the largest allocation of
// the device (a quarter of its memory on NVIDIA cards).
class Gpu {
 public:
  bool is_open() const { return queue_ != nullptr; }
  const std::string& info() const { return info_; }
  double memory() const { return (double)mem_; }
  bool unified() const { return unified_; }
  std::size_t loaded_rows() const { return m_; }

  // Opens the device and compiles the kernel. SAE_GPU_MEM_MB lowers the memory taken as available,
  // SAE_GPU_WINDOW_ROWS the rows of a window and SAE_GPU_BLOCK_ROWS those of a block (tests).
  void open(int device) {
    close();
    load_api();
    cl_uint np = 0;
    if (cl.GetPlatformIDs(0, nullptr, &np) != 0 || np == 0) throw std::runtime_error("no OpenCL platform found");
    std::vector<cl_handle> plats(np), devs;
    cl.GetPlatformIDs(np, plats.data(), nullptr);
    for (cl_handle pl : plats) {
      cl_uint nd = 0;
      if (cl.GetDeviceIDs(pl, DEVICE_TYPE_GPU, 0, nullptr, &nd) != 0 || nd == 0) continue;
      std::vector<cl_handle> d(nd);
      cl.GetDeviceIDs(pl, DEVICE_TYPE_GPU, nd, d.data(), nullptr);
      for (cl_handle h : d) {
        cl_ulong dbl = 0;
        cl.GetDeviceInfo(h, DEVICE_DOUBLE_FP_CONFIG, sizeof dbl, &dbl, nullptr);
        if (dbl != 0) devs.push_back(h);
      }
    }
    if (device < 0 || (std::size_t)device >= devs.size()) throw std::runtime_error("no OpenCL GPU with double precision found");
    dev_ = devs[device];
    char name[256] = {0};
    cl_ulong mem = 0, maxalloc = 0;
    cl_uint uni = 0;
    cl.GetDeviceInfo(dev_, DEVICE_NAME, sizeof name - 1, name, nullptr);
    cl.GetDeviceInfo(dev_, DEVICE_GLOBAL_MEM_SIZE, sizeof mem, &mem, nullptr);
    cl.GetDeviceInfo(dev_, DEVICE_MAX_MEM_ALLOC_SIZE, sizeof maxalloc, &maxalloc, nullptr);
    cl.GetDeviceInfo(dev_, DEVICE_HOST_UNIFIED_MEMORY, sizeof uni, &uni, nullptr);
    info_ = std::string(name) + " (" + std::to_string(mem / 1048576) + " MB)";
    unified_ = uni != 0;
    if (const char* e = std::getenv("SAE_GPU_MEM_MB")) {
      const double v = std::atof(e) * 1048576.0;
      if (v > 0 && v < (double)mem) mem = (cl_ulong)v;
    }
    mem_ = mem;
    maxalloc_ = std::min(maxalloc, mem);

    cl_int rc = 0;
    ctx_ = cl.CreateContext(nullptr, 1, &dev_, nullptr, nullptr, &rc);
    check(rc, "clCreateContext");
    queue_ = cl.CreateCommandQueue(ctx_, dev_, 0, &rc);
    check(rc, "clCreateCommandQueue");
    prog_ = cl.CreateProgramWithSource(ctx_, 1, &KERNEL_SRC, nullptr, &rc);
    check(rc, "clCreateProgramWithSource");
    rc = cl.BuildProgram(prog_, 1, &dev_, "", nullptr, nullptr);
    if (rc != 0) {
      std::vector<char> log(16384, 0);
      cl.GetProgramBuildInfo(prog_, dev_, PROGRAM_BUILD_LOG, log.size() - 1, log.data(), nullptr);
      throw std::runtime_error(std::string("OpenCL kernel build failed: ") + log.data());
    }
    kern_ = cl.CreateKernel(prog_, "predict", &rc);
    check(rc, "clCreateKernel");
    slice_ = 65536;
  }

  // rows of p covariates that a block and the whole window can hold
  std::size_t block_rows(std::size_t p) const {
    std::size_t block = (std::size_t)(maxalloc_ / (p * sizeof(float)));
    block = std::min(block, (std::size_t)(maxalloc_ / sizeof(double)));
    if (const char* e = std::getenv("SAE_GPU_BLOCK_ROWS")) {
      const long long v = std::atoll(e);
      if (v > 0 && (std::size_t)v < block) block = (std::size_t)v;
    }
    return block;
  }
  std::size_t capacity_rows(std::size_t p) const {
    const std::size_t cap = capacity_rows_device(p);
    if (const char* e = std::getenv("SAE_GPU_WINDOW_ROWS")) {   // tests
      const long long v = std::atoll(e);
      if (v > 0 && (std::size_t)v < cap) return (std::size_t)v;
    }
    return cap;
  }
  std::size_t capacity_rows_device(std::size_t p) const {
    // a tenth of the memory and 256 MB are left to the forests and to the driver
    const double usable = 0.9 * (double)mem_ - 268435456.0;
    const std::size_t block = block_rows(p);
    if (block == 0 || usable <= 0.0) return 0;
    const double rowbytes = (double)(p * sizeof(float));
    const double rows = (usable - (double)block * sizeof(double)) / rowbytes;
    if (rows >= (double)block) return (std::size_t)rows;
    return std::min(block, (std::size_t)(usable / (rowbytes + sizeof(double))));   // less than one block
  }

  // Copies m rows (row-major, p covariates) to the device; the buffers are kept when they fit.
  void load(const float* x, std::size_t m, std::size_t p) {
    if (!is_open()) throw std::runtime_error("the GPU is not open");
    if (m == 0 || m > capacity_rows(p)) throw std::runtime_error("the rows do not fit in the memory of the GPU " + info_);
    const std::size_t rowbytes = p * sizeof(float), block = block_rows(p);
    if (p != p_ || m > cap_rows_) {
      release_window();
      for (std::size_t off = 0; off < m; off += block) bx_.push_back(buffer(MEM_READ_ONLY, std::min(block, m - off) * rowbytes));
      bout_ = buffer(MEM_WRITE_ONLY, std::min(block, m) * sizeof(double));
      cap_rows_ = m;
      p_ = p;
      block_ = block;
    }
    for (std::size_t off = 0, k = 0; off < m; off += block_, ++k) write(bx_[k], x + off * p, std::min(block_, m - off) * rowbytes);
    m_ = m;
  }

  // sums over trees for every loaded row
  void predict(const void* nodes, const double* pred, const int* start, std::size_t ntree, std::size_t nnode,
               double* out) {
    if (!is_open() || m_ == 0) throw std::runtime_error("no population on the GPU");
    if (nnode > cap_nodes_) {
      release(bnodes_);
      release(bpred_);
      cap_nodes_ = nnode + nnode / 4;
      bnodes_ = buffer(MEM_READ_ONLY, cap_nodes_ * 8);
      bpred_ = buffer(MEM_READ_ONLY, cap_nodes_ * 8);
    }
    if (ntree > cap_trees_) {
      release(bstart_);
      cap_trees_ = ntree;
      bstart_ = buffer(MEM_READ_ONLY, cap_trees_ * 4);
    }
    write(bnodes_, nodes, nnode * 8);
    write(bpred_, pred, nnode * 8);
    write(bstart_, start, ntree * 4);
    const cl_int nt = (cl_int)ntree, p = (cl_int)p_;
    arg(1, sizeof(cl_handle), &bnodes_);
    arg(2, sizeof(cl_handle), &bpred_);
    arg(3, sizeof(cl_handle), &bstart_);
    arg(4, sizeof nt, &nt);
    arg(5, sizeof p, &p);
    arg(6, sizeof(cl_handle), &bout_);
    // slices of about a quarter of a second: the watchdog of GPUs driving a display
    // stops longer kernels
    const std::size_t local = 64;
    for (std::size_t r0 = 0, k = 0; r0 < m_; r0 += block_, ++k) {
      const std::size_t mb = std::min(block_, m_ - r0);
      arg(0, sizeof(cl_handle), &bx_[k]);
      for (std::size_t off = 0; off < mb;) {
        std::size_t m = std::min(slice_, mb - off);
        const bool whole = m % local == 0;
        const auto t0 = std::chrono::steady_clock::now();
        check(cl.EnqueueNDRangeKernel(queue_, kern_, 1, &off, &m, whole ? &local : nullptr, 0, nullptr, nullptr),
              "clEnqueueNDRangeKernel");
        check(cl.Finish(queue_), "clFinish");
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (m == slice_) {
          if (s < 0.12) slice_ *= 2;
          else if (s > 0.6 && slice_ > 4096) slice_ /= 2;
        }
        off += m;
      }
      check(cl.EnqueueReadBuffer(queue_, bout_, 1, 0, mb * sizeof(double), out + r0, 0, nullptr, nullptr), "clEnqueueReadBuffer");
    }
  }

  void close() {
    release_window();
    release(bnodes_); release(bpred_); release(bstart_);
    cap_nodes_ = cap_trees_ = 0;
    if (kern_) cl.ReleaseKernel(kern_);
    if (prog_) cl.ReleaseProgram(prog_);
    if (queue_) cl.ReleaseCommandQueue(queue_);
    if (ctx_) cl.ReleaseContext(ctx_);
    kern_ = prog_ = queue_ = ctx_ = nullptr;
  }

 private:
  Api cl;
  bool loaded_ = false;
  cl_handle dev_ = nullptr, ctx_ = nullptr, queue_ = nullptr, prog_ = nullptr, kern_ = nullptr;
  std::vector<cl_handle> bx_;
  cl_handle bout_ = nullptr, bnodes_ = nullptr, bpred_ = nullptr, bstart_ = nullptr;
  std::size_t m_ = 0, p_ = 0, cap_rows_ = 0, block_ = 0, cap_nodes_ = 0, cap_trees_ = 0, slice_ = 65536;
  cl_ulong mem_ = 0, maxalloc_ = 0;
  bool unified_ = false;
  std::string info_;

  void release_window() {
    for (cl_handle& b : bx_) release(b);
    bx_.clear();
    release(bout_);
    m_ = cap_rows_ = p_ = 0;
  }

  static void check(cl_int rc, const char* what) {
    if (rc != 0) throw std::runtime_error(std::string(what) + " failed (OpenCL error " + std::to_string(rc) + ")");
  }
  cl_handle buffer(cl_ulong flags, std::size_t bytes) {
    cl_int rc = 0;
    cl_handle b = cl.CreateBuffer(ctx_, flags, bytes, nullptr, &rc);
    check(rc, "clCreateBuffer");
    return b;
  }
  void write(cl_handle b, const void* src, std::size_t bytes) {
    check(cl.EnqueueWriteBuffer(queue_, b, 1, 0, bytes, src, 0, nullptr, nullptr), "clEnqueueWriteBuffer");
  }
  void arg(cl_uint i, std::size_t size, const void* v) { check(cl.SetKernelArg(kern_, i, size, v), "clSetKernelArg"); }
  void release(cl_handle& b) {
    if (b) cl.ReleaseMemObject(b);
    b = nullptr;
  }

  template <class T>
  void symbol(void* lib, const char* name, T& f) {
#ifdef _WIN32
    f = reinterpret_cast<T>(reinterpret_cast<void*>(GetProcAddress((HMODULE)lib, name)));
#else
    f = reinterpret_cast<T>(dlsym(lib, name));
#endif
    if (!f) throw std::runtime_error(std::string("OpenCL function not found: ") + name);
  }
  void load_api() {
    if (loaded_) return;
#ifdef _WIN32
    void* lib = (void*)LoadLibraryA("OpenCL.dll");
#else
    void* lib = dlopen("libOpenCL.so.1", RTLD_NOW | RTLD_LOCAL);
#endif
    if (!lib) throw std::runtime_error("the OpenCL library is not installed");
#define SAE_CL_SYMBOL(f) symbol(lib, "cl" #f, cl.f)
    SAE_CL_SYMBOL(GetPlatformIDs); SAE_CL_SYMBOL(GetDeviceIDs); SAE_CL_SYMBOL(GetDeviceInfo);
    SAE_CL_SYMBOL(CreateContext); SAE_CL_SYMBOL(CreateCommandQueue); SAE_CL_SYMBOL(CreateProgramWithSource);
    SAE_CL_SYMBOL(BuildProgram); SAE_CL_SYMBOL(GetProgramBuildInfo); SAE_CL_SYMBOL(CreateKernel);
    SAE_CL_SYMBOL(CreateBuffer); SAE_CL_SYMBOL(EnqueueWriteBuffer); SAE_CL_SYMBOL(EnqueueReadBuffer);
    SAE_CL_SYMBOL(SetKernelArg); SAE_CL_SYMBOL(EnqueueNDRangeKernel); SAE_CL_SYMBOL(Finish);
    SAE_CL_SYMBOL(ReleaseMemObject); SAE_CL_SYMBOL(ReleaseKernel); SAE_CL_SYMBOL(ReleaseProgram);
    SAE_CL_SYMBOL(ReleaseCommandQueue); SAE_CL_SYMBOL(ReleaseContext);
#undef SAE_CL_SYMBOL
    loaded_ = true;
  }
};

}  // namespace saegpu

#endif
