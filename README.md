# SAEforestHPC

Scalable Mixed Effects Random Forests (MERFs) for Small Area Estimation, for GPUs and
computing clusters.

`SAEforestHPC` is the version of [SAEforestArrow](https://github.com/VangiElia/SAEforestArrow)
for large runs: hundreds of millions of population units and hundreds of bootstrap
replicates. Both are forks of [SAEforest](https://github.com/krennpa/SAEforest) 1.0.1
(Krennmair & Frink) for MERF-based small area estimation of domain **means and totals with
nonparametric bootstrap MSE** on very large unit-level populations, such as raster cells.
The interface is the same: code written for `SAEforestArrow` runs after changing the
`library()` call, and the two packages can be installed side by side.

It also runs on a workstation or a laptop. Without a GPU the bootstrap forests are predicted
on the CPU; with little RAM the population is read from disk in chunks.

**Status: in development.** `SAEforestArrow` is the stable package, and the one to use to
reproduce published results. Functions and defaults of `SAEforestHPC` may still change.

## What it adds to SAEforestArrow

* **GPU prediction of the bootstrap forests** (`backend = "gpu"`). The bootstrap forests
  are predicted over the population by an OpenCL kernel. Only the driver of the graphics
  card is needed (no CUDA toolkit). Sums are accumulated in double precision in tree order.
* **Faster CPU prediction** (`backend = "cpu"`). The covariates are held in RAM in single
  precision (4 bytes per unit and covariate) and the forests use compact 8-byte nodes.
* **Automatic choice** (`backend = "auto"`, the default). A GPU is used if one is
  available, otherwise the CPU. If the population does not fit in the memory of the GPU it
  is passed through it in windows of rows; if it does not fit in RAM, or the covariates are
  not exactly representable in single precision, it is read from the disk cache in chunks
  (`backend = "stream"` forces this). The backend used is in `PopInfo$backend`.
* **Identical results.** Estimates, MSE and bootstrap replicates are the same with all
  backends, and the same as `SAEforestArrow` 2.0.1 for the same seed, on the same machine.
  Machines with a different compiler or mathematical library can give slightly different
  forests.
* **Second random intercept** (`upper_effect`): groups of domains, e.g. provinces or
  regions for municipalities. Domains without sample units receive the predicted effect of
  their group; the bootstrap resamples the random effects at both levels.
* **Post-estimation adjustment** (`SAEcalibrate()`): spread correction of the domain
  estimates and benchmarking to a direct estimate of the overall mean, with the bootstrap
  MSE recomputed from the stored replicates.
* **Faster bootstrap steps.** The forests of the error SD correction and the bootstrap
  MERFs are fitted by the same set of processes; the back-transformation of the bootstrap
  populations is multi-threaded.
* **Clusters.** The default number of cores is read from the Slurm job
  (`SLURM_JOB_CPUS_PER_NODE`), the memory check respects the memory requested by the job, and
  with `backend = "auto"` a GPU is not used inside a Slurm job that did not request one.

## What it shares with SAEforestArrow

As `SAEforestArrow`, with respect to SAEforest:

* `SAEpopulation()` builds the population directly from a raster: a mask layer
  selects the population cells, domains are given as polygons (rasterized by cell centre)
  and all or selected layers are the covariates. Valid cells are extracted once, in
  parallel and block-wise, into an on-disk `fst` cache that is streamed in chunks.
* A scalable estimation engine, used by default by `SAEforest_model()` for domain means.
  Its memory use does not grow with population size × bootstrap replications. Point
  estimates are identical to the original implementation, and the bootstrap follows the
  same scheme (Krennmair & Schmid, 2022).
* Domain totals (`total_factor`) and their MSE; `SAEaggregate()` for exact bootstrap MSEs
  of any aggregation of domains (e.g. municipalities to provinces, regions, country).
* `flatten_forest()` / `predict_flat_forest()`: multi-threaded C++ prediction of
  `ranger` regression forests, bit-identical to `ranger::predict()` but much faster
  with many covariates.
* Optional Box-Cox transformed MERF (`transform = "boxcox"`, `bc_lambda`, `bc_shift`) for
  skewed, heteroscedastic targets. Domain means are empirical-best-type back-transformations
  (expected back-transformed value given the predicted random effect, Gauss-Hermite
  quadrature), and the bootstrap runs on the transformed scale with unit-level
  back-transformed true values. With a transformation, bootstrap unit errors are drawn from
  all residuals (`boot_error_pool`).
* Optional heteroscedastic bootstrap variants (`boot_hetero`). The default reproduces the
  bootstrap of the original package.

## Installation

The package contains C++ code: on Windows [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
matching your R version is required, on macOS the Xcode command line tools. The GPU backend
needs no additional library at build time: the OpenCL driver is loaded at run time, and the
package works without it on the CPU.

```r
# from GitHub
install.packages("remotes")
remotes::install_github("VangiElia/SAEforestHPC")

# or from a local copy
remotes::install_local("path/to/SAEforestHPC")
# or, for development
devtools::load_all("path/to/SAEforestHPC")
```

## Example: GPU run with a provincial random effect

```r
library(SAEforestHPC)

pop <- SAEpopulation("cache/population")               # cache built once from the raster

# municipalities (domains) nested in provinces and regions: one row per municipality
groups <- unique(domains[, c("municipality", "province", "region")])

model <- SAEforest_model(Y = smp$volume, X = smp[, pop$predictors], dName = "municipality",
                         smp_data = smp, pop_data = pop,
                         MSE = "nonparametric", B = 500, B_adj = 100, total_factor = 0.49,
                         transform = "boxcox", bc_lambda = 0.35, bc_shift = 1,
                         upper_effect = groups[, c("municipality", "province")],
                         backend = "auto",              # GPU if available, otherwise CPU
                         num.trees = 500, seed = 1)

model$PopInfo$backend                                   # backend actually used
SAEaggregate(model, groups[, c("municipality", "region")], name = "region")

# spread correction within regions and benchmarking to a direct estimate of the overall mean
calibrated <- SAEcalibrate(model, groups[, c("municipality", "region")],
                           benchmark = 170.4, benchmark_se = 2.0)
```

## Example: forest growing stock per municipality from a raster

```r
library(SAEforestHPC)
library(sf)

# population: forest cells (layer "forest_mask" == 1) of a multi-layer covariate raster,
# municipalities by cell centre; built once, then re-opened with SAEpopulation(cache_dir)
pop <- SAEpopulation("predictors_70m.tif",
                     domains = st_read("municipalities.shp"), domain_field = "municipality",
                     mask = "forest_mask", mask_value = 1, exclude = c("id_layer"),
                     extra_fields = c("region", "province"),
                     cache_dir = "cache/population", cores = 12)

# sample: plot-level target (m3/ha) and the covariates of the cell containing each plot
model <- SAEforest_model(Y = smp$volume, X = smp[, pop$predictors], dName = "municipality",
                         smp_data = smp, pop_data = pop,
                         MSE = "nonparametric", B = 100, B_adj = 100,
                         total_factor = 0.49,          # 70 m cells = 0.49 ha -> totals in m3
                         num.trees = 500, seed = 1, cores = 40)

summarize_indicators(model, MSE = TRUE, CV = TRUE)     # Mean and Total per municipality
SAEaggregate(model, unique(smp[, c("municipality", "region")]), name = "region")

# the same with a Box-Cox transformed MERF (lambda chosen beforehand, e.g. by profile likelihood)
model_bc <- SAEforest_model(Y = smp$volume, X = smp[, pop$predictors], dName = "municipality",
                            smp_data = smp, pop_data = pop,
                            MSE = "nonparametric", B = 100, B_adj = 100, total_factor = 0.49,
                            transform = "boxcox", bc_lambda = 0.35, bc_shift = 1,
                            num.trees = 500, seed = 1, cores = 40)
```

The original SAEforest functionality (nonlinear indicators, aggregated covariates,
`engine = "legacy"`) is still available for data.frame populations. The vignette shipped with the
package is the original SAEforest vignette: it describes this original functionality, not
the scalable extensions documented above and in the help pages.

## References

Krennmair, P., & Schmid, T. (2022). Flexible domain prediction using mixed effects random
forests. *Journal of the Royal Statistical Society: Series C*, 71(5), 1865-1894.

Krennmair, P., Würz, N., & Schmid, T. (2022). Analysing opportunity cost of care work using
mixed effects random forests under aggregated census data. arXiv:2204.10736.

Box, G. E. P., & Cox, D. R. (1964). An analysis of transformations. *Journal of the Royal
Statistical Society: Series B*, 26(2), 211-252.

Molina, I., & Rao, J. N. K. (2010). Small area estimation of poverty indicators. *Canadian
Journal of Statistics*, 38(3), 369-385.

Mendez, G., & Lohr, S. (2011). Estimating residual variance in random forest regression.
*Computational Statistics & Data Analysis*, 55(11), 2937-2950.

## License

GPL (>= 2), as SAEforest. Original authors of SAEforest: Patrick Krennmair and Nicolas
Frink. Scalable extensions, GPU and cluster version: Elia Vangi.
