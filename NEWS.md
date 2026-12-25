# SAEforestHPC 2.1.0

First public version. SAEforestArrow 2.0.1 with the additions below; exported functions and
arguments of SAEforestArrow are unchanged.

## New

* `backend` (`"auto"`, `"cpu"`, `"gpu"`, `"stream"`) and `gpu_device` in `SAEforest_model()`:
  the bootstrap forests are predicted over the population on a GPU through OpenCL, or on the
  CPU with the covariates in RAM in single precision, or reading the population from disk in
  chunks. Estimates, MSE and bootstrap replicates are identical with all backends on the same
  machine.
  - `"auto"` uses a GPU if one is available, except within a Slurm job that did not request
    one and for integrated graphics.
  - A population larger than the memory of the GPU passes through it in windows of rows.
  - A population larger than the available RAM is read in chunks for every batch of forests
    and still predicted by the GPU; with less RAM fewer forests are predicted together.
  - `PopInfo$backend`, `PopInfo$gpu` and `PopInfo$forest_batch` report the path taken.
* `upper_effect`: second random intercept for groups of domains, with the exact conditional
  variance in the Box-Cox back-transformation and two-level resampling of the random effects
  in the bootstrap.
* `SAEcalibrate()`: spread correction and benchmarking of the domain estimates, with
  bootstrap MSE.
* `boot_dir`: directory of the temporary files of the bootstrap forests.
* The forests of the error SD correction are fitted in parallel, with the same results as one
  after the other; the bootstrap MERFs are handed out to the processes as they become free;
  the back-transformation of the bootstrap populations is multi-threaded.
* Default number of cores from the Slurm job (`SLURM_JOB_CPUS_PER_NODE`, then
  `SLURM_CPUS_PER_TASK`).

## Same results as SAEforestArrow 2.0.1

For the same seed, and without the new options, point estimates, bootstrap MSE and bootstrap
replicates of the scalable engine are identical to those of SAEforestArrow 2.0.1, with and
without Box-Cox transformation and heteroscedastic bootstrap; the original code paths
(`engine = "legacy"`, nonlinear indicators, aggregated covariates) are the same code. The only
visible difference is that the bootstrap fits show no progress bar.


# Inherited from SAEforestArrow

## SAEforestArrow 2.0.1

Clean-up of the code. No exported function or argument has changed, and the results of the
default (scalable) engine for domain means are identical to those of version 2.0.0 for the same
seed: point estimates, bootstrap MSE, replicates, with and without Box-Cox transformation.

### Bugs inherited from SAEforest 1.0.1, fixed

They only concern the original code paths (nonlinear indicators, aggregated covariates,
`engine = "legacy"`, `tune_parameters()`).

* `aggregate_to`: units were assigned to the aggregation groups by position, or the rows of the
  MSE were labelled in order of appearance instead of alphabetical order. The Monte Carlo
  indicators (`smearing = FALSE`) and all bootstrap MSEs were wrong unless the groups were
  contiguous and alphabetically sorted in the population. Smearing and mean point estimates were
  not affected.
* `aggData = TRUE`: when covariates were dropped to find calibration weights, the population mean
  of a different covariate was removed, so that a sample covariate was calibrated to the
  population mean of another one.
* `tune_parameters()`: the domain identifier was used as a covariate of the forest.
* `load_shapeaustria()` looked for the data in the package SAEforest.

### Other changes

* With `MSE = "wild"` or `aggData = TRUE` the same seed gives different random draws than 2.0.0,
  because redundant predictions, which consume random numbers, are no longer repeated.
* Clear errors when no sample domain is in the population, when `SAEaggregate()` receives a domain
  in more than one group, and when `summarize_indicators()` is asked for unknown indicators.
  `summarize_indicators()` no longer warns when all requested indicators are available.
* When the bias correction of the error SD fails (few trees), the original code paths use the
  uncorrected SD with a warning, as the scalable engine does, instead of stopping.
* The number of units outside the Box-Cox grid is also reported for the bootstrap predictions.
* `map_indicators()` keeps the order of the polygons of `map_obj` in the returned data. The domain
  column of some outputs is character instead of factor.
* Dependencies on dplyr and reshape2 removed; ggplot2 >= 3.4.0 required.


## SAEforestArrow 2.0.0

Scalable fork of SAEforest 1.0.1 for very large (raster) populations.

### New

* `SAEpopulation()`: population from a raster (all layers or a subset as covariates, a mask
  layer, domains from polygons rasterized by cell centre). Valid cells are extracted once,
  in parallel and block-wise, into an on-disk `fst` cache that is streamed in chunks.
  Also wraps in-memory data.frames and re-opens existing caches.
* `SAEforest_model()` accepts `SAEpop` objects or rasters (`pop_options`) as `pop_data`,
  and gains `total_factor` (domain totals and their MSE), `cores`, `chunk_rows`,
  `forest_batch`, `seed`, `verbose` and `engine`.
* Scalable engine for domain means (`meanOnly = TRUE`, unit-level data), used by default:
  memory no longer grows with population size x `B`. Point estimates are identical to the
  original implementation; the nonparametric MSE bootstrap follows the same distribution.
  - only domain sums of forest predictions are kept, the population is streamed;
  - random effects via `ranef()` look-up (identical to `predict.merMod` on new data);
  - bootstrap unit errors are drawn in C++ one replicate at a time and summed per domain;
  - bootstrap MERFs are fitted in parallel on the (small) bootstrap samples only.
* `flatten_forest()`, `predict_flat_forest()`: multi-threaded C++ prediction of ranger
  regression forests, bit-identical to `ranger::predict()` and ~10-15x faster with many
  covariates (ranger sorts all covariates at each prediction call).
* `summarize_indicators()` reports `Total` besides `Mean` when available.
* `SAEaggregate()`: means and totals of any aggregation of domains (e.g. municipalities to
  provinces, regions, country) with exact bootstrap MSEs, computed from the bootstrap
  replicates stored in the model (covariances between domains included). It is identical to
  re-running the model with `aggregate_to`.
* Box-Cox transformed MERF (scalable engine): arguments `transform = "boxcox"`, `bc_lambda`,
  `bc_shift`, `bt_nodes`, `bt_grid`.
  - The MERF is fitted to the transformed target.
  - Domain means are empirical-best-type predictions on the original scale: expected
    back-transformed values given the predicted random effect, integrating the unit error
    and the remaining random-effect uncertainty by Gauss-Hermite quadrature (Molina & Rao,
    2010).
  - The nonparametric bootstrap runs on the transformed scale; true and estimated
    bootstrap domain means are back-transformed unit by unit.
  - With `bc_lambda = 1`, `bc_shift = 1` (identity) the results equal `transform = "none"`
    with the same bootstrap error pool, as long as no transformed value falls below
    `-bc_shift`, where the back-transformation is truncated.
* `boot_error_pool` (`"auto"`, `"domain"`, `"all"`): pool of the unit errors of the
  bootstrap populations.
  - `"domain"` (the original scheme) draws the errors of sampled domains from their own,
    within-domain centred residuals; `"all"` draws them from all residuals.
  - `"auto"` uses `"domain"` without a transformation (results unchanged) and `"all"` with
    Box-Cox. After a back-transformation the true domain means depend on the whole error
    distribution, which the few own residuals of a sampled domain do not represent.
* `boot_hetero` (`"none"`, `"unit"`, `"unit_re"`): optional heteroscedastic variants of the
  bootstrap (unit errors with SD proportional to a power of the level; optionally random
  effects proportional to the domain level). `"none"` (default) is the original bootstrap.

### Differences from SAEforest 1.0.1

* `MERFranger()`: a unit that is in-bag in every tree (possible with few trees) has no
  out-of-bag prediction. `ranger` returns `NaN`, `lmer` then drops the unit, and the fit stopped
  with "Missing data in dependent variable". Such units now get the prediction of the whole
  forest. Results are unchanged whenever all out-of-bag predictions exist (always in practice
  with a few hundred trees).

* Block bootstrap of errors: in the original code, a domain with a single sample unit
  calls `sample(x, ...)` with a length-one numeric `x`, so that its errors are drawn from
  `1:x` instead of `x`. The scalable engine draws the errors in C++ and is not affected.
  `engine = "legacy"` keeps this behaviour, for comparison.

# SAEforest 1.0.1

# - remove dependencies to rgeos, maptools and sp
