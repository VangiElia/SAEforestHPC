# Bias-corrected SD of the unit errors for the MSE bootstrap ----------------------------------
# The residual variance of the MERF includes the estimation variance of the forest. Following
# Mendez & Lohr (2011), the latter is estimated by refitting the forest to B bootstrap targets
# (OOB predictions + resampled residuals) and subtracted.
#
# With a cluster 'cl' the B forests are fitted by its processes, sharing 'cores' threads: with
# small samples this is much faster than one forest at a time on all threads. The results are
# the same: ranger() draws its seed with runif(1, 0, .Machine$integer.max) when none is given,
# so the seeds are drawn here, in the same order, and passed to it.
#
# Where it can fail: with few trees or a small B the estimated bias can exceed the residual
# variance, or some units have no OOB prediction. No correction is made then, with a warning.
adjust_ErrorSD <- function(Y, X, mod, B, ..., cl = NULL, cores = 1) {
  forest_args <- list(...)
  pred_OOB <- mod$Forest$predictions
  res <- Y - predict(mod$Forest, X)$predictions
  res <- res - mean(res)

  y_star <- pred_OOB + matrix(sample(res, length(res) * B, replace = TRUE), ncol = B)
  seeds <- if (is.null(forest_args$seed)) {
    stats::runif(B, 0, .Machine$integer.max)
  } else {
    rep(forest_args$seed, B)
  }
  forest_args$seed <- NULL
  tasks <- lapply(seq_len(B), function(b) list(y = y_star[, b], seed = seeds[b]))
  if (is.null(cl)) {
    pred_star <- pbapply::pblapply(tasks, adjust_fit, covariates = X, forest_args = forest_args)
  } else {
    forest_args$num.threads <- max(1L, floor(cores / min(length(cl), B)))
    pred_star <- parallel::clusterApplyLB(
      cl, tasks, detach_env(adjust_fit),
      covariates = X, forest_args = forest_args
    )
  }
  adj_var <- mod$ErrorSD^2 - mean(rowMeans((do.call(cbind, pred_star) - pred_OOB)^2))
  if (is.na(adj_var) || adj_var < 0) {
    warning(
      "The bias correction of the error SD (Mendez & Lohr) cannot be computed or exceeds the ",
      "residual variance (few trees or B_adj too small?): the uncorrected error SD of the MERF ",
      "is used."
    )
    return(mod$ErrorSD)
  }
  sqrt(adj_var)
}

# OOB predictions of the forest fitted to one bootstrap target (runs also in PSOCK workers,
# without the package namespace: see detach_env)
adjust_fit <- function(task, covariates, forest_args) {
  args <- c(list(x = covariates, y = task$y, seed = task$seed), forest_args)
  do.call(ranger::ranger, args)$predictions
}
