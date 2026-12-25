# Domain-level nonlinear indicators from unit-level covariates ----------------------------------
# Point estimates by smearing or, with smearing = FALSE, from B_MC Monte Carlo populations
SAEforest_nonLin <- function(Y, X, dName, smp_data, pop_data, smearing, MSE, B, B_adj, B_MC,
                             importance, merf_control, threshold, custom_indicator,
                             aggregate_to, na.rm, out_call, ...) {
  d <- prepare_legacy_data(Y, X, dName, smp_data, pop_data, na.rm)
  level <- aggregate_to %||% dName
  # one function for the point estimates and for each bootstrap sample
  estimator <- function(Y, X, smp_data, importance = "none") {
    args <- list(
      Y, X, dName, threshold, smp_data, d$pop, level, merf_control, custom_indicator,
      importance = importance, ...
    )
    if (smearing) {
      do.call(point_nonLin, args)
    } else {
      do.call(point_MC_nonLin, c(args, B_point = B_MC))
    }
  }
  point <- estimator(d$Y, d$X, d$data, importance)

  adj_SD <- mse <- NULL
  if (MSE != "none") {
    message("Error SD Bootstrap started:")
    adj_SD <- adjust_ErrorSD(d$Y, d$X, point$MERFmodel, B_adj, ...)
    message("MSE Bootstrap with ", B, " rounds started:")
    mse <- MSE_SAEforest_nonLin(
      d$Y, d$X, dName, threshold, d$data, point$MERFmodel, adj_SD, d$pop, B, level,
      custom_indicator, MSE, estimator
    )
  }
  new_SAEforest(
    if (smearing) "SAEforest_nonLin" else "MC_MERF_nonLin", point$MERFmodel, out_call,
    sae_specs(level, d$pop, d$data), d$data, point$Indicators, mse, adj_SD
  )
}
