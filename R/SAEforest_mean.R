# Domain-level means with the original SAEforest code -------------------------------------------

# Sample and population of the original code. The population is sorted by domain, with the
# domains in the order of the factor levels: the bootstraps depend on it.
prepare_legacy_data <- function(Y, X, dName, smp_data, pop_data, na.rm) {
  keep <- if (na.rm) stats::complete.cases(smp_data) else rep(TRUE, length(Y))
  smp <- prepare_sample(Y, X, smp_data, dName, keep)
  if (na.rm) {
    pop_data <- pop_data[stats::complete.cases(pop_data[c(colnames(X), dName)]), , drop = FALSE]
  }
  pop_data[[dName]] <- domain_factor(pop_data[[dName]])
  c(smp, list(pop = pop_data[order(pop_data[[dName]]), , drop = FALSE]))
}

# Unit-level covariates (engine = "legacy")
SAEforest_mean <- function(Y, X, dName, smp_data, pop_data, MSE, B, B_adj, importance,
                           merf_control, aggregate_to, na.rm, out_call, ...) {
  d <- prepare_legacy_data(Y, X, dName, smp_data, pop_data, na.rm)
  level <- aggregate_to %||% dName
  point <- point_mean(
    d$Y, d$X, dName, d$data, d$pop, level, merf_control,
    importance = importance, ...
  )

  adj_SD <- mse <- NULL
  if (MSE != "none") {
    message("Error SD Bootstrap started:")
    adj_SD <- adjust_ErrorSD(d$Y, d$X, point$MERFmodel, B_adj, ...)
    message("Bootstrap with ", B, " rounds started")
    mse <- MSE_SAEforest_mean(
      d$Y, d$X, dName, d$data, point$MERFmodel, adj_SD, d$pop, B, level, merf_control
    )
  }
  new_SAEforest(
    "SAEforest_mean", point$MERFmodel, out_call, sae_specs(level, d$pop, d$data), d$data,
    point$Indicators, mse, adj_SD,
    NrCovar = NULL
  )
}

# Aggregated covariates (aggData = TRUE)
SAEforest_meanAGG <- function(Y, X, dName, smp_data, pop_data, MSE, B, B_adj, importance,
                              merf_control, popnsize, OOsample_obs, ADDsamp_obs, w_min, na.rm,
                              out_call, ...) {
  d <- prepare_legacy_data(Y, X, dName, smp_data, pop_data, na.rm)
  point <- point_meanAGG(
    d$Y, d$X, dName, d$data, d$pop,
    OOsample_obs = OOsample_obs, ADDsamp_obs = ADDsamp_obs, w_min = w_min,
    merf_control = merf_control, importance = importance, ...
  )

  adj_SD <- mse <- NULL
  if (MSE != "none") {
    message("Error SD Bootstrap started:")
    adj_SD <- adjust_ErrorSD(d$Y, d$X, point$MERFmodel, B_adj, ...)
    message("Bootstrap with ", B, " rounds started")
    popnsize[[dName]] <- dom_key(popnsize[[dName]])
    mse <- MSE_SAEforest_aggOOB(
      d$Y, d$X, dName, d$data, point, adj_SD, d$pop, B, popnsize, merf_control, ...
    )
  }
  new_SAEforest(
    "SAEforest_meanAGG", point$MERFmodel, out_call, sae_specs(dName, d$pop, d$data), d$data,
    point$Indicators, mse, adj_SD,
    NrCovar = point$wAreaInfo
  )
}
