# Point estimators of the original SAEforest code -----------------------------------------------
# All return the estimates ('Indicators', one row per output domain) and the fitted MERF
# ('MERFmodel'). 'level' is the variable defining the output domains: 'dName' or 'aggregate_to'.
# '...' are arguments of ranger.

# Means, unit-level covariates ----------------------------------------------------------------
point_mean <- function(Y, X, dName, smp_data, pop_data, level, merf_control,
                       importance = "none", ...) {
  model <- fit_merf(Y, X, dName, smp_data, importance, merf_control, ...)
  means <- stats::aggregate(
    list(Mean = predict(model, pop_data)),
    by = pop_data[level], FUN = mean
  )
  list(Indicators = means, MERFmodel = model)
}


# Nonlinear indicators, unit-level covariates (smearing) ----------------------------------------
# The distribution of the target in a domain is the set of all sums prediction + residual.
# Memory: N_i x n values for the largest domain, which is what limits the domain size.
point_nonLin <- function(Y, X, dName, threshold, smp_data, pop_data, level, merf_control,
                         custom_indicator, importance = "none", ...) {
  model <- fit_merf(Y, X, dName, smp_data, importance, merf_control, ...)
  preds <- split(unname(predict(model, pop_data)), pop_data[[level]], drop = TRUE)
  res <- unname(model$OOBresiduals)
  indicators <- lapply(preds, function(p) {
    calc_indicat(c(outer(p, res, "+")), get_thresh(Y, threshold), custom_indicator)
  })
  list(Indicators = indicator_table(do.call(rbind, indicators), level), MERFmodel = model)
}


# Nonlinear indicators, unit-level covariates (Monte Carlo version) -----------------------------
# Means of the indicators over B_point simulated populations. The random effect of a domain is
# its prediction plus a draw shrunk by 1 - gamma_i, the share not explained by the n_i units.
point_MC_nonLin <- function(Y, X, dName, threshold, smp_data, pop_data, level, merf_control,
                            custom_indicator, B_point, importance = "none", ...) {
  model <- fit_merf(Y, X, dName, smp_data, importance, merf_control, ...)
  unit_preds <- unname(predict(model, pop_data))
  comp <- ran_comp(Y, X, smp_data[[dName]], model, model$ErrorSD)

  pop_dom <- pop_data[[dName]]
  D <- nlevels(pop_dom)
  n_i <- as.numeric(table(factor(smp_data[[dName]], levels = levels(pop_dom))))
  gamma_i <- model$RanEffSD^2 / (model$RanEffSD^2 + model$ErrorSD^2 / n_i) # 0 for n_i = 0
  e <- matrix(sample(comp$forest_res, length(unit_preds) * B_point, replace = TRUE),
    ncol = B_point
  )
  v <- replicate(B_point, sample(comp$ran_effs, D, replace = TRUE))
  y_star <- unit_preds + e + (1 - gamma_i[pop_dom]) * v[pop_dom, ]

  tau_star <- lapply(seq_len(B_point), function(b) {
    indicators_by_domain(
      y_star[, b], pop_data[[level]], get_thresh(Y, threshold), custom_indicator
    )
  })
  indicators <- Reduce(`+`, tau_star) / B_point
  list(Indicators = indicator_table(indicators, level), MERFmodel = model)
}

# Matrix of indicators (one named row per domain) as a data.frame with the domain first
indicator_table <- function(indicators, level) {
  out <- data.frame(rownames(indicators), indicators, check.names = FALSE)
  names(out)[1] <- level
  rownames(out) <- NULL
  out
}


# Means, aggregated covariates --------------------------------------------------------------
# Only the domain means of the covariates are known for the population. The mean of a domain is
# a weighted mean of the predictions of its sample units, with empirical likelihood weights that
# make the covariate means match those of the population (Krennmair et al., 2022a).
#
# Out-of-sample domains, and domains where the weights cannot be computed, borrow units from
# the closest domain. NOTE: borrowing calls set.seed(), so that the same units are borrowed in
# every bootstrap replicate. This also resets the random number stream of the user's session.
BORROW_SEED <- 712

point_meanAGG <- function(Y, X, dName, smp_data, Xpop_agg, OOsample_obs, ADDsamp_obs, w_min,
                          merf_control, wSet = NULL, importance = "none", verbose = TRUE, ...) {
  model <- fit_merf(Y, X, dName, smp_data, importance, merf_control, ...)
  smp_data$u_ij <- predict(model$EffectModel, smp_data, allow.new.levels = TRUE)
  smp_data$forest_preds <- predict(model$Forest, smp_data)$predictions + smp_data$u_ij

  # covariates by decreasing importance: the least important are dropped first if needed
  if (is.null(wSet)) {
    wSet <- names(sort(ranger::importance(model$Forest), decreasing = TRUE))
  }
  wSet <- intersect(wSet, names(Xpop_agg))

  # distances between the covariate means of the domains. They are not standardised:
  # covariates with a large variance dominate the choice of the closest domain.
  pop_dom <- as.character(Xpop_agg[[dName]])
  distances <- as.matrix(stats::dist(Xpop_agg[, names(Xpop_agg) != dName, drop = FALSE]))
  dimnames(distances) <- list(pop_dom, pop_dom)
  diag(distances) <- NA

  units <- split(smp_data, as.character(smp_data[[dName]]))
  sampled <- pop_dom %in% names(units)
  for (dom in pop_dom[!sampled]) {
    closest <- pop_dom[sampled][which.min(distances[sampled, dom])]
    borrowed <- borrow_units(units[[closest]], OOsample_obs, dName, dom)
    borrowed$forest_preds <- borrowed$forest_preds - borrowed$u_ij # random effect not shared
    borrowed$u_ij <- 0
    units[[dom]] <- borrowed
  }
  units <- units[pop_dom]

  mu <- as.matrix(Xpop_agg[wSet])
  rownames(mu) <- pop_dom
  weighted <- lapply(pop_dom, function(dom) {
    own <- units[[dom]]
    fit <- calibrate(own, mu[dom, ])
    if (is.null(fit)) {
      extended <- own
      if (ADDsamp_obs > 0) {
        closest <- pop_dom[which.min(distances[, dom])]
        extended <- rbind(own, borrow_units(units[[closest]], ADDsamp_obs, dName, dom))
        fit <- calibrate(extended, mu[dom, ])
      }
      fit <- fit %||% calibrate(extended, mu[dom, ], w_min)
    }
    if (!is.null(fit)) {
      return(fit)
    }
    if (verbose) message("Calculation of weights failed for area: ", dom)
    own$weights <- 1 / nrow(own) # plain mean of the predictions
    list(units = own, covariates = NA)
  })

  modified <- do.call(rbind, lapply(weighted, `[[`, "units"))
  rownames(modified) <- NULL
  modified[[dName]] <- factor(
    modified[[dName]],
    levels = c(levels(smp_data[[dName]]), pop_dom[!sampled])
  )
  modified$W_mean <- modified$forest_preds * modified$weights
  list(
    Indicators = stats::aggregate(list(Mean = modified$W_mean), by = modified[dName], FUN = sum),
    MERFmodel = model,
    ModifiedSet = modified,
    ADDsamp_obs = ADDsamp_obs, OOsample_obs = OOsample_obs, wSet = wSet, w_min = w_min,
    wAreaInfo = lapply(weighted, `[[`, "covariates")
  )
}

# n units drawn with replacement from another domain and assigned to domain 'dom'
borrow_units <- function(units, n, dName, dom) {
  set.seed(BORROW_SEED)
  units <- units[sample.int(nrow(units), n, replace = TRUE), ]
  units[[dName]] <- dom
  units
}

# Calibration weights of the units of one domain for the covariate means 'mu' (named, by
# decreasing importance of the covariates). NULL if there is no solution. With 'w_min' the least
# important covariates are dropped one by one, down to w_min, until a solution is found.
calibrate <- function(units, mu, w_min = NULL) {
  x <- as.matrix(units[names(mu)])
  x <- x[, colSums(x != 0) > 0, drop = FALSE] # all 0 in the domain: no information
  n_covars <- if (is.null(w_min)) ncol(x) else rev(seq_len(ncol(x) - 1))
  for (p in n_covars[n_covars >= (w_min %||% 1)]) {
    used <- colnames(x)[seq_len(p)]
    weights <- elm_weights(x[, used, drop = FALSE], mu[used])
    if (round(sum(weights), digits = 7) == 1) {
      units$weights <- weights
      return(list(units = units, covariates = used))
    }
  }
  NULL
}
