# MSE bootstraps for nonlinear indicators, unit-level covariates ------------------------------
# MSE: "nonparametric" (i.i.d. resampled errors) or "wild" (errors following the level of the
# prediction, Krennmair et al., 2022b). 'estimator' is the function that produced the point
# estimates, called again on every bootstrap sample with arguments (Y, X, smp_data).
# Memory: N x B values in several copies, see the scalable engine for large populations.
MSE_SAEforest_nonLin <- function(Y, X, dName, threshold, smp_data, mod, ADJsd, pop_data, B, level,
                                 custom_indicator, MSE, estimator) {
  pop_dom <- pop_data[[dName]]
  unit_preds <- predict(mod$Forest, pop_data)$predictions
  if (MSE == "wild") {
    comp <- ran_comp_wild(Y, smp_data, mod)
    fitted_s <- predict(mod$Forest, X)$predictions + predict(mod$EffectModel, smp_data)
    draw_errors <- function(mu) wild_errors(mu, fitted_s, comp$forest_res)
  } else {
    comp <- ran_comp(Y, X, smp_data[[dName]], mod, ADJsd)
    draw_errors <- function(mu) sample(comp$forest_res, length(mu), replace = TRUE)
  }

  u <- replicate(B, sample(comp$ran_effs, nlevels(pop_dom), replace = TRUE))
  mu <- unit_preds + u[pop_dom, ]
  y_star <- mu + apply(mu, 2, draw_errors)
  tau_star <- lapply(seq_len(B), function(b) {
    y <- y_star[, b]
    indicators_by_domain(y, pop_data[[level]], get_thresh(y, threshold), custom_indicator)
  })

  samples <- draw_boot_samples(y_star, pop_data, smp_data, dName)
  tau_b <- pbapply::pblapply(samples, function(s) {
    as.matrix(estimator(s$y_star, s[colnames(X)], s)$Indicators[, -1])
  })
  mse <- Reduce(`+`, Map(function(b, star) (b - star)^2, tau_b, tau_star)) / B
  rownames(mse) <- rownames(tau_star[[1]])
  indicator_table(mse, level)
}
