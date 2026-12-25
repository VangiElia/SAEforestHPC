# Nonparametric MSE bootstraps of the original SAEforest code for means -------------------------

# Rows of the bootstrap samples, one column of 'y_star' (N x B) per bootstrap population
draw_boot_samples <- function(y_star, pop_data, smp_data, dName) {
  pop_dom <- pop_data[[dName]]
  n_i <- table(factor(smp_data[[dName]], levels = levels(pop_dom)))
  rows_by_dom <- split(seq_along(pop_dom), pop_dom)
  lapply(seq_len(ncol(y_star)), function(b) {
    rows <- sample_select(rows_by_dom, n_i)
    cbind(pop_data[rows, , drop = FALSE], y_star = y_star[rows, b])
  })
}

# Unit-level covariates. Used with engine = "legacy" only: it keeps N x B matrices in memory
# (8 bytes each, several copies), the reason why the scalable engine exists.
# NOTE: as in SAEforest 1.0.1 the arguments of ranger (num.trees, mtry, ...) are not passed to
# the bootstrap forests, which use the defaults of ranger. The scalable engine passes them.
MSE_SAEforest_mean <- function(Y, X, dName, smp_data, mod, ADJsd, pop_data, B, level,
                               merf_control) {
  smp_dom <- smp_data[[dName]]
  pop_dom <- pop_data[[dName]]
  N_i <- as.numeric(table(pop_dom))
  comp <- ran_comp(Y, X, smp_dom, mod, ADJsd)
  unit_preds <- predict(mod$Forest, pop_data)$predictions

  # y_star = f(x) + u + e, one column per bootstrap population
  res_by_dom <- split(comp$forest_res, factor(smp_dom, levels = levels(pop_dom)))
  e <- replicate(B, block_sample(N_i, res_by_dom, comp$forest_res))
  u <- replicate(B, sample(comp$ran_effs, length(N_i), replace = TRUE))
  y_star <- unit_preds + u[pop_dom, ] + e
  tau_star <- apply(y_star, 2, function(y) tapply(y, pop_data[[level]], mean))

  samples <- draw_boot_samples(y_star, pop_data, smp_data, dName)
  tau_b <- pbapply::pbsapply(samples, function(s) {
    point_mean(
      s$y_star, s[colnames(X)], dName, s, pop_data, level, merf_control
    )$Indicators$Mean
  })

  out <- data.frame(rownames(tau_star), Mean = rowMeans((tau_star - tau_b)^2), row.names = NULL)
  names(out)[1] <- level
  out
}


# Aggregated covariates (Krennmair et al., 2022a). There is no population to generate: the true
# mean of a domain is mu + u + mean error, where the mean error combines the errors of the n_i
# sample units with a draw for the N_i - n_i others (SD of a mean: sigma / sqrt(N_i - n_i)).
MSE_SAEforest_aggOOB <- function(Y, X, dName, smp_data, point, ADJsd, Xpop_agg, B, popnsize,
                                 merf_control, ...) {
  smp_dom <- smp_data[[dName]]
  # the domains of the sample come first, in the order of the levels of smp_dom
  domains <- as.character(point$Indicators[[dName]])
  sampled <- domains %in% levels(smp_dom)
  n_i <- as.numeric(table(smp_dom))
  N_i <- popnsize[match(domains, popnsize[[dName]]), names(popnsize) != dName]
  n_rest <- N_i
  n_rest[sampled] <- N_i[sampled] - n_i

  comp <- ran_comp(Y, X, smp_dom, point$MERFmodel, ADJsd)
  u_ij <- tapply(point$ModifiedSet$u_ij, point$ModifiedSet[[dName]], mean)
  mu <- as.numeric(point$Indicators$Mean - u_ij)

  e_ij <- matrix(sample(comp$forest_res, length(Y) * B, replace = TRUE), ncol = B)
  u_i <- replicate(B, sample(comp$ran_effs, length(domains), replace = TRUE))
  y_star <- point$MERFmodel$Forest$predictions + u_i[sampled, ][smp_dom, ] + e_ij

  # where a domain is completely sampled n_rest = 0: infinite SD, but weight 0 -> NaN MSE
  e_rest <- t(vapply(n_rest, function(n) {
    sample((comp$forest_res / ADJsd) * sqrt(ADJsd^2 / n), B, replace = TRUE)
  }, numeric(B)))
  e_mean <- e_rest
  e_smp <- apply(e_ij, 2, function(e) tapply(e, smp_dom, mean))
  e_mean[sampled, ] <- e_smp * n_i / N_i[sampled] +
    e_rest[sampled, ] * (n_rest / N_i)[sampled]
  tau_star <- mu + u_i + e_mean

  tau_b <- pbapply::pbapply(y_star, 2, function(y) {
    point_meanAGG(
      y, X, dName, smp_data, Xpop_agg,
      OOsample_obs = point$OOsample_obs, ADDsamp_obs = point$ADDsamp_obs, w_min = point$w_min,
      merf_control = merf_control, wSet = point$wSet, verbose = FALSE, ...
    )$Indicators$Mean
  })
  data.frame(point$Indicators[dName], Mean = rowMeans((tau_star - tau_b)^2))
}
