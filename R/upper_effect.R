# Upper-level random effect (argument upper_effect of the scalable engine) ---------------------
#
# y_ij = f(x_ij) + w_g + u_i + e_ij, with domain i nested in group g (e.g. municipalities in
# provinces). A domain without sample units keeps the predicted effect of its group instead of
# 0, and the bootstrap resamples the random effects at both levels.
#
# Where it can fail: with few groups the SD of the group effects is poorly estimated, and lmer
# often returns 0 for one of the two SDs in the bootstrap samples (singular fit): the pool of
# that level is then all zeros, which is the correct limit.

# Table (domain, group) with character keys and one row per domain
check_upper_effect <- function(upper_effect, dName) {
  if (!is.data.frame(upper_effect) || ncol(upper_effect) != 2 ||
    names(upper_effect)[1] != dName) {
    stop(
      "upper_effect must be a data.frame with two columns: ", dName,
      " and the group of each domain."
    )
  }
  out <- unique(data.frame(
    dom_key(upper_effect[[1]]), dom_key(upper_effect[[2]]),
    stringsAsFactors = FALSE
  ))
  names(out) <- names(upper_effect)
  if (anyNA(out) || anyDuplicated(out[[1]])) {
    stop("upper_effect must give exactly one group per domain.")
  }
  out
}

# Group of the domains 'keys'; all of them must be in the table
upper_group <- function(upper_effect, keys, what) {
  grp <- upper_effect[[2]][match(keys, upper_effect[[1]])]
  if (anyNA(grp)) {
    stop("upper_effect has no group for ", length(unique(keys[is.na(grp)])), " ", what, ".")
  }
  grp
}

# Groups of the population domains and of the sample:
#   name          column of the group in the sample data
#   levels        groups of the population and of the sample
#   g_dom         group (index of 'levels') of each population domain
#   smp_grp       group of each sample unit
#   n_smp, g_smp  sample size and group of each sampled domain, also of those without
#                 population units: they contribute to the predicted effect of their group
upper_structure <- function(upper_effect, dom_levels, smp_key) {
  grp <- upper_group(upper_effect, dom_levels, "population domains")
  smp_grp <- upper_group(upper_effect, smp_key, "sample domains")
  n_smp <- table(smp_key)
  levels <- sort(unique(c(grp, smp_grp)))
  list(
    name = names(upper_effect)[2], levels = levels, g_dom = match(grp, levels),
    smp_grp = smp_grp, n_smp = as.numeric(n_smp),
    g_smp = match(smp_grp[match(names(n_smp), smp_key)], levels)
  )
}

# SD of the random intercepts named 'groups'. VarCorr() lists the terms by decreasing number of
# levels, not in the order of the formula: they are matched by name.
ranef_sd <- function(effect_model, groups) {
  v <- as.data.frame(lme4::VarCorr(effect_model))
  v$sdcor[match(groups, v$grp)]
}

# Predictive SD of a unit given the sample, sqrt(sigma_e^2 + Var(w_g + u_i | sample)), for
# domains with n_class sample units in group g_class. With
#   gamma_i = sigma_u^2 / (sigma_u^2 + sigma_e^2 / n_i)   (0 out of sample) and
#   Var(w_g | sample) = 1 / (1 / sigma_g^2 + sum_i 1 / (sigma_u^2 + sigma_e^2 / n_i)),
# the conditional variance is sigma_u^2 (1 - gamma_i) + (1 - gamma_i)^2 Var(w_g | sample).
# Equal to bt_tau() for sigma_g = 0. n_smp, g_smp: see upper_structure().
bt_tau_nested <- function(n_class, g_class, n_smp, g_smp, n_groups, sigma_u, sigma_e, sigma_g) {
  info <- numeric(n_groups)
  s <- tapply(1 / (sigma_u^2 + sigma_e^2 / n_smp), g_smp, sum)
  info[as.integer(names(s))] <- s
  var_g <- sigma_g^2 / (1 + sigma_g^2 * info)
  # pmax() only avoids 0 / 0 in the branch that ifelse() discards
  gamma <- ifelse(n_class > 0, sigma_u^2 / (sigma_u^2 + sigma_e^2 / pmax(n_class, 1)), 0)
  sqrt(sigma_e^2 + sigma_u^2 * (1 - gamma) + (1 - gamma)^2 * var_g[g_class])
}

# Pools of random effects of the bootstrap at two levels, as ran_comp() does at one: mean
# residuals of the groups and deviations of the domain means from them, rescaled to the
# estimated SDs and centred. 'residuals', 'dom' and 'grp' refer to the sample units, sorted by
# domain. An estimated SD of 0 gives a pool of zeros (also with a single group, whose SD is NA).
ran_comp_nested <- function(residuals, dom, grp, sd_domain, sd_upper) {
  scale_pool <- function(x, sd) if (sd > 0) scale_centred(x, sd) else x * 0
  dom <- as.character(dom)
  grp <- as.character(grp)
  r_grp <- tapply(residuals, grp, mean)
  r_dom <- tapply(residuals, factor(dom, levels = unique(dom)), mean)
  first <- !duplicated(dom)
  list(
    domain = scale_pool(as.numeric(r_dom) - as.numeric(r_grp[grp[first]]), sd_domain),
    upper = scale_pool(as.numeric(r_grp), sd_upper)
  )
}
