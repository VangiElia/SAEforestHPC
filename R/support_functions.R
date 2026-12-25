# Components of the point estimators and of the MSE bootstraps --------------------------------

# Predefined and custom indicators of one domain, as a named vector. Negative values are
# excluded from the poverty gap and the Gini coefficient, which are not defined for them.
calc_indicat <- function(Y, threshold, custom) {
  probs <- c(0.1, 0.2, 0.25, 0.5, 0.75, 0.8, 0.9)
  q <- stats::quantile(Y, probs, na.rm = TRUE, names = FALSE)
  non_neg <- Y
  non_neg[Y < 0] <- NA
  indicators <- c(
    Mean = mean(Y, na.rm = TRUE),
    Quant10 = q[1], Quant25 = q[3], Median = q[4], Quant75 = q[5], Quant90 = q[7],
    Gini = ineq::Gini(non_neg, na.rm = TRUE),
    Hcr = mean(Y < threshold, na.rm = TRUE),
    Pgap = mean((non_neg < threshold) * (threshold - non_neg) / threshold, na.rm = TRUE),
    Qsr = sum(Y[Y > q[6]]) / sum(Y[Y < q[2]])
  )
  c(indicators, unlist(lapply(custom, function(f) f(Y, threshold))))
}

# Indicators of all domains: matrix with one row per level of 'dom'
indicators_by_domain <- function(y, dom, threshold, custom) {
  do.call(rbind, tapply(y, dom, calc_indicat, threshold = threshold, custom = custom))
}

# Poverty threshold: a number, a function of the target or (NULL) 60% of its median
get_thresh <- function(y, threshold) {
  if (is.null(threshold)) {
    return(0.6 * stats::median(y, na.rm = TRUE))
  }
  if (is.function(threshold)) threshold(y) else threshold
}


# Random components of the bootstrap populations ---------------------------------------------

scale_centred <- function(x, sd) {
  x <- x / stats::sd(x) * sd
  x - mean(x)
}

# Random components of Krennmair & Schmid (2022). The residuals of the forest are split into
# domain means and deviations from them; the first give the random effects, the second the unit
# errors, both rescaled to the estimated SDs and centred. Returns also the unscaled residuals.
# Where it can fail: in a domain with a single sample unit the deviation is exactly 0; with
# many such domains the errors are a mixture with a spike at 0.
ran_comp <- function(Y, X, dom, mod, ADJsd) {
  residuals <- Y - predict(mod$Forest, X)$predictions
  # factor() drops the levels without units: a bootstrap sample has all domains of the population
  # as levels, and an empty domain would turn all random effects into NA
  r_bar <- tapply(residuals, factor(dom), mean)
  forest_eij <- residuals - as.numeric(r_bar[as.character(dom)])
  list(
    ran_effs = scale_centred(as.numeric(r_bar), mod$RanEffSD),
    forest_res = scale_centred(forest_eij, ADJsd),
    residuals = residuals, forest_eij = forest_eij
  )
}

# Random components of the wild bootstrap (Krennmair et al., 2022b): predicted random effects
# and OOB residuals. The residuals are not rescaled, see wild_errors().
ran_comp_wild <- function(Y, smp_data, mod) {
  u <- predict(mod$EffectModel, smp_data)
  res <- Y - mod$Forest$predictions - u
  list(
    ran_effs = scale_centred(unique(u), mod$RanEffSD),
    forest_res = res - mean(res)
  )
}

# Wild bootstrap errors: each unit gets the residual of the sample unit with the closest fitted
# value, with random sign, so that the error variance follows the level of the prediction.
# Possible improvement: the search compares every population unit with every sample unit;
# sorting 'fitted_s' and using findInterval() would be much faster for large populations.
wild_errors <- function(y, fitted_s, forest_res) {
  closest <- vapply(y, function(v) which.min(abs(v - fitted_s)), integer(1))
  abs(forest_res[closest]) * sample(c(-1, 1), length(y), replace = TRUE)
}

# Unit errors of a population sorted by domain: sampled domains draw from their own residuals
# ('res_by_dom', one element per domain), the others from all residuals.
# KNOWN ISSUE, kept as in SAEforest 1.0.1 because engine = "legacy" exists for comparisons with
# it: for a domain with a single sample unit, sample(x, ...) with a number x draws from 1:x and
# not from x. The scalable engine draws the errors in C++ and is not affected.
block_sample <- function(N_i, res_by_dom, forest_res) {
  in_smp <- lengths(res_by_dom) > 0
  errors <- vector("list", length(N_i))
  for (d in which(in_smp)) errors[[d]] <- sample(res_by_dom[[d]], N_i[d], replace = TRUE)
  for (d in which(!in_smp)) errors[[d]] <- sample(forest_res, N_i[d], replace = TRUE)
  unlist(errors)
}

# Draws a bootstrap sample with the domain sample sizes 'n_i' from the population, whose rows
# are given by domain in 'rows_by_dom'
sample_select <- function(rows_by_dom, n_i) {
  unlist(Map(function(rows, n) rows[sample.int(length(rows), n)], rows_by_dom, n_i),
    use.names = FALSE
  )
}


# Empirical likelihood ----------------------------------------------------------------------

# Weights of the units of one domain such that the weighted means of their covariates 'x' equal
# the known population means 'mu' (they sum to 1 if a solution exists)
elm_weights <- function(x, mu) {
  z <- x - rep(mu, each = nrow(x))
  as.vector(1 / (nrow(x) * (z %*% elm_lambda(z) + 1)))
}

# Lagrange multipliers of the empirical likelihood: Newton steps with step halving, falling back
# towards the gradient direction when the Newton step does not increase the likelihood. Adapted
# from the code by A. Owen used in SAEforest. The constants are those effective there.
# It fails to converge if 'mu' is outside the convex hull of the rows of x: the caller must check
# that the weights sum to 1.
elm_lambda <- function(z, maxit = 25, gradtol = 1e-8, svdtol = 1e-9) {
  n <- nrow(z)
  lam <- rep(0, ncol(z))
  newton_wts <- c(1 / 3^(0:3), rep(0, 12))
  gradient_wts <- sqrt((.5^(0:15))^2 - newton_wts^2)
  gradient_wts[12:16] <- gradient_wts[12:16] / .1^-(1:5)

  for (it in seq_len(maxit)) {
    arg <- 1 + z %*% lam
    wts1 <- plog(arg, 1 / n, 1)
    wts2 <- sqrt(-plog(arg, 1 / n, 2))
    grad <- colSums(-z * as.vector(wts1))

    dec <- svd(z * as.vector(wts2))
    d <- dec$d
    # nearly singular Hessian (collinear covariates): regularised
    if (min(d) < max(d) * svdtol + 1e-128) d <- d + svdtol * max(d) + 1e-128
    newton_step <- dec$v %*% diag(1 / d, length(d)) %*% t(dec$u) %*% (wts1 / wts2)
    gradient_step <- -grad
    if (sum(newton_step^2) < sum(gradient_step^2)) {
      gradient_step <- gradient_step * sum(newton_step^2)^0.5 / sum(gradient_step^2)^0.5
    }

    loglik <- -sum(plog(arg, 1 / n))
    improved <- FALSE
    for (i in seq_along(newton_wts)) {
      new_lam <- lam + newton_wts[i] * newton_step + gradient_wts[i] * gradient_step
      if (-sum(plog(1 + z %*% new_lam, 1 / n)) < loglik) {
        lam <- new_lam
        improved <- TRUE
        break
      }
    }
    if (!improved || mean(abs(grad)) <= gradtol) break
  }
  lam
}

# Logarithm (or its derivative of order d) continued by a quadratic below eps, so that the
# likelihood is defined, and strongly penalised, also for negative weights
plog <- function(z, eps, d = 0) {
  low <- z < eps
  out <- switch(as.character(d),
    "0" = ifelse(low, log(eps) - 1.5 + 2 * z / eps - 0.5 * (z / eps)^2, log(pmax(z, eps))),
    "1" = ifelse(low, 2 / eps - z / eps^2, 1 / z),
    "2" = ifelse(low, -1 / eps^2, -1 / z^2)
  )
  matrix(out, nrow(z))
}
