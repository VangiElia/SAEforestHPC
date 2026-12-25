# Box-Cox transformation (transform = "boxcox") ---------------------------------------------
#
# The MERF is fitted to T(y) = ((y + shift)^lambda - 1) / lambda (log(y + shift) for
# lambda = 0). Back-transforming the predictions directly would be biased (Jensen's
# inequality): domain means on the original scale are EBP-type predictions
#   mean_j E[ Tinv(eta_ij + u_i + v) ],  v ~ N(0, tau_i^2),
# with u_i the predicted random effect (0 for out-of-sample domains) and
# tau_i^2 = sigma_e^2 + sigma_u^2 (1 - gamma_i), gamma_i = sigma_u^2 / (sigma_u^2 + sigma_e^2 / n_i)
# (gamma = 0 out of sample), i.e. the predictive variance of a unit given the sample.
#
# One quadrature per population unit would be far too slow. The expectation depends on the
# unit only through its linear predictor, and on the domain only through n_i: it is tabulated
# once on a fine grid for each distinct n_i and interpolated linearly for every unit.
#
# Where it can fail: normality of v on the transformed scale is assumed, not checked, and the
# back-transformation is truncated at -shift when lambda * t + 1 < 0.

bc_fwd <- function(y, lambda, shift) {
  if (lambda == 0) log(y + shift) else ((y + shift)^lambda - 1) / lambda
}

# The same function exists in C++ (src/boot_pass.cpp), where it is applied unit by unit
# to the bootstrap populations: any change must be made in both places.
bc_inv <- function(t, lambda, shift) {
  if (lambda == 0) {
    return(exp(t) - shift)
  }
  pmax(lambda * t + 1, 0)^(1 / lambda) - shift
}

# Nodes and weights of the Gauss-Hermite quadrature for the standard normal distribution:
# eigenvalues and squared first components of the eigenvectors of the Jacobi matrix of the
# Hermite polynomials (Golub & Welsch, 1969)
gh_normal <- function(n) {
  i <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- sqrt(i)
  J[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE)
  list(nodes = e$values, weights = e$vectors[1, ]^2)
}

# Predictive SD of a unit given the sample, for domains with n sample units
bt_tau <- function(n, sigma_u, sigma_e) {
  # pmax() only avoids 0 / 0 in the branch that ifelse() discards
  gamma <- ifelse(n > 0, sigma_u^2 / (sigma_u^2 + sigma_e^2 / pmax(n, 1)), 0)
  sqrt(sigma_e^2 + sigma_u^2 * (1 - gamma))
}

# Tables h_k(t) = E[Tinv(t + tau_k Z)] on a regular grid of t, one column per tau
bt_tables <- function(range_t, tau, lambda, shift, n_grid = 4000, n_nodes = 20) {
  gh <- gh_normal(n_nodes)
  grid <- seq(range_t[1], range_t[2], length.out = n_grid)
  tab <- vapply(tau, function(s) {
    h <- numeric(n_grid)
    for (q in seq_len(n_nodes)) {
      h <- h + gh$weights[q] * bc_inv(grid + s * gh$nodes[q], lambda, shift)
    }
    h
  }, numeric(n_grid))
  list(t0 = grid[1], dt = grid[2] - grid[1], n = n_grid, tab = tab)
}

# Interpolates h_k(t) for vectors t and k (column of the table); points outside the grid are
# clamped. The estimators use the C++ version, which also sums per domain (cpp_bt_sum); this
# one returns the unit-level values, needed for pixel maps and to test the C++ code.
bt_eval <- function(t, k, tb) {
  x <- pmin(pmax((t - tb$t0) / tb$dt + 1, 1), tb$n - 1e-9)
  i <- floor(x)
  w <- x - i
  tb$tab[cbind(i, k)] * (1 - w) + tb$tab[cbind(i + 1, k)] * w
}

# Back-transformation tables of one fitted MERF. 'k_dom' gives the table column of each domain:
# one column per distinct n_i or, with an upper-level effect ('upper', see upper_effect.R), per
# distinct pair (group, n_i), because the predictive SD then depends on the sample of the whole
# group. The grid extends the range of the transformed target by 6 SD of the random effects:
# forest predictions never leave the range of the target, so only an extreme random effect can
# fall outside (such units are clamped, counted and reported with a warning).
bt_setup <- function(y_range, n_d, sigma_u, sigma_e, bc, upper = NULL, sigma_g = 0) {
  if (is.null(upper)) {
    classes <- sort(unique(n_d))
    k_dom <- match(n_d, classes)
    tau <- bt_tau(classes, sigma_u, sigma_e)
  } else {
    base <- max(n_d) + 1 # one number per pair (group, n_i)
    key <- (upper$g_dom - 1) * base + n_d
    classes <- sort(unique(key))
    k_dom <- match(key, classes)
    tau <- bt_tau_nested(
      classes %% base, classes %/% base + 1, upper$n_smp, upper$g_smp, length(upper$levels),
      sigma_u, sigma_e, sigma_g
    )
  }
  tables <- bt_tables(
    y_range + c(-1, 1) * (6 * sqrt(sigma_u^2 + sigma_g^2) + 1), tau, bc$lambda, bc$shift,
    n_grid = bc$grid, n_nodes = bc$nodes
  )
  c(tables, list(k_dom = k_dom))
}
