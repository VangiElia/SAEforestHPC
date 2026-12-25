# Bugs inherited from SAEforest 1.0.1 and fixed in version 2.0.1, and errors for wrong input

load_eusilc <- function(every = 5) {
  data("eusilcA_pop", package = "SAEforestHPC", envir = environment())
  data("eusilcA_smp", package = "SAEforestHPC", envir = environment())
  pop <- eusilcA_pop[order(eusilcA_pop$district), ]
  list(
    smp = eusilcA_smp, X = eusilcA_smp[, -c(1, 16, 17, 18)],
    pop = pop[seq(1, nrow(pop), every), ]
  )
}

test_that("results by aggregate_to do not depend on the names of the groups", {
  d <- load_eusilc()
  # new names that reverse the alphabetical order of the states
  states <- sort(unique(as.character(d$pop$state)))
  recode <- function(s) sprintf("%02d", length(states) + 1 - match(as.character(s), states))
  fit <- function(rename, ...) {
    if (rename) {
      d$smp$state <- recode(d$smp$state)
      d$pop$state <- recode(d$pop$state)
    }
    set.seed(1)
    m <- SAEforest_model(
      Y = d$smp$eqIncome, X = d$X, dName = "district", smp_data = d$smp, pop_data = d$pop,
      aggregate_to = "state", MSE = "nonparametric", B = 2, B_adj = 2, num.trees = 40,
      num.threads = 2, ...
    )
    lapply(list(m$Indicators, m$MSE_Estimates), function(tab) {
      key <- if (rename) as.character(tab$state) else recode(tab$state)
      as.matrix(tab[order(key), -1, drop = FALSE])
    })
  }
  for (args in list(
    list(engine = "legacy"), list(meanOnly = FALSE),
    list(meanOnly = FALSE, smearing = FALSE, B_MC = 2)
  )) {
    expect_equal(
      do.call(fit, c(TRUE, args)), do.call(fit, c(FALSE, args)),
      ignore_attr = TRUE
    )
  }
})

test_that("calibration weights reproduce the means of the covariates that are kept", {
  set.seed(1)
  units <- data.frame(a = rnorm(50), b = rnorm(50), c = rnorm(50), d = rnorm(50))
  mu <- c(a = 0.1, b = -0.1, c = 0.05, d = 100) # d is outside the range of the sample
  expect_null(calibrate(units, mu))
  fit <- calibrate(units, mu, w_min = 2)
  expect_identical(fit$covariates, c("a", "b", "c"))
  expect_equal(colSums(units[fit$covariates] * fit$units$weights), mu[fit$covariates],
    tolerance = 1e-6
  )
})

test_that("the domain identifier is not a covariate in tune_parameters", {
  d <- load_eusilc()
  method <- merf_caret_method("district")
  param <- data.frame(num.trees = 10, mtry = 3, min.node.size = 10, splitrule = "variance")
  m <- method$fit(cbind(d$X, d$smp["district"]), d$smp$eqIncome, param = param)
  expect_setequal(m$Forest$forest$independent.variable.names, names(d$X))
})

test_that("the C++ and R back-transformations are the same", {
  bc <- list(lambda = 0.35, shift = 1, nodes = 20, grid = 4000)
  bt <- bt_setup(c(0, 10), n_d = c(0, 3), sigma_u = 1, sigma_e = 2, bc = bc)
  eta <- seq(0, 10, length.out = 50)
  dom <- rep(1:2, 25)
  u <- c(0, 0.5)
  s <- cpp_bt_sum(eta, dom, u, bt$k_dom, bt$tab, bt$t0, bt$dt, seq_along(eta), length(eta))
  expect_equal(s$sum, bt_eval(eta + u[dom], bt$k_dom[dom], bt))
  expect_identical(s$clamped, 0)
})

test_that("wrong domain identifiers are reported", {
  d <- load_eusilc()
  expect_error(
    SAEforest_model(
      Y = d$smp$eqIncome, X = d$X, dName = "district", num.trees = 5, verbose = FALSE,
      smp_data = transform(d$smp, district = paste0("x", district)),
      pop_data = SAEpopulation(d$pop, domain_field = "district", predictors = names(d$X))
    ),
    "None of the domains"
  )
  m <- SAEforest_model(
    Y = d$smp$eqIncome, X = d$X, dName = "district", smp_data = d$smp, pop_data = d$pop,
    num.trees = 5, cores = 2, verbose = FALSE
  )
  groups <- unique(d$pop[c("district", "state")])
  expect_error(SAEaggregate(m, groups[-1, ]), "no group")
  expect_error(
    SAEaggregate(m, rbind(groups, data.frame(district = groups$district[1], state = "other"))),
    "more than one group"
  )
})
