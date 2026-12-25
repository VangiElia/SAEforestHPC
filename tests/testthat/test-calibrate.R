test_that("SAEcalibrate benchmarks, keeps group means and recomputes the MSE", {
  data("eusilcA_pop")
  data("eusilcA_smp")
  m <- SAEforest_model(
    Y = eusilcA_smp$eqIncome, X = eusilcA_smp[, -c(1, 16, 17, 18)],
    dName = "district", smp_data = eusilcA_smp, pop_data = eusilcA_pop,
    MSE = "nonparametric", B = 4, B_adj = 3, seed = 2, cores = 2,
    num.trees = 50, total_factor = 2, verbose = FALSE
  )
  g <- unique(eusilcA_pop[, c("district", "state")])
  N <- as.numeric(m$PopInfo$N_total[as.character(m$Indicators$district)])
  # no spread correction, no benchmark: nothing changes
  c0 <- SAEcalibrate(m, g, spread = 0)
  expect_equal(c0$Indicators$Mean, m$Indicators$Mean)
  expect_equal(c0$MSE_Estimates$Mean, m$MSE_Estimates$Mean)
  # spread correction: larger spread, same state means
  c1 <- SAEcalibrate(m, g, spread = 1)
  expect_true(all(c1$Calibration$spread_factor >= 1))
  a0 <- SAEaggregate(m, g, "state")
  a1 <- SAEaggregate(c1, g, "state")
  expect_equal(a1$Mean, a0$Mean)
  expect_gt(stats::sd(c1$Indicators$Mean), stats::sd(m$Indicators$Mean))
  expect_true(all(c1$Indicators$Mean > 0))
  cl <- SAEcalibrate(m, g, spread = 1, scale = "linear")
  expect_equal(SAEaggregate(cl, g, "state")$Mean, a0$Mean)
  # benchmark: overall mean equal to the target, totals consistent
  target <- 1.05 * sum(m$Indicators$Mean * N) / sum(N)
  c2 <- SAEcalibrate(m, g, spread = 1, benchmark = target, benchmark_se = 0.01 * target, seed = 3)
  expect_equal(sum(c2$Indicators$Mean * N) / sum(N), target)
  expect_equal(c2$Indicators$Total, c2$Indicators$Mean * N * 2)
  expect_equal(c2$MSE_Estimates$Total, c2$MSE_Estimates$Mean * (N * 2)^2)
  expect_equal(c2$MSE_Estimates$Mean, rowMeans((c2$Bootstrap$tau_star - c2$Bootstrap$tau_b)^2))
  expect_error(SAEcalibrate(c2, g), "calibrated already")
})
