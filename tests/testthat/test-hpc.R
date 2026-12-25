# In-memory backends, threaded bootstrap populations and upper-level random effect

sim <- function(seed = 1, sg = 0) {
  set.seed(seed)
  f32 <- function(x) round(x * 64) / 64 # exactly representable as float
  dom <- data.frame(dom = 1:60, reg = rep(letters[1:6], each = 10))
  pop <- data.frame(dom = rep(1:60, each = 80))
  for (v in c("x1", "x2", "x3", "x4")) pop[[v]] <- f32(rnorm(nrow(pop)))
  w <- rnorm(6, sd = sg)[match(dom$reg, letters)]
  u <- rnorm(60, sd = 1)
  pop$y <- 20 + 3 * pop$x1 + 2 * (pop$x2 > 0) * pop$x3 + (w + u)[pop$dom] + rnorm(nrow(pop), sd = 2)
  smp <- pop[unlist(lapply(c(1:20, 31:50), function(d) sample(which(pop$dom == d), 8))), ]
  list(pop = pop, smp = smp, dom = dom)
}
fit <- function(s, ...) {
  SAEforest_model(
    Y = s$smp$y, X = s$smp[, c("x1", "x2", "x3", "x4")], dName = "dom", smp_data = s$smp,
    pop_data = s$pop, num.trees = 50, seed = 5, cores = 2, verbose = FALSE, chunk_rows = 1000, ...
  )
}
core <- function(m) m[c("Indicators", "MSE_Estimates", "AdjustedSD", "Bootstrap")]

test_that("compact forests predict exactly as ranger", {
  s <- sim()
  rf <- ranger::ranger(x = s$smp[, 2:5], y = s$smp$y, num.trees = 40, min.node.size = 1)
  ff <- flatten_forest(rf)
  ff$depth <- cpp_tree_depth(ff$left, ff$right, ff$tree_start)
  x <- data.matrix(s$pop[, 2:5])
  pop <- cpp_pop_create(nrow(x), 4)
  expect_equal(cpp_pop_fill(pop, 0, x, 2), 0)
  pk <- cpp_forest_pack(ff$var, ff$val, ff$left, ff$right, ff$tree_start, ff$depth, 4)
  expect_identical(cpp_pop_predict(pop, pk, 2, FALSE, 100), predict(rf, s$pop)$predictions)
  x[7, 2] <- 0.1
  expect_equal(cpp_pop_fill(pop, 0, x, 2), 1)
})

test_that("cpu and stream backends give identical results", {
  s <- sim()
  for (tr in c("none", "boxcox")) {
    a <- lapply(c("cpu", "stream"), function(be) {
      fit(s, MSE = "nonparametric", B = 4, B_adj = 4, transform = tr, bc_lambda = 0.5, backend = be)
    })
    expect_identical(core(a[[1]]), core(a[[2]]))
    expect_equal(a[[1]]$PopInfo$backend, "cpu")
  }
})

test_that("short memory and GPU backends give identical results", {
  s <- sim()
  has_gpu <- !inherits(try(cpp_gpu_open(0L, 4L), silent = TRUE), "try-error")
  cpp_gpu_close()
  run <- function(tr, be, ram = NULL, env = character(0)) {
    old <- options(SAEforestHPC.ram_gb = ram)
    on.exit(options(old))
    if (length(env)) {
      do.call(Sys.setenv, as.list(env))
      on.exit(Sys.unsetenv(names(env)), add = TRUE)
    }
    fit(s, MSE = "nonparametric", B = 4, B_adj = 4, transform = tr, bc_lambda = 0.5, backend = be)
  }
  expect_equal(ram_batch(1e6, 10, 8, avail = NA), 8)
  expect_equal(ram_batch(1e6, 10, 8, avail = (72e6 + 3 * 8e6) / 0.9 + 1e5), 3L)
  expect_equal(ram_batch(1e6, 10, 8, avail = 1e6), 0L)
  for (tr in c("none", "boxcox")) {
    ref <- run(tr, "cpu")
    a <- run(tr, "cpu", ram = 1e-9) # population not in RAM: read in chunks
    expect_equal(a$PopInfo$backend, "stream")
    expect_identical(core(ref), core(a))
    if (has_gpu) {
      g <- run(tr, "gpu")
      expect_equal(g$PopInfo$gpu$population, "whole")
      expect_identical(core(ref), core(g))
      g <- run(tr, "gpu", env = c(SAE_GPU_WINDOW_ROWS = "700", SAE_GPU_BLOCK_ROWS = "300"))
      expect_equal(g$PopInfo$gpu$population, "windows")
      expect_identical(core(ref), core(g))
      g <- run(tr, "gpu", ram = 1e-9)
      expect_equal(c(g$PopInfo$backend, g$PopInfo$gpu$population), c("stream", "chunks"))
      expect_identical(core(ref), core(g))
    }
  }
})

test_that("threaded bootstrap populations follow the serial random stream", {
  set.seed(3)
  n <- 5000
  dom <- sort(sample.int(10, n, TRUE))
  base <- rnorm(n, 5)
  u <- rnorm(10)
  pool <- rnorm(37)
  arg <- list(dom, dom, 10L, rep(0L, 10), rep(37L, 10), pool)
  sel <- c(3L, 100L, 4000L)
  # the serial function returns the errors of all units when all are selected
  set.seed(9)
  e <- do.call(cpp_boot_errors, c(arg, list(seq_len(n))))$e_sel
  set.seed(9)
  a <- do.call(cpp_boot_errors_bc, c(arg, list(sel, base, u, 0.35, 1, 1)))
  set.seed(9)
  b <- do.call(cpp_boot_errors_bc, c(arg, list(sel, base, u, 0.35, 1, 3)))
  expect_identical(a, b)
  expect_identical(a$e_sel, e[sel])
  expect_equal(a$E, as.numeric(rowsum(bc_inv(base + u[dom] + e, 0.35, 1), dom)))
})

test_that("parallel error SD correction equals the serial one", {
  s <- sim()
  s$smp$dom <- factor(s$smp$dom)
  X <- s$smp[, 2:5]
  set.seed(2)
  m <- MERFranger(s$smp$y, X, "(1|dom)", s$smp, num.trees = 50)
  set.seed(4)
  a <- adjust_ErrorSD(s$smp$y, X, m, B = 6, num.trees = 50)
  cl <- parallel::makePSOCKcluster(2)
  on.exit(parallel::stopCluster(cl))
  set.seed(4)
  b <- adjust_ErrorSD(s$smp$y, X, m, B = 6, num.trees = 50, cl = cl, cores = 2)
  expect_identical(a, b)
})

test_that("nested predictive variance equals the exact conditional variance", {
  n <- c(3, 1, 5, 0, 2, 0)
  g <- c(1, 1, 1, 1, 2, 2)
  su <- 1.1
  se <- 2
  sg <- 0.7
  id <- rep(seq_along(n), n)
  Zu <- outer(id, seq_along(n), "==") * 1
  Zg <- outer(g[id], 1:2, "==") * 1
  V <- su^2 * tcrossprod(Zu) + sg^2 * tcrossprod(Zg) + diag(se^2, length(id))
  exact <- sapply(seq_along(n), function(i) {
    k <- su^2 * Zu[, i] + sg^2 * Zg[, g[i]]
    sqrt(se^2 + su^2 + sg^2 - drop(k %*% solve(V, k)))
  })
  expect_equal(bt_tau_nested(n, g, n[n > 0], g[n > 0], 2, su, se, sg), exact)
  expect_equal(bt_tau_nested(n, g, n[n > 0], g[n > 0], 2, su, se, 0), bt_tau(n, su, se))
})

test_that("upper-level effect improves domains without sample units", {
  s <- sim(seed = 11, sg = 4)
  truth <- tapply(s$pop$y, s$pop$dom, mean)
  m0 <- fit(s)
  m1 <- fit(s, upper_effect = s$dom)
  err <- function(m, d) sqrt(mean((m$Indicators$Mean[match(d, m$Indicators$dom)] - truth[d])^2))
  expect_gt(m1$MERFmodel$UpperEffSD, 1)
  expect_lt(abs(err(m1, 51:60) - err(m0, 51:60)), 5) # group never sampled: no information
  s2 <- list(pop = s$pop, smp = s$smp[!s$smp$dom %in% c(5:10), ], dom = s$dom)
  m2 <- fit(s2, upper_effect = s$dom)
  m3 <- fit(s2)
  expect_lt(err(m2, 5:10), err(m3, 5:10))
  for (tr in c("none", "boxcox")) {
    b <- fit(s,
      upper_effect = s$dom, MSE = "nonparametric", B = 4, B_adj = 4, transform = tr,
      bc_lambda = 0.5
    )
    expect_true(all(is.finite(b$MSE_Estimates$Mean)))
  }
  expect_error(fit(s, upper_effect = s$dom[-1, ]), "no group")
})
