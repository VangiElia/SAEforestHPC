#' Spread correction and benchmarking of domain estimates, with bootstrap MSE
#'
#' Post-estimation adjustment of the domain means of a scalable \code{SAEforest_mean} model:
#' \enumerate{
#'   \item \emph{Spread correction} (constrained estimator, Louis 1984; Ghosh 1992). Model-based
#'   domain estimates vary less than the true domain means. Within each group (e.g. region) the
#'   estimates are moved away from the group mean by the factor
#'   \eqn{a = \sqrt{1 + k \bar{MSE} / V}}, where \eqn{V} is the variance of the estimates
#'   and \eqn{\bar{MSE}} the mean of their estimated MSEs (both weighted by the domain
#'   sizes), so that their spread matches the one expected for the true means. \code{k = spread}
#'   (1 = full correction, 0 = none).
#'   \item \emph{Benchmarking}. All estimates are multiplied by one factor, so that the overall
#'   mean equals an external (direct, design-based) estimate \code{benchmark}.
#' }
#' The same two steps are applied to every stored bootstrap replicate of the estimates. In
#' replicate \eqn{b} the benchmark is the overall bootstrap truth plus a normal error with
#' standard deviation \code{benchmark_se} (the sampling error of the direct estimator, taken
#' as independent of the model error). The MSEs are recomputed from the adjusted replicates,
#' and \code{\link{SAEaggregate}} applied to the result gives MSEs of any aggregation.
#'
#' @param object An object of class \code{SAEforest_mean} with bootstrap replicates.
#' @param groups Groups for the spread correction: data.frame (domain, group) or vector named
#' by domain. \code{NULL}: one group.
#' @param spread Strength of the spread correction (0 to 1).
#' @param benchmark Direct estimate of the overall mean (\code{NULL}: no benchmarking).
#' @param benchmark_se Standard error of \code{benchmark}.
#' @param seed Seed of the benchmark errors of the bootstrap replicates.
#' @param scale Scale of the spread correction: \code{"log"} (default; estimates stay positive,
#' the variance is taken on the logarithms, with relative MSEs, and the group mean is restored by
#' a common factor) or \code{"linear"} (estimates can be truncated at zero).
#'
#' @return The object with adjusted \code{Indicators}, \code{MSE_Estimates} and
#' \code{Bootstrap$tau_b}; element \code{Calibration} records factors and settings.
#' @export
SAEcalibrate <- function(object, groups = NULL, spread = 1, benchmark = NULL, benchmark_se = 0,
                         seed = 1, scale = c("log", "linear")) {
  # Where it can fail: the spread factor uses the estimated MSEs, so it inherits their bias; a
  # group with a single domain has no variance and is left unchanged; on the log scale the
  # relative MSE is a first-order (delta method) approximation, poor for estimates close to 0.
  scale <- match.arg(scale)
  if (!inherits(object, "SAEforest_mean") || is.null(object$Bootstrap)) {
    stop("object must be a SAEforest_mean object with bootstrap replicates.")
  }
  if (!is.null(object$Calibration)) stop("object is calibrated already.")
  if (spread < 0 || spread > 1) stop("spread must be between 0 and 1.")
  doms <- dom_key(object$Indicators[[1]])
  boot <- object$Bootstrap
  if (!identical(dom_key(boot$domains), doms) ||
    !identical(dom_key(object$MSE_Estimates[[1]]), doms)) {
    stop("Indicators, MSE estimates and bootstrap replicates refer to different domains.")
  }
  est <- object$Indicators$Mean
  N <- as.numeric(object$PopInfo$N_total[doms])
  if (is.null(groups)) {
    g <- rep(1L, length(doms))
  } else {
    group_of <- if (is.data.frame(groups)) {
      stats::setNames(as.character(groups[[2]]), dom_key(groups[[1]]))
    } else {
      stats::setNames(as.character(groups), dom_key(names(groups)))
    }
    g <- unname(group_of[doms])
    if (anyNA(g)) stop(sum(is.na(g)), " domains have no group.")
    g <- as.integer(factor(g))
  }
  N_g <- as.numeric(rowsum(N, g))
  group_mean <- function(x) as.numeric(rowsum(x * N, g)) / N_g
  overall_mean <- function(x) sum(x * N) / sum(N)
  # mean MSE of the group: absolute (linear scale) or relative (log scale, delta method)
  mse_g <- if (scale == "linear") {
    group_mean(object$MSE_Estimates$Mean)
  } else {
    group_mean(ifelse(est > 0, object$MSE_Estimates$Mean / est^2, 0))
  }

  # Estimates 'e' moved away from the mean of their group; returns also the factors 'a'
  spread_out <- function(e) {
    if (spread == 0) {
      return(list(e = e, a = rep(1, length(N_g))))
    }
    m <- group_mean(e)
    if (scale == "linear") {
      v <- group_mean((e - m[g])^2)
      a <- ifelse(v > 0, sqrt(1 + spread * mse_g / v), 1)
      return(list(e = pmax(m[g] + a[g] * (e - m[g]), 0), a = a))
    }
    # log scale: estimates stay positive; the group mean is restored by a common factor
    log_e <- log(pmax(e, .Machine$double.eps))
    log_m <- group_mean(log_e)
    v <- group_mean((log_e - log_m[g])^2)
    a <- ifelse(v > 0, sqrt(1 + spread * mse_g / v), 1)
    x <- exp(log_m[g] + a[g] * (log_e - log_m[g]))
    list(e = x * (m / group_mean(x))[g], a = a)
  }

  spread_est <- spread_out(est)
  factor_bench <- if (is.null(benchmark)) 1 else benchmark / overall_mean(spread_est$e)
  new_mean <- spread_est$e * factor_bench

  B <- ncol(boot$tau_b)
  set.seed(seed)
  bench_error <- stats::rnorm(B) * benchmark_se
  tau_b <- boot$tau_b
  for (b in seq_len(B)) {
    e <- spread_out(boot$tau_b[, b])$e
    if (!is.null(benchmark)) {
      e <- e * (overall_mean(boot$tau_star[, b]) + bench_error[b]) / overall_mean(e)
    }
    tau_b[, b] <- e
  }
  mse <- rowMeans((boot$tau_star - tau_b)^2)

  object$Calibration <- list(
    spread = spread, scale = scale, spread_factor = spread_est$a, benchmark = benchmark,
    benchmark_se = benchmark_se, benchmark_factor = factor_bench, seed = seed,
    uncalibrated = data.frame(
      object$Indicators[1],
      Mean = est, MSE = object$MSE_Estimates$Mean
    )
  )
  object$Indicators$Mean <- new_mean
  object$MSE_Estimates$Mean <- mse
  total_factor <- object$PopInfo$total_factor
  if (!is.null(total_factor)) {
    object$Indicators$Total <- new_mean * N * total_factor
    object$MSE_Estimates$Total <- mse * (N * total_factor)^2
  }
  object$Bootstrap$tau_b <- tau_b
  object
}
