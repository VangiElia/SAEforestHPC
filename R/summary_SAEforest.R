#' Summarizes an 'SAEforest' object
#'
#' Shows additional information about the data, the SAE model and its components.
#' Information is extracted from a \code{SAEforest} object. The returned object
#' is suitable for printing with \code{print}.

#' @param object An object of class \code{SAEforest} representing point
#' and MSE estimates. Objects differ depending on the estimation method.
#' @param ... Optional additional inputs that are ignored for this method.
#'
#' @return An object of class \code{summary.SAEforest} including information about the sample
#' and population data, the model fit and random forest specific metrics.
#' @seealso \code{\link{SAEforestObject}}
#' @examples
#' \donttest{
#' # Loading data
#' data("eusilcA_pop")
#' data("eusilcA_smp")
#'
#' income <- eusilcA_smp$eqIncome
#' X_covar <- eusilcA_smp[, -c(1, 16, 17, 18)]
#'
#' # Example 1:
#' # Calculating point estimates and discussing basic generic functions
#'
#' model1 <- SAEforest_model(
#'   Y = income, X = X_covar, dName = "district",
#'   smp_data = eusilcA_smp, pop_data = eusilcA_pop,
#'   num.trees = 50, mtry = 3
#' )
#'
#' # SAEforest generics:
#' summary(model1)
#' }
#' @export
summary.SAEforest <- function(object, ...) {
  class_error(object)
  model <- object$MERFmodel
  specs <- model$data_specs
  forest <- model$Forest

  dom_sizes <- rbind(Sample_domains = summary(as.numeric(specs$ni_smp)))
  if (!inherits(object, "SAEforest_meanAGG")) { # population sizes are unknown there
    dom_sizes <- rbind(dom_sizes, Population_domains = summary(as.numeric(specs$ni_pop)))
  }
  forest_info <- data.frame(c(
    "Type:" = forest$treetype,
    "Number of trees:" = forest$num.trees,
    "Number of independent variables:" = forest$num.independent.variables,
    "Mtry:" = forest$mtry,
    "Minimal node size:" = forest$min.node.size,
    "Variable importance mode:" = forest$importance.mode,
    "Splitrule:" = forest$splitrule,
    "Rsquared (OOB):" = round(forest$r.squared, digits = 5)
  ))
  colnames(forest_info) <- NULL
  LogLik <- as.data.frame(t(model$LogLik), row.names = "")
  colnames(LogLik) <- NULL

  structure(
    list(
      call_SAE = model$call,
      dom_info = domain_table(specs),
      smp_size = specs$N_surv,
      pop_size = if (!inherits(object, "SAEforest_meanAGG")) specs$N_pop,
      sizedom_smp_pop = dom_sizes,
      forest_info = forest_info,
      sum_lm = summary(model$EffectModel),
      icc = model$RanEffSD^2 / (model$RanEffSD^2 + model$ErrorSD^2),
      LogLik = LogLik,
      iter = model$IterationsUsed,
      maxIter = model$MaxIterations,
      Tol = model$ErrorTolerance
    ),
    class = c("summary.SAEforest", "SAEforest")
  )
}

#' @export
print.summary.SAEforest <- function(x, ...) {
  print_header()
  cat("Call:\n")
  print(x$call_SAE)
  print_section("Domains")
  print(x$dom_info)
  cat("\nTotals:\n")
  cat("Units in sample:", x$smp_size, "\n")
  if (!is.null(x$pop_size)) cat("Units in population:", x$pop_size, "\n")
  cat("\n")
  print(x$sizedom_smp_pop)
  print_section("Random forest component:")
  print(x$forest_info)
  print_section("Structural component of random effects:")
  print(x$sum_lm)
  cat("\nICC: ", x$icc, "\n")
  print_section("Convergence of MERF algorithm:")
  # the algorithm stops at MaxIterations also without convergence
  status <- if (x$iter < x$maxIter) "Convergence achieved" else "Stopped"
  cat(status, "after", x$iter, "iterations.\n")
  cat("A maximum of", x$maxIter, "iterations used and tolerance set to:", x$Tol, "\n")
  cat("\nMonitored Log-Likelihood:")
  print(x$LogLik)
  invisible(x)
}
