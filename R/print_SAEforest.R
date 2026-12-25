#' Prints a 'SAEforest' object
#'
#' Basic information of an \code{\link{SAEforestObject}} is printed.
#' @param x Object of class \code{SAEforest}, representing point and MSE
#' estimates obtained by function \code{\link{SAEforest_model}}.
#' @seealso \code{\link{SAEforestObject}}
#' @param ... Optional additional inputs that are ignored for this method.
#'
#' @return Prints basic information on survey data characteristics.
#'
#' @export
print.SAEforest <- function(x, ...) {
  class_error(x)
  specs <- x$MERFmodel$data_specs
  print_header()
  cat("\nInformation on Domains\n")
  print(domain_table(specs))
  cat("\nUnits in sample:", specs$N_surv, "\n")
  if (!inherits(x, "SAEforest_meanAGG")) cat("Units in population:", specs$N_pop, "\n")
  cat(
    "\nModel Information:",
    "An SAEforest object contains point and uncertainty estimates as well as separate",
    "model components of the random forest part and of the mixed effects part.",
    "",
    "Methods of lme4 are applicable to the random effects components stored in",
    "'object$MERFmodel$EffectModel'. Methods for random forests from ranger are applicable",
    "to the fixed effects components stored in 'object$MERFmodel$Forest'.",
    sep = "\n"
  )
  cat("\n")
  invisible(x)
}

# Elements shared by the print methods
RULE <- strrep("_", 64)

print_header <- function() {
  cat(RULE, "Mixed Effects Random Forest for Small Area Estimation", RULE, "", sep = "\n")
}

print_section <- function(title) cat("", title, RULE, "", sep = "\n")

domain_table <- function(specs) {
  data.frame(
    "In-sample" = specs$D_in, "Out-of-sample" = specs$D_out, "Total" = specs$D_total,
    row.names = "", check.names = FALSE
  )
}
