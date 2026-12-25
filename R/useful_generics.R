# Definition of some useful generics from lme4

# Extract fixed effects of a SAEforest object ---------------------------------------------
# Output corresponds to an object of class ranger
#' @export
fixef.SAEforest <- function(object, add.dropped = FALSE, ...) {
  class_error(object)
  object$MERFmodel$Forest
}


# Extract survey data of a SAEforest object ----------------------------------------------
#' @export
getData.SAEforest <- function(object) {
  class_error(object)
  object$MERFmodel$data
}


# Extract ranef of a SAEforest object ----------------------------------------------------
#' @export
ranef.SAEforest <- function(object, ...) {
  class_error(object)
  ranef(object$MERFmodel$EffectModel, ...)
}


# Extract residuals of a SAEforest object ------------------------------------------------
#' @export
residuals.SAEforest <- function(object, ...) {
  class_error(object)
  object$MERFmodel$OOBresiduals
}


# Extract sigma of a SAEforest object ----------------------------------------------------
#' @export
sigma.SAEforest <- function(object, ...) {
  class_error(object)
  sigma(object$MERFmodel$EffectModel, ...)
}


# Extract VarCorr of a SAEforest object --------------------------------------------------
#' @export
VarCorr.SAEforest <- function(x, sigma = 1, ...) {
  class_error(x)
  VarCorr(x$MERFmodel$EffectModel, ...)
}
