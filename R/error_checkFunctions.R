# Checks of the user input ---------------------------------------------------------------------
# Input is checked once, by the exported functions. Internal functions rely on it and do not
# repeat the checks.

class_error <- function(object) {
  if (!inherits(object, "SAEforest")) {
    stop("The object has to be created by the SAEforest package for 'SAEforest'- methods to work.")
  }
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) stop(name, " must be TRUE or FALSE.")
}

check_number <- function(x, name, min = -Inf) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < min) {
    stop(
      name, " must be a single numeric value",
      if (is.finite(min)) paste(" of at least", min), "."
    )
  }
}

check_choice <- function(x, name, choices) {
  if (!is.character(x) || length(x) != 1 || !x %in% choices) {
    stop(name, " must be one of: ", paste0('"', choices, '"', collapse = ", "), ".")
  }
}

check_gg_theme <- function(gg_theme) {
  if (!inherits(gg_theme, "gg") && !inherits(gg_theme, "theme")) {
    stop("gg_theme must be a theme of ggplot2.")
  }
}


# SAEforest_model -----------------------------------------------------------------------------

# Target, covariates and domains of the sample. 'in_data' requires Y and the columns of X to be
# columns of smp_data: it detects a Y or X taken from another version of the data.
check_sample <- function(Y, X, dName, smp_data, in_data) {
  if (!is.data.frame(smp_data)) {
    stop("The survey sample data must be a data frame.")
  }
  if (!is.numeric(Y) || length(Y) != nrow(smp_data)) {
    stop("Y must be a numeric vector with one value per row of the survey sample data.")
  }
  if (!(is.data.frame(X) || is.matrix(X)) || nrow(X) != nrow(smp_data)) {
    stop("X must be a data frame of covariates with one row per row of the survey sample data.")
  }
  if (in_data && !(data.frame(Y) %in% smp_data && all(X %in% smp_data))) {
    stop("Y and the columns of X must be included in the survey sample data.")
  }
  if (!is.character(dName) || length(dName) != 1 || !dName %in% names(smp_data)) {
    stop("dName must be the name of the domain identifier in the survey sample data.")
  }
  if (dName %in% colnames(X) || (in_data && data.frame(smp_data[[dName]]) %in% X)) {
    stop("X must not contain the domain-level identifier.")
  }
}

# Agreement of the population (names of its covariates) with the sample
check_covariates <- function(X, available) {
  miss <- setdiff(colnames(X), available)
  if (length(miss) > 0) {
    stop(
      "Covariates of X not available in the population data: ",
      paste(utils::head(miss, 10), collapse = ", ")
    )
  }
}

# Population given as a data.frame: more can be verified than for a disk cache
check_population_frame <- function(dName, smp_data, pop_data, aggregate_to, aggData, na.rm) {
  if (!is.data.frame(pop_data)) {
    stop("pop_data must be a data frame or a population of SAEpopulation().")
  }
  if (!dName %in% names(pop_data)) stop("pop_data must contain the domain identifier ", dName, ".")
  if (!aggData && nrow(pop_data) < nrow(smp_data)) {
    stop("The population data set cannot have less observations than the sample data set.")
  }
  if (!na.rm && (anyNA(smp_data) || anyNA(pop_data))) {
    stop(
      "The survey or the population data contain missing values: set na.rm = TRUE or ",
      "impute them."
    )
  }
  if (!all(dom_key(stats::na.omit(smp_data[[dName]])) %in% dom_key(pop_data[[dName]]))) {
    stop("The survey sample data contains domains that are not contained in the population data.")
  }
  if (!is.null(aggregate_to)) {
    if (!is.character(aggregate_to) || length(aggregate_to) != 1 ||
      !aggregate_to %in% names(pop_data)) {
      stop("aggregate_to must be the name of a variable of pop_data.")
    }
  }
}

check_model_options <- function(MSE, MSE_choices, B, B_adj, importance, merf_control, n,
                                total_factor) {
  check_choice(MSE, "MSE", MSE_choices)
  if (MSE != "none") {
    check_number(B, "B", min = 2)
    check_number(B_adj, "B_adj", min = 2)
  }
  check_choice(
    importance, "importance", c("none", "impurity", "impurity_corrected", "permutation")
  )
  check_number(merf_control$MaxIterations, "MaxIterations", min = 2)
  check_number(merf_control$ErrorTolerance, "ErrorTolerance", min = .Machine$double.xmin)
  init <- merf_control$initialRandomEffects
  if (!is.numeric(init) || !length(init) %in% c(1, n)) {
    stop("initialRandomEffects must be a single number or a numeric vector of length ", n, ".")
  }
  if (!is.null(total_factor)) check_number(total_factor, "total_factor")
}

# Options of the nonlinear indicators
check_nonlinear_options <- function(smearing, B_MC, threshold, custom_indicator) {
  check_flag(smearing, "smearing")
  if (!smearing) check_number(B_MC, "B_MC", min = 2)
  if (is.function(threshold)) {
    if (!identical(names(formals(threshold)), "Y")) {
      stop("If threshold is a function, its only argument must be Y.")
    }
  } else if (!is.null(threshold)) {
    check_number(threshold, "threshold")
  }
  is_indicator <- function(f) {
    is.function(f) && identical(names(formals(f)), c("Y", "threshold"))
  }
  if (!is.null(custom_indicator) &&
    !(is.list(custom_indicator) && all(vapply(custom_indicator, is_indicator, logical(1))))) {
    stop("custom_indicator must be a list of functions with exactly the arguments Y and threshold.")
  }
}

# Options of the means under aggregated covariates
check_aggregated_options <- function(dName, pop_data, MSE, popnsize, importance, OOsample_obs,
                                     ADDsamp_obs, w_min) {
  if (importance == "none") {
    stop("Calibration weights need the variable importance: importance cannot be \"none\".")
  }
  check_number(OOsample_obs, "OOsample_obs", min = 0)
  check_number(ADDsamp_obs, "ADDsamp_obs", min = 0)
  check_number(w_min, "w_min", min = 2)
  if (w_min > ncol(pop_data)) stop("w_min cannot exceed the number of covariates.")
  if (MSE == "none") {
    return(invisible())
  }
  valid <- is.data.frame(popnsize) && dName %in% names(popnsize) && ncol(popnsize) == 2 &&
    is.numeric(popnsize[[setdiff(names(popnsize), dName)]]) &&
    setequal(dom_key(popnsize[[dName]]), dom_key(pop_data[[dName]]))
  if (!valid) {
    stop(
      "popnsize must be a data frame with two columns: ", dName, " with the domains of ",
      "pop_data, and the population size of each domain."
    )
  }
}


# Methods and utilities -------------------------------------------------------------------------

# Indicators selected by the user: "all", or names of estimated indicators. For objects with
# means only, other names are ignored with a warning.
select_indicators <- function(object, indicator) {
  available <- names(object$Indicators)[-1]
  if (any(indicator %in% c("all", "All"))) {
    return(available)
  }
  unknown <- setdiff(indicator, available)
  if (length(unknown) == 0 && length(indicator) > 0) {
    return(indicator)
  }
  if (!inherits(object, c("SAEforest_mean", "SAEforest_meanAGG"))) {
    stop(
      "Indicators not estimated: ", paste(unknown, collapse = ", "), ". Available: ",
      paste(available, collapse = ", "), "."
    )
  }
  warning(
    "Only the following indicators are available for this object: ",
    paste(available, collapse = ", "), "."
  )
  selected <- intersect(indicator, available)
  if (length(selected) == 0) "Mean" else selected
}

check_uncertainty_options <- function(object, MSE, CV) {
  class_error(object)
  check_flag(MSE, "MSE")
  check_flag(CV, "CV")
  if (is.null(object$MSE_Estimates) && (MSE || CV)) {
    stop("The object has no MSE estimates: MSE and CV must be FALSE.")
  }
}
