# Small helpers shared by the estimators ---------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

# Prefix of the progress messages
stamp <- function() format(Sys.time(), "[%Y-%m-%d %H:%M:%S] ")

# Random intercept terms of the MERF in lme4 syntax, one per grouping variable
random_intercept <- function(groups) paste0("(1|", groups, ")", collapse = " + ")

# Default number of cores: those of the Slurm job, if any (detectCores() would return those of
# the whole node), otherwise all but one. SLURM_JOB_CPUS_PER_NODE counts all the CPUs of the job
# on the node ("64", or "64(x2)" on several nodes); SLURM_CPUS_PER_TASK is only the share of one
# task when the job has several (e.g. --ntasks=2 --cpus-per-task=32, used to spread a job over
# both processors of a node).
default_cores <- function() {
  as_count <- function(x) suppressWarnings(as.integer(sub("^([0-9]+).*$", "\\1", x)))
  slurm <- as_count(Sys.getenv(c("SLURM_JOB_CPUS_PER_NODE", "SLURM_CPUS_PER_TASK")))
  slurm <- slurm[!is.na(slurm)]
  max(1L, if (length(slurm) > 0) slurm[1] else parallel::detectCores() - 1L)
}

# Domain identifiers as character keys. Sample, population, polygons and model objects store
# the same identifier with different types (integer, double, factor, character): everything is
# matched through these keys. Whole numbers go through integer because as.character() writes
# some of them in scientific notation (100000 becomes "1e+05") and the match would fail.
# Limit: whole numbers beyond .Machine$integer.max keep the as.character() notation.
dom_key <- function(x) {
  is_whole <- is.numeric(x) && all(x == round(x) & abs(x) < .Machine$integer.max, na.rm = TRUE)
  as.character(if (is_whole) as.integer(x) else x)
}

# Factor of domain identifiers with the levels in order of appearance
domain_factor <- function(x) {
  key <- dom_key(x)
  factor(key, levels = unique(key))
}

# Functions shipped to PSOCK workers must not carry the package namespace: the workers would
# have to load the installed package, which fails (or silently uses an old version) when the
# package under development is loaded with devtools::load_all(). The price is that a shipped
# function cannot call other internal functions and needs '::' for everything outside base R.
detach_env <- function(f) {
  environment(f) <- globalenv()
  f
}

# One-line text progress bar with elapsed and remaining time (readable in log files)
progress_bar <- function(done, total, t0, label, width = 30) {
  frac <- done / total
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  n <- round(frac * width)
  sprintf(
    "[%s%s] %5.1f%% | %s | elapsed %.1f min | ETA %.1f min",
    strrep("#", n), strrep("-", width - n), 100 * frac, label, elapsed,
    elapsed / frac * (1 - frac)
  )
}


# Steps common to all estimators -----------------------------------------------------------

# Keeps the units in 'keep' and sorts the sample by domain. The bootstrap procedures rely on
# this order: they build domain-wise vectors with rep(domain value, n_i).
# Limit: a vector of initialRandomEffects is not re-ordered with the sample. It only sets the
# starting point of the EM iterations, but a scalar is safer.
prepare_sample <- function(Y, X, smp_data, dName, keep) {
  smp_data <- smp_data[keep, , drop = FALSE]
  smp_data[[dName]] <- domain_factor(smp_data[[dName]])
  o <- order(smp_data[[dName]])
  list(
    Y = Y[keep][o],
    X = X[keep, , drop = FALSE][o, , drop = FALSE],
    data = smp_data[o, , drop = FALSE]
  )
}

# MERF with a random intercept per domain (and per group of domains, when 'dName' holds two
# names, see upper_effect.R). 'merf_control' holds the settings of the EM algorithm
# (initialRandomEffects, ErrorTolerance, MaxIterations), '...' those of ranger. Missing values
# have already been handled by the callers.
fit_merf <- function(Y, X, dName, data, importance, merf_control, ...) {
  do.call(MERFranger, c(
    list(
      Y = Y, X = X, random = random_intercept(dName), data = data,
      importance = importance, na.rm = FALSE
    ),
    merf_control, list(...)
  ))
}

# Sorts a table of estimates by its first column (the domain identifier)
sort_by_domain <- function(x) {
  x <- x[order(as.character(x[[1]])), ]
  rownames(x) <- NULL
  x
}

# Sample and population characteristics reported by print() and summary()
sae_specs <- function(level, pop_data, smp_data) {
  ni_smp <- table(smp_data[[level]])
  ni_pop <- table(pop_data[[level]])
  list(
    N_surv = nrow(smp_data),
    N_pop = nrow(pop_data),
    D_out = sum(!names(ni_pop) %in% names(ni_smp)),
    D_in = length(ni_smp),
    D_total = length(ni_pop),
    ni_smp = ni_smp,
    ni_pop = ni_pop,
    dName = level
  )
}

# Assembles the object returned by every estimator (see SAEforestObject); '...' are the
# elements specific to one of them. c() drops the class of the MERF on purpose: MERFmodel is
# documented as a plain list.
new_SAEforest <- function(class, model, out_call, data_specs, smp_data, Indicators,
                          MSE_Estimates = NULL, AdjustedSD = NULL, ...) {
  structure(
    list(
      MERFmodel = c(model,
        call = out_call, data_specs = list(data_specs),
        data = list(smp_data)
      ),
      Indicators = sort_by_domain(Indicators),
      MSE_Estimates = if (!is.null(MSE_Estimates)) sort_by_domain(MSE_Estimates),
      AdjustedSD = AdjustedSD,
      ...
    ),
    class = c(class, "SAEforest")
  )
}
