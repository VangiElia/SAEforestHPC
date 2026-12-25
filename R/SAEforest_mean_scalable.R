# Scalable point and MSE estimates for domain-level means (and totals) -----------------------
#
# Same estimator and nonparametric bootstrap as point_mean() / MSE_SAEforest_mean()
# (Krennmair & Schmid, 2022), reorganised so that memory does not grow with
# population size x bootstrap replications:
#   * the population is streamed in chunks (data.frame or raster cache, see SAEpopulation);
#   * only sums of the unit-level predictions are kept;
#   * random effects are looked up from ranef() (see ranef_lookup);
#   * the bootstrap errors of all population units are drawn in C++ one replicate at a time
#     and summed, only the errors of the bootstrap-sampled units are kept;
#   * the B bootstrap MERFs are fitted in parallel on the (small) bootstrap samples and
#     written to disk; one pass over the population then predicts all of them, on the CPU or on
#     a GPU, with the covariates held in RAM in single precision when they fit (backend.R).
#
# Sums are kept per "cell" = domain x group of 'aggregate_to' (without aggregate_to a cell is a
# domain). Domains cannot be used directly, because one domain may be split between groups,
# and groups cannot either, because the random effect to add differs between domains.
#
# The bootstrap steps are in bootstrap_scalable.R, the Box-Cox functions in boxcox.R, the
# second random intercept for groups of domains in upper_effect.R.
#
# Results depend on the seed AND on the order of the random draws below: moving a step that
# draws random numbers changes all results after it (not their distribution).
#
# Possible improvements: the bootstrap populations are the longest step left on one core,
# because the unit errors come from the random number generator of R (see cpp_boot_errors).

SAEforest_mean_scalable <- function(Y, X, dName, smp_data, pop, MSE, B, B_adj, importance,
                                    merf_control, aggregate_to, na.rm, total_factor, cores,
                                    chunk_rows, forest_batch, seed, verbose, boot_hetero,
                                    hetero_min_level, boot_error_pool, bc, backend, gpu_device,
                                    upper_effect, boot_dir, out_call, ...) {
  t_start <- Sys.time()
  timings <- list()
  tick <- function(what, t0) {
    timings[[what]] <<- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  }
  say <- function(...) if (verbose) message(stamp(), ...)

  cores <- cores %||% default_cores()
  forest_args <- list(...)
  forest_args$num.threads <- forest_args$num.threads %||% cores
  if (!is.null(seed)) set.seed(seed)

  # sample ---------------------------------------------------------------------------------
  keep <- if (na.rm) {
    stats::complete.cases(X) & !is.na(Y) & !is.na(smp_data[[dName]])
  } else {
    rep(TRUE, length(Y))
  }
  smp <- prepare_sample(Y, as.data.frame(X), as.data.frame(smp_data), dName, keep)
  if (!is.null(bc)) {
    if (any(smp$Y + bc$shift <= 0)) {
      stop("Y + bc_shift must be positive for the Box-Cox transformation.")
    }
    smp$Y <- bc_fwd(smp$Y, bc$lambda, bc$shift) # from here on everything is on the T scale
  }

  # population domains ---------------------------------------------------------------------
  t0 <- Sys.time()
  say("Reading population domain structure ...")
  smp_key <- as.character(smp$data[[dName]])
  struct <- population_structure(pop, aggregate_to, smp_key)
  upper <- NULL
  if (!is.null(upper_effect)) {
    upper <- upper_structure(check_upper_effect(upper_effect, dName), struct$dom_levels, smp_key)
    smp$data[[upper$name]] <- factor(upper$smp_grp)
  }
  n_unmatched <- sum(is.na(struct$smp_dom))
  if (n_unmatched > 0) {
    say(
      n_unmatched, " sample units lie in domains without population units: used for model ",
      "fitting only."
    )
  }
  tick("population_structure", t0)
  say(
    "Population: ", format(length(struct$dom), big.mark = ","), " units, ",
    length(struct$n_d), " domains (", sum(struct$n_d > 0), " in sample, ",
    sum(struct$n_d == 0), " out of sample); sample: ", length(smp$Y), " units."
  )

  # MERF on the sample ---------------------------------------------------------------------
  t0 <- Sys.time()
  say("Fitting the MERF on the sample ...")
  model <- do.call(fit_merf, c(
    list(smp$Y, smp$X, c(dName, upper$name), smp$data, importance, merf_control), forest_args
  ))
  tick("merf_fit", t0)
  say(
    "MERF converged after ", model$IterationsUsed, " iterations (OOB R2 of forest: ",
    round(model$Forest$r.squared, 3), ")."
  )
  u_hat <- ranef_lookup(model$EffectModel, dName, struct$dom_levels)
  if (!is.null(upper)) {
    u_hat <- u_hat + ranef_lookup(model$EffectModel, upper$name, upper$levels)[upper$g_dom]
    sd_re <- ranef_sd(model$EffectModel, c(dName, upper$name))
    model$RanEffSD <- sd_re[1]
    model$UpperEffSD <- sd_re[2]
    say(sprintf(
      "SD of the random effects: %s %.4g, %s %.4g; unit errors %.4g.",
      dName, sd_re[1], upper$name, sd_re[2], model$ErrorSD
    ))
  }
  bt <- if (!is.null(bc)) {
    bt_setup(
      range(smp$Y), struct$n_d, model$RanEffSD, model$ErrorSD, bc, upper,
      model$UpperEffSD %||% 0
    )
  }

  # Units of the bootstrap samples: drawn before the population is read, so that their
  # covariates can be collected during the same pass
  do_mse <- MSE != "none"
  forest <- flatten_forest(model$Forest)
  if (do_mse) {
    t0 <- Sys.time()
    boot_rows <- draw_boot_rows(struct, B)
    tick("boot_sampling", t0)
    # the covariates are copied to RAM during the first pass, for the bootstrap pass
    on.exit(cpp_gpu_close(), add = TRUE)
    plan <- backend_plan(
      if (compact_forest(forest)) backend else "stream", gpu_device, length(struct$dom),
      length(forest$var_names), forest_batch, say
    )
  }

  # pass 1 over the population: point estimates ----------------------------------------------
  t0 <- Sys.time()
  chunks <- pop_chunks(pop, chunk_rows)
  say("Predicting the population (", nrow(chunks), " chunks) ...")
  point <- point_population_pass(
    pop, chunks, forest, u_hat, struct, bt,
    boot_units = if (do_mse) sort(unique(unlist(boot_rows, use.names = FALSE))),
    keep_units = do_mse && (boot_hetero != "none" || !is.null(bc)),
    plan = if (do_mse) plan, cores = cores, say = say
  )
  tick("population_pass_point", t0)

  Indicators <- data.frame(struct$grp_levels, Mean = group_means(point$S, u_hat, struct, bt))
  names(Indicators)[1] <- aggregate_to %||% dName
  N_total <- total_units(pop, struct)
  if (!is.null(total_factor)) {
    Indicators$Total <- Indicators$Mean * N_total * total_factor
  }

  data_specs <- list(
    N_surv = length(smp$Y),
    N_pop = length(struct$dom),
    D_out = sum(struct$n_d == 0),
    D_in = sum(struct$n_d > 0),
    D_total = length(struct$n_d),
    ni_smp = table(smp$data[[dName]]),
    ni_pop = as.table(stats::setNames(struct$N_d, struct$dom_levels)),
    dName = aggregate_to %||% dName
  )
  pop_info <- list(
    N_units = stats::setNames(struct$N_g, struct$grp_levels),
    N_total = stats::setNames(N_total, struct$grp_levels),
    total_factor = total_factor, cores = cores, chunk_rows = chunk_rows,
    transform = if (!is.null(bc)) c(list(type = "boxcox"), bc)
  )

  if (!do_mse) {
    tick("total", t_start)
    say("Done (", format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), ").")
    return(new_SAEforest(
      "SAEforest_mean", model, out_call, data_specs, smp$data, Indicators,
      NrCovar = NULL, PopInfo = c(pop_info, list(timings = timings))
    ))
  }

  plan <- backend_ready(point$plan, length(struct$dom), say)

  # MSE: bootstrap components ----------------------------------------------------------------
  # One set of processes fits the forests of the error SD correction and the bootstrap MERFs
  cl <- parallel::makePSOCKcluster(max(1L, min(cores, max(B, B_adj))))
  on.exit(if (!is.null(cl)) parallel::stopCluster(cl), add = TRUE)

  t0 <- Sys.time()
  say("Error SD bootstrap (B_adj = ", B_adj, ") on ", length(cl), " processes ...")
  adj_SD <- adjust_ErrorSD(smp$Y, smp$X, model, B_adj, ..., cl = cl, cores = cores)
  tick("adjust_errorSD", t0)
  say("Adjusted error SD: ", signif(adj_SD, 5), " (model: ", signif(model$ErrorSD, 5), ")")
  comp <- boot_components(
    smp, model, adj_SD, dName, struct, upper, point, boot_error_pool, boot_hetero,
    hetero_min_level, say
  )

  # bootstrap populations, samples and MERFs -------------------------------------------------
  # The forests go to a new folder, inside 'boot_dir' if given, that is removed at the end
  boot_dir <- tempfile("SAEforest_boot_", tmpdir = boot_dir %||% tempdir())
  dir.create(boot_dir, recursive = TRUE)
  on.exit(unlink(boot_dir, recursive = TRUE), add = TRUE)

  t0 <- Sys.time()
  say("Generating ", B, " bootstrap populations and samples ...")
  boot <- draw_boot_populations(
    boot_rows, comp, point, struct, upper, bc, colnames(smp$X), boot_dir, cores
  )
  tick("boot_populations", t0)

  t0 <- Sys.time()
  say("Fitting ", B, " bootstrap MERFs on ", min(length(cl), B), " processes ...")
  fits <- fit_boot_merfs(cl, boot$tasks, c(dName, upper$name), merf_control, list(...), cores)
  parallel::stopCluster(cl) # frees the memory of the workers before the bootstrap pass
  cl <- NULL
  tick("boot_merf_fits", t0)
  iters <- vapply(fits, `[[`, numeric(1), "iter")
  say(
    "Bootstrap MERFs done (iterations: median ", stats::median(iters), ", max ",
    max(iters), ")."
  )

  # pass 2 over the population: bootstrap estimates --------------------------------------------
  t0 <- Sys.time()
  tau_b <- boot_population_pass(
    pop, chunks, forest$var_names, fits, boot$y_range, struct, upper, bc, plan, chunk_rows,
    cores, say
  )
  tick("population_pass_boot", t0)

  mse <- rowMeans((boot$tau_star - tau_b)^2)
  MSE_Estimates <- Indicators
  MSE_Estimates$Mean <- mse
  if (!is.null(total_factor)) {
    # population sizes are known constants, so the MSE of a total is that of the mean rescaled
    MSE_Estimates$Total <- mse * (N_total * total_factor)^2
  }

  o_out <- order(struct$grp_levels) # order of the rows of Indicators (see sort_by_domain)
  tick("total", t_start)
  say("Done (", format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), ").")
  new_SAEforest(
    "SAEforest_mean", model, out_call, data_specs, smp$data, Indicators, MSE_Estimates, adj_SD,
    NrCovar = NULL,
    PopInfo = c(pop_info, list(
      timings = timings, boot_iterations = iters, boot_hetero = boot_hetero,
      hetero = comp$hetero_info, boot_error_pool = boot_error_pool, backend = plan$backend,
      gpu = plan$gpu_use, forest_batch = plan$batch, upper_effect = upper$name
    )),
    # true and estimated domain means of every replicate: with them SAEaggregate() computes
    # the exact bootstrap MSE of any aggregation without running the model again
    Bootstrap = list(
      tau_star = boot$tau_star[o_out, , drop = FALSE], tau_b = tau_b[o_out, , drop = FALSE],
      domains = struct$grp_levels[o_out]
    )
  )
}


# Domain structure of the population ---------------------------------------------------------
# Units are described by integer codes only (4 bytes each): 'dom' domain and 'cell' (see top of
# the file) of every unit. Suffixes: _d per domain, _c per cell, _g per group of the output.
population_structure <- function(pop, aggregate_to, smp_key) {
  pd <- pop_domain_codes(pop, aggregate_to)
  D <- length(pd$levels)

  if (is.null(aggregate_to)) {
    cell <- pd$code
    cell_dom <- cell_grp <- seq_len(D)
    grp_levels <- pd$levels
  } else {
    G <- length(pd$agg_levels)
    # one number per (domain, group) pair; double, because D x G can exceed the integer range
    key <- (as.numeric(pd$code) - 1) * G + pd$agg_code
    used <- sort(unique(key))
    cell <- match(key, used)
    cell_dom <- as.integer((used - 1) %/% G) + 1L
    cell_grp <- as.integer((used - 1) %% G) + 1L
    grp_levels <- pd$agg_levels
  }

  smp_dom <- match(smp_key, pd$levels) # NA: domain without population units
  if (all(is.na(smp_dom))) {
    stop(
      "None of the domains of the sample is in the population: check that the domain ",
      "identifiers have the same coding (sample: ", smp_key[1], ", population: ",
      pd$levels[1], ")."
    )
  }
  N_c <- tabulate(cell, nbins = length(cell_dom))
  list(
    dom = pd$code, dom_levels = pd$levels, smp_dom = smp_dom,
    N_d = tabulate(pd$code, nbins = D),
    n_d = tabulate(smp_dom[!is.na(smp_dom)], nbins = D),
    cell = cell, cell_dom = cell_dom, cell_grp = cell_grp, N_c = N_c,
    grp_levels = grp_levels,
    N_g = cpp_group_sum(as.numeric(N_c), cell_grp, length(grp_levels))
  )
}

# Units behind the totals of each group. Mask cells with missing covariates have no prediction
# but do belong to the population: each is counted with the mean of its domain, by rescaling
# the units of the domain by N_mask / N.
# Limits: a domain without any complete cell is not in the population structure at all, so its
# cells are missing from the totals; group means are weighted with the predicted units only.
total_units <- function(pop, struct) {
  if (is.null(pop$unit_counts)) {
    return(struct$N_g)
  }
  uc <- pop$unit_counts
  keys <- dom_key(pop$lookup[[pop$domain_field]][match(uc$.code, pop$lookup$.code)])
  ratio <- (uc$N_mask / uc$N)[match(struct$dom_levels, keys)]
  cpp_group_sum(struct$N_c * ratio[struct$cell_dom], struct$cell_grp, length(struct$grp_levels))
}


# Predictions of the population --------------------------------------------------------------

# Values by domain name aligned to 'levels', 0 for the domains that are not in 'keys' (the
# predicted random effect of an out-of-sample domain is its expectation, 0)
align_or_zero <- function(values, keys, levels) {
  out <- values[match(levels, keys)]
  out[is.na(out)] <- 0
  out
}

# Random intercepts of the domains in 'levels'. Equivalent to
# predict(effect_model, newdata, allow.new.levels = TRUE), without building the model frame of
# the whole population: lme4 ignores the offset (the forest predictions) for new data, and the
# model has no fixed part, so only the random intercept is left.
ranef_lookup <- function(effect_model, dName, levels) {
  re <- lme4::ranef(effect_model)[[dName]]
  align_or_zero(re[[1]], dom_key(rownames(re)), levels)
}

# Sums per cell of the predictions 'eta' of some units. Without a transformation the random
# effects are left out, because group_means() adds them to the sums much faster. The
# back-transformation is not linear: there they must be added to each unit.
cell_sums <- function(eta, dom, cell, n_cells, u, bt) {
  if (is.null(bt)) {
    return(list(sum = cpp_group_sum(eta, cell, n_cells), clamped = 0))
  }
  cpp_bt_sum(eta, dom, u, bt$k_dom, bt$tab, bt$t0, bt$dt, cell, n_cells)
}

group_means <- function(S, u, struct, bt) {
  if (is.null(bt)) S <- S + struct$N_c * u[struct$cell_dom]
  cpp_group_sum(S, struct$cell_grp, length(struct$grp_levels)) / struct$N_g
}

warn_clamped <- function(n) {
  if (n > 0) {
    warning(n, " population units outside the back-transformation grid (clamped).", call. = FALSE)
  }
}

# Point predictions of all units: cell sums 'S' and, for the bootstrap, covariates 'X_boot' and
# forest predictions 'eta_boot' of the rows 'boot_units' (sorted). 'eta' keeps the forest
# prediction of every unit (8 bytes x population size), only when the bootstrap needs it.
# 'plan' (see backend.R) receives the covariates of the chunks for the bootstrap pass.
point_population_pass <- function(pop, chunks, forest, u_hat, struct, bt, boot_units,
                                  keep_units, plan, cores, say) {
  n_cells <- length(struct$N_c)
  S <- numeric(n_cells)
  n_clamped <- 0
  eta <- if (keep_units) numeric(length(struct$dom))
  eta_boot <- numeric(length(boot_units))
  X_boot <- matrix(NA_real_, length(boot_units), length(forest$var_names),
    dimnames = list(NULL, forest$var_names)
  )
  for (k in seq_len(nrow(chunks))) {
    rows <- chunks$gfrom[k]:chunks$gto[k]
    x_k <- pop_read_chunk(pop, chunks[k, ], forest$var_names)
    if (!is.null(plan)) plan <- backend_store(plan, chunks$gfrom[k] - 1, x_k, cores)
    eta_k <- predict_flat_matrix(forest, x_k, cores)
    s <- cell_sums(eta_k, struct$dom[rows], struct$cell[rows], n_cells, u_hat, bt)
    S <- S + s$sum
    n_clamped <- n_clamped + s$clamped
    if (keep_units) eta[rows] <- eta_k
    pos <- which(boot_units >= chunks$gfrom[k] & boot_units <= chunks$gto[k])
    local_rows <- boot_units[pos] - chunks$gfrom[k] + 1
    X_boot[pos, ] <- x_k[local_rows, , drop = FALSE]
    eta_boot[pos] <- eta_k[local_rows]
    if (k %% 20 == 0 || k == nrow(chunks)) say("  chunk ", k, "/", nrow(chunks))
  }
  warn_clamped(n_clamped)
  list(
    S = S, eta = eta, boot_units = boot_units, X_boot = X_boot, eta_boot = eta_boot,
    plan = plan
  )
}
