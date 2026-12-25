# Nonparametric bootstrap of the scalable engine -----------------------------------------------
#
# 1. draw_boot_rows()         units of the B bootstrap samples (same n_i as the sample)
# 2. boot_components()        distributions of the random effects and of the unit errors
# 3. draw_boot_populations()  true domain means (tau_star) and data of the bootstrap samples
# 4. fit_boot_merfs()         MERFs on the bootstrap samples, in parallel
# 5. boot_population_pass()   estimated domain means (tau_b)
# MSE = mean over the replicates of (tau_star - tau_b)^2. 'struct' is the result of
# population_structure(), 'point' that of point_population_pass(), 'upper' that of
# upper_structure() (NULL without an upper-level effect).


# Rows of the population in each bootstrap sample: simple random sampling without replacement
# within the sampled domains. Domains with fewer population than sample units (possible with a
# raster: plots outside the mask) are drawn with replacement to keep n_i.
draw_boot_rows <- function(struct, B) {
  D <- length(struct$N_d)
  rows_by_dom <- order(struct$dom) # units of domain d: the N_d[d] positions after start[d]
  start <- c(0L, cumsum(struct$N_d)[-D])
  lapply(seq_len(B), function(b) {
    unlist(lapply(which(struct$n_d > 0), function(d) {
      N <- struct$N_d[d]
      n <- struct$n_d[d]
      rows_by_dom[start[d] + sample.int(N, n, replace = n > N)]
    }), use.names = FALSE)
  })
}


# Random components of the bootstrap populations. Returns
#   ran_effs            pool of the random effects of the domains
#   upper_effs          pool of the random effects of the groups (upper-level effect only)
#   u_scale             factor of the random effect of each domain (1: homoscedastic)
#   pool, offset, K     domain d draws its unit errors from pool[offset[d] + 1:K[d]]
#   error_scale         factor of the error of each unit (empty: homoscedastic)
#   hetero_info         estimated variance function (NULL: homoscedastic)
boot_components <- function(smp, model, adj_SD, dName, struct, upper, point, error_pool,
                            hetero, min_level, say) {
  comp <- ran_comp(smp$Y, smp$X, smp$data[[dName]], model, adj_SD)
  out <- list(
    ran_effs = comp$ran_effs, u_scale = rep(1, length(struct$n_d)),
    error_scale = numeric(0), hetero_info = NULL
  )
  errors <- comp$forest_res
  if (!is.null(upper)) {
    nested <- ran_comp_nested(
      comp$residuals, smp$data[[dName]], upper$smp_grp, model$RanEffSD, model$UpperEffSD
    )
    out$ran_effs <- nested$domain
    out$upper_effs <- nested$upper
  }

  if (hetero != "none") {
    vf <- variance_function(comp, smp, model, adj_SD, dName, min_level)
    errors <- vf$pool
    out$error_scale <- vf$scale(point$eta)
    out$hetero_info <- vf[c("power", "const", "min_level", "sd_by_decile")]
    say(sprintf("Heteroscedastic bootstrap errors: SD proportional to level^%.2f.", vf$power))
  }
  if (hetero == "unit_re") {
    # Random effects proportional to the mean forest prediction of the domain. The scale has
    # quadratic mean 1 over the sampled domains, so that the SD of the random effects is kept.
    S_d <- cpp_group_sum(point$S, struct$cell_dom, length(struct$n_d))
    level_d <- pmax(S_d / struct$N_d, min_level)
    out$u_scale <- level_d / sqrt(mean(level_d[struct$n_d > 0]^2))
    out$ran_effs <- scale_centred(
      stats::na.omit(vf$r_bar / out$u_scale[match(names(vf$r_bar), struct$dom_levels)]),
      model$RanEffSD
    )
    out$hetero_info$re_scale_range <- range(out$u_scale)
    say(sprintf(
      "Random effects proportional to the domain level (scale %.2f-%.2f).",
      min(out$u_scale), max(out$u_scale)
    ))
  }

  # The pool holds the errors of the sample units sorted by population domain, followed by all
  # errors: a domain points either to its own block or to the second part. Units of domains
  # that are not in the population are only in the second part.
  in_pop <- which(!is.na(struct$smp_dom))
  out$pool <- c(errors[in_pop][order(struct$smp_dom[in_pop])], errors)
  own <- error_pool == "domain" & struct$n_d > 0
  start_own <- c(0L, cumsum(struct$n_d)[-length(struct$n_d)])
  out$K <- ifelse(own, struct$n_d, length(errors))
  out$offset <- ifelse(own, start_own, length(in_pop))
  out
}


# Variance function of the heteroscedastic bootstrap (boot_hetero != "none") -----------------
# SD of the unit errors = const * level^power, with level = prediction of the unit:
#   * 'power' is the slope of log(SD) on log(mean level) over the deciles of the fitted values
#     (OOB forest predictions + random effects), using OOB residuals: in-bag residuals are
#     too small, and more so where the forest overfits;
#   * the unit residuals of ran_comp() are standardised by level^power, with the in-bag
#     prediction as level, consistently with the residuals themselves;
#   * 'const' makes the mean squared error over the sample equal to ADJsd^2.
# Levels below 'min_level' are raised to it: the errors would vanish where the prediction
# approaches 0. The power law fails for targets with levels <= 0; those deciles are dropped.
variance_function <- function(comp, smp, model, ADJsd, dName, min_level) {
  dom <- smp$data[[dName]]
  level_oob <- model$Forest$predictions +
    ranef_lookup(model$EffectModel, dName, as.character(dom))
  res_oob <- smp$Y - level_oob
  decile <- cut(level_oob, unique(stats::quantile(level_oob, seq(0, 1, 0.1))),
    include.lowest = TRUE
  )
  sd_by_decile <- data.frame(
    level = as.numeric(tapply(level_oob, decile, mean)),
    sd = as.numeric(tapply(res_oob, decile, stats::sd))
  )
  usable <- which(sd_by_decile$sd > 0 & sd_by_decile$level > 0)
  sd_by_decile <- sd_by_decile[usable, , drop = FALSE]
  if (nrow(sd_by_decile) < 3) {
    stop("Too few distinct fitted values to estimate the variance function.")
  }
  fit <- stats::lm(log(sd) ~ log(level), data = sd_by_decile)
  power <- unname(stats::coef(fit)[2])

  level_scale <- function(level) pmax(level, min_level)^power
  scale_inbag <- level_scale(smp$Y - comp$residuals)
  z <- comp$forest_eij / scale_inbag
  z <- (z - mean(z)) / stats::sd(z)
  const <- ADJsd / sqrt(mean(scale_inbag^2))
  r_bar <- tapply(comp$residuals, as.character(dom), mean)
  list(
    pool = const * z, scale = level_scale, power = power, const = const,
    min_level = min_level, sd_by_decile = sd_by_decile,
    r_bar = stats::setNames(as.numeric(r_bar), names(r_bar))
  )
}


# Bootstrap populations and samples ----------------------------------------------------------
# For each replicate: random effects, unit errors of the whole population (in C++, only their
# sums are returned), true domain means and the data of the bootstrap sample. With Box-Cox
# everything is generated on the transformed scale and the unit values are back-transformed
# one by one, on 'cores' threads, before they are summed.
draw_boot_populations <- function(boot_rows, comp, point, struct, upper, bc, x_names, boot_dir,
                                  cores) {
  B <- length(boot_rows)
  n_cells <- length(struct$N_c)
  seeds <- sample.int(.Machine$integer.max, B)
  tau_star <- matrix(NA_real_, length(struct$grp_levels), B)
  tasks <- vector("list", B)

  for (b in seq_len(B)) {
    u <- sample(comp$ran_effs, length(struct$n_d), replace = TRUE) * comp$u_scale
    if (!is.null(upper)) {
      u <- u + sample(comp$upper_effs, length(upper$levels), replace = TRUE)[upper$g_dom]
    }
    rows <- boot_rows[[b]]
    # the C++ code returns the errors of the sampled units in one pass over the population,
    # which needs them sorted; repeated units (sampling with replacement) are allowed
    o <- order(rows)
    if (is.null(bc)) {
      err <- cpp_boot_errors(
        struct$dom, struct$cell, n_cells, comp$offset, comp$K, comp$pool, rows[o],
        scale = comp$error_scale
      )
      S <- point$S + struct$N_c * u[struct$cell_dom] + err$E
    } else {
      err <- cpp_boot_errors_bc(
        struct$dom, struct$cell, n_cells, comp$offset, comp$K, comp$pool, rows[o],
        point$eta, u, bc$lambda, bc$shift, cores
      )
      S <- err$E # random effects and errors are already in the back-transformed values
    }
    tau_star[, b] <- cpp_group_sum(S, struct$cell_grp, nrow(tau_star)) / struct$N_g

    e <- numeric(length(rows))
    e[o] <- err$e_sel
    unit <- match(rows, point$boot_units)
    dom <- struct$dom[rows]
    tasks[[b]] <- list(
      seed = seeds[b],
      y = point$eta_boot[unit] + u[dom] + e,
      X = as.data.frame(point$X_boot[unit, x_names, drop = FALSE], optional = TRUE),
      dom = struct$dom_levels[dom],
      grp = if (!is.null(upper)) upper$levels[upper$g_dom[dom]],
      file = file.path(boot_dir, sprintf("boot_%04d.rds", b))
    )
  }
  if (anyNA(tau_star)) stop("Missing values in the bootstrap domain means.")
  list(tau_star = tau_star, tasks = tasks, y_range = lapply(tasks, function(task) range(task$y)))
}


# Bootstrap MERFs, fitted in parallel --------------------------------------------------------
# One process per replicate rather than one forest at a time on all cores: with small samples
# the lmer step is a large share of the time and runs on a single core. PSOCK clusters work on
# every operating system. The replicates are handed out one at a time as the processes become
# free, because their number of EM iterations differs a lot. The forests are returned through
# files, because serialising them through the sockets is slow and would keep all B in the
# memory of the main process. 'groups': names of the random intercepts, domain first.
fit_boot_merfs <- function(cl, tasks, groups, merf_control, forest_args, cores) {
  forest_args$num.threads <- max(1L, floor(cores / min(length(cl), length(tasks))))
  merf_args <- c(
    list(random = random_intercept(groups), importance = "none", na.rm = FALSE),
    merf_control, forest_args
  )
  parallel::clusterCall(
    cl, detach_env(boot_worker_init), detach_env(MERFranger), detach_env(flatten_forest),
    groups, merf_args
  )
  parallel::clusterApplyLB(cl, tasks, detach_env(boot_worker_fit))
}

# The two functions below run in the workers, without the package namespace (see detach_env).
# The global environment they write to is that of the worker.
boot_worker_init <- function(merf_fun, flatten_fun, groups, merf_args) {
  assign(".SAEboot", list(
    merf = merf_fun, flatten = flatten_fun, groups = groups, merf_args = merf_args
  ), envir = globalenv())
  invisible()
}

# Returns, for each random intercept, the predicted effects ('ranef', named by level) and
# their SD ('sigma'); the SDs are matched by name, see ranef_sd()
boot_worker_fit <- function(task) {
  job <- get(".SAEboot", envir = globalenv())
  set.seed(task$seed)
  data <- task$X
  data[[job$groups[1]]] <- factor(task$dom, levels = unique(task$dom))
  if (length(job$groups) > 1) data[[job$groups[2]]] <- factor(task$grp)
  m <- do.call(job$merf, c(list(Y = task$y, X = task$X, data = data), job$merf_args))
  saveRDS(job$flatten(m$Forest), task$file, compress = FALSE)
  re <- lme4::ranef(m$EffectModel)
  sd <- as.data.frame(lme4::VarCorr(m$EffectModel))
  list(
    ranef = lapply(re[job$groups], function(z) stats::setNames(z[[1]], rownames(z))),
    sigma = sd$sdcor[match(job$groups, sd$grp)], sigma_e = m$ErrorSD,
    iter = m$IterationsUsed, file = task$file
  )
}


# Bootstrap estimates of the domain means ------------------------------------------------------
# The forests are predicted in batches (see backend.R for the paths): a larger batch reads the
# population fewer times, or passes it fewer times through the GPU, but keeps more forests and,
# in RAM, 8 bytes per unit and forest in memory. Each bootstrap MERF has its own random effects
# and, with Box-Cox, its own back-transformation tables. The files of the forests are deleted
# as soon as they have been used. 'var_names': covariates in the order of the forests.
boot_population_pass <- function(pop, chunks, var_names, fits, y_range, struct, upper, bc, plan,
                                 chunk_rows, cores, say) {
  B <- length(fits)
  n_cells <- length(struct$N_c)
  tau_b <- matrix(NA_real_, length(struct$grp_levels), B)
  batches <- split(seq_len(B), ceiling(seq_len(B) / plan$batch))
  packed <- plan$backend != "stream" || plan$gpu_mode > 0
  n_clamped <- 0
  t0 <- Sys.time()

  for (i in seq_along(batches)) {
    batch <- lapply(batches[[i]], function(b) {
      fit <- fits[[b]]
      forest <- readRDS(fit$file)
      unlink(fit$file)
      # computed once here instead of at every prediction; the workers cannot do it, because
      # they have no access to the C++ code of the package
      forest$depth <- cpp_tree_depth(forest$left, forest$right, forest$tree_start)
      u <- align_or_zero(fit$ranef[[1]], names(fit$ranef[[1]]), struct$dom_levels)
      if (!is.null(upper)) {
        u <- u +
          align_or_zero(fit$ranef[[2]], names(fit$ranef[[2]]), upper$levels)[upper$g_dom]
      }
      list(
        forest = if (packed) pack_forest(forest) else forest, u = u,
        bt = if (!is.null(bc)) {
          bt_setup(
            y_range[[b]], struct$n_d, fit$sigma[1], fit$sigma_e, bc, upper,
            if (is.null(upper)) 0 else fit$sigma[2]
          )
        }
      )
    })
    if (packed) {
      forests <- lapply(batch, `[[`, "forest")
      # per forest: random effects and table of the back-transformation (see cpp_bt_sum)
      bt_args <- if (!is.null(bc)) {
        lapply(batch, function(z) c(list(u = z$u), z$bt[c("tab", "t0", "dt")]))
      } else {
        list()
      }
      k_dom <- if (!is.null(bc)) batch[[1]]$bt$k_dom else integer(0)
    }

    if (plan$backend != "stream") {
      s <- cpp_boot_pass(
        plan$pop, forests, struct$dom, struct$cell, n_cells, bt_args, k_dom, chunk_rows, cores,
        plan$gpu_mode
      )
      S <- s$sum
      n_clamped <- n_clamped + s$clamped
      say(progress_bar(
        max(batches[[i]]), B, t0, sprintf("forest %d/%d", max(batches[[i]]), B)
      ))
    } else {
      S <- matrix(0, n_cells, length(batch))
      for (k in seq_len(nrow(chunks))) {
        rows <- chunks$gfrom[k]:chunks$gto[k]
        x_k <- pop_read_chunk(pop, chunks[k, ], var_names)
        dom_k <- struct$dom[rows]
        cell_k <- struct$cell[rows]
        if (packed) {
          # the chunk goes to the GPU in single precision, for all the forests of the batch
          cpp_pop_resize(plan$chunk, nrow(x_k))
          cpp_pop_fill(plan$chunk, 0, x_k, cores)
          s <- cpp_boot_pass(
            plan$chunk, forests, dom_k, cell_k, n_cells, bt_args, k_dom, nrow(x_k), cores, 2L
          )
          S <- S + s$sum
          n_clamped <- n_clamped + s$clamped
        } else {
          for (j in seq_along(batch)) {
            eta <- predict_flat_matrix(batch[[j]]$forest, x_k, cores)
            s <- cell_sums(eta, dom_k, cell_k, n_cells, batch[[j]]$u, batch[[j]]$bt)
            S[, j] <- S[, j] + s$sum
            n_clamped <- n_clamped + s$clamped
          }
        }
        done <- (batches[[i]][1] - 1) * nrow(chunks) + k * length(batch)
        say(progress_bar(
          done, B * nrow(chunks), t0,
          sprintf("batch %d/%d chunk %d/%d", i, length(batches), k, nrow(chunks))
        ))
      }
    }
    for (j in seq_along(batch)) {
      tau_b[, batches[[i]][j]] <- group_means(S[, j], batch[[j]]$u, struct, batch[[j]]$bt)
    }
  }
  warn_clamped(n_clamped)
  tau_b
}

# Forest in the compact form of the in-memory and GPU paths (see src/boot_pass.cpp)
pack_forest <- function(forest) {
  packed <- cpp_forest_pack(
    forest$var, forest$val, forest$left, forest$right, forest$tree_start, forest$depth,
    length(forest$var_names)
  )
  if (is.null(packed)) {
    stop("A bootstrap forest is too large for this backend: use backend = 'stream'.")
  }
  packed
}
