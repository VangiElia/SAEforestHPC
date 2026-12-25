# Population data for the scalable MERF estimators ---------------------------------------
#
# The population (unit-level covariates of every domain unit) can be a data.frame in
# memory or a raster. A raster is converted once into an on-disk cache of the valid
# units (mask cells with a domain and complete covariates), stored as 'fst' parts that
# are streamed chunk-wise by the estimators, so memory use does not grow with the
# population size.

#' Population data for SAEforest_model
#'
#' Builds an object of class \code{SAEpop} describing the unit-level population. For
#' rasters, all valid cells (inside \code{mask}, inside a domain polygon and with complete
#' covariates) are extracted in parallel, row block by row block, into an on-disk cache
#' (\code{cache_dir}) that is later streamed in chunks by \code{\link{SAEforest_model}}.
#' The extraction runs once; an existing cache is re-opened by passing its directory.
#'
#' @param x A \code{terra::SpatRaster} (file-backed) or raster file name whose layers are
#' the covariates; a data.frame of unit-level population data; or the directory of an
#' existing population cache.
#' @param domains Domain definition for rasters: polygons (\code{sf}, \code{SpatVector}
#' or vector file name) with the attribute \code{domain_field}; a single-layer raster
#' (or file name) with integer domain codes on the grid of \code{x}; or the name of a
#' layer of \code{x}. Polygons are rasterized on the grid of \code{x} by cell centre.
#' @param domain_field Name of the domain identifier. It becomes the domain column of
#' the population and must equal \code{dName} in \code{SAEforest_model}.
#' @param mask Optional name of a layer of \code{x}; only cells where it equals
#' \code{mask_value} belong to the population.
#' @param mask_value Value of \code{mask} identifying population cells.
#' @param predictors Covariate layers (default: all layers except \code{mask}, a domain
#' layer and \code{exclude}).
#' @param exclude Layers not used as covariates.
#' @param extra_fields Further polygon attributes (e.g. region codes) stored per domain;
#' they can be used as \code{aggregate_to} in \code{SAEforest_model}.
#' @param cache_dir Directory of the cache (created; must be empty unless
#' \code{overwrite = TRUE}).
#' @param cores Number of parallel processes for the extraction.
#' @param rows_per_task,rows_per_read Raster rows per parallel task and per read.
#' @param compress Compression level of the fst parts (0-100).
#' @param overwrite Logical, overwrite an existing cache.
#' @param verbose Logical, report progress.
#'
#' @return An object of class \code{SAEpop}.
#' @export
SAEpopulation <- function(x, domains = NULL, domain_field = NULL, mask = NULL, mask_value = 1,
                          predictors = NULL, exclude = NULL, extra_fields = NULL,
                          cache_dir = NULL, cores = NULL, rows_per_task = 64L,
                          rows_per_read = 16L, compress = 50, overwrite = FALSE,
                          verbose = TRUE) {
  if (is.character(x) && length(x) == 1 && dir.exists(x)) {
    return(open_pop_cache(x))
  }
  if (is.null(domain_field)) stop("domain_field is required.")

  if (is.data.frame(x)) {
    predictors <- predictors %||% setdiff(names(x), c(domain_field, extra_fields, exclude))
    miss <- setdiff(c(domain_field, predictors, extra_fields), names(x))
    if (length(miss) > 0) stop("Columns not found in x: ", paste(miss, collapse = ", "))
    return(structure(list(
      type = "memory", data = x, domain_field = domain_field, predictors = predictors,
      extra_fields = extra_fields
    ), class = "SAEpop"))
  }

  build_pop_cache(
    x = x, domains = domains, domain_field = domain_field, mask = mask,
    mask_value = mask_value, predictors = predictors, exclude = exclude,
    extra_fields = extra_fields, cache_dir = cache_dir, cores = cores,
    rows_per_task = rows_per_task, rows_per_read = rows_per_read, compress = compress,
    overwrite = overwrite, verbose = verbose
  )
}


# Build the raster cache -------------------------------------------------------------------

# GDAL keeps decompressed blocks in a cache of 5% of the RAM per process by default: with many
# workers this alone can exhaust the memory of the machine.
GDAL_CACHE_MB <- "512"

build_pop_cache <- function(x, domains, domain_field, mask, mask_value, predictors, exclude,
                            extra_fields, cache_dir, cores, rows_per_task, rows_per_read,
                            compress, overwrite, verbose) {
  t_start <- Sys.time()
  terra::setGDALconfig("GDAL_CACHEMAX", GDAL_CACHE_MB) # stays set for the R session
  if (is.null(cache_dir)) stop("cache_dir is required to build a population cache from a raster.")

  r <- if (inherits(x, "SpatRaster")) x else terra::rast(x)
  src <- terra::sources(r)
  if (any(src == "")) { # the workers read the files, they cannot access the objects in memory
    stop("The raster must be file-backed (write it to disk with terra::writeRaster first).")
  }
  layers <- names(r)
  if (anyDuplicated(layers)) stop("Raster layer names must be unique.")

  prepare_cache_dir(cache_dir, overwrite)
  dom <- resolve_domains(domains, domain_field, extra_fields, r, cache_dir, verbose)

  predictors <- predictors %||% setdiff(layers, c(mask, dom$layer, exclude))
  miss <- setdiff(c(predictors, mask), layers)
  if (length(miss) > 0) stop("Layers not found in the raster: ", paste(miss, collapse = ", "))
  if (domain_field %in% predictors) stop("domain_field must not be a covariate.")

  # parallel extraction by row blocks ------------------------------------------------------
  starts <- seq(1L, terra::nrow(r), by = rows_per_task)
  # by default at most 16 processes: beyond that the disk is usually the bottleneck
  cores <- cores %||% min(16L, parallel::detectCores() - 1L)
  cores <- max(1L, min(cores, length(starts)))
  if (verbose) {
    message(
      stamp(), "Extracting ", length(predictors), " covariates from ", terra::nrow(r), " x ",
      terra::ncol(r), " cells in ", length(starts), " row blocks with ", cores,
      " processes ..."
    )
  }
  job <- list(
    src = src, layers = layers, read_layers = c(mask, predictors, dom$layer), mask = mask,
    mask_value = mask_value, predictors = predictors, dom_layer = dom$layer,
    dom_file = dom$file, nr = terra::nrow(r), nc = terra::ncol(r),
    rows_per_task = rows_per_task, rows_per_read = rows_per_read,
    out_dir = file.path(cache_dir, "parts"), compress = compress, gdal_cache_mb = GDAL_CACHE_MB
  )
  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, detach_env(pop_worker_init), job)
  res <- pbapply::pblapply(starts, detach_env(pop_worker_task), cl = cl)

  # meta data ------------------------------------------------------------------------------
  # written last: a cache without meta.rds is the sign of an interrupted extraction and is
  # refused by open_pop_cache()
  parts <- do.call(rbind, lapply(res, `[[`, "part"))
  parts <- parts[parts$n > 0, ]
  parts$offset <- c(0, cumsum(parts$n)[-nrow(parts)]) # units before each part
  rownames(parts) <- NULL

  n_mask <- sum_counts(lapply(res, `[[`, "mask")) # mask cells with a domain
  n_na <- sum_counts(lapply(res, `[[`, "na")) # ... of which with missing covariates
  lookup <- dom$lookup %||% stats::setNames(
    data.frame(n_mask$code, n_mask$code), c(".code", domain_field)
  )
  unit_counts <- data.frame(
    .code = lookup$.code,
    N_mask = align_or_zero(n_mask$n, n_mask$code, lookup$.code),
    N_na = align_or_zero(n_na$n, n_na$code, lookup$.code)
  )
  unit_counts$N <- unit_counts$N_mask - unit_counts$N_na

  meta <- list(
    version = 1L,
    type = "cache",
    created = Sys.time(),
    raster = src,
    raster_layers = layers,
    nrow = terra::nrow(r), ncol = terra::ncol(r),
    crs = terra::crs(r),
    extent = as.vector(terra::ext(r)),
    domain_field = domain_field,
    extra_fields = extra_fields,
    predictors = predictors,
    mask = mask, mask_value = mask_value,
    lookup = lookup,
    unit_counts = unit_counts,
    n_mask_nodomain = sum(vapply(res, `[[`, numeric(1), "n_nodomain")),
    parts = parts,
    N = sum(parts$n)
  )
  saveRDS(meta, file.path(cache_dir, "meta.rds"))
  if (verbose) {
    message(
      stamp(), "Population cache ready: ", format(meta$N, big.mark = ","), " units in ",
      sum(unit_counts$N > 0), " domains; ", format(sum(unit_counts$N_na), big.mark = ","),
      " mask cells with missing covariates; ", format(meta$n_mask_nodomain, big.mark = ","),
      " mask cells outside all domains. (",
      format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), ")"
    )
  }
  open_pop_cache(cache_dir)
}

# Creates the cache directory; with overwrite = TRUE only the files of a cache are deleted,
# whatever else the directory contains
prepare_cache_dir <- function(cache_dir, overwrite) {
  if (length(list.files(cache_dir)) > 0) {
    if (!overwrite) {
      stop(
        "cache_dir is not empty. Use overwrite = TRUE or open it with ",
        "SAEpopulation(cache_dir)."
      )
    }
    unlink(
      file.path(cache_dir, c("parts", "meta.rds", "domains.tif", "domains.tif.aux.xml")),
      recursive = TRUE
    )
  }
  dir.create(file.path(cache_dir, "parts"), recursive = TRUE, showWarnings = FALSE)
}

# Source of the domain code of every cell: 'layer' (a layer of x) or 'file' (a raster on the
# grid of x), plus, for polygons, the 'lookup' table from codes to identifiers and extra fields
resolve_domains <- function(domains, domain_field, extra_fields, r, cache_dir, verbose) {
  is_name <- is.character(domains) && length(domains) == 1
  if (is_name && domains %in% names(r)) {
    return(list(layer = domains))
  }
  is_polygon_file <- is_name &&
    grepl("\\.(shp|gpkg|geojson|json|sqlite|gdb)$", domains, ignore.case = TRUE)
  if (is_polygon_file || inherits(domains, c("sf", "sfc", "SpatVector"))) {
    v <- if (inherits(domains, "SpatVector")) domains else terra::vect(domains)
    return(rasterize_domains(v, domain_field, extra_fields, r, cache_dir, verbose))
  }
  if (is_name || inherits(domains, "SpatRaster")) {
    dr <- if (is_name) terra::rast(domains) else domains
    if (terra::nlyr(dr) != 1) stop("The domain raster must have a single layer.")
    terra::compareGeom(r, dr)
    if (terra::sources(dr) == "") stop("The domain raster must be file-backed.")
    return(list(file = terra::sources(dr)))
  }
  stop("domains must be polygons, a domain raster or the name of a layer of x.")
}

# Polygons are rasterized by cell centre: every cell belongs to at most one domain. Domains
# smaller than a cell may get none and are then missing from the estimates.
rasterize_domains <- function(v, domain_field, extra_fields, r, cache_dir, verbose) {
  miss <- setdiff(c(domain_field, extra_fields), names(v))
  if (length(miss) > 0) {
    stop("Fields not found in the domain polygons: ", paste(miss, collapse = ", "))
  }
  v <- terra::project(v, terra::crs(r))
  lookup <- as.data.frame(v)[, c(domain_field, extra_fields), drop = FALSE]
  # the raster can only hold integers: whole-number identifiers are used as they are, any other
  # identifier is numbered
  key <- lookup[[domain_field]]
  is_integer <- is.numeric(key) &&
    all(key == round(key) & abs(key) < .Machine$integer.max, na.rm = TRUE)
  code <- if (is_integer) as.integer(key) else match(key, unique(key))
  v$.code <- code
  lookup <- cbind(.code = code, lookup)
  lookup <- lookup[!duplicated(code) & !is.na(code), ] # a domain can have several polygons

  if (verbose) {
    message(stamp(), "Rasterizing ", nrow(lookup), " domains on the population grid ...")
  }
  dom_file <- file.path(cache_dir, "domains.tif")
  terra::rasterize(v, r[[1]],
    field = ".code", touches = FALSE, filename = dom_file, datatype = "INT4S",
    overwrite = TRUE
  )
  list(file = dom_file, lookup = lookup)
}

# Sum over the workers of the number of cells per domain code
sum_counts <- function(tables) {
  tb <- do.call(rbind, tables)
  n <- tapply(tb$n, tb$code, sum)
  data.frame(code = as.integer(names(n)), n = as.numeric(n))
}


# Worker side of the raster extraction, run in PSOCK workers without the package namespace
# (see detach_env). The global environment they write to is that of the worker.

pop_worker_init <- function(job) {
  terra::setGDALconfig("GDAL_CACHEMAX", job$gdal_cache_mb)
  terra::terraOptions(memfrac = 0.1, progress = 0)
  r <- terra::rast(job$src)
  names(r) <- job$layers
  job$r <- r[[job$read_layers]]
  terra::readStart(job$r) # the files stay open for all the tasks of the worker
  if (!is.null(job$dom_file)) {
    job$dr <- terra::rast(job$dom_file)
    terra::readStart(job$dr)
  }
  assign(".SAEpop_job", job, envir = globalenv())
  invisible()
}

# Extracts the rows row0, row0 + 1, ... of the raster and writes the valid cells in one part.
# The rows are read a few at a time, because all layers of the rows being read are in memory.
pop_worker_task <- function(row0) {
  job <- get(".SAEpop_job", envir = globalenv())
  row_end <- min(job$nr, row0 + job$rows_per_task - 1L)
  units <- list()
  dom_mask <- integer(0) # domain of the mask cells ...
  dom_na <- integer(0) # ... and of those with missing covariates
  n_nodomain <- 0

  for (row in seq(row0, row_end, by = job$rows_per_read)) {
    n_rows <- min(job$rows_per_read, row_end - row + 1L)
    v <- terra::readValues(job$r, row = row, nrows = n_rows, col = 1, ncols = job$nc, mat = TRUE)
    colnames(v) <- job$read_layers
    dom <- if (is.null(job$dr)) {
      v[, job$dom_layer]
    } else {
      terra::readValues(job$dr, row = row, nrows = n_rows, col = 1, ncols = job$nc)
    }
    in_mask <- if (is.null(job$mask)) {
      rep(TRUE, nrow(v))
    } else {
      v[, job$mask] %in% job$mask_value
    }
    n_nodomain <- n_nodomain + sum(in_mask & is.na(dom))
    idx <- which(in_mask & !is.na(dom))
    dom <- dom[idx]
    # codes damaged by resampling the raster would otherwise be truncated to wrong domains
    if (any(dom != round(dom))) stop("Domain codes must be integers.")
    dom <- as.integer(dom)
    x <- v[idx, job$predictors, drop = FALSE]
    ok <- stats::complete.cases(x)
    dom_mask <- c(dom_mask, dom)
    dom_na <- c(dom_na, dom[!ok])
    units[[length(units) + 1]] <- cbind(
      # .cell: terra cell numbers, to map unit-level results back to the raster
      data.frame(.cell = ((row - 1) * job$nc + idx)[ok], .dom = dom[ok]),
      as.data.frame(x[ok, , drop = FALSE], optional = TRUE)
    )
  }

  units <- do.call(rbind, units)
  file <- sprintf("part_%06d.fst", row0)
  if (nrow(units) > 0) {
    fst::write_fst(units, file.path(job$out_dir, file), compress = job$compress)
  }
  count <- function(dom) {
    code <- sort(unique(dom))
    data.frame(code = code, n = as.numeric(tabulate(match(dom, code), length(code))))
  }
  list(
    part = data.frame(row0 = as.integer(row0), file = file, n = as.numeric(nrow(units))),
    mask = count(dom_mask), na = count(dom_na), n_nodomain = n_nodomain
  )
}


# Open an existing cache -------------------------------------------------------------------

open_pop_cache <- function(cache_dir) {
  meta_file <- file.path(cache_dir, "meta.rds")
  if (!file.exists(meta_file)) stop("No population cache (meta.rds) found in ", cache_dir)
  meta <- readRDS(meta_file)
  is_missing <- !file.exists(file.path(cache_dir, "parts", meta$parts$file))
  if (any(is_missing)) stop(sum(is_missing), " cache parts are missing in ", cache_dir)
  structure(
    c(meta, list(cache_dir = normalizePath(cache_dir, winslash = "/"))),
    class = "SAEpop"
  )
}


#' @export
print.SAEpop <- function(x, ...) {
  big <- function(n) format(n, big.mark = ",")
  cat("SAEpop population data\n")
  if (x$type == "memory") {
    cat(
      "  in memory:", big(nrow(x$data)), "units,", length(x$predictors),
      "covariates, domain field:", x$domain_field, "\n"
    )
  } else {
    cat("  cache:", x$cache_dir, "\n")
    cat("  raster:", paste(x$raster, collapse = ", "), "\n")
    cat(
      "  units:", big(x$N), "in", sum(x$unit_counts$N > 0), "domains (", x$domain_field, ")\n"
    )
    cat("  covariates:", length(x$predictors), "\n")
    if (!is.null(x$mask)) cat("  mask:", x$mask, "==", x$mask_value, "\n")
    cat("  mask cells with missing covariates:", big(sum(x$unit_counts$N_na)), "\n")
    cat("  mask cells outside all domains:", big(x$n_mask_nodomain), "\n")
  }
  invisible(x)
}


# Internal interface used by the estimators ------------------------------------------------
# The estimators access the population only through these functions, so that data.frames and
# disk caches are interchangeable. A new type of population only needs to be added here.

# Domain (and optional aggregation group) of every population unit, as integer codes
pop_domain_codes <- function(pop, aggregate_to = NULL) {
  if (pop$type == "memory") {
    dom <- factor(dom_key(pop$data[[pop$domain_field]]))
    out <- list(code = as.integer(dom), levels = levels(dom))
    if (!is.null(aggregate_to)) {
      agg <- factor(dom_key(pop$data[[aggregate_to]]))
      out$agg_code <- as.integer(agg)
      out$agg_levels <- levels(agg)
    }
    return(out)
  }

  files <- file.path(pop$cache_dir, "parts", pop$parts$file)
  raw <- unlist(lapply(files, function(f) fst::read_fst(f, columns = ".dom")[[1]]))
  used <- sort(unique(raw))
  lookup <- pop$lookup[match(used, pop$lookup$.code), , drop = FALSE]
  out <- list(code = match(raw, used), levels = dom_key(lookup[[pop$domain_field]]))
  if (!is.null(aggregate_to)) {
    if (!aggregate_to %in% names(lookup)) {
      stop("aggregate_to must be one of the extra_fields stored in the population cache.")
    }
    agg <- factor(dom_key(lookup[[aggregate_to]]))
    out$agg_code <- as.integer(agg)[out$code]
    out$agg_levels <- levels(agg)
  }
  out
}

# Ranges of at most chunk_rows consecutive units. A chunk may span several parts of the cache:
# the parts of sparse raster rows are too small for an efficient multi-threaded prediction.
pop_chunks <- function(pop, chunk_rows) {
  n <- if (pop$type == "memory") nrow(pop$data) else pop$N
  from <- seq(1, n, by = max(1, floor(chunk_rows)))
  data.frame(gfrom = from, gto = c(from[-1] - 1, n))
}

# Covariate matrix of one chunk, columns in the order of var_names, checked for missing values
pop_read_chunk <- function(pop, chunk, var_names) {
  if (pop$type == "memory") {
    return(as_covariate_matrix(
      pop$data[chunk$gfrom:chunk$gto, var_names, drop = FALSE], var_names
    ))
  }
  parts <- pop$parts
  overlapping <- which(
    parts$offset + parts$n >= chunk$gfrom & parts$offset < chunk$gto
  )
  x <- matrix(NA_real_, chunk$gto - chunk$gfrom + 1, length(var_names),
    dimnames = list(NULL, var_names)
  )
  for (i in overlapping) {
    from <- max(chunk$gfrom, parts$offset[i] + 1) # units of the population in this part ...
    to <- min(chunk$gto, parts$offset[i] + parts$n[i])
    df <- fst::read_fst(
      file.path(pop$cache_dir, "parts", parts$file[i]),
      columns = var_names, from = from - parts$offset[i], to = to - parts$offset[i]
    )
    rows <- (from:to) - chunk$gfrom + 1 # ... and their rows in the chunk
    for (j in seq_along(var_names)) x[rows, j] <- df[[j]]
  }
  if (anyNA(x)) stop("Missing values in the covariates used for prediction.")
  x
}
