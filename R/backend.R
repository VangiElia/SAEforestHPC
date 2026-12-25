# Backend of the bootstrap pass over the population --------------------------------------------
#
# The bootstrap forests are predicted over the population
#   * on a GPU or on the CPU, with the covariates held in RAM in single precision (raster data
#     are 32-bit floats: nothing is lost) and the forests packed in 8-byte nodes
#     (src/boot_pass.cpp); on a GPU the covariates are copied whole to its memory, or pass
#     through it in windows of rows when they do not fit;
#   * or, as in SAEforestArrow, reading the population again in chunks for every batch of
#     forests (label "stream"): when it does not fit in RAM (a GPU still predicts the chunks),
#     when the covariates are not exactly representable in single precision, or on request.
# All paths add the same numbers in the same order: results are identical.
#
# A 'plan' is a list that follows the population through the engine:
#   requested   backend asked by the user
#   device      description of the open GPU (cpp_gpu_open), NULL if none is used
#   batch       forests predicted together: 'forest_batch' when the population is read in
#               chunks, as many as the memory allows (8 at most) when it is in RAM
#   pop, chunk  covariates in single precision: whole population, or buffer of one chunk for a
#               GPU when the population is not in RAM (external pointers, NULL if unused)
#   backend     path taken ("cpu", "gpu" or "stream"), set by backend_ready() with
#   gpu_mode    0 no GPU, 1 population on the GPU, 2 through the GPU in windows or chunks
#   gpu_use     name of the GPU and how the population reaches it, for the result
#
# Where it can fail: the memory check is a snapshot (other processes may take the memory later)
# and is skipped where the free memory cannot be read (macOS). OpenCL drivers differ: a kernel
# that does not compile or a device without double precision ends with a clear error for
# backend = "gpu" and with the CPU for "auto".

# Memory (bytes) that the process can still take, NA if unknown. Within a Slurm job it is the
# memory requested minus the memory already used by the process; otherwise the available memory
# of the machine. options(SAEforestHPC.ram_gb = ) overrides it (tests, other schedulers).
available_ram <- function() {
  opt <- getOption("SAEforestHPC.ram_gb")
  if (!is.null(opt)) {
    return(as.numeric(opt) * 2^30)
  }
  if (file.exists("/proc/meminfo")) {
    kb <- function(file, key) {
      line <- grep(paste0("^", key, ":"), readLines(file, warn = FALSE), value = TRUE)
      if (length(line) == 0) NA_real_ else as.numeric(gsub("[^0-9]", "", line[1]))
    }
    free <- kb("/proc/meminfo", "MemAvailable") * 1024
    job_mb <- suppressWarnings(as.numeric(Sys.getenv("SLURM_MEM_PER_NODE", NA)))
    if (!is.na(job_mb) && job_mb > 0) {
      used <- kb("/proc/self/status", "VmRSS") * 1024
      free <- min(free, job_mb * 2^20 - if (is.na(used)) 0 else used, na.rm = TRUE)
    }
    return(free)
  }
  if (.Platform$OS.type == "windows") {
    kb <- tryCatch(
      suppressWarnings(system2("powershell", c(
        "-NoProfile", "-Command", "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory"
      ), stdout = TRUE, stderr = FALSE)),
      error = function(e) character(0)
    )
    kb <- suppressWarnings(as.numeric(kb[nzchar(kb)][1]))
    if (length(kb) == 1 && !is.na(kb)) {
      return(kb * 1024)
    }
  }
  NA_real_
}

# Forests predicted together with the population in RAM: at most max_batch, fewer if the memory
# is short, 0 if not even one fits. The bootstrap pass holds 4 bytes per unit and covariate,
# 8 bytes per unit and forest of the batch, and the unit vectors of the engine (32 bytes).
ram_batch <- function(N, p, max_batch = 8, avail = available_ram()) {
  if (is.na(avail)) {
    return(max_batch)
  }
  as.integer(max(0, min(max_batch, floor((0.9 * avail - N * (4 * p + 32)) / (8 * N)))))
}

# TRUE if backend "auto" may look for a GPU: not within a Slurm job that did not ask for one,
# where the GPUs of the node belong to other jobs
gpu_allowed <- function() {
  if (!nzchar(Sys.getenv("SLURM_JOB_ID"))) {
    return(TRUE)
  }
  any(nzchar(Sys.getenv(
    c("SLURM_JOB_GPUS", "SLURM_GPUS_ON_NODE", "SLURM_STEP_GPUS", "CUDA_VISIBLE_DEVICES")
  )))
}

# Opens the GPU; without one returns an empty list with the reason as attribute. With backend
# "auto" a GPU that shares the memory of the host (integrated graphics) is not used: it is
# slower than the CPU threads and takes its memory from the same RAM.
gpu_try <- function(device, p, auto) {
  none <- function(reason) structure(list(), reason = reason)
  if (auto && !gpu_allowed()) {
    return(none("the Slurm job has no GPU"))
  }
  gpu <- tryCatch(
    cpp_gpu_open(as.integer(device), as.integer(p)),
    error = function(e) conditionMessage(e)
  )
  if (is.character(gpu)) {
    return(none(gpu))
  }
  if (auto && isTRUE(gpu$unified)) {
    cpp_gpu_close()
    return(none(paste0(gpu$name, " shares the memory of the host")))
  }
  gpu
}

# The packed forests hold at most 255 covariates; forests that flatten_forest() could not
# flatten are predicted by ranger
compact_forest <- function(forest) is.null(forest$ranger) && length(forest$var_names) <= 255

# Plan for a population of N units and p covariates, made before the first pass over the
# population, which fills it (backend_store). The caller closes the GPU (cpp_gpu_close).
backend_plan <- function(backend, gpu_device, N, p, forest_batch, say) {
  plan <- list(requested = backend, batch = max(1, forest_batch), gpu_mode = 0L)
  if (backend == "stream") {
    return(plan)
  }
  plan$batch_stream <- plan$batch
  if (backend %in% c("auto", "gpu")) {
    gpu <- gpu_try(gpu_device, p, backend == "auto")
    if (length(gpu) > 0) {
      plan$device <- gpu
    } else if (backend == "gpu") {
      stop("backend = 'gpu': ", attr(gpu, "reason"), ".")
    } else {
      say("No GPU is used (", attr(gpu, "reason"), "): bootstrap predictions on the CPU.")
    }
  }
  batch_ram <- ram_batch(N, p, min(plan$batch, 8))
  if (batch_ram > 0) {
    plan$pop <- cpp_pop_create(N, p)
    plan$batch <- batch_ram
  } else {
    say(sprintf(
      paste(
        "The population (%.1f GB in single precision) does not fit in the available memory",
        "(%.1f GB): it is read in chunks for every batch of forests."
      ),
      N * p * 4 / 2^30, available_ram() / 2^30
    ))
    if (!is.null(plan$device)) plan$chunk <- cpp_pop_create(0, p)
  }
  plan
}

# Copies the chunk 'x', which starts after row 'row0' of the population, to the plan. A chunk
# that is not exactly representable in single precision ends the use of the fast paths.
backend_store <- function(plan, row0, x, cores) {
  if (!is.null(plan$pop)) {
    inexact <- cpp_pop_fill(plan$pop, row0, x, cores)
  } else if (!is.null(plan$chunk)) {
    cpp_pop_resize(plan$chunk, nrow(x)) # nothing is kept: only the check is needed here
    inexact <- cpp_pop_fill(plan$chunk, 0, x, cores)
  } else {
    return(plan)
  }
  if (inexact > 0) {
    if (plan$requested != "auto") {
      warning(
        "Covariates not exactly representable in single precision: backend 'stream' is used.",
        call. = FALSE
      )
    }
    plan$pop <- plan$chunk <- plan$device <- NULL
    plan$batch <- plan$batch_stream
    cpp_gpu_close()
  }
  plan
}

# After the first pass: copies the population to the GPU, if any, and fixes the path taken
backend_ready <- function(plan, N, say) {
  if (!is.null(plan$device)) {
    name <- plan$device$name
    if (is.null(plan$pop)) {
      how <- "chunks"
      say("Bootstrap predictions on the GPU ", name, ": population read in chunks.")
    } else if (cpp_gpu_load(plan$pop)) {
      how <- "whole"
      say("Bootstrap predictions on the GPU ", name, ": whole population in its memory.")
    } else {
      how <- "windows"
      rows <- min(N, plan$device$capacity_rows)
      if (rows < 1) stop("The memory of the GPU ", name, " is too small: use backend = 'cpu'.")
      say(sprintf(
        paste(
          "Bootstrap predictions on the GPU %s: the population does not fit in its memory,",
          "%d windows of %s rows."
        ),
        name, ceiling(N / rows), format(rows, big.mark = ",", scientific = FALSE)
      ))
    }
    plan$gpu_mode <- if (how == "whole") 1L else 2L
    plan$gpu_use <- list(name = name, population = how)
  }
  plan$backend <- if (is.null(plan$pop)) "stream" else if (plan$gpu_mode > 0) "gpu" else "cpu"
  plan
}
