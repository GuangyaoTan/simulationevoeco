# =============================================================================
# R/part3/part3_hpc_run.R
#
# Runs ONE job of the Part 3 invasion experiment and saves one .rds file per
# completed s value ("block"). Base R only.
#
# Usage, from the PROJECT ROOT:
#   Rscript --vanilla R/part3/part3_hpc_run.R <mode> [job_index]
#     <mode>      local_test | smoke | planA | planB   (always required)
#     job_index   optional; if omitted, PBS_ARRAY_INDEX is used.
#                 If both are given they must agree.
#
# From the RStudio console (for local testing):
#   source("R/part3/part3_hpc_run.R")
#   p3_hpc_main(c("local_test", "1"))
#
# Safety rules:
#   - smoke, planA and planB refuse to run unless PBS_JOBID is set
#     (i.e. inside a qsub job), so local runs can never create formal results.
#   - A block file that already exists is NEVER overwritten. If it matches the
#     current configuration, that block is skipped (so resubmitting a failed
#     job only fills in the missing blocks). If it does not match, the job
#     stops with an error.
#   - Each block is written to a temporary file, read back, checked and only
#     then renamed to its final name, so a killed job cannot leave a
#     half-written result file.
# =============================================================================

p3_say <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
}

p3_resolve_job <- function(args) {
  arg_index <- if (length(args) >= 2) args[2] else ""
  env_index <- Sys.getenv("PBS_ARRAY_INDEX", unset = "")
  if (nzchar(arg_index) && nzchar(env_index) && arg_index != env_index) {
    stop("Job index argument (", arg_index, ") differs from PBS_ARRAY_INDEX (",
         env_index, ")", call. = FALSE)
  }
  raw <- if (nzchar(arg_index)) arg_index else env_index
  if (!nzchar(raw)) {
    stop("No job index: give it as the second argument or set PBS_ARRAY_INDEX",
         call. = FALSE)
  }
  if (!grepl("^[0-9]+$", raw)) {
    stop("Job index must be a positive whole number, got '", raw, "'", call. = FALSE)
  }
  as.integer(raw)
}

# Decide whether an existing block file may be skipped. The file is skipped
# only if ALL important configuration fields, both code MD5 sums, the
# burn-in community and the integrity of the saved records match the current
# run. Otherwise the job stops with an error and the file is left untouched.
p3_check_existing_block <- function(file, cfg, k, resident, md5) {
  old <- tryCatch(readRDS(file), error = function(e) NULL)
  if (is.null(old) || !is.list(old) || is.null(old$meta) || is.null(old$runs) ||
      is.null(old$resident)) {
    stop("Existing file ", file, " is unreadable or malformed. It was NOT ",
         "overwritten. Move it aside by hand, then resubmit this job.", call. = FALSE)
  }
  m <- old$meta
  r <- old$runs

  checks <- c(
    mode = identical(m$mode, cfg$mode),
    formal = identical(isTRUE(m$formal), isTRUE(cfg$formal)),
    job = identical(as.integer(m$job), cfg$job),
    J = isTRUE(all.equal(m$J, cfg$J)),
    s = isTRUE(all.equal(m$s, cfg$s_values[k])),
    s_index = identical(as.integer(m$s_index), as.integer(k)),
    n_reps = isTRUE(all.equal(m$n_reps, cfg$n_reps)),
    nu_burn = isTRUE(all.equal(m$nu_burn, cfg$nu_burn)),
    burn_in_generations = isTRUE(all.equal(m$burn_in_generations, cfg$burn_in_generations)),
    max_generations = isTRUE(all.equal(m$max_generations, cfg$max_generations)),
    seed_burn = identical(as.integer(m$seed_burn), cfg$seed_burn),
    seed_block = identical(as.integer(m$seed_block), cfg$seed_blocks[k]),
    md5_model = identical(unname(as.character(m$md5_model)), md5[1]),
    md5_params = identical(unname(as.character(m$md5_params)), md5[2]),
    resident = identical(as.integer(old$resident), as.integer(resident)),
    integrity = isTRUE(tryCatch(
      is.data.frame(r) &&
        all(P3_REQUIRED_RUN_FIELDS %in% names(r)) &&
        nrow(r) == cfg$n_reps &&
        !anyDuplicated(r$run_id) &&
        identical(as.character(r$run_id),
                  p3_run_id(cfg$mode, cfg$J, cfg$job, k, seq_len(cfg$n_reps))) &&
        all(r$status %in% c("extinction", "fixation", "censored")) &&
        sum(r$status == "fixation") == m$n_fixation &&
        sum(r$status == "extinction") == m$n_extinction &&
        sum(r$status == "censored") == m$n_censored,
      error = function(e) FALSE)))

  if (!all(checks)) {
    stop("Existing file ", file, " does not match the current run (failed checks: ",
         paste(names(checks)[!checks], collapse = ", "), "). It was NOT ",
         "overwritten. Investigate before rerunning.", call. = FALSE)
  }
  invisible(old)
}

p3_hpc_main <- function(args) {
  t_job <- Sys.time()
  usage <- "Usage: Rscript --vanilla R/part3/part3_hpc_run.R <local_test|smoke|planA|planB> [job_index]"
  if (length(args) < 1 || length(args) > 2) stop(usage, call. = FALSE)

  # --- project root and code files ------------------------------------------
  model_file <- "R/part3/part3_model.R"
  params_file <- "R/part3/part3_params.R"
  if (!file.exists(model_file) || !file.exists(params_file)) {
    stop("Cannot find ", model_file, " and ", params_file, ". Run from the ",
         "project root. Current working directory: ", getwd(), call. = FALSE)
  }
  source(model_file)
  source(params_file)

  mode <- args[1]
  job <- p3_resolve_job(args)
  cfg <- p3_get_config(mode, job)

  pbs_jobid <- Sys.getenv("PBS_JOBID", unset = "")
  if (isTRUE(cfg$requires_pbs) && !nzchar(pbs_jobid) &&
      Sys.getenv("P3_ALLOW_LOCAL_FORMAL", unset = "") != "1") {
    stop("Mode '", mode, "' is reserved for jobs submitted with qsub ",
         "(PBS_JOBID is not set). Use mode local_test on your own computer.",
         call. = FALSE)
  }

  host <- tryCatch(Sys.info()[["nodename"]], error = function(e) NA_character_)
  md5 <- unname(tools::md5sum(c(model_file, params_file)))

  p3_say("Part 3 HPC run started")
  p3_say("mode =", mode, "| job =", job, "| formal =", cfg$formal)
  p3_say("host =", host, "| PBS_JOBID =", pbs_jobid,
         "| PBS_ARRAY_INDEX =", Sys.getenv("PBS_ARRAY_INDEX", unset = ""))
  p3_say("R =", R.version.string, "| RNGkind =", paste(RNGkind(), collapse = "/"))
  p3_say("working directory =", getwd())
  p3_say("J =", cfg$J, "| s =", paste(cfg$s_values, collapse = ", "),
         "| n_reps per s =", cfg$n_reps, "| max_generations =", cfg$max_generations)
  p3_say("burn-in: nu =", cfg$nu_burn, "| generations =", cfg$burn_in_generations,
         "| seed_burn =", cfg$seed_burn)
  p3_say("output directory =", cfg$out_dir)

  # --- output directory -------------------------------------------------------
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(cfg$out_dir) || file.access(cfg$out_dir, 2) != 0) {
    stop("Output directory ", cfg$out_dir, " does not exist or is not writable",
         call. = FALSE)
  }

  # --- burn-in (one resident community per job, shared by all s blocks) ------
  t_burn <- Sys.time()
  set.seed(cfg$seed_burn)
  resident <- p3_burn_in(cfg$J, cfg$nu_burn, cfg$burn_in_generations,
                         initial = cfg$burn_in_initial)
  p3_say("burn-in finished: resident richness =", p3_species_richness(resident),
         "| seconds =", round(as.numeric(difftime(Sys.time(), t_burn, units = "secs")), 2))

  # --- one block per s value --------------------------------------------------
  for (k in seq_along(cfg$s_values)) {
    s <- cfg$s_values[k]
    out_file <- p3_block_file(cfg, k)

    if (file.exists(out_file)) {
      p3_check_existing_block(out_file, cfg, k, resident, md5)
      p3_say("block s =", s, "already complete -> skipped:", out_file)
      next
    }

    t_block <- Sys.time()
    runs <- p3_run_replicates(resident, s, cfg$n_reps, cfg$max_generations,
                              seed = cfg$seed_blocks[k])
    elapsed <- as.numeric(difftime(Sys.time(), t_block, units = "secs"))

    names(runs)[names(runs) == "seed"] <- "seed_block"
    runs$mode <- mode
    runs$job <- cfg$job
    runs$s_index <- k
    runs$seed_burn <- cfg$seed_burn
    runs$run_id <- p3_run_id(mode, cfg$J, cfg$job, k, runs$rep)
    runs <- runs[, c(P3_REQUIRED_RUN_FIELDS,
                     setdiff(names(runs), P3_REQUIRED_RUN_FIELDS))]

    if (nrow(runs) != cfg$n_reps || anyDuplicated(runs$run_id) ||
        !all(runs$status %in% c("extinction", "fixation", "censored"))) {
      stop("Internal check failed for block s = ", s, call. = FALSE)
    }

    meta <- list(mode = mode, formal = cfg$formal, job = cfg$job,
                 J = cfg$J, s = s, s_index = k, n_reps = cfg$n_reps,
                 nu_burn = cfg$nu_burn,
                 burn_in_generations = cfg$burn_in_generations,
                 max_generations = cfg$max_generations,
                 seed_burn = cfg$seed_burn, seed_block = cfg$seed_blocks[k],
                 n_fixation = sum(runs$status == "fixation"),
                 n_extinction = sum(runs$status == "extinction"),
                 n_censored = sum(runs$status == "censored"),
                 resident_richness = p3_species_richness(resident),
                 elapsed_sec = elapsed,
                 finished_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                 host = host, pbs_jobid = pbs_jobid,
                 pbs_array_index = Sys.getenv("PBS_ARRAY_INDEX", unset = ""),
                 r_version = R.version.string, rng_kind = RNGkind(),
                 md5_model = md5[1], md5_params = md5[2])
    block <- list(meta = meta, resident = resident, runs = runs)

    tmp_file <- file.path(cfg$out_dir, paste0(".tmp_", basename(out_file), "_",
                                              Sys.getpid()))
    saveRDS(block, tmp_file)
    check <- tryCatch(readRDS(tmp_file), error = function(e) NULL)
    if (is.null(check) || !identical(check$runs, runs)) {
      stop("Could not verify temporary file ", tmp_file, call. = FALSE)
    }
    if (file.exists(out_file)) {
      stop(out_file, " appeared while this job was running; not overwritten. ",
           "Temporary copy kept at ", tmp_file, call. = FALSE)
    }
    if (!file.rename(tmp_file, out_file)) {
      stop("Could not rename ", tmp_file, " to ", out_file, call. = FALSE)
    }

    p3_say("saved", out_file, "| s =", s, "| n =", nrow(runs),
           "| fixation =", meta$n_fixation, "| extinction =", meta$n_extinction,
           "| censored =", meta$n_censored, "| seconds =", round(elapsed, 2))
  }

  p3_say("JOB COMPLETE | total seconds =",
         round(as.numeric(difftime(Sys.time(), t_job, units = "secs")), 2))
  invisible(TRUE)
}

# Run automatically only when called with Rscript (not when sourced in
# RStudio, and not when another script sets P3_NO_MAIN <- TRUE first).
if (!interactive() && !isTRUE(get0("P3_NO_MAIN", ifnotfound = FALSE))) {
  p3_hpc_main(commandArgs(trailingOnly = TRUE))
}
