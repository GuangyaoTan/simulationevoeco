# =============================================================================
# R/part3/part3_params.R
#
# Frozen parameters and run modes for the Part 3 invasion experiment.
# This file only defines objects and helper functions (base R only).
#
# Run modes (each has its OWN output directory, file prefix and seed range):
#   local_test : tiny runs on your own computer (never formal results)
#   smoke      : tiny runs on the HPC to check PBS, R and paths (never formal)
#   planA      : formal minimum deliverable, array indices 1-20
#   planB      : optional extra replicates, array indices 21-40
#                (same parameters as Plan A; only run if Plan A succeeded)
#
# Seeds: seed_burn  = seed_base + 100 * job
#        seed_block = seed_burn + s_index        (s_index = 1, 2, 3, 4)
# so every (mode, job, s) combination has its own reproducible stream.
# =============================================================================

P3_COMMON <- list(
  J = 100L,
  s_values = c(0, 0.02, 0.05, 0.1),
  nu_burn = 0.1,                 # speciation during burn-in only
  burn_in_generations = 200,
  burn_in_initial = "max",
  max_generations = 2000         # censoring limit for the invasion phase
)

P3_MODES <- list(
  local_test = list(formal = FALSE, requires_pbs = FALSE,
                    n_reps = 3L, job_range = 1:3, seed_base = 8000000L,
                    out_dir = "results/part3/local_test",
                    burn_in_generations = 20),   # shorter burn-in: speed only
  smoke      = list(formal = FALSE, requires_pbs = TRUE,
                    n_reps = 5L, job_range = 1:2, seed_base = 9000000L,
                    out_dir = "results/part3/hpc_smoke"),
  planA      = list(formal = TRUE, requires_pbs = TRUE,
                    n_reps = 250L, job_range = 1:20, seed_base = 1000000L,
                    out_dir = "results/part3/hpc_planA"),
  planB      = list(formal = TRUE, requires_pbs = TRUE,
                    n_reps = 250L, job_range = 21:40, seed_base = 2000000L,
                    out_dir = "results/part3/hpc_planB")
)

# Columns every saved run table must contain (used by the analysis script).
P3_REQUIRED_RUN_FIELDS <- c("run_id", "mode", "job", "s_index", "s", "J", "rep",
                            "seed_burn", "seed_block", "max_generations",
                            "status", "fixed", "censored", "time_steps",
                            "time_generations", "final_invader_n",
                            "S0_resident")


# -----------------------------------------------------------------------------
# Configuration helpers
# -----------------------------------------------------------------------------

p3_validate_config <- function(cfg) {
  problems <- character(0)
  is_whole <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && x == round(x)
  if (!(is_whole(cfg$J) && cfg$J >= 2)) problems <- c(problems, "J must be a whole number >= 2")
  sv <- cfg$s_values
  if (!(is.numeric(sv) && length(sv) >= 1 && length(sv) < 100 &&
        all(is.finite(sv)) && all(sv > -1) && !anyDuplicated(sv))) {
    problems <- c(problems, "s_values must be 1-99 distinct finite numbers > -1")
  }
  if (!(is.numeric(cfg$nu_burn) && length(cfg$nu_burn) == 1 &&
        cfg$nu_burn >= 0 && cfg$nu_burn <= 1)) problems <- c(problems, "nu_burn must be in [0, 1]")
  if (!(is.numeric(cfg$burn_in_generations) && cfg$burn_in_generations >= 0)) {
    problems <- c(problems, "burn_in_generations must be >= 0")
  }
  if (!(is.numeric(cfg$max_generations) && cfg$max_generations > 0)) {
    problems <- c(problems, "max_generations must be > 0")
  }
  if (!(is_whole(cfg$n_reps) && cfg$n_reps >= 1)) problems <- c(problems, "n_reps must be a whole number >= 1")
  if (!(is.character(cfg$out_dir) && length(cfg$out_dir) == 1 && nzchar(cfg$out_dir))) {
    problems <- c(problems, "out_dir must be a non-empty path")
  }
  if (length(problems) > 0) {
    stop("Invalid Part 3 configuration: ", paste(problems, collapse = "; "), call. = FALSE)
  }
  invisible(TRUE)
}

# Full configuration for one job of one mode.
p3_get_config <- function(mode, job) {
  if (length(mode) != 1 || is.na(mode) || !(mode %in% names(P3_MODES))) {
    stop("Unknown mode '", paste(mode, collapse = " "), "'. Allowed modes: ",
         paste(names(P3_MODES), collapse = ", "), call. = FALSE)
  }
  cfg <- P3_COMMON
  m <- P3_MODES[[mode]]
  for (nm in names(m)) cfg[[nm]] <- m[[nm]]
  if (length(job) != 1 || is.na(job) || !(job %in% cfg$job_range)) {
    stop("Job index ", paste(job, collapse = " "), " is not allowed for mode '", mode,
         "'. Allowed: ", min(cfg$job_range), "-", max(cfg$job_range), call. = FALSE)
  }
  cfg$mode <- mode
  cfg$job <- as.integer(job)
  cfg$seed_burn <- as.integer(cfg$seed_base + 100L * cfg$job)
  cfg$seed_blocks <- as.integer(cfg$seed_burn + seq_along(cfg$s_values))
  p3_validate_config(cfg)
  cfg
}

# Output file for one completed (mode, job, s) block.
p3_block_file <- function(cfg, s_index) {
  file.path(cfg$out_dir, sprintf("%s_J%d_job%03d_sidx%d.rds",
                                 cfg$mode, as.integer(cfg$J), cfg$job, as.integer(s_index)))
}

# Unique identifier for every simulation record.
p3_run_id <- function(mode, J, job, s_index, rep) {
  sprintf("%s_J%d_job%03d_sidx%d_rep%04d",
          mode, as.integer(J), as.integer(job), as.integer(s_index), as.integer(rep))
}

# Check that modes never share output directories or random seeds.
p3_check_all_modes <- function() {
  dirs <- vapply(P3_MODES, function(m) m$out_dir, character(1))
  if (anyDuplicated(dirs)) stop("Two run modes share an output directory", call. = FALSE)
  all_seeds <- unlist(lapply(names(P3_MODES), function(mode) {
    unlist(lapply(P3_MODES[[mode]]$job_range, function(job) {
      cfg <- p3_get_config(mode, job)
      c(cfg$seed_burn, cfg$seed_blocks)
    }))
  }))
  if (anyDuplicated(all_seeds)) stop("Random seeds overlap between jobs or modes", call. = FALSE)
  invisible(TRUE)
}

p3_check_all_modes()
