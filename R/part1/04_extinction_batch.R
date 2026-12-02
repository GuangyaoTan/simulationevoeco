
# Part 1 - Figure 1B: Extinction simulations
# Date: 2026-12-02 (HPC-ready version)
#
# Each task runs 40 simulations for each starting
# population size: 3, 10, 30 and 100 adults.
#
# Total: 20 tasks x 40 runs = 800 runs per population size.
#
# RUN MODES (set with the environment variable PART1_MODE;
# there is NO default - a missing or unknown mode stops the script):
#
#   local_test : any computer. Output -> results/part1/local_test/
#   smoke      : HPC (or local) smoke test. Output -> results/part1/hpc_smoke/
#   formal     : real HPC run only. Needs a real PBS job environment,
#                exactly 40 runs per size. Output -> results/part1/
#
# Run with Rscript (NOT source() in RStudio):
#   PART1_MODE=local_test TASK_ID=2 N_REPS=2 Rscript R/part1/04_extinction_batch.R

if (interactive()) {
  stop("Run this script with Rscript from the project root, not interactively.",
       call. = FALSE)
}

# ----------------------------------
# 0. Run mode and environment checks
# ----------------------------------

allowed_modes <- c("local_test", "smoke", "formal")

run_mode <- Sys.getenv("PART1_MODE", unset = "")

if (!(run_mode %in% allowed_modes)) {
  stop(
    "PART1_MODE must be one of: ",
    paste(allowed_modes, collapse = ", "),
    ". Got: '", run_mode, "'. No default mode is applied.",
    call. = FALSE
  )
}

# Strict integer parsing: rejects "1.5", "abc", "", "-3", "1e1"
parse_strict_int <- function(x, name) {
  if (length(x) != 1 || is.na(x) || !grepl("^[0-9]{1,6}$", x)) {
    stop(name, " must be a non-negative whole number, got: '", x, "'",
         call. = FALSE)
  }
  as.integer(x)
}

pbs_jobid  <- Sys.getenv("PBS_JOBID", unset = "")
pbs_index  <- Sys.getenv("PBS_ARRAY_INDEX", unset = "")
pbs_envtyp <- Sys.getenv("PBS_ENVIRONMENT", unset = "")
task_env   <- Sys.getenv("TASK_ID", unset = "")
nreps_env  <- Sys.getenv("N_REPS", unset = "")

if (run_mode == "formal") {

  # Formal results may only come from a real PBS job
  if (!nzchar(pbs_jobid)) {
    stop("formal mode requires a PBS job environment (PBS_JOBID is empty).",
         call. = FALSE)
  }
  if (nzchar(pbs_envtyp) && pbs_envtyp != "PBS_BATCH") {
    stop("formal mode requires a PBS batch job; PBS_ENVIRONMENT = '",
         pbs_envtyp, "'.", call. = FALSE)
  }

  # Exactly 40 runs per starting size; N_REPS may not change this
  if (nzchar(nreps_env) && nreps_env != "40") {
    stop("formal mode always uses 40 runs per size; N_REPS = '", nreps_env,
         "' is not allowed.", call. = FALSE)
  }
  n_reps <- 40L

  # Array job: PBS_ARRAY_INDEX. Single job fallback: TASK_ID.
  if (nzchar(pbs_index)) {
    if (nzchar(task_env) && task_env != pbs_index) {
      stop("TASK_ID ('", task_env, "') conflicts with PBS_ARRAY_INDEX ('",
           pbs_index, "').", call. = FALSE)
    }
    task_raw <- pbs_index
  } else if (nzchar(task_env)) {
    task_raw <- task_env
  } else {
    stop("formal mode needs PBS_ARRAY_INDEX or TASK_ID.", call. = FALSE)
  }

} else {

  # local_test and smoke: small runs, default 2 per size
  n_reps <- parse_strict_int(
    if (nzchar(nreps_env)) nreps_env else "2", "N_REPS"
  )
  if (n_reps < 1 || n_reps > 40) {
    stop("N_REPS must be between 1 and 40 in ", run_mode, " mode.",
         call. = FALSE)
  }

  if (nzchar(pbs_index)) {
    task_raw <- pbs_index
  } else if (nzchar(task_env)) {
    task_raw <- task_env
  } else {
    stop(run_mode, " mode needs PBS_ARRAY_INDEX or TASK_ID.", call. = FALSE)
  }
}

task_id <- parse_strict_int(task_raw, "Task ID")

if (task_id < 1 || task_id > 20) {
  stop("Task ID must be between 1 and 20, got: ", task_id, call. = FALSE)
}

cat("Mode:", run_mode, "\n")
cat("Task ID:", task_id, "\n")
cat("Runs per population size:", n_reps, "\n")
if (nzchar(pbs_jobid)) cat("PBS job:", pbs_jobid, "\n")

# ----------------------------------
# 1. Load the corrected model
# ----------------------------------

model_file <- "R/part1/Demographic_fixed.R"

if (!file.exists(model_file)) {
  stop("Cannot find ", model_file, ". Current directory is ", getwd(),
       ". Run from the project root.", call. = FALSE)
}

source(model_file)

# ----------------------------------
# 2. Model parameters
# ----------------------------------

growth_matrix <- matrix(c(
  0.1, 0,   0,    0,
  0.5, 0.4, 0,    0,
  0,   0.4, 0.7,  0,
  0,   0,   0.25, 0.4
), nrow = 4, byrow = TRUE)

reproduction_matrix <- matrix(c(
  0, 0, 0, 2.6,
  0, 0, 0, 0,
  0, 0, 0, 0,
  0, 0, 0, 0
), nrow = 4, byrow = TRUE)

clutch_distribution <- c(
  0.06, 0.08, 0.13,
  0.15, 0.16, 0.18,
  0.15, 0.06, 0.03
)

# ----------------------------------
# 3. Simulation settings
# ----------------------------------

initial_sizes <- c(3, 10, 30, 100)
simulation_length <- 120

# ----------------------------------
# 4. Output location and result checks
# ----------------------------------

output_dir <- switch(
  run_mode,
  local_test = "results/part1/local_test",
  smoke      = "results/part1/hpc_smoke",
  formal     = "results/part1"
)

output_file <- file.path(
  output_dir,
  sprintf("extinction_task_%02d.rda", task_id)
)

# Expected design: task, size, replicate and seed for every row
make_design <- function(task_id, n_reps) {
  design <- data.frame(
    task_id = rep(task_id, length(initial_sizes) * n_reps),
    initial_adults = rep(initial_sizes, each = n_reps),
    replicate = rep(seq_len(n_reps), times = length(initial_sizes))
  )
  size_index <- match(design$initial_adults, initial_sizes)
  design$seed <- design$task_id * 10000 + size_index * 1000 + design$replicate
  design
}

# Returns a character vector of problems (empty = result is valid)
check_batch <- function(x, task_id, n_reps) {

  required <- c("task_id", "initial_adults", "replicate",
                "seed", "extinct", "final_population")

  if (!is.data.frame(x)) return("batch_results is not a data frame")

  absent <- setdiff(required, names(x))
  if (length(absent) > 0) {
    return(paste("missing columns:", paste(absent, collapse = ", ")))
  }

  expected_n <- length(initial_sizes) * n_reps
  if (nrow(x) != expected_n) {
    return(paste0("expected ", expected_n, " rows, found ", nrow(x)))
  }

  if (!all(vapply(x[required], is.numeric, logical(1))) ||
      anyNA(x[required])) {
    return("non-numeric or missing values")
  }

  problems <- character(0)
  design <- make_design(task_id, n_reps)

  for (col in c("task_id", "initial_adults", "replicate", "seed")) {
    if (!all(x[[col]] == design[[col]])) {
      problems <- c(problems, paste("column", col, "does not match design"))
    }
  }

  if (anyDuplicated(x$seed)) problems <- c(problems, "duplicate seeds")

  if (!all(is.finite(x$seed)) ||
      !all(x$seed == floor(x$seed)) ||
      !all(x$seed > 0) ||
      !all(x$seed < .Machine$integer.max)) {
    problems <- c(problems, "invalid seeds")
  }

  if (!all(x$extinct %in% c(0, 1))) {
    problems <- c(problems, "extinct is not 0/1")
  }

  if (!all(is.finite(x$final_population)) ||
      !all(x$final_population >= 0) ||
      !all(x$final_population == floor(x$final_population))) {
    problems <- c(problems, "invalid final_population")
  } else if (!all(x$extinct == as.integer(x$final_population == 0))) {
    problems <- c(problems, "extinct inconsistent with final_population")
  }

  problems
}

# Load batch_results from an RDA into its own environment
load_batch <- function(file) {
  e <- new.env(parent = emptyenv())
  loaded <- tryCatch(load(file, envir = e), error = function(err) NULL)
  if (is.null(loaded) || !("batch_results" %in% loaded)) return(NULL)
  get("batch_results", envir = e)
}

# Never overwrite an existing result file.
# Compatible file -> report and stop cleanly (nothing changed).
# Incompatible or unreadable file -> error.
if (file.exists(output_file)) {
  existing <- load_batch(output_file)
  if (is.null(existing)) {
    stop("Existing file is unreadable or has no batch_results: ",
         output_file, ". NOT overwritten.", call. = FALSE)
  }
  problems <- check_batch(existing, task_id, n_reps)
  if (length(problems) > 0) {
    stop("Existing file is incompatible (",
         paste(problems, collapse = "; "), "): ",
         output_file, ". NOT overwritten.", call. = FALSE)
  }
  cat("\nResult already exists and is valid:", output_file, "\n")
  cat("Nothing was run and nothing was overwritten.\n")
  quit(save = "no", status = 0)
}

# ----------------------------------
# 5. Run one stochastic simulation
# ----------------------------------

run_one_simulation <- function(initial_adults, seed) {

  initial_state <- c(0, 0, 0, initial_adults)

  set.seed(seed)

  population <- stochastic_simulation(
    initial_state = initial_state,
    growth_matrix = growth_matrix,
    reproduction_matrix = reproduction_matrix,
    clutch_distribution = clutch_distribution,
    simulation_length = simulation_length
  )

  # Check the output
  stopifnot(
    length(population) == simulation_length + 1,
    population[1] == initial_adults,
    all(is.finite(population)),
    all(population >= 0),
    all(population == floor(population))
  )

  # Check that extinction is permanent
  if (any(population == 0)) {
    first_zero <- which(population == 0)[1]
    stopifnot(all(population[first_zero:length(population)] == 0))
  }

  # Extinction is recorded as 1, survival as 0
  extinct <- as.integer(tail(population, 1) == 0)

  return(c(
    extinct = extinct,
    final_population = tail(population, 1)
  ))
}

# ----------------------------------
# 6. Run the batch
# ----------------------------------

results_list <- list()
row_id <- 1

for (i in seq_along(initial_sizes)) {

  initial_adults <- initial_sizes[i]

  for (rep in seq_len(n_reps)) {

    # Unique seed for each task, population and repeat
    seed <- task_id * 10000 + i * 1000 + rep

    result <- run_one_simulation(
      initial_adults = initial_adults,
      seed = seed
    )

    results_list[[row_id]] <- data.frame(
      task_id = task_id,
      initial_adults = initial_adults,
      replicate = rep,
      seed = seed,
      extinct = as.integer(result["extinct"]),
      final_population = as.numeric(result["final_population"])
    )

    row_id <- row_id + 1
  }
}

# Combine results into one table
batch_results <- do.call(rbind, results_list)

stopifnot(nrow(batch_results) == length(initial_sizes) * n_reps)

problems <- check_batch(batch_results, task_id, n_reps)
if (length(problems) > 0) {
  stop("Result check failed: ", paste(problems, collapse = "; "),
       call. = FALSE)
}

# ----------------------------------
# 7. Save results safely
# ----------------------------------
# Write to a temporary file in the same folder, verify it,
# then rename it to the final name.

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

tmp_file <- file.path(
  output_dir,
  sprintf(".tmp_extinction_task_%02d_%s.rda", task_id, Sys.getpid())
)

tryCatch({

  save(batch_results, file = tmp_file)

  check_copy <- load_batch(tmp_file)

  if (is.null(check_copy) ||
      length(check_batch(check_copy, task_id, n_reps)) > 0 ||
      !isTRUE(all.equal(check_copy, batch_results))) {
    stop("Temporary file failed verification.")
  }

  # Last check immediately before placing the file
  if (file.exists(output_file)) {
    stop("Result file appeared during the run; NOT overwriting: ",
         output_file)
  }

  if (!file.rename(tmp_file, output_file)) {
    stop("Could not rename temporary file to ", output_file)
  }

}, error = function(e) {
  if (file.exists(tmp_file)) unlink(tmp_file)
  stop(conditionMessage(e), call. = FALSE)
})

# Verify the final file once more
final_copy <- load_batch(output_file)
if (is.null(final_copy) ||
    length(check_batch(final_copy, task_id, n_reps)) > 0) {
  stop("Final file failed verification: ", output_file, call. = FALSE)
}

# ----------------------------------
# 8. Print a summary
# ----------------------------------

cat("\nBatch completed!\n")
cat("Mode:", run_mode, "\n")
cat("Results saved to:", output_file, "\n")
cat("Total simulations:", nrow(batch_results), "\n")

if (run_mode != "formal") {
  cat("\nNOT FORMAL RESULTS (", run_mode, " mode)\n", sep = "")
}

cat("\nExtinction rate by starting population:\n")

print(
  aggregate(
    extinct ~ initial_adults,
    data = batch_results,
    FUN = mean
  )
)
