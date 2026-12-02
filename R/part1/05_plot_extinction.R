
# Part 1 - Figure 1B: Extinction probability
# Date: 2026-12-02 (HPC-ready version)
#
# Compare extinction probability for starting populations
# of 3, 10, 30 and 100 adults.
#
# The analysis mode is chosen on the command line (no default):
#
#   Rscript R/part1/05_plot_extinction.R local_test
#   Rscript R/part1/05_plot_extinction.R smoke
#   Rscript R/part1/05_plot_extinction.R formal
#   Rscript R/part1/05_plot_extinction.R partial
#
#   local_test : results/part1/local_test/extinction_task_01.rda only
#   smoke      : every extinction_task_XX.rda in results/part1/hpc_smoke/
#   formal     : all 20 files results/part1/extinction_task_01..20.rda,
#                exactly 40 runs per size per task = 3,200 records
#   partial    : only the formal task files that actually exist; the
#                figure is labelled INCOMPLETE and missing tasks are reported
#
# Data from different modes are never combined.
# This script does not source or run 04_extinction_batch.R.

# ----------------------------------
# 1. Choose the data source
# ----------------------------------

allowed_modes <- c("local_test", "smoke", "formal", "partial")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1 || !(args[1] %in% allowed_modes)) {
  stop(
    "Choose exactly one analysis mode: ",
    paste(allowed_modes, collapse = " | "),
    "\nExample: Rscript R/part1/05_plot_extinction.R formal",
    call. = FALSE
  )
}

mode <- args[1]

initial_sizes <- c(3, 10, 30, 100)
n_tasks_total <- 20L
formal_reps <- 40L
task_file_regex <- "^extinction_task_[0-9]{2}\\.rda$"

output_dir <- "figures/part1"

missing_tasks <- integer(0)
expected_reps <- NULL   # NULL = infer from the first file (local_test, smoke)

# ----------------------------------
# 2. Find the results files
# ----------------------------------

if (mode == "local_test") {

  result_files <- "results/part1/local_test/extinction_task_01.rda"

  figure_name  <- "Figure1B_LOCAL_TEST"
  summary_dir  <- "results/part1/local_test"
  summary_stem <- "extinction_summary_LOCAL_TEST"
  data_status  <- "LOCAL_TEST_ONLY"

} else if (mode == "smoke") {

  result_files <- sort(list.files(
    "results/part1/hpc_smoke",
    pattern = task_file_regex,
    full.names = TRUE
  ))

  if (length(result_files) == 0) {
    stop("No smoke result files found in results/part1/hpc_smoke/",
         call. = FALSE)
  }

  figure_name  <- "Figure1B_HPC_SMOKE"
  summary_dir  <- "results/part1/hpc_smoke"
  summary_stem <- "extinction_summary_HPC_SMOKE"
  data_status  <- "SMOKE_TEST_ONLY"

} else {

  # formal and partial both look only at the formal task files
  all_formal_files <- sprintf(
    "results/part1/extinction_task_%02d.rda",
    seq_len(n_tasks_total)
  )

  present <- file.exists(all_formal_files)
  missing_tasks <- which(!present)
  expected_reps <- formal_reps

  if (mode == "formal") {

    if (length(missing_tasks) > 0) {
      stop(
        "formal mode needs all 20 task files. Missing task IDs: ",
        paste(missing_tasks, collapse = ", "),
        "\nUse 'partial' mode only for an explicitly incomplete analysis.",
        call. = FALSE
      )
    }

    figure_name  <- "Figure1B_extinction_probability"
    summary_dir  <- "results/part1"
    summary_stem <- "extinction_summary"
    data_status  <- "COMPLETE_HPC_EXPERIMENT"

  } else {

    if (length(missing_tasks) == n_tasks_total) {
      stop("partial mode: no formal task files found in results/part1/",
           call. = FALSE)
    }
    if (length(missing_tasks) == 0) {
      stop("All 20 task files exist: use 'formal' mode instead.",
           call. = FALSE)
    }

    figure_name  <- "Figure1B_PARTIAL_INCOMPLETE"
    summary_dir  <- "results/part1/partial"
    summary_stem <- "extinction_summary_PARTIAL"
    data_status  <- "PARTIAL_INCOMPLETE"
  }

  result_files <- all_formal_files[present]
}

cat("Analysis mode:", mode, "\n")
cat("Data status:", data_status, "\n")

# Check that every required file exists
# (formal / partial / smoke already checked above)
absent_files <- result_files[!file.exists(result_files)]

if (length(absent_files) > 0) {
  stop(
    "Missing results files:\n",
    paste(absent_files, collapse = "\n"),
    call. = FALSE
  )
}

# ----------------------------------
# 3. Load and check each results file
# ----------------------------------

required_columns <- c(
  "task_id",
  "initial_adults",
  "replicate",
  "seed",
  "extinct",
  "final_population"
)

# Load one RDA into its own environment, then validate it completely.
read_batch <- function(file, expected_reps) {

  fail <- function(msg) stop(file, ": ", msg, call. = FALSE)

  task_from_name <- as.integer(
    sub("^extinction_task_([0-9]{2})\\.rda$", "\\1", basename(file))
  )
  if (is.na(task_from_name)) fail("unexpected file name")

  temp_env <- new.env(parent = emptyenv())

  loaded_names <- tryCatch(
    load(file, envir = temp_env),
    error = function(e) fail(paste("cannot be read:", conditionMessage(e)))
  )

  if (!("batch_results" %in% loaded_names)) {
    fail("batch_results not found")
  }

  x <- get("batch_results", envir = temp_env)

  if (!is.data.frame(x) || !all(required_columns %in% names(x))) {
    fail("batch_results is not a data frame with the required columns")
  }

  x <- x[, required_columns]

  if (!all(vapply(x, is.numeric, logical(1))) || anyNA(x)) {
    fail("non-numeric or missing values")
  }

  if (nrow(x) == 0 || nrow(x) %% length(initial_sizes) != 0) {
    fail(paste("unexpected number of rows:", nrow(x)))
  }

  reps <- nrow(x) / length(initial_sizes)

  if (reps < 1 || reps > formal_reps) fail("unexpected replicates per size")

  if (!is.null(expected_reps) && reps != expected_reps) {
    fail(paste0("expected ", expected_reps,
                " replicates per size, found ", reps))
  }

  if (!all(x$task_id == task_from_name)) {
    fail("task_id inside the file does not match the file name")
  }

  if (!all(x$initial_adults %in% initial_sizes)) {
    fail("unexpected initial population size")
  }

  # Each size must have replicates 1..reps exactly once
  found_key <- paste(x$initial_adults, x$replicate)
  wanted_key <- paste(
    rep(initial_sizes, each = reps),
    rep(seq_len(reps), times = length(initial_sizes))
  )

  if (anyDuplicated(found_key) || !setequal(found_key, wanted_key)) {
    fail("replicate counts per starting size are wrong")
  }

  # Seeds must follow the batch script's rule
  wanted_seed <- x$task_id * 10000 +
    match(x$initial_adults, initial_sizes) * 1000 +
    x$replicate

  if (!all(x$seed == wanted_seed) || anyDuplicated(x$seed)) {
    fail("seeds are wrong or duplicated")
  }

  if (!all(x$extinct %in% c(0, 1))) fail("extinct is not 0/1")

  if (!all(is.finite(x$final_population)) ||
      !all(x$final_population >= 0) ||
      !all(x$final_population == floor(x$final_population))) {
    fail("invalid final_population")
  }

  if (!all(x$extinct == as.integer(x$final_population == 0))) {
    fail("extinct does not match final_population")
  }

  list(data = x, reps = reps)
}

batches <- list()

for (k in seq_along(result_files)) {

  res <- read_batch(result_files[k], expected_reps)

  # In local_test / smoke, all files must use the same replicate count
  if (is.null(expected_reps)) expected_reps <- res$reps

  batches[[k]] <- res$data
}

all_results <- do.call(rbind, batches)
rownames(all_results) <- NULL

# ----------------------------------
# 4. Check the combined data
# ----------------------------------

tasks_used <- sort(unique(as.integer(all_results$task_id)))

stopifnot(
  !anyDuplicated(all_results$seed),
  !anyDuplicated(paste(
    all_results$task_id,
    all_results$initial_adults,
    all_results$replicate,
    sep = "_"
  )),
  identical(
    sort(unique(as.integer(all_results$initial_adults))),
    as.integer(initial_sizes)
  ),
  length(tasks_used) == length(result_files),
  nrow(all_results) ==
    length(result_files) * length(initial_sizes) * expected_reps
)

# Extra checks for the complete HPC experiment
if (mode == "formal") {

  counts <- table(
    all_results$task_id,
    all_results$initial_adults
  )

  stopifnot(
    nrow(all_results) == 3200,
    identical(tasks_used, seq_len(n_tasks_total)),
    identical(dim(counts), c(20L, 4L)),
    all(counts == 40)
  )
}

cat("Data checks passed!\n")
cat("Files used:", length(result_files), "\n")
cat("Task IDs used:", paste(tasks_used, collapse = ", "), "\n")
cat("Replicates per size per task:", expected_reps, "\n")
cat("Total simulations:", nrow(all_results), "\n")

if (mode == "partial") {
  cat("\n*** PARTIAL DATA: ", length(tasks_used), " of ",
      n_tasks_total, " tasks completed ***\n", sep = "")
  cat("Missing task IDs:", paste(missing_tasks, collapse = ", "), "\n")
}

# ----------------------------------
# 5. Calculate extinction probability
# ----------------------------------

# For each starting population:
# extinction probability = extinct runs / total runs

summary_results <- data.frame(
  initial_adults = initial_sizes,
  n_runs = integer(length(initial_sizes)),
  n_extinct = integer(length(initial_sizes)),
  extinction_probability = numeric(length(initial_sizes)),
  ci_lower = numeric(length(initial_sizes)),
  ci_upper = numeric(length(initial_sizes))
)

for (i in seq_along(initial_sizes)) {

  size <- initial_sizes[i]

  subset_data <- all_results[
    all_results$initial_adults == size,
  ]

  n <- nrow(subset_data)
  extinct_count <- sum(subset_data$extinct)

  # Exact binomial 95% confidence interval
  ci <- binom.test(extinct_count, n)$conf.int

  summary_results$n_runs[i] <- n
  summary_results$n_extinct[i] <- extinct_count

  summary_results$extinction_probability[i] <-
    extinct_count / n

  summary_results$ci_lower[i] <- ci[1]
  summary_results$ci_upper[i] <- ci[2]
}

# Label every summary with the data it came from
summary_results$analysis_mode <- mode
summary_results$data_status <- data_status

print(summary_results)

# ----------------------------------
# 6. Create Figure 1B
# ----------------------------------

n_by_size <- summary_results$n_runs

plot_title <- switch(
  mode,
  local_test = "Figure 1B - LOCAL TEST ONLY",
  smoke      = "Figure 1B - HPC SMOKE TEST ONLY",
  partial    = "Figure 1B - PARTIAL DATA (INCOMPLETE)",
  formal     = "Extinction probability by starting population"
)

subtitle_lines <- switch(
  mode,
  local_test = paste("Only", expected_reps,
                     "simulations per starting population"),
  smoke      = paste0(expected_reps, " simulations per size per task; ",
                      length(tasks_used), " task(s); not a result"),
  partial    = c(
    paste0("INCOMPLETE: ", length(tasks_used), " of ",
           n_tasks_total, " HPC tasks completed"),
    paste0("Actual runs per size: ", paste(n_by_size, collapse = " / "))
  ),
  formal     = character(0)
)

draw_figure <- function() {

  par(mar = c(5, 5, if (mode == "partial") 4.5 else 3, 1))

  plot(
    summary_results$initial_adults,
    summary_results$extinction_probability,
    type = "b",
    log = "x",
    pch = 19,
    lwd = 2,
    cex = 1.3,
    col = "black",
    ylim = c(0, 1),
    xaxt = "n",
    xlab = "Initial number of adults (log scale)",
    ylab = "Probability of extinction",
    main = plot_title
  )

  axis(
    side = 1,
    at = initial_sizes,
    labels = initial_sizes
  )

  # Add 95% confidence intervals
  arrows(
    x0 = summary_results$initial_adults,
    y0 = summary_results$ci_lower,
    x1 = summary_results$initial_adults,
    y1 = summary_results$ci_upper,
    angle = 90,
    code = 3,
    length = 0.04
  )

  grid(nx = NA, ny = NULL, col = "grey85")

  # Subtitle lines (top line closest to the plot)
  for (j in seq_along(subtitle_lines)) {
    mtext(
      subtitle_lines[j],
      side = 3,
      line = 0.2 + (length(subtitle_lines) - j) * 1.2,
      cex = 0.8
    )
  }

  # Faint watermark on incomplete / test figures
  if (mode %in% c("partial", "smoke")) {
    text(
      x = 10^mean(par("usr")[1:2]),
      y = 0.5,
      labels = if (mode == "partial") "INCOMPLETE" else "SMOKE TEST",
      cex = 3,
      col = rgb(0, 0, 0, 0.12),
      srt = 30
    )
  }
}

# ----------------------------------
# 7. Save the figure
# ----------------------------------

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

png_file <- file.path(
  output_dir,
  paste0(figure_name, ".png")
)

pdf_file <- file.path(
  output_dir,
  paste0(figure_name, ".pdf")
)

png(
  filename = png_file,
  width = 7,
  height = 5,
  units = "in",
  res = 300
)

draw_figure()
dev.off()

pdf(
  file = pdf_file,
  width = 7,
  height = 5
)

draw_figure()
dev.off()

# ----------------------------------
# 8. Save the summary table (CSV) and a compact summary (RDA)
# ----------------------------------

dir.create(
  summary_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

summary_file <- file.path(summary_dir, paste0(summary_stem, ".csv"))
summary_rda  <- file.path(summary_dir, paste0(summary_stem, ".rda"))

write.csv(
  summary_results,
  file = summary_file,
  row.names = FALSE
)

figure1b_summary <- list(
  analysis_mode = mode,
  data_status = data_status,
  summary = summary_results,
  tasks_used = tasks_used,
  tasks_missing = missing_tasks,
  replicates_per_size_per_task = expected_reps,
  n_total = nrow(all_results),
  n_by_size = stats::setNames(n_by_size, initial_sizes),
  files_used = result_files,
  created = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
)

save(figure1b_summary, file = summary_rda)

# ----------------------------------
# 9. Print completion message
# ----------------------------------

cat("\nFigure 1B processing completed!\n")

cat("Mode:", mode, "\n")
cat("Data status:", data_status, "\n")
cat("PNG:", png_file, "\n")
cat("PDF:", pdf_file, "\n")
cat("Summary CSV:", summary_file, "\n")
cat("Summary RDA:", summary_rda, "\n")

if (mode == "local_test") {
  cat("\nLOCAL TEST ONLY - NOT FINAL RESULTS\n")
}

if (mode == "smoke") {
  cat("\nHPC SMOKE TEST ONLY - NOT FINAL RESULTS\n")
}

if (mode == "partial") {
  cat("\nPARTIAL DATA - NOT A COMPLETE HPC EXPERIMENT\n")
  cat("Tasks completed:", length(tasks_used), "of", n_tasks_total, "\n")
  cat("Missing task IDs:", paste(missing_tasks, collapse = ", "), "\n")
  cat("Actual runs per starting size:",
      paste(initial_sizes, n_by_size, sep = "=", collapse = ", "), "\n")
  cat("Report these sample sizes; do not describe this as the full",
      "20-job / 3,200-simulation experiment.\n")
}

if (mode == "formal") {
  cat("\nCOMPLETE HPC EXPERIMENT: 20 tasks, 3,200 simulations\n")
}
