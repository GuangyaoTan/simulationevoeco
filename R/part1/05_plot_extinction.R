
# Part 1 - Figure 1B: Extinction probability
# Date: 2026-11-29
#
# Compare extinction probability for starting populations
# of 3, 10, 30 and 100 adults.
#
# Use "local_test" for today's small test.
# Change to "htc" after the cluster runs are finished.

# ----------------------------------
# 1. Choose the data source
# ----------------------------------

mode <- "local_test"

initial_sizes <- c(3, 10, 30, 100)

# ----------------------------------
# 2. Find the results files
# ----------------------------------

if (mode == "local_test") {
  
  result_files <- "results/part1/local_test/extinction_task_01.rda"
  
  output_dir <- "figures/part1"
  
  figure_name <- "Figure1B_LOCAL_TEST"
  
} else if (mode == "htc") {
  
  # 20 HTC tasks, each containing 160 simulations
  result_files <- sprintf(
    "results/part1/extinction_task_%02d.rda",
    1:20
  )
  
  output_dir <- "figures/part1"
  
  figure_name <- "Figure1B_extinction_probability"
  
} else {
  
  stop("Invalid mode: choose 'local_test' or 'htc'")
  
}

# Check that every required file exists
missing_files <- result_files[!file.exists(result_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing results files:\n",
    paste(missing_files, collapse = "\n")
  )
}

# ----------------------------------
# 3. Load the simulation results
# ----------------------------------

# Load each RDA into its own environment
# to avoid overwriting existing R objects.

read_batch <- function(file) {
  
  temp_env <- new.env(parent = emptyenv())
  
  loaded_names <- load(file, envir = temp_env)
  
  if (!("batch_results" %in% loaded_names)) {
    stop("batch_results not found in: ", file)
  }
  
  get("batch_results", envir = temp_env)
}

all_results <- do.call(
  rbind,
  lapply(result_files, read_batch)
)

rownames(all_results) <- NULL

# ----------------------------------
# 4. Check the data
# ----------------------------------

required_columns <- c(
  "task_id",
  "initial_adults",
  "replicate",
  "seed",
  "extinct",
  "final_population"
)

stopifnot(
  all(required_columns %in% names(all_results)),
  all(complete.cases(all_results[, required_columns])),
  all(all_results$extinct %in% c(0, 1)),
  all(all_results$final_population >= 0),
  all(all_results$final_population == floor(all_results$final_population)),
  all(all_results$extinct ==
        as.integer(all_results$final_population == 0)),
  identical(
    sort(unique(as.integer(all_results$initial_adults))),
    as.integer(initial_sizes)
  )
)

# Check that each simulation has a unique seed
stopifnot(
  !anyDuplicated(all_results$seed)
)

# Check that no replicate has been included twice
replicate_ids <- paste(
  all_results$task_id,
  all_results$initial_adults,
  all_results$replicate,
  sep = "_"
)

stopifnot(!anyDuplicated(replicate_ids))

# Extra checks for official HTC data
if (mode == "htc") {
  
  stopifnot(
    nrow(all_results) == 3200,
    identical(
      sort(unique(as.integer(all_results$task_id))),
      1:20
    )
  )
  
  counts <- table(
    all_results$task_id,
    all_results$initial_adults
  )
  
  stopifnot(
    identical(dim(counts), c(20L, 4L)),
    all(counts == 40)
  )
}

cat("Data checks passed!\n")
cat("Total simulations:", nrow(all_results), "\n")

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

print(summary_results)

# ----------------------------------
# 6. Create Figure 1B
# ----------------------------------

draw_figure <- function() {
  
  par(mar = c(5, 5, 3, 1))
  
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
    main = if (mode == "local_test") {
      "Figure 1B - LOCAL TEST ONLY"
    } else {
      "Extinction probability by starting population"
    }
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
  
  if (mode == "local_test") {
    mtext(
      "Only 2 simulations per starting population",
      side = 3,
      line = 0.2,
      cex = 0.8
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
# 8. Save the summary table
# ----------------------------------

if (mode == "local_test") {
  
  summary_file <- "results/part1/local_test/extinction_summary_LOCAL_TEST.csv"
  
} else {
  
  summary_file <- "results/part1/extinction_summary.csv"
  
}

write.csv(
  summary_results,
  file = summary_file,
  row.names = FALSE
)

# ----------------------------------
# 9. Print completion message
# ----------------------------------

cat("\nFigure 1B processing completed!\n")

cat("Mode:", mode, "\n")
cat("PNG:", png_file, "\n")
cat("PDF:", pdf_file, "\n")
cat("Summary:", summary_file, "\n")

if (mode == "local_test") {
  cat("\nLOCAL TEST ONLY - NOT FINAL RESULTS\n")
}
