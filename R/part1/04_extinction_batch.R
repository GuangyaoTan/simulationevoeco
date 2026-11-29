
# Part 1 - Figure 1B: Extinction simulations
# Date: 2026-11-29
#
# Each HTC task runs 40 simulations for each starting
# population size: 3, 10, 30 and 100 adults.
#
# Total: 20 tasks x 40 runs = 800 runs per population size.

# ----------------------------------
# 1. Load the corrected model
# ----------------------------------

source("R/part1/Demographic_fixed.R")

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

# Default: 40 runs per population size.
# We can use N_REPS=2 for a quick local test.

n_reps <- as.integer(
  Sys.getenv("N_REPS", unset = "40")
)

# Read the HTC array task number.
# Use TASK_ID locally if PBS_ARRAY_INDEX is unavailable.

task_id <- as.integer(
  Sys.getenv(
    "PBS_ARRAY_INDEX",
    unset = Sys.getenv("TASK_ID", unset = "1")
  )
)

stopifnot(
  !is.na(task_id),
  task_id >= 1,
  task_id <= 20,
  !is.na(n_reps),
  n_reps >= 1
)

cat("Task ID:", task_id, "\n")
cat("Runs per population size:", n_reps, "\n")

# ----------------------------------
# 4. Run one stochastic simulation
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
# 5. Run the batch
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

# ----------------------------------
# 6. Save results
# ----------------------------------

output_dir <- "results/part1"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_file <- file.path(
  output_dir,
  sprintf("extinction_task_%02d.rda", task_id)
)

save(batch_results, file = output_file)

# ----------------------------------
# 7. Print a summary
# ----------------------------------

cat("\nBatch completed!\n")
cat("Results saved to:", output_file, "\n")
cat("Total simulations:", nrow(batch_results), "\n")

cat("\nExtinction rate by starting population:\n")

print(
  aggregate(
    extinct ~ initial_adults,
    data = batch_results,
    FUN = mean
  )
)
