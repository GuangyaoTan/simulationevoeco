# Part 1 - Stochastic population model test
# Date: 2026-11-27

# Load the original model
source("R/part1/Demographic.R")

# Add the missing vector addition function
# Keep the lecturer's original file unchanged
sum_vect <- function(a, b) {
  return(a + b)
}

# Define the growth matrix
growth_matrix <- matrix(c(
  0.1, 0, 0, 0,
  0.5, 0.4, 0, 0,
  0, 0.4, 0.7, 0,
  0, 0, 0.25, 0.4
), nrow = 4, byrow = TRUE)

# Define the reproduction matrix
reproduction_matrix <- matrix(c(
  0, 0, 0, 2.6,
  0, 0, 0, 0,
  0, 0, 0, 0,
  0, 0, 0, 0
), nrow = 4, byrow = TRUE)

# Define clutch size probabilities
clutch_distribution <- c(
  0.06, 0.08, 0.13,
  0.15, 0.16, 0.18,
  0.15, 0.06, 0.03
)

# Initial population: 10 adults
initial_state <- c(0, 0, 0, 10)

# Run the stochastic simulation
set.seed(123)

stoch_results <- stochastic_simulation(
  initial_state = initial_state,
  growth_matrix = growth_matrix,
  reproduction_matrix = reproduction_matrix,
  clutch_distribution = clutch_distribution,
  simulation_length = 24
)

# Check the output
stopifnot(length(stoch_results) == 25)
stopifnot(stoch_results[1] == 10)
stopifnot(all(stoch_results >= 0))
stopifnot(all(stoch_results == floor(stoch_results)))

# Test reproducibility
set.seed(123)

stoch_results_repeat <- stochastic_simulation(
  initial_state = initial_state,
  growth_matrix = growth_matrix,
  reproduction_matrix = reproduction_matrix,
  clutch_distribution = clutch_distribution,
  simulation_length = 24
)

stopifnot(identical(stoch_results, stoch_results_repeat))

# Display results
print(stoch_results)
cat("Final population size:", tail(stoch_results, 1), "\n")
cat("All stochastic model tests passed!\n")