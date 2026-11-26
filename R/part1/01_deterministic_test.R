# Part 1 - Deterministic population model
# Date: 2026-11-26
# Test with an initial population of 10 adults

# Load the original functions
source("R/part1/Demographic.R")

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

# Combine the two matrices
projection_matrix <- growth_matrix + reproduction_matrix

# Start with 10 adults
initial_state <- c(0, 0, 0, 10)

# Run the deterministic simulation
det_results <- deterministic_simulation(
  initial_state = initial_state,
  projection_matrix = projection_matrix,
  simulation_length = 24
)

# Check the output
stopifnot(length(det_results) == 25)
stopifnot(det_results[1] == 10)

# Print the results
print(det_results)
cat("Final population size:", tail(det_results, 1), "\n")
cat("Test passed!\n")