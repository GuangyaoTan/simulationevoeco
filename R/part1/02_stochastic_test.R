# Part 1 - Stochastic population model test (corrected implementation)
# Date: 2026-11-27
# Run from the project root: source("R/part1/02_stochastic_test.R")

# Load the fixed version. Keep the lecturer's Demographic.R unchanged.
source("R/part1/Demographic_fixed.R")

# Stage-transition probabilities, given by the lecturer
growth_matrix <- matrix(c(
  0.1, 0, 0, 0,
  0.5, 0.4, 0, 0,
  0, 0.4, 0.7, 0,
  0, 0, 0.25, 0.4
), nrow = 4, byrow = TRUE)

# Recruitment matrix, given by the lecturer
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

initial_state <- c(0, 0, 0, 10)
simulation_length <- 24

# Quick checks of the supplied parameters and the helper function
stopifnot(isTRUE(all.equal(sum(clutch_distribution), 1)))
stopifnot(identical(sum_vect(c(1, 2), c(3, 4)), c(4, 6)))
stopifnot(all(colSums(growth_matrix) <= 1))

# Run a stochastic simulation and check the output
set.seed(123)
stoch_results <- stochastic_simulation(
  initial_state = initial_state,
  growth_matrix = growth_matrix,
  reproduction_matrix = reproduction_matrix,
  clutch_distribution = clutch_distribution,
  simulation_length = simulation_length
)

stopifnot(length(stoch_results) == simulation_length + 1)
stopifnot(stoch_results[1] == 10)
stopifnot(all(is.finite(stoch_results)))
stopifnot(all(stoch_results >= 0))
stopifnot(all(stoch_results == floor(stoch_results)))

# With the same seed, the simulation should give exactly the same output
set.seed(123)
stoch_results_repeat <- stochastic_simulation(
  initial_state = initial_state,
  growth_matrix = growth_matrix,
  reproduction_matrix = reproduction_matrix,
  clutch_distribution = clutch_distribution,
  simulation_length = simulation_length
)
stopifnot(identical(stoch_results, stoch_results_repeat))

# Extinction must leave the population at zero
set.seed(123)
empty_results <- stochastic_simulation(
  initial_state = c(0, 0, 0, 0),
  growth_matrix = growth_matrix,
  reproduction_matrix = reproduction_matrix,
  clutch_distribution = clutch_distribution,
  simulation_length = simulation_length
)
stopifnot(length(empty_results) == 25, all(empty_results == 0))

print(stoch_results)
cat("Final population size:", tail(stoch_results, 1), "\n")
cat("All stochastic model tests passed!\n")
