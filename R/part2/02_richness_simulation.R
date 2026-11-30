
# Part 2 - Species richness over time
# Date: 2026-11-30

# Load the neutral model functions
source("R/part2/01_neutral_model.R")

# Model parameters
J <- 100
n_generations <- 200
nu <- 0.1

# Run the model for several generations
run_richness <- function(initial_community, n_generations, nu) {
  
  community <- initial_community
  next_species_id <- max(community) + 1
  
  richness <- integer(n_generations + 1)
  richness[1] <- species_richness(community)
  
  for (t in seq_len(n_generations)) {
    
    result <- neutral_generation(
      community = community,
      next_species_id = next_species_id,
      nu = nu
    )
    
    community <- result$community
    next_species_id <- result$next_species_id
    
    richness[t + 1] <- species_richness(community)
  }
  
  return(list(
    richness = richness,
    community = community
  ))
}

# Start with 100 different species
set.seed(123)

max_result <- run_richness(
  initial_community = seq_len(J),
  n_generations = n_generations,
  nu = nu
)

# Start with only one species
set.seed(456)

min_result <- run_richness(
  initial_community = rep(1, J),
  n_generations = n_generations,
  nu = nu
)

# Check the results
stopifnot(
  length(max_result$richness) == n_generations + 1,
  length(min_result$richness) == n_generations + 1,
  max_result$richness[1] == J,
  min_result$richness[1] == 1,
  length(max_result$community) == J,
  length(min_result$community) == J,
  all(max_result$richness >= 1 & max_result$richness <= J),
  all(min_result$richness >= 1 & min_result$richness <= J)
)

cat("All richness tests passed!\n")

cat("Maximum initial richness: ",
    max_result$richness[1], "\n")

cat("Minimum initial richness: ",
    min_result$richness[1], "\n")

cat("Final richness (maximum start): ",
    tail(max_result$richness, 1), "\n")

cat("Final richness (minimum start): ",
    tail(min_result$richness, 1), "\n")

# Plot the species richness time series
plot(
  0:n_generations,
  max_result$richness,
  type = "l",
  col = "blue",
  lwd = 2,
  ylim = c(1, J),
  xlab = "Generation",
  ylab = "Species richness",
  main = "Neutral community model"
)

lines(
  0:n_generations,
  min_result$richness,
  col = "red",
  lwd = 2
)

legend(
  "topright",
  legend = c("Maximum initial richness",
             "Minimum initial richness"),
  col = c("blue", "red"),
  lty = 1,
  lwd = 2,
  bty = "n"
)
