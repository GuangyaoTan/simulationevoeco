
# Part 2 - Dynamic equilibrium and species abundance
# Date: 2026-12-01

source("R/part2/01_neutral_model.R")

# Model parameters
J <- 100
nu <- 0.1

burn_in <- 200
collection_generations <- 100
sample_every <- 5

# Collect species abundance distributions
# after a burn-in period.

collect_equilibrium <- function(
    initial_community,
    nu,
    burn_in,
    collection_generations,
    sample_every
) {
  
  community <- initial_community
  next_species_id <- max(community) + 1
  
  n_samples <- collection_generations %/% sample_every
  
  if (n_samples < 1) {
    stop("Sampling period is too short")
  }
  
  n_octaves <- length(species_octaves(community))
  
  octave_samples <- matrix(
    NA_real_,
    nrow = n_samples,
    ncol = n_octaves
  )
  
  richness_samples <- numeric(n_samples)
  
  sample_index <- 0
  
  total_generations <- burn_in + collection_generations
  
  for (t in seq_len(total_generations)) {
    
    result <- neutral_generation(
      community = community,
      next_species_id = next_species_id,
      nu = nu
    )
    
    community <- result$community
    next_species_id <- result$next_species_id
    
    # Collect samples after burn-in
    if (
      t > burn_in &&
      (t - burn_in) %% sample_every == 0
    ) {
      
      sample_index <- sample_index + 1
      
      octave_samples[sample_index, ] <-
        species_octaves(community)
      
      richness_samples[sample_index] <-
        species_richness(community)
    }
  }
  
  return(list(
    mean_octaves = colMeans(octave_samples),
    mean_richness = mean(richness_samples),
    octave_samples = octave_samples,
    richness_samples = richness_samples
  ))
}

# --------------------------------
# Maximum initial richness
# --------------------------------

set.seed(3001)

max_equilibrium <- collect_equilibrium(
  initial_community = seq_len(J),
  nu = nu,
  burn_in = burn_in,
  collection_generations = collection_generations,
  sample_every = sample_every
)

# --------------------------------
# Minimum initial richness
# --------------------------------

set.seed(3002)

min_equilibrium <- collect_equilibrium(
  initial_community = rep(1, J),
  nu = nu,
  burn_in = burn_in,
  collection_generations = collection_generations,
  sample_every = sample_every
)

# --------------------------------
# Check results
# --------------------------------

stopifnot(
  nrow(max_equilibrium$octave_samples) == 20,
  nrow(min_equilibrium$octave_samples) == 20,
  all(max_equilibrium$mean_octaves >= 0),
  all(min_equilibrium$mean_octaves >= 0),
  abs(sum(max_equilibrium$mean_octaves) -
        max_equilibrium$mean_richness) < 1e-8,
  abs(sum(min_equilibrium$mean_octaves) -
        min_equilibrium$mean_richness) < 1e-8
)

cat("All equilibrium tests passed!\n")

cat(
  "Mean richness (maximum start):",
  max_equilibrium$mean_richness, "\n"
)

cat(
  "Mean richness (minimum start):",
  min_equilibrium$mean_richness, "\n"
)

# Display the average octave distribution
octave_summary <- data.frame(
  octave = seq_along(max_equilibrium$mean_octaves),
  maximum_start = max_equilibrium$mean_octaves,
  minimum_start = min_equilibrium$mean_octaves
)

print(octave_summary)
