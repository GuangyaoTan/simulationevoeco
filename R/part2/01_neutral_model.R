
# Part 2 - Neutral community model
# Date: 2026-11-30

# One neutral step
neutral_step <- function(community, next_species_id, nu) {
  
  J <- length(community)
  
  if (J < 2) {
    stop("Community must contain at least 2 individuals")
  }
  
  if (length(nu) != 1 || !is.finite(nu) ||
      nu < 0 || nu > 1) {
    stop("Speciation rate must be between 0 and 1")
  }
  
  # Choose one individual to die
  dead <- sample.int(J, 1)
  
  # Choose a different individual as the parent
  parent <- sample.int(J - 1, 1)
  
  if (parent >= dead) {
    parent <- parent + 1
  }
  
  # Decide whether a new species appears
  if (runif(1) < nu) {
    
    community[dead] <- next_species_id
    next_species_id <- next_species_id + 1
    
  } else {
    
    community[dead] <- community[parent]
    
  }
  
  return(list(
    community = community,
    next_species_id = next_species_id
  ))
}

# Count the number of species
species_richness <- function(community) {
  length(unique(community))
}

# Run one generation
neutral_generation <- function(community, next_species_id, nu) {
  
  J <- length(community)
  
  # The coursework defines one generation as J/2 steps.
  # Round up for odd community sizes.
  n_steps <- ceiling(J / 2)
  
  for (i in seq_len(n_steps)) {
    
    result <- neutral_step(
      community = community,
      next_species_id = next_species_id,
      nu = nu
    )
    
    community <- result$community
    next_species_id <- result$next_species_id
  }
  
  return(list(
    community = community,
    next_species_id = next_species_id
  ))
}

