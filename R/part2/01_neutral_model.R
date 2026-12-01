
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


# Convert species abundances into octaves
#
# Octave 1: species with 1 individual
# Octave 2: species with 2-3 individuals
# Octave 3: species with 4-7 individuals
# Octave 4: species with 8-15 individuals
# And so on.

species_octaves <- function(community) {
  
  if (length(community) == 0) {
    stop("Community cannot be empty")
  }
  
  # Count individuals belonging to each species
  abundances <- as.numeric(table(community))
  
  # Assign each species to an octave
  octave_index <- floor(log2(abundances)) + 1L
  
  # Keep a consistent number of octave categories
  n_octaves <- floor(log2(length(community))) + 1L
  
  # Count species in each octave
  octaves <- tabulate(
    octave_index,
    nbins = n_octaves
  )
  
  return(octaves)
}

