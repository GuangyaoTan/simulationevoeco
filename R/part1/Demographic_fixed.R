# CMEE 2024 HPC exercises R code provided 
# Stochastic and deterministic demographic model
# Adjustments made for reproducible coursework simulations.
# The original lecturer-supplied Demographic.R is kept unchanged.

# Add stage-specific counts element by element.
sum_vect <- function(a, b) {
  return(a + b)
}

deterministic_step <- function(state,projection_matrix){
  new_state = projection_matrix %*% state
  return(new_state)
}

deterministic_simulation <- function(initial_state,projection_matrix,simulation_length){
  population_size <- numeric(simulation_length + 1) # list as long as sim length + 1 
  population_size[1] <- sum(initial_state) # first value = sum initial state
  for (i in seq_len(simulation_length)) { 
    initial_state <- deterministic_step(initial_state, projection_matrix) # step through
    population_size[i + 1] <- sum(initial_state) # add to index
  }
  return(population_size)
}

multinomial <- function(pool, probs) {
  # Each individual survives/transitions to a stage, or dies.
  if (any(!is.finite(probs)) || any(probs < 0)) {
    stop("Transition probabilities must be finite and non-negative.")
  }
  total_prob <- sum(probs)
  if (total_prob > 1 + 1e-9) {
    stop("Sum of transition probabilities is greater than 1.")
  }
  death_prob <- max(0, 1 - total_prob)  # tolerate tiny rounding differences
  probd <- c(probs, death_prob)
  # Generate only one multinomial draw, not 11 unused draws.
  x <- as.vector(rmultinom(n = 1, size = pool, prob = probd))
  return(x[seq_along(probs)])  # omit the death category
}

survival_maturation <- function(state,growth_matrix){
  new_state <- rep(0, length(state)) # 1. new population state
  for (i in 1:length(state)){
    current_individuals <- state[i] # 2.1 individuals in life stage i
    transition_probs <- growth_matrix[,i] # 2.2 initialise probabilities from matrix
    individuals_count <- multinomial(current_individuals, transition_probs) # 2.2 individuals that remain in stage i
    new_state <- sum_vect(new_state, individuals_count)
  }
  return(new_state) # 3. return new_state
}

random_draw <- function(probability_distribution) {
  draw <- sample(1:length(probability_distribution), size = 1, prob = probability_distribution, replace = TRUE)
  return(draw)
}

stochastic_recruitment <- function(reproduction_matrix,clutch_distribution){
  recruitment_rate <- reproduction_matrix[1, ncol(reproduction_matrix)] # get recruitment rate
  expected_clutch_size <- sum(clutch_distribution * (1:length(clutch_distribution))) # get mean clutch size
  recruitment_probability <- recruitment_rate / expected_clutch_size # recruitment probability
  if (recruitment_probability > 1) { # check probability
    stop("Inconsistency in model parameters: Recruitment probability cannot exceed 1.") 
  }
  return(recruitment_probability)
}

offspring_calc <- function(state, clutch_distribution, recruitment_probability) {
  offspring = 0 
  x = state[length(state)] # number of adults
  number_clutch = rbinom(1, x, recruitment_probability) # number of recruiting adults
  
  if (number_clutch > 0) { # check for population collapse
    for (i in 1:number_clutch) {
      clutch = random_draw(clutch_distribution) # get clutch size
      offspring = offspring + clutch # sum number of offspring
    }
  }
  
  return(offspring) # total number of offspring
}

stochastic_step <- function(state,growth_matrix,reproduction_matrix,clutch_distribution,recruitment_probability){
  new_state = survival_maturation(state, growth_matrix) # survival and maturation
  total_offspring = offspring_calc(state, clutch_distribution, recruitment_probability) # number of offspring produced
  new_state[1] = new_state[1] + total_offspring # add to new state
  return(new_state)
}

stochastic_simulation <- function(initial_state,growth_matrix,reproduction_matrix,clutch_distribution,simulation_length){
  population_size <- numeric(simulation_length + 1) # population of length sim + 1
  population_size[1] = sum(initial_state) # first value sum of initial state
  recruitment_probability = stochastic_recruitment(reproduction_matrix, clutch_distribution) # recruitment probability
  
  for(i in seq_len(simulation_length)){
    new_state = stochastic_step(initial_state, growth_matrix, reproduction_matrix, clutch_distribution, recruitment_probability) # one step of stochastic model
    population_size[i + 1] = sum(new_state) # update population time series
    if (sum(new_state) == 0){break} # stop if the population is zero
    initial_state = new_state # update for next iter
  }
  
  # population_size was initialised with zeros; after extinction,
  # any remaining time steps are already recorded as zero.
  
  return(population_size)
}

