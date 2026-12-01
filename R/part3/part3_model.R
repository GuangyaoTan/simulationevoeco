# =============================================================================
# R/part3/part3_model.R
#
# Part 3 microproject: nearly-neutral invasion of a neutral community
#
# Model (agreed, frozen design):
#   1. Burn-in: a neutral community of fixed size J (Part 2 rules).
#        - one random individual dies;
#        - a parent is chosen uniformly from the OTHER J - 1 individuals
#          (the dead individual cannot be replaced by its own offspring);
#        - with probability nu the offspring is a new species,
#          otherwise it inherits the parent's species identity.
#        - one generation = J / 2 neutral steps.
#   2. Introduction: one individual of a brand-new species (the invader)
#      replaces one randomly chosen resident (community size stays J).
#   3. Invasion phase (death-first, weighted reproduction, NO speciation):
#        - one random individual dies (uniform, fitness does not affect death);
#        - a parent is chosen from the OTHER J - 1 individuals with
#          probability proportional to fitness (invader 1 + s, residents 1);
#        - the offspring inherits the parent's species identity (nu = 0).
#      The run stops when the invader is lost (extinction), when it occupies
#      all J positions (fixation), or when max_generations is reached
#      (censored, i.e. unfinished).
#
# Everything uses base R only. This file only DEFINES functions: sourcing it
# runs no simulations, so it is safe to source from tests, pilot and HPC
# scripts. All functions are prefixed with "p3_" to avoid clashes with
# Part 1 and Part 2 code.
# =============================================================================


# -----------------------------------------------------------------------------
# Input checks
# -----------------------------------------------------------------------------

p3_check_J <- function(J) {
  if (length(J) != 1 || !is.numeric(J) || is.na(J) || J < 2 || J != round(J)) {
    stop("J must be a single whole number >= 2")
  }
  invisible(as.integer(J))
}

p3_check_s <- function(s) {
  if (length(s) != 1 || !is.numeric(s) || !is.finite(s) || s <= -1) {
    stop("s must be a single finite number greater than -1")
  }
  invisible(s)
}

p3_check_nu <- function(nu) {
  if (length(nu) != 1 || !is.numeric(nu) || is.na(nu) || nu < 0 || nu > 1) {
    stop("nu must be a single number between 0 and 1")
  }
  invisible(nu)
}

p3_check_nonneg <- function(x, name) {
  if (length(x) != 1 || !is.numeric(x) || is.na(x) || x < 0) {
    stop(name, " must be a single number >= 0")
  }
  invisible(x)
}


# -----------------------------------------------------------------------------
# Basic community utilities
# -----------------------------------------------------------------------------

# Maximum initial richness: every individual is a different species.
p3_init_max_richness <- function(J) {
  J <- p3_check_J(J)
  seq_len(J)
}

# Minimum initial richness: all individuals belong to one species.
p3_init_min_richness <- function(J) {
  J <- p3_check_J(J)
  rep(1L, J)
}

p3_species_richness <- function(community) {
  length(unique(community))
}


# -----------------------------------------------------------------------------
# Parent selection (shared by burn-in and invasion phase)
#
# dead    : index of the individual that has just died
# weights : non-negative reproductive weights for ALL J positions
#
# The dead individual is removed from the candidate set before sampling,
# so it can never be chosen, whatever its weight. Among the remaining J - 1
# individuals, the probability of being chosen is weight / sum(weights).
# -----------------------------------------------------------------------------

p3_choose_parent <- function(dead, weights) {
  J <- length(weights)
  if (J < 2) stop("at least two individuals are needed to choose a parent")
  if (length(dead) != 1 || is.na(dead) || dead < 1 || dead > J || dead != round(dead)) {
    stop("dead must be a single index between 1 and length(weights)")
  }
  if (any(!is.finite(weights)) || any(weights < 0)) {
    stop("weights must be finite and non-negative")
  }
  candidates <- seq_len(J)[-dead]
  w <- weights[-dead]
  if (sum(w) <= 0) stop("all candidate parents have zero weight")
  candidates[sample.int(length(candidates), size = 1L, prob = w)]
}


# -----------------------------------------------------------------------------
# Burn-in: neutral dynamics with speciation (Part 2 rules)
# -----------------------------------------------------------------------------

# One neutral step. next_id is the identity to give the next new species.
# Returns list(community, next_id).
p3_neutral_step <- function(community, nu, next_id) {
  J <- length(community)
  dead <- sample.int(J, 1L)
  parent <- p3_choose_parent(dead, rep(1, J))
  if (runif(1) < nu) {
    community[dead] <- next_id
    next_id <- next_id + 1L
  } else {
    community[dead] <- community[parent]
  }
  list(community = community, next_id = next_id)
}

# Run the neutral model for a given number of generations (J / 2 steps each).
# initial: "max" (every individual unique) or "min" (one species).
# Returns the final community as an integer vector.
p3_burn_in <- function(J, nu, generations, initial = "max") {
  J <- p3_check_J(J)
  p3_check_nu(nu)
  p3_check_nonneg(generations, "generations")
  if (initial == "max") {
    community <- p3_init_max_richness(J)
  } else if (initial == "min") {
    community <- p3_init_min_richness(J)
  } else {
    stop("initial must be \"max\" or \"min\"")
  }
  next_id <- as.integer(max(community)) + 1L
  n_steps <- round(generations * J / 2)
  for (k in seq_len(n_steps)) {
    step <- p3_neutral_step(community, nu, next_id)
    community <- step$community
    next_id <- step$next_id
  }
  as.integer(community)
}


# -----------------------------------------------------------------------------
# Invasion phase
# -----------------------------------------------------------------------------

# Introduce one invader of a brand-new species by replacing a random resident.
# Returns list(community, invader_id, position).
p3_introduce_invader <- function(community) {
  J <- length(community)
  invader_id <- as.integer(max(community)) + 1L
  position <- sample.int(J, 1L)
  community[position] <- invader_id
  list(community = as.integer(community), invader_id = invader_id,
       position = position)
}

# One death-first invasion step with weighted reproduction and NO speciation.
# is_invader: logical vector marking invader individuals.
# Returns list(community, is_invader).
p3_invasion_step <- function(community, is_invader, s) {
  J <- length(community)
  dead <- sample.int(J, 1L)
  weights <- 1 + s * is_invader          # invader 1 + s, residents 1
  parent <- p3_choose_parent(dead, weights)
  community[dead] <- community[parent]   # offspring inherits identity (nu = 0)
  is_invader[dead] <- is_invader[parent]
  list(community = community, is_invader = is_invader)
}

# Simulate one invasion from a given resident community until extinction,
# fixation, or the censoring limit (max_generations).
#
# Returns a list with:
#   status           "extinction", "fixation" or "censored"
#   event            TRUE if the run reached an absorbing state
#   censored         TRUE if the run was stopped unfinished
#   time_steps       observed number of invasion steps
#   time_generations observed time in generations (steps / (J / 2))
#   final_invader_n  invader abundance at the end
#   S0_resident      resident species richness just after introduction
#   community        final community vector
#   invader_id       species identity of the invader
p3_simulate_invasion <- function(resident_community, s, max_generations) {
  J <- p3_check_J(length(resident_community))
  p3_check_s(s)
  p3_check_nonneg(max_generations, "max_generations")

  intro <- p3_introduce_invader(resident_community)
  community <- intro$community
  is_invader <- community == intro$invader_id
  S0_resident <- p3_species_richness(community[!is_invader])

  max_steps <- ceiling(max_generations * J / 2)
  steps <- 0
  n_invader <- sum(is_invader)

  while (n_invader > 0 && n_invader < J && steps < max_steps) {
    step <- p3_invasion_step(community, is_invader, s)
    community <- step$community
    is_invader <- step$is_invader
    steps <- steps + 1
    n_invader <- sum(is_invader)
  }

  if (n_invader == 0) {
    status <- "extinction"
  } else if (n_invader == J) {
    status <- "fixation"
  } else {
    status <- "censored"
  }

  list(status = status,
       event = status != "censored",
       censored = status == "censored",
       time_steps = steps,
       time_generations = steps / (J / 2),
       final_invader_n = n_invader,
       S0_resident = S0_resident,
       community = community,
       invader_id = intro$invader_id)
}

# Run n_reps independent invasions from the SAME resident community.
# If seed is given, set.seed(seed) is called once before the replicates.
# Returns a data.frame with one row per replicate.
p3_run_replicates <- function(resident_community, s, n_reps, max_generations,
                              seed = NULL) {
  J <- p3_check_J(length(resident_community))
  p3_check_s(s)
  if (length(n_reps) != 1 || is.na(n_reps) || n_reps < 1 || n_reps != round(n_reps)) {
    stop("n_reps must be a whole number >= 1")
  }
  if (!is.null(seed)) set.seed(seed)

  status <- character(n_reps)
  censored <- logical(n_reps)
  time_steps <- numeric(n_reps)
  time_generations <- numeric(n_reps)
  final_invader_n <- integer(n_reps)
  S0_resident <- integer(n_reps)

  for (r in seq_len(n_reps)) {
    run <- p3_simulate_invasion(resident_community, s, max_generations)
    status[r] <- run$status
    censored[r] <- run$censored
    time_steps[r] <- run$time_steps
    time_generations[r] <- run$time_generations
    final_invader_n[r] <- as.integer(run$final_invader_n)
    S0_resident[r] <- as.integer(run$S0_resident)
  }

  data.frame(rep = seq_len(n_reps),
             seed = if (is.null(seed)) NA_integer_ else as.integer(seed),
             J = J,
             s = s,
             max_generations = max_generations,
             status = status,
             fixed = as.integer(status == "fixation"),
             censored = censored,
             time_steps = time_steps,
             time_generations = time_generations,
             final_invader_n = final_invader_n,
             S0_resident = S0_resident,
             stringsAsFactors = FALSE)
}


# -----------------------------------------------------------------------------
# Analytical results
# -----------------------------------------------------------------------------

# Exact fixation probability of ONE invader under the death-first process used
# here (death uniform; parent chosen in proportion to fitness from the OTHER
# J - 1 individuals). With i invaders and r = 1 + s:
#   T+(i) = (J - i)/J * i r / (i r + J - i - 1)
#   T-(i) = i/J * (J - i) / ((i - 1) r + J - i)
#   gamma_i = T-(i) / T+(i) = (i r + J - i - 1) / (r ((i - 1) r + J - i))
#   P_fix = 1 / (1 + sum_{k=1}^{J-1} prod_{i=1}^{k} gamma_i)
p3_exact_pfix <- function(J, s) {
  J <- p3_check_J(J)
  p3_check_s(s)
  if (s == 0) return(1 / J)
  r <- 1 + s
  i <- seq_len(J - 1)
  gamma <- (i * r + J - i - 1) / (r * ((i - 1) * r + J - i))
  1 / (1 + sum(exp(cumsum(log(gamma)))))
}

# Classic (birth-death) Moran fixation probability, for comparison only.
p3_moran_pfix <- function(J, s) {
  J <- p3_check_J(J)
  p3_check_s(s)
  if (s == 0) return(1 / J)
  r <- 1 + s
  (1 - 1 / r) / (1 - r^(-J))
}


# -----------------------------------------------------------------------------
# Simple statistics
# -----------------------------------------------------------------------------

# Wilson score interval for a binomial proportion x / n.
p3_wilson_ci <- function(x, n, conf = 0.95) {
  if (n <= 0) return(c(estimate = NA, lower = NA, upper = NA))
  z <- qnorm(1 - (1 - conf) / 2)
  p <- x / n
  denom <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / denom
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denom
  c(estimate = p, lower = centre - half, upper = centre + half)
}

# Summarise a replicate data.frame. Censored runs are counted separately and
# excluded from the fixation-probability denominator; their number is
# reported so it can never be hidden.
p3_summarise_runs <- function(runs) {
  n_total <- nrow(runs)
  n_fix <- sum(runs$status == "fixation")
  n_ext <- sum(runs$status == "extinction")
  n_cens <- sum(runs$status == "censored")
  n_resolved <- n_fix + n_ext
  ci <- p3_wilson_ci(n_fix, n_resolved)
  data.frame(n_total = n_total, n_fixation = n_fix, n_extinction = n_ext,
             n_censored = n_cens, p_fix = unname(ci["estimate"]),
             ci_lower = unname(ci["lower"]), ci_upper = unname(ci["upper"]))
}


# -----------------------------------------------------------------------------
# Small demonstration (J = 20, s = 0.1). Call p3_demo() explicitly.
# -----------------------------------------------------------------------------

p3_demo <- function(J = 20, s = 0.1, nu_burn = 0.1, burn_generations = 200,
                    n_reps = 2000, max_generations = 1000, seed = 20261201) {
  set.seed(seed)
  resident <- p3_burn_in(J, nu_burn, burn_generations, initial = "max")
  cat("Resident community after burn-in (J =", J, "):\n")
  print(resident)
  cat("Resident species richness:", p3_species_richness(resident), "\n\n")

  example <- p3_simulate_invasion(resident, s, max_generations)
  cat("One example invasion: status =", example$status,
      "| time =", round(example$time_generations, 2), "generations\n\n")

  timing <- system.time(
    runs <- p3_run_replicates(resident, s, n_reps, max_generations, seed = seed + 1)
  )
  summ <- p3_summarise_runs(runs)
  cat(n_reps, "replicate invasions, J =", J, ", s =", s, "\n")
  print(summ)
  cat("Exact death-first P_fix :", signif(p3_exact_pfix(J, s), 4), "\n")
  cat("Classic Moran P_fix     :", signif(p3_moran_pfix(J, s), 4), "\n")
  cat("Neutral expectation 1/J :", signif(1 / J, 4), "\n")
  cat("Elapsed time for replicates (s):", round(timing[["elapsed"]], 2), "\n")
  invisible(list(resident = resident, runs = runs, summary = summ))
}
