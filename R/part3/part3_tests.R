# =============================================================================
# R/part3/part3_tests.R
#
# Unit tests and a small demonstration for R/part3/part3_model.R
#
# Run from the PROJECT ROOT (the folder that contains "R/"):
#   source("R/part3/part3_tests.R")
# or in a terminal:
#   Rscript R/part3/part3_tests.R
#
# Stochastic tests use fixed seeds and a tolerance of 4 standard errors, so a
# correct model fails a given statistical test with probability < 1e-4.
# The script stops with an error if any test fails.
# =============================================================================

if (!file.exists("R/part3/part3_model.R")) {
  stop("Cannot find R/part3/part3_model.R. Set the working directory to the ",
       "project root first. Current working directory: ", getwd())
}
source("R/part3/part3_model.R")

cat("R version:", R.version.string, "\n\n")


# -----------------------------------------------------------------------------
# Small test framework (base R only)
# -----------------------------------------------------------------------------

p3_test_state <- new.env()
p3_test_state$passed <- character(0)
p3_test_state$failed <- character(0)

run_test <- function(name, test_fun) {
  result <- tryCatch({
    test_fun()
    TRUE
  }, error = function(e) {
    cat("  FAIL:", name, "\n        ", conditionMessage(e), "\n")
    FALSE
  })
  if (result) {
    cat("  PASS:", name, "\n")
    p3_test_state$passed <- c(p3_test_state$passed, name)
  } else {
    p3_test_state$failed <- c(p3_test_state$failed, name)
  }
}

# TRUE if the observed proportion x / n is within z standard errors of p.
within_se <- function(x, n, p, z = 4) {
  abs(x / n - p) <= z * sqrt(p * (1 - p) / n)
}

expect_error <- function(expr_fun) {
  failed <- tryCatch({ expr_fun(); FALSE }, error = function(e) TRUE)
  if (!failed) stop("expected an error but none occurred")
}


# -----------------------------------------------------------------------------
# 0. Demonstration: J = 20, s = 0.1
# -----------------------------------------------------------------------------

cat("==== Demonstration: J = 20, s = 0.1 ====\n")
demo <- p3_demo(J = 20, s = 0.1, n_reps = 2000)
cat("\n")

total_time <- system.time({

cat("==== Unit tests ====\n")

# -----------------------------------------------------------------------------
# 1. Constant community size
# -----------------------------------------------------------------------------

run_test("1a burn-in keeps community size J", function() {
  set.seed(101)
  for (J in c(2, 5, 20, 37)) {
    for (nu in c(0, 0.1, 1)) {
      comm <- p3_burn_in(J, nu, generations = 10)
      stopifnot(length(comm) == J, !anyNA(comm), all(comm >= 1))
    }
  }
})

run_test("1b invasion steps keep community size J", function() {
  set.seed(102)
  J <- 15
  intro <- p3_introduce_invader(p3_init_max_richness(J))
  stopifnot(length(intro$community) == J)
  comm <- intro$community
  is_inv <- comm == intro$invader_id
  for (k in 1:2000) {
    step <- p3_invasion_step(comm, is_inv, s = 0.2)
    comm <- step$community
    is_inv <- step$is_invader
    stopifnot(length(comm) == J, length(is_inv) == J, !anyNA(comm))
  }
})

run_test("1c introduction replaces exactly one resident", function() {
  set.seed(103)
  resident <- p3_init_max_richness(30)
  intro <- p3_introduce_invader(resident)
  stopifnot(length(intro$community) == 30,
            sum(intro$community == intro$invader_id) == 1,
            !(intro$invader_id %in% resident),
            sum(intro$community != resident) == 1)
})

# -----------------------------------------------------------------------------
# 2. Correct parent selection probabilities
# -----------------------------------------------------------------------------

run_test("2a weighted parent choice follows weights", function() {
  set.seed(201)
  n <- 20000
  w <- c(1, 1, 2, 1)                 # individual 1 is dead
  draws <- replicate(n, p3_choose_parent(dead = 1, weights = w))
  expected <- c("2" = 0.25, "3" = 0.50, "4" = 0.25)
  for (k in names(expected)) {
    stopifnot(within_se(sum(draws == as.integer(k)), n, expected[[k]]))
  }
})

run_test("2b equal weights give a uniform parent", function() {
  set.seed(202)
  n <- 20000
  draws <- replicate(n, p3_choose_parent(dead = 3, weights = rep(1, 5)))
  for (k in c(1, 2, 4, 5)) stopifnot(within_se(sum(draws == k), n, 0.25))
})

run_test("2c invasion step uses fitness 1 + s for the invader", function() {
  # J = 3 with one invader (position 1). If a resident dies, the parent is
  # the invader with probability (1 + s) / (1 + s + 1).
  set.seed(203)
  s <- 0.5
  n <- 20000
  comm <- c(99L, 1L, 2L)
  is_inv <- c(TRUE, FALSE, FALSE)
  w <- 1 + s * is_inv
  draws <- replicate(n, p3_choose_parent(dead = 2, weights = w))
  stopifnot(within_se(sum(draws == 1), n, (1 + s) / (2 + s)))
})

run_test("2d invalid inputs are rejected", function() {
  expect_error(function() p3_choose_parent(1, c(1)))
  expect_error(function() p3_choose_parent(5, c(1, 1, 1)))
  expect_error(function() p3_choose_parent(1, c(1, -1, 1)))
  expect_error(function() p3_choose_parent(1, c(1, 0, 0)))
  expect_error(function() p3_check_J(1))
  expect_error(function() p3_check_s(-1))
  expect_error(function() p3_check_nu(1.5))
})

# -----------------------------------------------------------------------------
# 3. Exclusion of the dead individual as a parent
# -----------------------------------------------------------------------------

run_test("3a dead individual is never chosen, even with a large weight", function() {
  set.seed(301)
  stopifnot(all(replicate(500, p3_choose_parent(1, c(1000, 1))) == 2),
            all(replicate(500, p3_choose_parent(2, c(1, 1000))) == 1))
  for (k in 1:3000) {
    J <- sample(2:30, 1)
    dead <- sample.int(J, 1)
    w <- runif(J, 0.1, 5)
    stopifnot(p3_choose_parent(dead, w) != dead)
  }
})

# -----------------------------------------------------------------------------
# 4. No speciation during invasion
# -----------------------------------------------------------------------------

run_test("4a invasion creates no new species and richness never rises", function() {
  set.seed(401)
  J <- 25
  intro <- p3_introduce_invader(p3_init_max_richness(J))
  allowed <- unique(intro$community)
  comm <- intro$community
  is_inv <- comm == intro$invader_id
  richness <- p3_species_richness(comm)
  for (k in 1:5000) {
    step <- p3_invasion_step(comm, is_inv, s = 0.1)
    comm <- step$community
    is_inv <- step$is_invader
    new_richness <- p3_species_richness(comm)
    stopifnot(all(comm %in% allowed),
              new_richness <= richness,
              identical(is_inv, comm == intro$invader_id))
    richness <- new_richness
  }
})

run_test("4b burn-in speciation: nu = 0 adds nothing, nu = 1 always speciates", function() {
  set.seed(402)
  comm0 <- p3_burn_in(20, nu = 0, generations = 20, initial = "min")
  stopifnot(all(comm0 == 1L))
  comm1 <- p3_burn_in(20, nu = 1, generations = 20, initial = "min")
  stopifnot(p3_species_richness(comm1) == 20)
})

# -----------------------------------------------------------------------------
# 5. Correct extinction, fixation and censoring states
# -----------------------------------------------------------------------------

run_test("5a resolved runs end in a true absorbing state", function() {
  set.seed(501)
  resident <- p3_init_max_richness(6)
  statuses <- character(300)
  for (k in 1:300) {
    run <- p3_simulate_invasion(resident, s = 0.3, max_generations = 1e4)
    statuses[k] <- run$status
    stopifnot(run$status %in% c("extinction", "fixation"),
              run$event, !run$censored)
    if (run$status == "fixation") {
      stopifnot(all(run$community == run$invader_id), run$final_invader_n == 6)
    } else {
      stopifnot(!any(run$community == run$invader_id), run$final_invader_n == 0)
    }
  }
  stopifnot(any(statuses == "fixation"), any(statuses == "extinction"))
})

run_test("5b J = 2 is absorbed after exactly one step", function() {
  set.seed(502)
  for (k in 1:200) {
    run <- p3_simulate_invasion(c(1L, 2L), s = 0.7, max_generations = 10)
    stopifnot(run$time_steps == 1, run$event)
  }
})

run_test("5c censored runs are recorded as unfinished", function() {
  set.seed(503)
  J <- 50
  max_gen <- 0.5                       # ceiling(0.5 * 50 / 2) = 13 steps
  max_steps <- ceiling(max_gen * J / 2)
  runs <- p3_run_replicates(p3_init_max_richness(J), s = 0.1, n_reps = 300,
                            max_generations = max_gen)
  cens <- runs[runs$censored, ]
  stopifnot(nrow(cens) > 0,
            all(cens$status == "censored"),
            all(cens$time_steps == max_steps),
            all(abs(cens$time_generations - max_steps / (J / 2)) < 1e-12),
            all(cens$final_invader_n > 0 & cens$final_invader_n < J),
            all(runs$time_steps <= max_steps))
  done <- runs[!runs$censored, ]
  stopifnot(all(done$status %in% c("extinction", "fixation")),
            all(done$fixed == as.integer(done$status == "fixation")))
  run0 <- p3_simulate_invasion(p3_init_max_richness(J), 0.1, max_generations = 0)
  stopifnot(run0$status == "censored", run0$time_steps == 0,
            run0$final_invader_n == 1)
})

# -----------------------------------------------------------------------------
# 6. Random seed reproducibility
# -----------------------------------------------------------------------------

run_test("6a same seed gives identical results; different seed differs", function() {
  resident <- p3_init_max_richness(20)
  a <- p3_run_replicates(resident, 0.1, 50, 1000, seed = 99)
  b <- p3_run_replicates(resident, 0.1, 50, 1000, seed = 99)
  d <- p3_run_replicates(resident, 0.1, 50, 1000, seed = 100)
  stopifnot(identical(a, b), !identical(a$time_steps, d$time_steps))
  set.seed(7); x <- p3_burn_in(30, 0.1, 20)
  set.seed(7); y <- p3_burn_in(30, 0.1, 20)
  stopifnot(identical(x, y))
})

# -----------------------------------------------------------------------------
# 7. Agreement with analytical fixation probabilities
# -----------------------------------------------------------------------------

run_test("7a exact formula: known special cases", function() {
  for (J in 2:60) stopifnot(abs(p3_exact_pfix(J, 0) - 1 / J) < 1e-12)
  for (s in c(0.01, 0.1, 1, 5)) stopifnot(abs(p3_exact_pfix(2, s) - 0.5) < 1e-12)
  p <- sapply(c(0, 0.01, 0.05, 0.1, 0.5), function(s) p3_exact_pfix(50, s))
  stopifnot(all(diff(p) > 0))
  # values checked independently in a separate Python implementation
  stopifnot(abs(p3_exact_pfix(20, 0.1) - 0.10325) < 1e-4,
            abs(p3_exact_pfix(100, 0.05) - 0.0475) < 1e-4)
  # death-first and classic Moran converge for large J
  stopifnot(abs(p3_exact_pfix(400, 0.05) / p3_moran_pfix(400, 0.05) - 1) < 0.02)
})

run_test("7b simulated P_fix matches exact value (J = 20, s = 0 and 0.1)", function() {
  set.seed(701)
  resident <- p3_burn_in(20, 0.1, 100)
  for (s in c(0, 0.1)) {
    runs <- p3_run_replicates(resident, s, n_reps = 6000, max_generations = 1e4,
                              seed = 702 + round(100 * s))
    stopifnot(sum(runs$censored) == 0)
    p_exact <- p3_exact_pfix(20, s)
    ok <- within_se(sum(runs$fixed), nrow(runs), p_exact)
    cat(sprintf("        s = %.1f: simulated %.4f, exact %.4f\n",
                s, mean(runs$fixed), p_exact))
    stopifnot(ok)
  }
})

run_test("7c invader fate does not depend on resident richness", function() {
  n <- 6000
  rich <- p3_run_replicates(p3_init_max_richness(20), 0.1, n, 1e4, seed = 711)
  mono <- p3_run_replicates(p3_init_min_richness(20), 0.1, n, 1e4, seed = 712)
  p1 <- mean(rich$fixed); p2 <- mean(mono$fixed)
  pooled <- (sum(rich$fixed) + sum(mono$fixed)) / (2 * n)
  se_diff <- sqrt(pooled * (1 - pooled) * 2 / n)
  cat(sprintf("        max richness %.4f vs one species %.4f\n", p1, p2))
  stopifnot(abs(p1 - p2) <= 4 * se_diff)
})

})  # end of total_time


# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n==== Test summary ====\n")
cat("Passed:", length(p3_test_state$passed),
    "| Failed:", length(p3_test_state$failed),
    "| Time for tests (s):", round(total_time[["elapsed"]], 1), "\n")
if (length(p3_test_state$failed) > 0) {
  stop("Some tests failed: ", paste(p3_test_state$failed, collapse = "; "))
} else {
  cat("All Part 3 model tests passed.\n")
}
