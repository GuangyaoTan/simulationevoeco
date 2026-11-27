
# Part 1 - Figure 1A
# Date: 2026-11-27
#
# Compare deterministic and stochastic population models.
# Blue = 10 initial adults
# Red = 100 initial adults
# Solid lines = deterministic
# Dashed lines = stochastic

# ----------------------------------
# 1. Load the corrected model
# ----------------------------------

source("R/part1/Demographic_fixed.R")

# ----------------------------------
# 2. Set model parameters
# ----------------------------------

growth_matrix <- matrix(c(
  0.1, 0,   0,    0,
  0.5, 0.4, 0,    0,
  0,   0.4, 0.7,  0,
  0,   0,   0.25, 0.4
), nrow = 4, byrow = TRUE)

reproduction_matrix <- matrix(c(
  0, 0, 0, 2.6,
  0, 0, 0, 0,
  0, 0, 0, 0,
  0, 0, 0, 0
), nrow = 4, byrow = TRUE)

projection_matrix <- growth_matrix + reproduction_matrix

clutch_distribution <- c(
  0.06, 0.08, 0.13,
  0.15, 0.16, 0.18,
  0.15, 0.06, 0.03
)

# ----------------------------------
# 3. Simulation settings
# ----------------------------------

simulation_length <- 24
time_steps <- 0:simulation_length

initial_sizes <- c(10, 100)

line_colours <- c(
  "10" = "blue",
  "100" = "red"
)

# Number of stochastic simulations per population
n_stochastic <- 5

# Use different seeds for the two population sizes
base_seeds <- c(
  "10" = 1000,
  "100" = 2000
)

# ----------------------------------
# 4. Run the simulations
# ----------------------------------

run_scenario <- function(initial_adults, base_seed) {
  
  initial_state <- c(0, 0, 0, initial_adults)
  
  # Deterministic simulation
  det <- deterministic_simulation(
    initial_state = initial_state,
    projection_matrix = projection_matrix,
    simulation_length = simulation_length
  )
  
  # Store stochastic simulation results
  stoch <- matrix(
    NA_real_,
    nrow = n_stochastic,
    ncol = simulation_length + 1
  )
  
  for (k in seq_len(n_stochastic)) {
    
    set.seed(base_seed + k)
    
    stoch[k, ] <- stochastic_simulation(
      initial_state = initial_state,
      growth_matrix = growth_matrix,
      reproduction_matrix = reproduction_matrix,
      clutch_distribution = clutch_distribution,
      simulation_length = simulation_length
    )
  }
  
  return(list(
    det = as.numeric(det),
    stoch = stoch
  ))
}

# Run both initial population sizes
results <- list()

for (size in initial_sizes) {
  
  key <- as.character(size)
  
  results[[key]] <- run_scenario(
    initial_adults = size,
    base_seed = base_seeds[[key]]
  )
}

# ----------------------------------
# 5. Check simulation results
# ----------------------------------

for (key in names(results)) {
  
  stopifnot(
    length(results[[key]]$det) == length(time_steps)
  )
  
  stopifnot(
    ncol(results[[key]]$stoch) == length(time_steps)
  )
  
  stopifnot(
    all(results[[key]]$stoch >= 0)
  )
  
  stopifnot(
    all(results[[key]]$stoch ==
          floor(results[[key]]$stoch))
  )
}

cat("Simulation checks passed!\n")

# ----------------------------------
# 6. Prepare data for log scale
# ----------------------------------

# Zero cannot be plotted on a logarithmic axis.
# Replace zeros with NA for plotting only.

zero_to_na <- function(x) {
  x[x <= 0] <- NA
  return(x)
}

# Find the range of positive population values
all_values <- unlist(
  lapply(results, function(r) {
    c(r$det, r$stoch)
  })
)

positive_values <- all_values[
  is.finite(all_values) & all_values > 0
]

# Add a small amount of space around the data
y_limits <- c(
  min(positive_values) * 0.8,
  max(positive_values) * 1.6
)

# ----------------------------------
# 7. Create Figure 1A
# ----------------------------------

draw_figure <- function() {
  
  par(
    mar = c(4.5, 5, 2, 1),
    las = 1
  )
  
  # Create one plot with a logarithmic y-axis
  plot(
    NA,
    xlim = range(time_steps),
    ylim = y_limits,
    log = "y",
    xlab = "Time step",
    ylab = "Total population size (log scale)",
    main = "Deterministic and stochastic population dynamics"
  )
  
  # Add results for both initial population sizes
  for (key in names(results)) {
    
    col <- line_colours[[key]]
    stoch <- results[[key]]$stoch
    
    # Draw stochastic simulations first
    for (k in seq_len(nrow(stoch))) {
      
      lines(
        time_steps,
        zero_to_na(stoch[k, ]),
        col = adjustcolor(col, alpha.f = 0.6),
        lty = 2,
        lwd = 1.3
      )
      
      # Mark the last positive population
      # if extinction occurs during the simulation
      if (any(stoch[k, ] == 0)) {
        
        last <- max(which(stoch[k, ] > 0))
        
        points(
          time_steps[last],
          stoch[k, last],
          pch = 4,
          col = col,
          cex = 1.1
        )
      }
    }
    
    # Draw deterministic simulation
    lines(
      time_steps,
      results[[key]]$det,
      col = col,
      lty = 1,
      lwd = 2.5
    )
  }
  
  # Legend
  legend(
    "topleft",
    legend = c(
      "100 adults - deterministic",
      "100 adults - stochastic",
      "10 adults - deterministic",
      "10 adults - stochastic"
    ),
    col = c(
      "red", "red",
      "blue", "blue"
    ),
    lty = c(1, 2, 1, 2),
    lwd = c(2.5, 1.3, 2.5, 1.3),
    bty = "n",
    cex = 0.8
  )
  
  # Explain extinction markers if present
  any_extinction <- any(
    vapply(
      results,
      function(r) any(r$stoch == 0),
      logical(1)
    )
  )
  
  if (any_extinction) {
    mtext(
      "Crosses indicate the last positive size before extinction",
      side = 1,
      line = 3.5,
      cex = 0.7
    )
  }
}

# ----------------------------------
# 8. Save PNG and PDF
# ----------------------------------

out_dir <- "figures/part1"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

png_file <- file.path(
  out_dir,
  "Figure1A_population_timeseries.png"
)

pdf_file <- file.path(
  out_dir,
  "Figure1A_population_timeseries.pdf"
)

# Save high-resolution PNG
png(
  filename = png_file,
  width = 7,
  height = 5,
  units = "in",
  res = 300
)

draw_figure()
dev.off()

# Save PDF
pdf(
  file = pdf_file,
  width = 7,
  height = 5
)

draw_figure()
dev.off()

# ----------------------------------
# 9. Print results
# ----------------------------------

cat("\nFigure saved to:\n")
cat(png_file, "\n")
cat(pdf_file, "\n")

for (key in names(results)) {
  
  stoch <- results[[key]]$stoch
  
  cat("\nInitial adults =", key, "\n")
  
  cat(
    "Deterministic final population:",
    round(tail(results[[key]]$det, 1), 2),
    "\n"
  )
  
  cat(
    "Stochastic final populations:",
    stoch[, ncol(stoch)],
    "\n"
  )
  
  cat(
    "Extinct stochastic runs:",
    sum(stoch[, ncol(stoch)] == 0),
    "out of",
    n_stochastic,
    "\n"
  )
}

cat("\nFigure 1A completed!\n")
