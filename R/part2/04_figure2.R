
# Part 2 - Final Figure 2
# Date: 2026-12-01
# Run from the project root:
# source("R/part2/04_figure2.R")

source("R/part2/01_neutral_model.R")

# -----------------------------------
# 1. Parameters
# -----------------------------------

J <- 100
T <- 200
nu <- 0.1

burn_in <- T
collection_generations <- 100
sample_every <- 5

stopifnot(
  J >= 2,
  T >= 1,
  nu >= 0,
  nu <= 1,
  burn_in >= 0,
  collection_generations >= sample_every,
  sample_every >= 1
)

# -----------------------------------
# 2. Richness time series
# -----------------------------------

run_richness <- function(initial_community, T, nu) {
  
  community <- initial_community
  next_species_id <- max(community) + 1
  
  richness <- integer(T + 1)
  richness[1] <- species_richness(community)
  
  for (t in seq_len(T)) {
    
    result <- neutral_generation(
      community,
      next_species_id,
      nu
    )
    
    community <- result$community
    next_species_id <- result$next_species_id
    
    richness[t + 1] <- species_richness(community)
  }
  
  richness
}

set.seed(123)
max_richness <- run_richness(seq_len(J), T, nu)

set.seed(456)
min_richness <- run_richness(rep(1, J), T, nu)

# -----------------------------------
# 3. Equilibrium sampling
# -----------------------------------

collect_octaves <- function(
    initial_community,
    nu,
    burn_in,
    collection_generations,
    sample_every
) {
  
  community <- initial_community
  next_species_id <- max(community) + 1
  
  n_samples <- collection_generations %/% sample_every
  n_octaves <- floor(log2(length(community))) + 1
  
  samples <- matrix(
    NA_real_,
    nrow = n_samples,
    ncol = n_octaves
  )
  
  sample_index <- 0
  
  total_generations <- burn_in + collection_generations
  
  for (t in seq_len(total_generations)) {
    
    result <- neutral_generation(
      community,
      next_species_id,
      nu
    )
    
    community <- result$community
    next_species_id <- result$next_species_id
    
    if (t > burn_in &&
        (t - burn_in) %% sample_every == 0) {
      
      sample_index <- sample_index + 1
      samples[sample_index, ] <- species_octaves(community)
    }
  }
  
  colMeans(samples)
}

set.seed(3001)
max_octaves <- collect_octaves(
  seq_len(J), nu, burn_in,
  collection_generations, sample_every
)

set.seed(3002)
min_octaves <- collect_octaves(
  rep(1, J), nu, burn_in,
  collection_generations, sample_every
)

# -----------------------------------
# 4. Validate the results
# -----------------------------------

stopifnot(
  length(max_richness) == T + 1,
  length(min_richness) == T + 1,
  max_richness[1] == J,
  min_richness[1] == 1,
  all(max_richness >= 1 & max_richness <= J),
  all(min_richness >= 1 & min_richness <= J),
  length(max_octaves) == length(min_octaves),
  all(is.finite(max_octaves)),
  all(is.finite(min_octaves))
)

cat("Figure 2 data checks passed!\n")

# -----------------------------------
# 5. Octave labels
# -----------------------------------

n_octaves <- length(max_octaves)

octave_labels <- sapply(seq_len(n_octaves), function(i) {
  
  lower <- 2^(i - 1)
  upper <- min(J, 2^i - 1)
  
  if (lower == upper) {
    as.character(lower)
  } else {
    paste0(lower, "-", upper)
  }
})

# -----------------------------------
# 6. Draw two-panel figure
# -----------------------------------

draw_figure2 <- function() {
  
  par(
    mfrow = c(1, 2),
    mar = c(4.5, 4.5, 3, 1),
    oma = c(0, 0, 0, 0)
  )
  
  # Panel A: Species richness
  plot(
    0:T,
    max_richness,
    type = "l",
    col = "blue",
    lwd = 2,
    ylim = c(0, J),
    xlab = "Generation",
    ylab = "Species richness",
    main = "A. Species richness over time"
  )
  
  lines(
    0:T,
    min_richness,
    col = "red",
    lwd = 2
  )
  
  legend(
    "topright",
    legend = c(
      "Maximum initial richness",
      "Minimum initial richness"
    ),
    col = c("blue", "red"),
    lty = 1,
    lwd = 2,
    bty = "n",
    cex = 0.75
  )
  
  # Panel B: Mean species abundance
  octave_matrix <- rbind(
    max_octaves,
    min_octaves
  )
  
  barplot(
    octave_matrix,
    beside = TRUE,
    col = c("blue", "red"),
    names.arg = octave_labels,
    border = NA,
    ylim = c(0, max(octave_matrix) * 1.4),
    xlab = "Individuals per species (octaves)",
    ylab = "Mean number of species",
    main = "B. Mean species abundance",
    cex.names = 0.8
  )
  
  legend(
    "topright",
    legend = c(
      "Maximum initial richness",
      "Minimum initial richness"
    ),
    fill = c("blue", "red"),
    bty = "n",
    cex = 0.75
  )
}

# -----------------------------------
# 7. Save PDF and PNG
# -----------------------------------

dir.create(
  "results/part2",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "figures/part2",
  recursive = TRUE,
  showWarnings = FALSE
)

pdf(
  "results/part2/Figure2_neutral_community.pdf",
  width = 11,
  height = 5
)

draw_figure2()
dev.off()

png(
  "figures/part2/Figure2_neutral_community.png",
  width = 11,
  height = 5,
  units = "in",
  res = 300
)

draw_figure2()
dev.off()

# -----------------------------------
# 8. Print summary
# -----------------------------------

cat("\nFigure 2 completed!\n")

cat(
  "Mean richness (maximum start):",
  round(sum(max_octaves), 2), "\n"
)

cat(
  "Mean richness (minimum start):",
  round(sum(min_octaves), 2), "\n"
)

cat(
  "PDF: results/part2/Figure2_neutral_community.pdf\n"
)

cat(
  "PNG: figures/part2/Figure2_neutral_community.png\n"
)
