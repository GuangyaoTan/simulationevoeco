
# Part 3: Nearly-neutral invasion model workflow
# Base R only

dir.create("figures/part3", recursive = TRUE,
           showWarnings = FALSE)

output <- "figures/part3/Part3_model_concept.pdf"

pdf(output, width = 12, height = 7, useDingbats = FALSE)

par(mar = c(0, 0, 0, 0), family = "sans")
plot.new()
plot.window(xlim = c(0, 12), ylim = c(0, 7))

draw_box <- function(x0, x1, y0, y1,
                     heading, detail, fill) {
  rect(x0, y0, x1, y1,
       col = fill, border = "#374151", lwd = 1.4)
  
  text((x0 + x1)/2, y1 - 0.30,
       heading, font = 2, cex = 0.98)
  
  text((x0 + x1)/2, (y0 + y1)/2 - 0.13,
       detail, cex = 0.83)
}

draw_arrow <- function(x0, y0, x1, y1) {
  arrows(x0, y0, x1, y1,
         length = 0.12, lwd = 1.6,
         col = "#475569")
}

text(6, 6.65,
     "Nearly-neutral invasion model: simulation workflow",
     font = 2, cex = 1.45)

draw_box(0.35, 2.75, 4.65, 5.95,
         "Neutral community",
         "J = 100 individuals",
         "#EFF6FF")

draw_box(3.15, 5.65, 4.65, 5.95,
         "Burn-in",
         "200 generations\nSpeciation: nu = 0.1",
         "#EFF6FF")

draw_box(6.05, 8.55, 4.65, 5.95,
         "Introduce invader",
         "1 invader\n99 resident individuals",
         "#EFF6FF")

draw_arrow(2.75, 5.30, 3.15, 5.30)
draw_arrow(5.65, 5.30, 6.05, 5.30)

draw_box(2.60, 9.40, 2.85, 4.15,
         "Stochastic invasion dynamics",
         paste(
           "Random death and fitness-weighted reproduction",
           "Residents: weight = 1; invader: weight = 1 + s",
           "s = 0, 0.02, 0.05, 0.1; no new speciation",
           sep = "\n"
         ),
         "#F0FDF4")

draw_arrow(7.30, 4.65, 7.30, 4.15)

# Branch into three possible outcomes
segments(6, 2.85, 6, 2.40,
         lwd = 1.6, col = "#475569")
segments(2.05, 2.40, 9.95, 2.40,
         lwd = 1.6, col = "#475569")

draw_arrow(2.05, 2.40, 2.05, 1.90)
draw_arrow(6.00, 2.40, 6.00, 1.90)
draw_arrow(9.95, 2.40, 9.95, 1.90)

draw_box(0.75, 3.35, 0.85, 1.90,
         "Extinction",
         "0 invaders remain",
         "#FEF2F2")

draw_box(4.70, 7.30, 0.85, 1.90,
         "Fixation",
         "All 100 individuals\nare invader descendants",
         "#F0FDF4")

draw_box(8.65, 11.25, 0.85, 1.90,
         "Censored",
         "Unresolved after\n2,000 generations",
         "#FFFBEB")

text(6, 0.38,
     paste(
       "Formal HPC experiment:",
       "20 array jobs x 4 selection values x 250 replicates",
       "= 20,000 trajectories"
     ),
     cex = 0.85, col = "#475569")

dev.off()

cat("Saved:", output, "\n")
