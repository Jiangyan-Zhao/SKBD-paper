rm(list = ls())  # clear workspace variables

source("scripts/Scenario_shape.R")

n_dose = ncol(Scenario_shape)
phi_set = unique(target_prob)
shape_set = c("Abrupt-jump", "Flat")

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

#------------------------------- dose--toxicity scenarios -------------------------------

# Each panel displays five curves of the same shape under a common target.
pdf("figures/shape_scenarios.pdf", width = 8, height = 8)
par(ps = 15, mfrow = c(2, 2), family = "serif", mar = c(4, 4, 3, 1))

panel = 0
for (phi in phi_set) {
  for (shape in shape_set) {
    idx = which(target_prob == phi & curve_shape == shape)
    idx = idx[order(true_MTD[idx])]
    stopifnot(length(idx) == n_dose, all(true_MTD[idx] == seq_len(n_dose)))
    panel = panel + 1
    
    plot(seq_len(n_dose), Scenario_shape[idx[1], ], type = "n",
         xlim = c(0.8, n_dose + 0.2), ylim = c(0, 1),
         main = bquote("(" * .(letters[panel]) * ")" ~ .(shape) * "," ~ phi == .(phi)),
         xlab = "dose level", ylab = "toxicity probability", axes = FALSE)
    abline(h = phi, lty = 2, col = "grey60")
    
    for (s in idx) {
      lines(seq_len(n_dose), Scenario_shape[s, ],
            type = "b", pch = 1, lty = 1, lwd = 1.5, cex = 0.8)
      points(true_MTD[s], Scenario_shape[s, true_MTD[s]], pch = 16, cex = 1)
    }
    
    axis(1, at = seq_len(n_dose))
    axis(2, at = seq(0, 1, by = 0.2), las = 2)
  }
}

dev.off()
