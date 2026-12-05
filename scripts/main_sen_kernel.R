rm(list = ls())  # clear workspace variables

library(SKBD)

#------------------------------- scenarios ---------------------------------------------

source("scripts/Scenario.R")

target_prob = targets
true_MTD = trueMTD
cohort_size = 3
n_cohort = 10
n_trial = 1e4
seed = formals(get_OC_SKBD)$seed

n_scenarios = nrow(Scenario)
scenario_id = seq_len(n_scenarios)
dose_set = seq_len(ncol(Scenario))

# Use dose ranks and the default minimum adjacent spacing.
# Vary only the asymmetric kernel used during dose exploration.
Kernel_grid = expand.grid(
  k_right = c(0.7, 0.8, 0.9),
  k_left = c(0.1, 0.2, 0.3),
  KEEP.OUT.ATTRS = FALSE
)
Kernel_grid = Kernel_grid[, c("k_left", "k_right")]
n_kernels = nrow(Kernel_grid)
kernel_id = with(Kernel_grid, sprintf("L%.1f_R%.1f", k_left, k_right))

stopifnot(length(target_prob) == n_scenarios,
          length(true_MTD) == n_scenarios,
          all(c("k_left", "k_right") %in% names(formals(get_OC_SKBD))))

SKBD_version = as.character(packageVersion("SKBD"))
SKBD_remote_sha = packageDescription("SKBD")$RemoteSha

dir.create("results", showWarnings = FALSE, recursive = TRUE)

#------------------------------- SKBD --------------------------------------------------

PCS_SKBD = PCA_SKBD = above_MTD_SKBD = ROD60_SKBD =
  matrix(NA_real_, nrow = n_scenarios, ncol = n_kernels,
         dimnames = list(scenario_id, kernel_id))

for (g in seq_len(n_kernels)) {
  cat(sprintf("\n=== Now running SKBD: k_left = %.1f, k_right = %.1f ===\n",
              Kernel_grid$k_left[g], Kernel_grid$k_right[g]))

  for (s in scenario_id) {
    OC = get_OC_SKBD(target_prob = target_prob[s],
                     tox_prob = Scenario[s, ],
                     n_cohort = n_cohort,
                     cohort_size = cohort_size,
                     k_left = Kernel_grid$k_left[g],
                     k_right = Kernel_grid$k_right[g],
                     n_trial = n_trial)

    PCS_SKBD[s, g] = OC$PCS
    PCA_SKBD[s, g] = OC$PCA
    above_MTD_SKBD[s, g] = OC$above_MTD
    ROD60_SKBD[s, g] = OC$ROD60
  }
}

#------------------------------- summary -----------------------------------------------

OC_sen_kernel = do.call(rbind, lapply(seq_len(n_kernels), function(g) {
  data.frame(
    Scenario = scenario_id, Target = target_prob, MTD = true_MTD,
    k_left = Kernel_grid$k_left[g], k_right = Kernel_grid$k_right[g],
    PCS = PCS_SKBD[, g], PCA = PCA_SKBD[, g],
    Above_MTD = above_MTD_SKBD[, g], ROD = ROD60_SKBD[, g]
  )
}))

OC_sen_kernel = OC_sen_kernel[order(OC_sen_kernel$Scenario,
                                    OC_sen_kernel$k_left,
                                    OC_sen_kernel$k_right), ]
rownames(OC_sen_kernel) = NULL

#------------------------------- average by target and kernel --------------------------

OC_average = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + k_left + k_right,
                       data = OC_sen_kernel, FUN = mean)
OC_average = OC_average[order(OC_average$Target, OC_average$k_left,
                              OC_average$k_right), ]
rownames(OC_average) = NULL

cat("\nAverage operating characteristics by target and kernel specification:\n\n")
print(OC_average, digits = 4)

#------------------------------- differences from default ------------------------------

metric_names = c("PCS", "PCA", "Above_MTD", "ROD")
OC_default = subset(OC_sen_kernel, k_left == 0.2 & k_right == 0.8)
stopifnot(nrow(OC_default) == n_scenarios)

OC_diff = OC_sen_kernel
OC_diff[metric_names] = OC_sen_kernel[metric_names] -
  OC_default[match(OC_sen_kernel$Scenario, OC_default$Scenario), metric_names]

OC_average_diff = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + k_left + k_right,
                            data = OC_diff, FUN = mean)
OC_average_diff = OC_average_diff[order(OC_average_diff$Target,
                                        OC_average_diff$k_left,
                                        OC_average_diff$k_right), ]
rownames(OC_average_diff) = NULL

cat("\nAverage differences from the default specification (0.2, 0.8):\n\n")
print(OC_average_diff, digits = 4)

# Save scenario-level metrics instead of storing all individual trial matrices.
save(Scenario, target_prob, true_MTD, dose_set, Kernel_grid,
     cohort_size, n_cohort, n_trial, seed,
     SKBD_version, SKBD_remote_sha,
     PCS_SKBD, PCA_SKBD, above_MTD_SKBD, ROD60_SKBD,
     OC_sen_kernel, OC_average, OC_diff, OC_average_diff,
     file = "results/OC_sen_kernel.RData")

#------------------------------- LaTeX output ------------------------------------------

# Match the layout of Table tab:sensitive in SM Section 1.3.2.
# All metrics are percentages; retain one decimal as in the original table.
latex_rows = character(0)
phi_values = sort(unique(OC_average$Target))

for (phi in phi_values) {
  latex_rows = c(latex_rows,
                 sprintf("\\multicolumn{6}{c}{Scenario %s} \\\\",
                         if (phi == 0.2) "1--10" else "11--20"),
                 "\\midrule")

  tab = OC_average[OC_average$Target == phi, ]
  left_values = sort(unique(tab$k_left))
  for (l in left_values) {
    idx = which(tab$k_left == l)
    for (j in seq_along(idx)) {
      i = idx[j]
      vals = sprintf("%.1f", unlist(tab[i, c("k_left", "k_right", metric_names)]))
      if (l == 0.2 && tab$k_right[i] == 0.8) {
        vals = paste0("\\textbf{", vals, "}")
      }
      # Display k_left once, in the middle row of each group.
      if (j != ceiling(length(idx) / 2)) vals[1] = ""
      latex_rows = c(latex_rows, paste0(paste(vals, collapse = " & "), " \\\\"))
    }
    if (l != tail(left_values, 1)) latex_rows = c(latex_rows, "\\hdashline")
  }
  if (phi != tail(phi_values, 1)) latex_rows = c(latex_rows, "\\midrule")
}

cat("\nLaTeX table (k_left & k_right & PCS & PCA & Above-MTD & ROD):\n\n")
cat(latex_rows, sep = "\n")
writeLines(latex_rows, "results/OC_sen_kernel_table.tex")
