rm(list = ls())  # clear workspace variables

library(SKBD)
source("scripts/Scenario.R")

#------------------------------- scenarios ---------------------------------------------

target_prob = targets
true_MTD = trueMTD
cohort_size = 3
n_cohort = 10
n_trial = 1e4
seed = formals(get_OC_SKBD)$seed

n_scenarios = nrow(Scenario)
scenario_id = seq_len(n_scenarios)

Kernel_grid = data.frame(
  Kernel = c("Asymmetric", "Symmetric (0.8)", "Symmetric (0.5)", "Symmetric (0.2)"),
  k_left = c(0.2, 0.8, 0.5, 0.2),
  k_right = c(0.8, 0.8, 0.5, 0.2)
)
n_kernels = nrow(Kernel_grid)
metric_names = c("PCS", "PCA", "Above_MTD", "ROD")

stopifnot(length(target_prob) == n_scenarios,
          length(true_MTD) == n_scenarios)

SKBD_version = as.character(packageVersion("SKBD"))
SKBD_remote_sha = packageDescription("SKBD")$RemoteSha

#------------------------------- asymmetric kernel: existing results -------------------

load("results/SKBD_fixed.RData")

stopifnot(all(lengths(list(PCS_SKBD, PCA_SKBD, above_MTD_SKBD,
                          ROD60_SKBD)) == n_scenarios))

OC_sen_sym_kernel = data.frame(
  Scenario = scenario_id, Target = target_prob, MTD = true_MTD,
  Kernel = Kernel_grid$Kernel[1],
  k_left = Kernel_grid$k_left[1], k_right = Kernel_grid$k_right[1],
  PCS = PCS_SKBD, PCA = PCA_SKBD,
  Above_MTD = above_MTD_SKBD, ROD = ROD60_SKBD
)

#------------------------------- symmetric kernels -------------------------------------

# Vary only the kernel used during dose exploration.
# The final MTD selection procedure remains unchanged.
for (g in 2:n_kernels) {
  cat(sprintf("\n=== Now running SKBD: k_left = %.1f, k_right = %.1f ===\n",
              Kernel_grid$k_left[g], Kernel_grid$k_right[g]))

  for (s in scenario_id) {
    OC = get_OC_SKBD(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                     n_cohort = n_cohort, cohort_size = cohort_size,
                     k_left = Kernel_grid$k_left[g],
                     k_right = Kernel_grid$k_right[g], n_trial = n_trial)

    OC_sen_sym_kernel = rbind(OC_sen_sym_kernel,
                             data.frame(Scenario = s, Target = target_prob[s],
                                        MTD = true_MTD[s], Kernel = Kernel_grid$Kernel[g],
                                        k_left = Kernel_grid$k_left[g],
                                        k_right = Kernel_grid$k_right[g],
                                        PCS = OC$PCS, PCA = OC$PCA,
                                        Above_MTD = OC$above_MTD, ROD = OC$ROD60))
  }
}

OC_sen_sym_kernel = OC_sen_sym_kernel[order(OC_sen_sym_kernel$Target,
                                            match(OC_sen_sym_kernel$Kernel, Kernel_grid$Kernel),
                                            OC_sen_sym_kernel$Scenario), ]
rownames(OC_sen_sym_kernel) = NULL
stopifnot(nrow(OC_sen_sym_kernel) == n_kernels * n_scenarios,
          all(is.finite(as.matrix(OC_sen_sym_kernel[metric_names]))))

#------------------------------- average by target and kernel --------------------------

OC_average = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + Kernel + k_left + k_right,
                       data = OC_sen_sym_kernel, FUN = mean)
OC_average = OC_average[order(OC_average$Target,
                              match(OC_average$Kernel, Kernel_grid$Kernel)), ]
rownames(OC_average) = NULL
stopifnot(nrow(OC_average) == n_kernels * length(unique(target_prob)))

cat("\nAverage operating characteristics by target and kernel specification:\n\n")
print(OC_average, digits = 4)

save(Scenario, target_prob, true_MTD, Kernel_grid,
     cohort_size, n_cohort, n_trial, seed, SKBD_version, SKBD_remote_sha,
     OC_sen_sym_kernel, OC_average,
     file = "results/OC_sen_sym_kernel.RData")

#------------------------------- LaTeX output ------------------------------------------

# Match Table tab:asym-vs-sym in SM Section 1.3.1.
latex_rows = c("\\begin{tabular}{lcccc}",
               "\t\\toprule",
               "\t& \\multicolumn{2}{c}{Accuracy} & \\multicolumn{2}{c}{Safety} \\\\",
               "\t\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
               "\t& PCS & PCA & Above-MTD & ROD \\\\",
               "\t\\midrule")
phi_values = sort(unique(target_prob))

for (phi in phi_values) {
  id = which(target_prob == phi)
  latex_rows = c(latex_rows,
                 sprintf("\t\\multicolumn{5}{c}{Scenario %d--%d} \\\\", min(id), max(id)))

  for (method in Kernel_grid$Kernel) {
    tab = OC_average[OC_average$Target == phi & OC_average$Kernel == method, ]
    stopifnot(nrow(tab) == 1)
    vals = sprintf("%.1f", unlist(tab[metric_names], use.names = FALSE))
    latex_rows = c(latex_rows,
                   paste0("\t", paste(c(method, vals), collapse = " & "), " \\\\"))
  }
  if (phi != tail(phi_values, 1)) latex_rows = c(latex_rows, "\t\\midrule")
}
latex_rows = c(latex_rows, "\t\\bottomrule", "\\end{tabular}")

cat("\nLaTeX table:\n\n")
cat(latex_rows, sep = "\n")
writeLines(latex_rows, "results/OC_sen_sym_kernel_table.tex")
