rm(list = ls())  # clear workspace variables

library(SKBD)
source("scripts/Scenario.R")

target_prob = c(rep(0.2, 10), rep(0.3, 10))
cohort_size = 3
n_cohort_set = c(6, 8, 12, 14)
N_set = sort(unique(c(30, n_cohort_set * cohort_size)))
n_trial = 1e4
n_scenarios = nrow(Scenario)
metric_names = c("PCS", "PCA", "Above_MTD", "ROD")

#------------------------------- N = 30: existing results ------------------------------

load("results/KBD_fixed.RData")
load("results/SKBD_fixed.RData")

OC_sample_size = rbind(
  data.frame(Scenario = seq_len(n_scenarios), Target = target_prob,
             N = 30, Design = "Keyboard", PCS = PCS_KBD, PCA = PCA_KBD,
             Above_MTD = above_MTD_KBD, ROD = ROD60_KBD),
  data.frame(Scenario = seq_len(n_scenarios), Target = target_prob,
             N = 30, Design = "SKBD", PCS = PCS_SKBD, PCA = PCA_SKBD,
             Above_MTD = above_MTD_SKBD, ROD = ROD60_SKBD)
)

#------------------------------- additional sample sizes -------------------------------

for (n_cohort in n_cohort_set) {
  for (method in c("Keyboard", "SKBD")) {
    cat("\nMaximum sample size:", n_cohort * cohort_size, "-", method, "\n")
    for (s in seq_len(n_scenarios)) {
      OC = get_OC_SKBD(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                       n_cohort = n_cohort, cohort_size = cohort_size,
                       shared = (method == "SKBD"), n_trial = n_trial)
      OC_sample_size = rbind(OC_sample_size,
                            data.frame(Scenario = s, Target = target_prob[s],
                                       N = n_cohort * cohort_size, Design = method,
                                       PCS = OC$PCS, PCA = OC$PCA,
                                       Above_MTD = OC$above_MTD, ROD = OC$ROD60))
    }
  }
}

OC_sample_size = OC_sample_size[order(OC_sample_size$Target, OC_sample_size$N,
                                      OC_sample_size$Design, OC_sample_size$Scenario), ]
rownames(OC_sample_size) = NULL
stopifnot(nrow(OC_sample_size) == 2 * length(N_set) * n_scenarios)

#------------------------------- average by target and sample size ---------------------

OC_average = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + N + Design,
                       data = OC_sample_size, FUN = mean)
OC_average = OC_average[order(OC_average$Target, OC_average$N, OC_average$Design), ]
rownames(OC_average) = NULL
stopifnot(nrow(OC_average) == 2 * length(unique(target_prob)) * length(N_set))

cat("\nAverage operating characteristics by target and maximum sample size:\n\n")
print(OC_average, digits = 4)

#------------------------------- differences (SKBD - Keyboard) -------------------------

OC_KBD = subset(OC_average, Design == "Keyboard")
OC_SKBD = subset(OC_average, Design == "SKBD")
stopifnot(identical(OC_KBD$Target, OC_SKBD$Target), identical(OC_KBD$N, OC_SKBD$N))

OC_diff = OC_SKBD[c("Target", "N")]
OC_diff[metric_names] = OC_SKBD[metric_names] - OC_KBD[metric_names]
rownames(OC_diff) = NULL

cat("\nAverage differences (SKBD - Keyboard):\n\n")
print(OC_diff, digits = 4)

save(Scenario, target_prob, cohort_size, n_cohort_set, n_trial,
     OC_sample_size, OC_average, OC_diff,
     file = "results/OC_sample_size.RData")

#------------------------------- LaTeX output ------------------------------------------

latex_rows = c("\\toprule",
               "& & \\multicolumn{2}{c}{Accuracy} & \\multicolumn{2}{c}{Safety} \\\\",
               "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
               "Max. sample size & Design & PCS & PCA & Above-MTD & ROD \\\\",
               "\\midrule") 

for (phi in sort(unique(target_prob))) {
  latex_rows = c(latex_rows, sprintf("\\multicolumn{6}{c}{$\\phi=%.1f$} \\\\", phi))
  for (N in N_set) {
    for (method in c("Keyboard", "SKBD")) {
      tab = OC_average[OC_average$Target == phi & OC_average$N == N &
                         OC_average$Design == method, ]
      stopifnot(nrow(tab) == 1)
      vals = sprintf("%.1f", unlist(tab[metric_names], use.names = FALSE))
      latex_rows = c(latex_rows,
                     paste0(paste(c(if (method == "Keyboard") N else "", method, vals),
                                  collapse = " & "), " \\\\"))
    }
    if (N != max(N_set)) latex_rows = c(latex_rows, "\\hdashline")
  }
  if (phi != max(target_prob)) latex_rows = c(latex_rows, "\\midrule")
}
latex_rows = c(latex_rows, "\\bottomrule")

cat("\nLaTeX table:\n\n")
cat(latex_rows, sep = "\n")
writeLines(latex_rows, "results/OC_sample_size_table.tex")


#------------------------------- plots -------------------------------------------------

source("scripts/main_sen_sample_size_plot.R")
