rm(list = ls())  # clear workspace variables

source("scripts/Scenario.R")

#------------------------------- BOIN simulation ---------------------------------------
# Use the official BOIN decision boundaries and final MTD selection rule.
# Calculate operating characteristics using the definitions in get_OC_SKBD().
get_OC_BOIN = function(target_prob, tox_prob, n_cohort, cohort_size,
                       start_dose = 1, cutoff_elimin = 0.95,
                       n_trial = 1000, seed = 6) {
  set.seed(seed)
  n_dose = length(tox_prob)
  n_patient = n_cohort * cohort_size
  Y = N = matrix(0, nrow = n_trial, ncol = n_dose)
  dose_select = rep(-1L, n_trial)

  boundary = BOIN::get.boundary(target = target_prob,
                                ncohort = n_cohort, cohortsize = cohort_size,
                                n.earlystop = 1000,
                                cutoff.eli = cutoff_elimin)
  tab = if (cohort_size > 1) boundary$full_boundary_tab else boundary$boundary_tab
  b_e = tab[2, ]
  b_d = tab[3, ]
  b_elim = tab[4, ]

  for (trial in seq_len(n_trial)) {
    d = start_dose
    y = n = rep(0, n_dose)
    is_eliminated = rep(FALSE, n_dose)

    for (cohort in seq_len(n_cohort)) {
      DLT = runif(cohort_size) < tox_prob[d]
      y[d] = y[d] + sum(DLT)
      n[d] = n[d] + cohort_size

      if (!is.na(b_elim[n[d]]) && y[d] >= b_elim[n[d]]) {
        is_eliminated[d:n_dose] = TRUE
        if (d == 1) break
        d = d - 1
        next
      }

      if (y[d] <= b_e[n[d]] && d < n_dose) {
        if (!is_eliminated[d + 1]) d = d + 1
      } else if (y[d] >= b_d[n[d]] && d > 1) {
        d = d - 1
      }
    }

    Y[trial, ] = y
    N[trial, ] = n

    if (!is_eliminated[1]) {
      selected = BOIN::select.mtd(target = target_prob, npts = n, ntox = y,
                                  cutoff.eli = cutoff_elimin,
                                  boundMTD = FALSE)$MTD
      if (selected %in% seq_len(n_dose)) dose_select[trial] = selected
    }
  }

  # Match get_OC_SKBD(): pooled allocation and realised sample size for ROD.
  target_dose = which.min(abs(tox_prob - target_prob))
  if (tox_prob[1] > target_prob + 0.05) target_dose = -1L
  above = tox_prob > target_prob
  n_total = rowSums(N)
  n_above = rowSums(N[, above, drop = FALSE])

  PCS = mean(dose_select == target_dose) * 100
  PCA = if (target_dose == -1L) 0 else sum(N[, target_dose]) / sum(N) * 100
  above_MTD = sum(n_above) / sum(N) * 100
  ROD60 = mean(n_above > 0.6 * n_total) * 100
  ROD80 = mean(n_above > 0.8 * n_total) * 100

  list(PCS = PCS, PCA = PCA, above_MTD = above_MTD,
       ROD60 = ROD60, ROD80 = ROD80,
       dose_select = dose_select, Y = Y, N = N,
       n_patient_mean = mean(n_total), n_DLT = mean(rowSums(Y)),
       earlystop_percent = mean(n_total < n_patient) * 100)
}

#------------------------------- fixed scenarios ---------------------------------------
target_prob = c(rep(0.2, 10), rep(0.3, 10))
cohort_size = 3
n_cohort = 10
n_trial = 1e4
n_scenarios = nrow(Scenario)

OC_BOIN = vector("list", n_scenarios)
PCS_BOIN = PCA_BOIN = above_MTD_BOIN = ROD60_BOIN = rep(NA_real_, n_scenarios)

for (s in seq_len(n_scenarios)) {
  cat("\n=== Now running scenario", s, "===\n")
  OC_BOIN[[s]] = get_OC_BOIN(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                             n_cohort = n_cohort, cohort_size = cohort_size,
                             n_trial = n_trial)
  PCS_BOIN[s] = OC_BOIN[[s]]$PCS
  PCA_BOIN[s] = OC_BOIN[[s]]$PCA
  above_MTD_BOIN[s] = OC_BOIN[[s]]$above_MTD
  ROD60_BOIN[s] = OC_BOIN[[s]]$ROD60
}

save(OC_BOIN, PCS_BOIN, PCA_BOIN, above_MTD_BOIN, ROD60_BOIN,
     file = "results/BOIN_fixed.RData")

#------------------------------- comparison --------------------------------------------
load("results/KBD_fixed.RData")
load("results/SKBD_fixed.RData")

OC_fixed = rbind(
  data.frame(Target = target_prob, Design = "Keyboard", PCS = PCS_KBD,
             PCA = PCA_KBD, Above_MTD = above_MTD_KBD, ROD = ROD60_KBD),
  data.frame(Target = target_prob, Design = "BOIN", PCS = PCS_BOIN,
             PCA = PCA_BOIN, Above_MTD = above_MTD_BOIN, ROD = ROD60_BOIN),
  data.frame(Target = target_prob, Design = "SKBD", PCS = PCS_SKBD,
             PCA = PCA_SKBD, Above_MTD = above_MTD_SKBD, ROD = ROD60_SKBD)
)
OC_average = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + Design,
                       data = OC_fixed, FUN = mean)
OC_average = OC_average[order(OC_average$Target,
                              match(OC_average$Design, c("Keyboard", "BOIN", "SKBD"))), ]
rownames(OC_average) = NULL
print(OC_average, digits = 4)


#------------------------------- LaTeX output ------------------------------------------
metric_names = c("PCS", "PCA", "Above_MTD", "ROD")
latex_rows = c("\\begin{tabular}{clrrrr}",
               "\t\\toprule",
               "\t& & \\multicolumn{2}{c}{Accuracy} & \\multicolumn{2}{c}{Safety} \\\\",
               "\t\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
               "\t$\\phi$ & Design & PCS & PCA & Above-MTD & ROD \\\\",
               "\t\\midrule")

for (phi in sort(unique(target_prob))) {
  for (method in c("Keyboard", "BOIN", "SKBD")) {
    tab = OC_average[OC_average$Target == phi & OC_average$Design == method, ]
    stopifnot(nrow(tab) == 1)
    vals = sprintf("%.2f", unlist(tab[metric_names], use.names = FALSE))
    latex_rows = c(latex_rows,
                   paste0("\t", paste(c(if (method == "Keyboard") sprintf("%.1f", phi) else "",
                                       method, vals), collapse = " & "), " \\\\"))
  }
  if (phi != max(target_prob)) latex_rows = c(latex_rows, "\t\\midrule")
}
latex_rows = c(latex_rows, "\t\\bottomrule", "\\end{tabular}")

cat("\nLaTeX table:\n\n")
cat(latex_rows, sep = "\n")
writeLines(latex_rows, "results/OC_BOIN_table.tex")
