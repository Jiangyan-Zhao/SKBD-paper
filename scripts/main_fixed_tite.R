rm(list = ls())  # clear workspace variables

library(SKBD)
source("scripts/Scenario.R")

target_prob = c(rep(0.2, 10), rep(0.3, 10))
cohort_size = 3
n_cohort = 10

# Require the revised TITE-SKBD implementation.
if (!all(c("pri_alpha", "pri_beta") %in% names(formals(get_OC_TITE_SKBD)))) {
  stop("Update SKBD to the revised TITE-SKBD version before running this script.")
}

OC_SKBD = OC_KBD = vector("list", nrow(Scenario))
PCS_SKBD = PCS_KBD = rep(NA, 20)
PCA_SKBD = PCA_KBD = rep(NA, 20)
above_MTD_SKBD = above_MTD_KBD = rep(NA, 20)
ROD60_SKBD = ROD60_KBD = rep(NA, 20)
monotonic_SKBD = monotonic_KBD = rep(NA, 20)
ETR_SKBD = ETR_KBD = rep(NA, 20)
MSS_SKBD = MSS_KBD = rep(NA, 20)
MER_SKBD = MER_KBD = rep(NA, 20)
AER_SKBD = AER_KBD = rep(NA, 20)
time_SKBD = time_KBD = rep(NA, 20)

required_metrics = c("earlystop_percent", "n_patient_mean",
                     "MTD_elimination_percent", "above_MTD_elimination_percent",
                     "monotonic_percent", "duration_mean", "N", "Y", "dose_select")

#------------------------------- SKBD --------------------------------------------------
for (s in 1:nrow(Scenario)) {
  cat("\n=== Now running scenario", s, "(SKBD)===\n")
  OC_SKBD[[s]] = get_OC_TITE_SKBD(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                                  n_cohort = n_cohort, cohort_size = cohort_size,
                                  n_trial = 1e4)
  if (!all(required_metrics %in% names(OC_SKBD[[s]]))) {
    stop("Update SKBD to a version that returns the revised TITE operating characteristics.")
  }

  PCS_SKBD[s] = OC_SKBD[[s]]$PCS
  PCA_SKBD[s] = OC_SKBD[[s]]$PCA
  above_MTD_SKBD[s] = OC_SKBD[[s]]$above_MTD
  ROD60_SKBD[s] = OC_SKBD[[s]]$ROD60
  monotonic_SKBD[s] = OC_SKBD[[s]]$monotonic_percent
  ETR_SKBD[s] = OC_SKBD[[s]]$earlystop_percent
  MSS_SKBD[s] = OC_SKBD[[s]]$n_patient_mean
  MER_SKBD[s] = OC_SKBD[[s]]$MTD_elimination_percent
  AER_SKBD[s] = OC_SKBD[[s]]$above_MTD_elimination_percent
  time_SKBD[s] = OC_SKBD[[s]]$duration_mean
}

save(PCS_SKBD, PCA_SKBD, above_MTD_SKBD, ROD60_SKBD, monotonic_SKBD,
     ETR_SKBD, MSS_SKBD, MER_SKBD, AER_SKBD, time_SKBD,
     file = "results/SKBD_fixed_tite.RData")

#------------------------------- KBD --------------------------------------------------
for (s in 1:nrow(Scenario)) {
  cat("\n=== Now running scenario", s, "(KBD)===\n")
  OC_KBD[[s]] = get_OC_TITE_SKBD(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                                 n_cohort = n_cohort, cohort_size = cohort_size,
                                 shared = FALSE,
                                 n_trial = 1e4)
  if (!all(required_metrics %in% names(OC_KBD[[s]]))) {
    stop("Update SKBD to a version that returns the revised TITE operating characteristics.")
  }

  PCS_KBD[s] = OC_KBD[[s]]$PCS
  PCA_KBD[s] = OC_KBD[[s]]$PCA
  above_MTD_KBD[s] = OC_KBD[[s]]$above_MTD
  ROD60_KBD[s] = OC_KBD[[s]]$ROD60
  monotonic_KBD[s] = OC_KBD[[s]]$monotonic_percent
  ETR_KBD[s] = OC_KBD[[s]]$earlystop_percent
  MSS_KBD[s] = OC_KBD[[s]]$n_patient_mean
  MER_KBD[s] = OC_KBD[[s]]$MTD_elimination_percent
  AER_KBD[s] = OC_KBD[[s]]$above_MTD_elimination_percent
  time_KBD[s] = OC_KBD[[s]]$duration_mean
}

save(PCS_KBD, PCA_KBD, above_MTD_KBD, ROD60_KBD, monotonic_KBD,
     ETR_KBD, MSS_KBD, MER_KBD, AER_KBD, time_KBD,
     file = "results/KBD_fixed_tite.RData")

# Retain trial-level counts for additional safety analyses (Reviewer 1, Comment 4).
# Record the scenarios and settings alongside the simulation results.
SKBD_version = as.character(packageVersion("SKBD"))
save(OC_SKBD, OC_KBD, Scenario, target_prob, cohort_size, n_cohort, SKBD_version,
     file = "results/OC_fixed_tite_full.RData")

#------------------------------- LaTeX output ------------------------------------------

# Scenario-specific results, following the format in main_fixed.R.
format_row = function(method, values, id, digits) {
  vals = values[id]
  ave = if (all(is.na(vals))) NA_real_ else mean(vals, na.rm = TRUE)
  vals = c(vals, ave)
  vals = ifelse(is.na(vals), "NA", sprintf(paste0("%.", digits, "f"), vals))
  paste0(paste(c(method, vals), collapse = " & "), " \\\\")
}

write_table = function(metrics, digits, file) {
  latex_rows = "\\toprule"
  for (metric in names(metrics)) {
    for (i in 1:2) {
      id = ((i-1)*10+1):(i*10)
      header = if (i == 1) paste0("\\itshape ", metric) else ""
      latex_rows = c(latex_rows,
                     paste0(paste(c(header, paste("sc", id), "ave"), collapse = " & "), " \\\\"),
                     format_row("TITE-Keyboard", metrics[[metric]]$Keyboard, id, digits),
                     format_row("TITE-SKBD", metrics[[metric]]$SKBD, id, digits))
      if (i == 1) latex_rows = c(latex_rows, "\\hdashline")
    }
    if (metric != tail(names(metrics), 1)) latex_rows = c(latex_rows, "\\midrule")
  }
  latex_rows = c(latex_rows, "\\bottomrule")
  cat("\n", file, ":\n\n", sep = "")
  cat(latex_rows, sep = "\n")
  writeLines(latex_rows, file)
}

metrics_accuracy = list(
  PCS = list(Keyboard = PCS_KBD, SKBD = PCS_SKBD),
  PCA = list(Keyboard = PCA_KBD, SKBD = PCA_SKBD)
)
write_table(metrics_accuracy, 1, "results/OC_fixed_tite_accuracy_table.tex")

metrics_safety = list(
  "Above-MTD" = list(Keyboard = above_MTD_KBD, SKBD = above_MTD_SKBD),
  ROD = list(Keyboard = ROD60_KBD, SKBD = ROD60_SKBD)
)
write_table(metrics_safety, 1, "results/OC_fixed_tite_safety_table.tex")

# Additional operating characteristics for internal analysis.
# AER is undefined when the true MTD is the highest dose.
metrics_elimination = list(
  ETR = list(Keyboard = ETR_KBD, SKBD = ETR_SKBD),
  MSS = list(Keyboard = MSS_KBD, SKBD = MSS_SKBD),
  MER = list(Keyboard = MER_KBD, SKBD = MER_SKBD),
  AER = list(Keyboard = AER_KBD, SKBD = AER_SKBD)
)
write_table(metrics_elimination, 2, "results/OC_fixed_tite_elimination_table.tex")

metrics_duration = list(
  Duration = list(Keyboard = time_KBD, SKBD = time_SKBD)
)
write_table(metrics_duration, 1, "results/OC_fixed_tite_duration_table.tex")

#------------------------------- plots -------------------------------------------------

source("scripts/main_fixed_plot_tite.R")
