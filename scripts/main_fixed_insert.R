rm(list = ls())  # clear workspace variables

library(SKBD)
source("scripts/Scenario_Insert.R")

target_prob = rep(0.3, 6)
cohort_size = 3
n_cohort = 10
n_trial = 1e4
n_scenario = nrow(Scenario)

# Reuse the existing ADM results unless a new simulation is requested.
run_ADM = FALSE

stopifnot(n_scenario == 6, ncol(Scenario) == 5,
          identical(dim(Scenario), dim(Dose)), length(MTD) == n_scenario)
dir.create("results", showWarnings = FALSE)


OC_SKBD = OC_ADM = vector("list", n_scenario)
PCS_SKBD = PCS_ADM = matrix(NA, n_scenario, ncol(Scenario))
PCA_SKBD = PCA_ADM = matrix(NA, n_scenario, ncol(Scenario))
Ins_PCS_SKBD = Ins_PCS_ADM = rep(NA, n_scenario)
Ins_PCA_SKBD = Ins_PCA_ADM = rep(NA, n_scenario)
Ins_dose_mean_SKBD = Ins_dose_mean_ADM = rep(NA, n_scenario)
Ins_dose_sd_SKBD = Ins_dose_sd_ADM = rep(NA, n_scenario)
Ins_pct_SKBD = Ins_pct_ADM = rep(NA, n_scenario)

#------------------------------- Ins-SKBD ----------------------------------------------

for (s in seq_len(n_scenario)) {
  cat("\n=== Now running scenario", s, "(Ins-SKBD)===\n")
  OC_SKBD[[s]] = get_OC_Insert_SKBD(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                                    n_cohort = n_cohort, cohort_size = cohort_size,
                                    dose_set = Dose[s, ], n_trial = n_trial)
  
  PCS_SKBD[s, ] = OC_SKBD[[s]]$sel_pct_prespec
  PCA_SKBD[s, ]  = OC_SKBD[[s]]$pts_pct_prespec
  
  OC_SKBD_Ins = OC_SKBD[[s]]$insertion
  Ins_PCS_SKBD[s] = OC_SKBD_Ins$sel_pct
  Ins_PCA_SKBD[s] = OC_SKBD_Ins$pts_pct
  Ins_dose_mean_SKBD[s] = OC_SKBD_Ins$dose_mean
  Ins_dose_sd_SKBD[s] = OC_SKBD_Ins$dose_sd
  Ins_pct_SKBD[s] = OC_SKBD_Ins$trial_pct
}

# Retain the previous results for comparison with the revised ESS calibration.
old_file = "results/Ins_SKBD_fixed_before_ESS.RData"
if (file.exists("results/Ins_SKBD_fixed.RData") && !file.exists(old_file)) {
  if (!file.copy("results/Ins_SKBD_fixed.RData", old_file)) {
    stop("Unable to back up the previous Ins-SKBD results.")
  }
}

save(PCS_SKBD, PCA_SKBD, Ins_PCS_SKBD, Ins_PCA_SKBD,
     Ins_dose_mean_SKBD, Ins_dose_sd_SKBD, Ins_pct_SKBD,
     file = "results/Ins_SKBD_fixed.RData")

#------------------------------- ADM -----------------------------------------------

adm_file = "results/Ins_ADM_fixed.RData"
if (run_ADM || !file.exists(adm_file)) {
  source("scripts/ADM.R")
  for (s in seq_len(n_scenario)) {
    cat("\n=== Now running scenario", s, "(ADM)===\n")
    OC_ADM[[s]] = ADM.oc(target = target_prob[s], 
                         dose = Dose[s, ], p.true = Scenario[s, ], 
                         ncohort = n_cohort, cohortsize = cohort_size, 
                         ntrial = n_trial)

    PCS_ADM[s, ] = OC_ADM[[s]]$sel_pct_prespec
    PCA_ADM[s, ]  = OC_ADM[[s]]$pts_pct_prespec

    OC_ADM_Ins = OC_ADM[[s]]$insertion
    Ins_PCS_ADM[s] = OC_ADM_Ins$sel_pct
    Ins_PCA_ADM[s] = OC_ADM_Ins$pts_pct
    Ins_dose_mean_ADM[s] = OC_ADM_Ins$dose_mean
    Ins_dose_sd_ADM[s] = OC_ADM_Ins$dose_sd
    Ins_pct_ADM[s] = OC_ADM_Ins$trial_pct
  }

  save(PCS_ADM, PCA_ADM, 
       Ins_PCS_ADM, Ins_PCA_ADM, Ins_dose_mean_ADM, Ins_dose_sd_ADM, Ins_pct_ADM,
       file = "results/Ins_ADM_fixed.RData")
} else {
  cat("\nLoading existing ADM results:\n", adm_file, "\n")
  loaded = load(adm_file)
  required_ADM = c("PCS_ADM", "PCA_ADM", "Ins_PCS_ADM", "Ins_PCA_ADM",
                   "Ins_dose_mean_ADM", "Ins_dose_sd_ADM", "Ins_pct_ADM")
  if (!all(required_ADM %in% loaded)) {
    stop("Existing ADM results are incomplete. Set run_ADM = TRUE.")
  }
  if (!identical(dim(PCS_ADM), dim(Scenario)) ||
      !identical(dim(PCA_ADM), dim(Scenario)) ||
      !all(vapply(required_ADM[-(1:2)], function(x) length(get(x)), integer(1)) == n_scenario)) {
    stop("Existing ADM results do not match the scenario dimensions. Set run_ADM = TRUE.")
  }
}

#------------------------------- LaTeX output ------------------------------------------

# Tables 2 and 3: interior and boundary dose-insertion scenarios.
# Retain the manuscript's column order and two decimal places.
format_num = function(x, digits = 2) {
  ifelse(is.finite(x), sprintf(paste0("%.", digits, "f"), x), "NA")
}

format_par = function(x) {
  ifelse(is.finite(x), paste0("(", format_num(x), ")"), "NA")
}

format_row = function(values) {
  paste0("\t", paste(values, collapse = " & "), " \\\\")
}

format_method = function(method, s, PCS, PCA, Ins_PCS, Ins_PCA,
                         Ins_dose_mean, Ins_dose_sd, Ins_pct) {
  c(format_row(c(method, "\\% Sel", format_num(PCS[s, ]),
                 format_num(Ins_dose_mean[s]), format_num(Ins_PCS[s]),
                 format_num(Ins_pct[s]))),
    format_row(c("", "\\% pts", format_num(PCA[s, ]),
                 format_par(Ins_dose_sd[s]), format_par(Ins_PCA[s]), "")))
}

write_table = function(id, file) {
  latex_rows = c("\\begin{tabular}{llrrrrrrrr}",
                 "\t\\toprule",
                 format_row(c("Method", "", "\\multicolumn{5}{c}{Prespecified dose}",
                              "\\multicolumn{3}{c}{Added dose}")),
                 "\t\\cmidrule(lr){3-7}\\cmidrule(lr){8-10}")

  for (s in id) {
    scenario_name = paste("Scenario", s)
    if (s == 5) scenario_name = paste0(scenario_name, " (lower-boundary insertion)")
    if (s == 6) scenario_name = paste0(scenario_name, " (upper-boundary insertion)")
    scenario_name = paste0(scenario_name, ", MTD = ", format_num(MTD[s], 1))

    latex_rows = c(latex_rows,
                   format_row(paste0("\\multicolumn{10}{c}{", scenario_name, "}")),
                   format_row(c("", "Toxicity", format_num(Scenario[s, ]),
                                "Mean", "\\% Sel", "\\% Modification")),
                   format_row(c("", "Dose (mg)", format_num(Dose[s, ]),
                                "(SD)", "(\\% Pts)", "")),
                   format_method("Ins-SKBD", s, PCS_SKBD, PCA_SKBD,
                                 Ins_PCS_SKBD, Ins_PCA_SKBD, Ins_dose_mean_SKBD,
                                 Ins_dose_sd_SKBD, Ins_pct_SKBD),
                   format_method("ADM", s, PCS_ADM, PCA_ADM,
                                 Ins_PCS_ADM, Ins_PCA_ADM, Ins_dose_mean_ADM,
                                 Ins_dose_sd_ADM, Ins_pct_ADM))
    if (s != tail(id, 1)) latex_rows = c(latex_rows, "\t\\midrule")
  }
  latex_rows = c(latex_rows, "\t\\bottomrule", "\\end{tabular}")
  cat("\n", file, ":\n\n", sep = "")
  cat(latex_rows, sep = "\n")
  writeLines(latex_rows, file)
}

write_table(1:4, "results/OC_fixed_insert_interior_table.tex")
write_table(5:6, "results/OC_fixed_insert_boundary_table.tex")
