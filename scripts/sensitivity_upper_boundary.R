rm(list = ls())  # clear workspace variables

library(SKBD)

#------------------------------- Scenario -----------------------------------------------

target_prob = 0.3
dose_set = c(5, 10, 20, 35, 50)

Emax_para = function(d, p) {
  gamma = (log(1-p[1]) - log(p[1]) -
             log(1-p[2]) + log(p[2])) /
    (log(d[2]) - log(d[1]))

  EC50 = exp((log(1-p[1]) - log(p[1])) / gamma +
               log(d[1]))

  return(c(gamma, EC50))
}

para = Emax_para(c(35, 50), c(0.15, 0.20))
gamma = para[1]
EC50 = para[2]

tox_fun = function(d) {
  d^gamma / (d^gamma + EC50^gamma)
}

tox_prob = tox_fun(dose_set)

MTD = exp(log(EC50) +
            (log(target_prob) - log(1-target_prob)) / gamma)

#------------------------------- Simulation settings ------------------------------------

cohort_size = 3
n_cohort = 10
n_trial = 1e4
seed = 6

upper_rules = c("1.5x", "2x", "half_gap")

upper_boundary_dose = c(
  1.5 * tail(dose_set, 1),
  2 * tail(dose_set, 1),
  tail(dose_set, 1) + 0.5 * diff(tail(dose_set, 2))
)

names(upper_boundary_dose) = upper_rules

upper_boundary_tox_prob = tox_fun(upper_boundary_dose)

cat("\nUpper-boundary doses and true toxicity probabilities:\n")
print(data.frame(
  Rule = upper_rules,
  Dose = as.numeric(upper_boundary_dose),
  Toxicity = as.numeric(upper_boundary_tox_prob)
))

# Require the revised SKBD implementation.
required_args = c("upper_boundary_rule", "tox_fun")

if (!all(required_args %in%
         names(formals(SKBD::get_OC_Insert_SKBD)))) {
  stop("Update SKBD to a version supporting upper_boundary_rule and tox_fun.")
}

dir.create("results", showWarnings = FALSE)

#------------------------------- Ins-SKBD -----------------------------------------------

OC_upper = vector("list", length(upper_rules))
names(OC_upper) = upper_rules

PCS_upper = PCA_upper =
  matrix(NA, length(upper_rules), length(dose_set))

rownames(PCS_upper) = rownames(PCA_upper) = upper_rules

Ins_PCS_upper = Ins_PCA_upper =
  Ins_dose_mean_upper = Ins_dose_sd_upper =
  Ins_pct_upper = rep(NA, length(upper_rules))

for (i in seq_along(upper_rules)) {

  rule = upper_rules[i]

  cat("\n=== Upper-boundary rule:", rule, "===\n")

  OC_upper[[rule]] = get_OC_Insert_SKBD(
    target_prob = target_prob,
    tox_prob = tox_prob,
    dose_set = dose_set,
    n_cohort = n_cohort,
    cohort_size = cohort_size,
    C1 = 0.6,
    C2 = 0.6,
    k_left = 0.2,
    k_right = 0.8,
    n_trial = n_trial,
    seed = seed,
    upper_boundary_rule = rule,
    tox_fun = tox_fun
  )

  if (!all(c("sel_pct_prespec", "pts_pct_prespec",
             "insertion") %in% names(OC_upper[[rule]]))) {
    stop("Unexpected output from get_OC_Insert_SKBD().")
  }

  PCS_upper[i, ] = OC_upper[[rule]]$sel_pct_prespec
  PCA_upper[i, ] = OC_upper[[rule]]$pts_pct_prespec

  OC_ins = OC_upper[[rule]]$insertion

  Ins_PCS_upper[i] = OC_ins$sel_pct
  Ins_PCA_upper[i] = OC_ins$pts_pct
  Ins_dose_mean_upper[i] = OC_ins$dose_mean
  Ins_dose_sd_upper[i] = OC_ins$dose_sd
  Ins_pct_upper[i] = OC_ins$trial_pct
}

#------------------------------- Save results --------------------------------------------

SKBD_version = as.character(packageVersion("SKBD"))

save(OC_upper, PCS_upper, PCA_upper,
     Ins_PCS_upper, Ins_PCA_upper,
     Ins_dose_mean_upper, Ins_dose_sd_upper,
     Ins_pct_upper, upper_rules, upper_boundary_dose,
     upper_boundary_tox_prob,
     target_prob, tox_prob, dose_set, MTD,
     gamma, EC50,
     cohort_size, n_cohort, n_trial, seed, SKBD_version,
     file = "results/OC_insert_upper_boundary_sensitivity.RData")

#------------------------------- LaTeX output --------------------------------------------

format_num = function(x, digits = 2) {
  ifelse(is.finite(x),
         sprintf(paste0("%.", digits, "f"), x), "NA")
}

format_par = function(x) {
  ifelse(is.finite(x),
         paste0("(", format_num(x), ")"), "NA")
}

format_row = function(values) {
  paste0("\t", paste(values, collapse = " & "), " \\\\")
}

latex_rows = c(
  "\\begin{tabular}{llrrrrrrrr}",
  "\t\\toprule",
  format_row(c("Rule", "",
               "\\multicolumn{5}{c}{Prespecified dose}",
               "\\multicolumn{3}{c}{Added dose}")),
  "\t\\cmidrule(lr){3-7}\\cmidrule(lr){8-10}",
  format_row(paste0("\\multicolumn{10}{c}{Scenario 6 (upper-boundary insertion), MTD = ",
                    format_num(MTD, 1), "}")),
  format_row(c("", "Toxicity", format_num(tox_prob),
               "Mean", "\\% Sel", "\\% Modification")),
  format_row(c("", "Dose (mg)", format_num(dose_set),
               "(SD)", "(\\% Pts)", "")),
  "\t\\cmidrule(lr){1-10}"
)

for (i in seq_along(upper_rules)) {

  rule_label = paste0(
    upper_rules[i], " (",
    format_num(upper_boundary_dose[i], 1), " mg)"
  )

  latex_rows = c(
    latex_rows,
    format_row(c(rule_label, "\\% Sel",
                 format_num(PCS_upper[i, ]),
                 format_num(Ins_dose_mean_upper[i]),
                 format_num(Ins_PCS_upper[i]),
                 format_num(Ins_pct_upper[i]))),

    format_row(c("", "\\% pts",
                 format_num(PCA_upper[i, ]),
                 format_par(Ins_dose_sd_upper[i]),
                 format_par(Ins_PCA_upper[i]),
                 ""))
  )

  if (i < length(upper_rules)) {
    latex_rows = c(latex_rows, "\t\\midrule")
  }
}

latex_rows = c(latex_rows, "\t\\bottomrule", "\\end{tabular}")

table_file = "results/OC_insert_upper_boundary_sensitivity_table.tex"

cat("\n", table_file, ":\n\n", sep = "")
cat(latex_rows, sep = "\n")

writeLines(latex_rows, table_file)
