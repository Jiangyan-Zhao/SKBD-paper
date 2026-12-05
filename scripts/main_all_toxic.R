rm(list = ls())  # clear workspace variables

library(SKBD)

#------------------------------- scenarios ---------------------------------------------

# No acceptable dose: the lowest toxicity probability exceeds the target key.
Scenario = rbind(
  T1 = c(0.26, 0.36, 0.46, 0.56, 0.66),
  T2 = c(0.40, 0.50, 0.60, 0.70, 0.80),
  T3 = c(0.36, 0.46, 0.56, 0.66, 0.76),
  T4 = c(0.50, 0.60, 0.70, 0.80, 0.90)
)

target_prob = c(0.2, 0.2, 0.3, 0.3)
cohort_size = 3
n_cohort = 10
n_trial = 1e4
n_scenarios = nrow(Scenario)

stopifnot(all(Scenario[, 1] > target_prob + formals(get_OC_SKBD)$margin_right))

OC_SKBD = OC_KBD = vector("list", n_scenarios)
No_MTD_SKBD = No_MTD_KBD = rep(NA_real_, n_scenarios)
ETR_SKBD = ETR_KBD = rep(NA_real_, n_scenarios)
MSS_SKBD = MSS_KBD = rep(NA_real_, n_scenarios)
n_DLT_SKBD = n_DLT_KBD = rep(NA_real_, n_scenarios)

#------------------------------- SKBD --------------------------------------------------

for (s in seq_len(n_scenarios)) {
  OC_SKBD[[s]] = get_OC_SKBD(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                             n_cohort = n_cohort, cohort_size = cohort_size,
                             n_trial = n_trial)

  if (!all(c("select_percent", "earlystop_percent", "n_patient_mean", "n_DLT") %in%
           names(OC_SKBD[[s]]))) {
    stop("Update SKBD to a version that returns early termination metrics.")
  }

  No_MTD_SKBD[s] = tail(OC_SKBD[[s]]$select_percent, 1)
  ETR_SKBD[s] = OC_SKBD[[s]]$earlystop_percent
  MSS_SKBD[s] = OC_SKBD[[s]]$n_patient_mean
  n_DLT_SKBD[s] = OC_SKBD[[s]]$n_DLT
}

#------------------------------- KBD ---------------------------------------------------

for (s in seq_len(n_scenarios)) {
  OC_KBD[[s]] = get_OC_SKBD(target_prob = target_prob[s], tox_prob = Scenario[s, ],
                            n_cohort = n_cohort, cohort_size = cohort_size,
                            shared = FALSE,
                            n_trial = n_trial)

  No_MTD_KBD[s] = tail(OC_KBD[[s]]$select_percent, 1)
  ETR_KBD[s] = OC_KBD[[s]]$earlystop_percent
  MSS_KBD[s] = OC_KBD[[s]]$n_patient_mean
  n_DLT_KBD[s] = OC_KBD[[s]]$n_DLT
}

#------------------------------- results -----------------------------------------------

OC_all_toxic = data.frame(
  Scenario = rep(rownames(Scenario), each = 2),
  Target = rep(target_prob, each = 2),
  Design = rep(c("Keyboard", "SKBD"), n_scenarios),
  No_MTD = as.vector(rbind(No_MTD_KBD, No_MTD_SKBD)),
  ETR = as.vector(rbind(ETR_KBD, ETR_SKBD)),
  MSS = as.vector(rbind(MSS_KBD, MSS_SKBD)),
  Mean_DLTs = as.vector(rbind(n_DLT_KBD, n_DLT_SKBD))
)

# Under the present definition, PCS equals the no-MTD selection rate.
# With the default stopping rules, early termination implies no MTD selection.
stopifnot(isTRUE(all.equal(No_MTD_SKBD, vapply(OC_SKBD, function(x) x$PCS, numeric(1)))),
          isTRUE(all.equal(No_MTD_KBD, vapply(OC_KBD, function(x) x$PCS, numeric(1)))),
          all(OC_all_toxic$ETR <= OC_all_toxic$No_MTD + 1e-8),
          all(OC_all_toxic$MSS <= n_cohort * cohort_size))

SKBD_version = as.character(packageVersion("SKBD"))
dir.create("results", showWarnings = FALSE, recursive = TRUE)

save(Scenario, target_prob, cohort_size, n_cohort, n_trial, SKBD_version,
     No_MTD_SKBD, ETR_SKBD, MSS_SKBD, n_DLT_SKBD,
     No_MTD_KBD, ETR_KBD, MSS_KBD, n_DLT_KBD, OC_all_toxic,
     file = "results/OC_all_toxic.RData")

#------------------------------- LaTeX output ------------------------------------------

latex_rows = c("\\toprule",
               "Scenario & $\\phi$ & Design & No MTD & ETR & MSS & Mean DLTs \\\\",
               "\\midrule")

for (s in seq_len(n_scenarios)) {
  id = (2*s-1):(2*s)
  for (j in seq_along(id)) {
    i = id[j]
    vals = sprintf("%.2f", unlist(OC_all_toxic[i, c("No_MTD", "ETR", "MSS", "Mean_DLTs")]))
    row = c(if (j == 1) OC_all_toxic$Scenario[i] else "",
            if (j == 1) sprintf("%.1f", OC_all_toxic$Target[i]) else "",
            OC_all_toxic$Design[i], vals)
    latex_rows = c(latex_rows, paste0(paste(row, collapse = " & "), " \\\\"))
  }
  if (s < n_scenarios) {
    latex_rows = c(latex_rows, if (target_prob[s] != target_prob[s+1]) "\\midrule" else "\\hdashline")
  }
}

latex_rows = c(latex_rows, "\\bottomrule")
file = "results/OC_all_toxic_table.tex"

cat("\n", file, ":\n\n", sep = "")
cat(latex_rows, sep = "\n")
writeLines(latex_rows, file)
