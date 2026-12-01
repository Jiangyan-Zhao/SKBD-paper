rm(list = ls())  # clear workspace variables

library(SKBD)

#------------------------------- scenarios ---------------------------------------------

source("scripts/Scenario_shape.R")

cohort_size = 3
n_cohort = 10
n_trial = 1e4
seed = 6
n_scenarios = nrow(Scenario_shape)

dir.create("results", showWarnings = FALSE, recursive = TRUE)


OC_SKBD = OC_KBD = vector("list", n_scenarios)
names(OC_SKBD) = names(OC_KBD) = rownames(Scenario_shape)

PCS_SKBD = PCS_KBD = rep(NA, n_scenarios)
PCA_SKBD = PCA_KBD = rep(NA, n_scenarios)
# Retain the safety metrics returned by get_OC_SKBD().
above_MTD_SKBD = above_MTD_KBD = rep(NA, n_scenarios)
ROD60_SKBD = ROD60_KBD = rep(NA, n_scenarios)


#------------------------------- SKBD --------------------------------------------------

for (s in seq_len(n_scenarios)) {
  # cat("\n=== Now running SKBD scenario", rownames(Scenario_shape)[s], "===\n")
  
  OC_SKBD[[s]] = get_OC_SKBD(target_prob = target_prob[s],
                             tox_prob = Scenario_shape[s, ],
                             n_cohort = n_cohort,
                             cohort_size = cohort_size,
                             # k_left = 0.2, k_right = 0.8,
                             n_trial = n_trial,
                            seed = seed)
  
  PCS_SKBD[s] = OC_SKBD[[s]]$PCS
  
  PCA_SKBD[s] = OC_SKBD[[s]]$PCA
  
  above_MTD_SKBD[s] = OC_SKBD[[s]]$above_MTD
  
  ROD60_SKBD[s] = OC_SKBD[[s]]$ROD60
}

save(OC_SKBD, PCS_SKBD, PCA_SKBD, above_MTD_SKBD, ROD60_SKBD,
     file = "results/SKBD_shape.RData")


#------------------------------- KBD ---------------------------------------------------

for (s in seq_len(n_scenarios)) {
  # cat("\n=== Now running KBD scenario", rownames(Scenario_shape)[s], "===\n")
  
  OC_KBD[[s]] = get_OC_SKBD(target_prob = target_prob[s],
                            tox_prob = Scenario_shape[s, ],
                            n_cohort = n_cohort,
                            cohort_size = cohort_size,
                            shared = FALSE,
                            n_trial = n_trial,
                            seed = seed)
  
  PCS_KBD[s] = OC_KBD[[s]]$PCS
  
  PCA_KBD[s] = OC_KBD[[s]]$PCA
  
  above_MTD_KBD[s] = OC_KBD[[s]]$above_MTD
  
  ROD60_KBD[s] = OC_KBD[[s]]$ROD60
}

save(OC_KBD, PCS_KBD, PCA_KBD, above_MTD_KBD, ROD60_KBD,
     file = "results/KBD_shape.RData")


#------------------------------- summary -----------------------------------------------

OC_SKBD_summary = data.frame(
  Scenario = rownames(Scenario_shape),
  Target = target_prob,
  MTD = true_MTD,
  Curve = curve_shape,
  Method = "SKBD",
  PCS = PCS_SKBD,
  PCA = PCA_SKBD,
  Above_MTD = above_MTD_SKBD,
  ROD = ROD60_SKBD
)

OC_KBD_summary = data.frame(
  Scenario = rownames(Scenario_shape),
  Target = target_prob,
  MTD = true_MTD,
  Curve = curve_shape,
  Method = "Keyboard",
  PCS = PCS_KBD,
  PCA = PCA_KBD,
  Above_MTD = above_MTD_KBD,
  ROD = ROD60_KBD
)

OC_shape = rbind(OC_KBD_summary, OC_SKBD_summary)

OC_shape = OC_shape[
  order(match(OC_shape$Scenario, rownames(Scenario_shape)),
        OC_shape$Method), ]

rownames(OC_shape) = NULL

#------------------------------- difference --------------------------------------------

OC_diff = data.frame(
  Scenario = rownames(Scenario_shape),
  Target = target_prob,
  MTD = true_MTD,
  Curve = curve_shape,
  PCS = PCS_SKBD - PCS_KBD,
  PCA = PCA_SKBD - PCA_KBD,
  Above_MTD = above_MTD_SKBD - above_MTD_KBD,
  ROD = ROD60_SKBD - ROD60_KBD
)


#------------------------------- average by curve shape --------------------------------

# Each target and curve type contains all five MTD locations.
OC_average = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + Curve + Method,
                       data = OC_shape, FUN = mean)

OC_average = OC_average[order(OC_average$Target, OC_average$Curve, OC_average$Method), ]
rownames(OC_average) = NULL

cat("\nAverage operating characteristics by target and curve shape:\n\n")
print(OC_average, digits = 4)

OC_target = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + Method,
                      data = OC_shape, FUN = mean)
OC_curve = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Curve + Method,
                     data = OC_shape, FUN = mean)
OC_overall = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Method,
                       data = OC_shape, FUN = mean)

save(Scenario_shape, target_prob, true_MTD, curve_shape,
     cohort_size, n_cohort, n_trial, seed,
     OC_shape, OC_diff, OC_average, OC_target, OC_curve, OC_overall,
     file = "results/OC_shape.RData")


#------------------------------- LaTeX output ------------------------------------------

cat("\nLaTeX table (Curve & Design & PCS & PCA & Above-MTD & ROD):\n\n")

for (phi in unique(OC_average$Target)) {
  cat(sprintf("\\multicolumn{6}{c}{$\\phi=%.1f$} ", phi), "\\\\", "\n", sep = "")
  cat("\\midrule\n")

  for (shape in unique(OC_average$Curve)) {
    idx = which(OC_average$Target == phi & OC_average$Curve == shape)
    for (i in idx) {
      cat(
        if (OC_average$Method[i] == "Keyboard") shape else "",
        OC_average$Method[i],
        paste(sprintf("%.1f", unlist(OC_average[i, c("PCS", "PCA", "Above_MTD")])),
              collapse = " & "),
        sprintf("%.2f", OC_average$ROD[i]),
        sep = " & "
      )
      cat(" ", "\\\\", "\n", sep = "")
    }
    if (shape != tail(unique(OC_average$Curve), 1)) cat("\\hdashline\n")
  }
  if (phi != tail(unique(OC_average$Target), 1)) cat("\\midrule\n")
}
