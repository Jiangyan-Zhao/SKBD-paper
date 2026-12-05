rm(list = ls())  # clear workspace variables

library(SKBD)

#------------------------------- scenarios ---------------------------------------------

source("scripts/Scenario.R")

target_prob = targets
true_MTD = trueMTD
cohort_size = 3
n_cohort = 10
n_trial = 1e4
seed = 6
k_left = 0.2
k_right = 0.8

# All grids are on the standardised dose scale.
# Keep the dose-wise true DLT probabilities unchanged across grids.
Dose_grid = rbind(
  G1 = c(0, 0.25, 0.50, 0.75, 1),
  G2 = c(0, 0.10, 0.30, 0.60, 1),
  G3 = c(0, 0.40, 0.70, 0.90, 1),
  G4 = c(0, 0.25, 0.35, 0.65, 1)
)

grid_type = c(G1 = "Equally spaced", G2 = "Increasing spacing",
              G3 = "Decreasing spacing", G4 = "Locally clustered")
ref_gap = apply(Dose_grid, 1, function(d) min(diff(d)))
gap_ratio = apply(Dose_grid, 1, function(d) max(diff(d)) / min(diff(d)))

n_scenarios = nrow(Scenario)
n_grids = nrow(Dose_grid)
scenario_id = seq_len(n_scenarios)
grid_id = rownames(Dose_grid)

stopifnot(ncol(Scenario) == ncol(Dose_grid),
          length(target_prob) == n_scenarios,
          length(true_MTD) == n_scenarios,
          all(apply(Dose_grid, 1, function(d) all(diff(d) > 0))))

# Use a version of SKBD that supports ESS calibration and user-specified priors.
stopifnot(all(c("dose_set", "ref_gap", "pri_alpha", "pri_beta") %in%
                names(formals(get_OC_SKBD))))
SKBD_version = as.character(packageVersion("SKBD"))
SKBD_remote_sha = packageDescription("SKBD")$RemoteSha

dir.create("results", showWarnings = FALSE, recursive = TRUE)


#------------------------------- SKBD --------------------------------------------------

OC_SKBD = setNames(vector("list", n_grids), grid_id)
PCS_SKBD = PCA_SKBD = above_MTD_SKBD = ROD60_SKBD =
  matrix(NA_real_, nrow = n_scenarios, ncol = n_grids,
         dimnames = list(scenario_id, grid_id))

for (g in seq_len(n_grids)) {
  OC_SKBD[[g]] = vector("list", n_scenarios)
  cat("\n=== Now running SKBD:", grid_id[g], grid_type[g], "===\n")

  for (s in scenario_id) {
    OC_SKBD[[g]][[s]] = get_OC_SKBD(target_prob = target_prob[s],
                                   tox_prob = Scenario[s, ],
                                   dose_set = Dose_grid[g, ],
                                   n_cohort = n_cohort,
                                   cohort_size = cohort_size,
                                   k_left = k_left, k_right = k_right,
                                   ref_gap = ref_gap[g],
                                   pri_alpha = 1, pri_beta = 1,
                                   n_trial = n_trial, seed = seed)

    PCS_SKBD[s, g] = OC_SKBD[[g]][[s]]$PCS
    PCA_SKBD[s, g] = OC_SKBD[[g]][[s]]$PCA
    above_MTD_SKBD[s, g] = OC_SKBD[[g]][[s]]$above_MTD
    ROD60_SKBD[s, g] = OC_SKBD[[g]][[s]]$ROD60
  }
}

save(OC_SKBD, PCS_SKBD, PCA_SKBD, above_MTD_SKBD, ROD60_SKBD,
     Dose_grid, ref_gap, grid_type, gap_ratio, SKBD_version, SKBD_remote_sha,
     file = "results/SKBD_spacing.RData")


#------------------------------- KBD ---------------------------------------------------

# Keyboard uses dose indices, not numerical dose spacing.
# Hence only one simulation per toxicity scenario is required.
OC_KBD = vector("list", n_scenarios)
PCS_KBD = PCA_KBD = above_MTD_KBD = ROD60_KBD = rep(NA_real_, n_scenarios)

for (s in scenario_id) {
  OC_KBD[[s]] = get_OC_SKBD(target_prob = target_prob[s],
                            tox_prob = Scenario[s, ],
                            dose_set = Dose_grid["G1", ],
                            n_cohort = n_cohort,
                            cohort_size = cohort_size,
                            shared = FALSE,
                            pri_alpha = 1, pri_beta = 1,
                            n_trial = n_trial, seed = seed)

  PCS_KBD[s] = OC_KBD[[s]]$PCS
  PCA_KBD[s] = OC_KBD[[s]]$PCA
  above_MTD_KBD[s] = OC_KBD[[s]]$above_MTD
  ROD60_KBD[s] = OC_KBD[[s]]$ROD60
}

save(OC_KBD, PCS_KBD, PCA_KBD, above_MTD_KBD, ROD60_KBD,
     SKBD_version, SKBD_remote_sha, file = "results/KBD_spacing.RData")


#------------------------------- summary -----------------------------------------------

OC_KBD_summary = data.frame(
  Scenario = scenario_id, Target = target_prob, MTD = true_MTD,
  Grid = "All grids", Method = "Keyboard",
  PCS = PCS_KBD, PCA = PCA_KBD,
  Above_MTD = above_MTD_KBD, ROD = ROD60_KBD
)

OC_SKBD_summary = do.call(rbind, lapply(seq_len(n_grids), function(g) {
  data.frame(
    Scenario = scenario_id, Target = target_prob, MTD = true_MTD,
    Grid = grid_id[g], Method = "SKBD",
    PCS = PCS_SKBD[, g], PCA = PCA_SKBD[, g],
    Above_MTD = above_MTD_SKBD[, g], ROD = ROD60_SKBD[, g]
  )
}))

OC_spacing = rbind(OC_KBD_summary, OC_SKBD_summary)
grid_order = c("All grids", grid_id)
OC_spacing = OC_spacing[order(OC_spacing$Scenario,
                              match(OC_spacing$Grid, grid_order)), ]
rownames(OC_spacing) = NULL


#------------------------------- differences -------------------------------------------

# Differences relative to Keyboard and to equally spaced SKBD (G1).
metric_names = c("PCS", "PCA", "Above_MTD", "ROD")
OC_diff_KBD = OC_diff_G1 = OC_SKBD_summary
KBD_ref = OC_KBD_summary[match(OC_SKBD_summary$Scenario,
                               OC_KBD_summary$Scenario), metric_names]
G1_ref = OC_SKBD_summary[OC_SKBD_summary$Grid == "G1", ]
G1_ref = G1_ref[match(OC_SKBD_summary$Scenario, G1_ref$Scenario), metric_names]
OC_diff_KBD[metric_names] = OC_SKBD_summary[metric_names] - KBD_ref
OC_diff_G1[metric_names] = OC_SKBD_summary[metric_names] - G1_ref
rownames(OC_diff_KBD) = rownames(OC_diff_G1) = NULL


#------------------------------- average by target and grid ----------------------------

OC_average = aggregate(cbind(PCS, PCA, Above_MTD, ROD) ~ Target + Grid + Method,
                       data = OC_spacing, FUN = mean)
OC_average = OC_average[order(OC_average$Target,
                              match(OC_average$Grid, grid_order)), ]
rownames(OC_average) = NULL

cat("\nAverage operating characteristics by target and dose grid:\n\n")
print(OC_average, digits = 4)

save(Scenario, target_prob, true_MTD, Dose_grid, grid_type, ref_gap, gap_ratio,
     cohort_size, n_cohort, n_trial, seed, k_left, k_right,
     SKBD_version, SKBD_remote_sha,
     OC_spacing, OC_diff_KBD, OC_diff_G1, OC_average,
     file = "results/OC_spacing.RData")


#------------------------------- LaTeX output ------------------------------------------

cat("\nLaTeX table (Grid & Design & PCS & PCA & Above-MTD & ROD):\n\n")

for (phi in unique(OC_average$Target)) {
  cat(sprintf("\\multicolumn{6}{c}{$\\phi=%.1f$} ", phi), "\\\\", "\n", sep = "")
  cat("\\midrule\n")

  for (i in which(OC_average$Target == phi)) {
    g = OC_average$Grid[i]
    grid_label = if (g == "All grids") g else paste0(g, ": ", grid_type[g])
    cat(grid_label,
        OC_average$Method[i],
        paste(sprintf("%.1f", unlist(OC_average[i, c("PCS", "PCA", "Above_MTD")])),
              collapse = " & "),
        sprintf("%.2f", OC_average$ROD[i]), sep = " & ")
    cat(" ", "\\\\", "\n", sep = "")
  }
  if (phi != tail(unique(OC_average$Target), 1)) cat("\\midrule\n")
}
