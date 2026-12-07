rm(list = ls())  # clear workspace variables

library(parallel)

#------------------------------- random scenario simulation ---------------------------
run_random = function(n_dose, target_prob, n_cohort = 10, cohort_size = 3,
                      n_scenarios = 1000, n_trial = 1e4) {
  library(SKBD)

  #-------------------------- generate the random scenarios------------------------------
  tag = sprintf("J%dp%02d", n_dose, as.integer(round(10 * target_prob)))
  cat("\n===", tag, "===\n")
  scenarios = PUA(1:n_dose, target_prob, n_scenarios)

  pdf(paste0("figures/rand_scen_", tag, ".pdf"), width=12, height=6)
  par(ps = 15, mfrow = c(1, 2), family="serif")
  matplot(t(scenarios[1:20,]), type = "l", lty = 1,
          xlab = "dose level", ylab = "toxicity probability",
          main = "(a) dose-toxicity curves")
  abline(h = target_prob, lty = 2)
  boxplot(scenarios, xlab = "dose level", ylab = "toxicity probability",
          main = "(b) toxicity distribution")
  dev.off()
  #--------------------------------------------------------------------------------------

  PCS_SKBD = PCS_KBD = rep(NA, n_scenarios)
  PCA_SKBD = PCA_KBD = rep(NA, n_scenarios)
  above_MTD_SKBD = above_MTD_KBD = rep(NA, n_scenarios)
  ROD60_SKBD = ROD60_KBD = rep(NA, n_scenarios)

  #------------------------------- SKBD --------------------------------------------------
  for (s in 1:n_scenarios) {
    if(s %% 100 == 1){
      cat("\n", tag, "SKBD: scenario", s, "\n")
    }
    OC = get_OC_SKBD(target_prob = target_prob, tox_prob = scenarios[s, ],
                     n_cohort = n_cohort, cohort_size = cohort_size,
                     n_trial = n_trial)
    PCS_SKBD[s] = OC$PCS

    PCA_SKBD[s] = OC$PCA

    above_MTD_SKBD[s] = OC$above_MTD

    ROD60_SKBD[s] = OC$ROD60
  }
  rm(OC)

  OC_SKBD_summary = c(
    mean(PCS_SKBD), mean(PCA_SKBD),
    mean(above_MTD_SKBD), mean(ROD60_SKBD))

  cat("OC_SKBD summary: \n\n")
  cat(sprintf("%.1f", OC_SKBD_summary), sep = " & ")
  cat("\n")

  #------------------------------- KBD --------------------------------------------------
  for (s in 1:n_scenarios) {
    if(s %% 100 == 1){
      cat("\n", tag, "Keyboard: scenario", s, "\n")
    }
    OC = get_OC_SKBD(target_prob = target_prob, tox_prob = scenarios[s, ],
                     n_cohort = n_cohort, cohort_size = cohort_size,
                     shared = FALSE,
                     n_trial = n_trial)
    PCS_KBD[s] = OC$PCS

    PCA_KBD[s] = OC$PCA

    above_MTD_KBD[s] = OC$above_MTD

    ROD60_KBD[s] = OC$ROD60
  }
  rm(OC)

  OC_KBD_summary = c(
    mean(PCS_KBD), mean(PCA_KBD),
    mean(above_MTD_KBD), mean(ROD60_KBD))

  cat("OC_KBD summary: \n\n")
  cat(sprintf("%.1f", OC_KBD_summary), sep = " & ")
  cat("\n")

  #------------------------------- save results ----------------------------------------
  OC_result = data.frame(
    PCS = PCS_SKBD - PCS_KBD,
    PCA = PCA_SKBD - PCA_KBD,
    above_MTD = above_MTD_SKBD - above_MTD_KBD,
    ROD = ROD60_SKBD - ROD60_KBD,
    PCS_SKBD = PCS_SKBD, PCS_KBD = PCS_KBD,
    PCA_SKBD = PCA_SKBD, PCA_KBD = PCA_KBD,
    above_MTD_SKBD = above_MTD_SKBD, above_MTD_KBD = above_MTD_KBD,
    ROD_SKBD = ROD60_SKBD, ROD_KBD = ROD60_KBD
  )

  SKBD_version = as.character(packageVersion("SKBD"))
  SKBD_remote_sha = packageDescription("SKBD")$RemoteSha

  OC_name = paste0("OC_", tag)
  assign(OC_name, OC_result)
  save(list = c(OC_name, "OC_SKBD_summary", "OC_KBD_summary",
                "scenarios", "n_dose", "target_prob", "n_cohort", "cohort_size",
                "n_scenarios", "n_trial", "SKBD_version", "SKBD_remote_sha"),
       file = paste0("results/", OC_name, ".RData"))

  #------------------------------- summary of differences -------------------------------
  x = OC_result$ROD
  list(SKBD = OC_SKBD_summary,
       Keyboard = OC_KBD_summary,
       Difference = colMeans(OC_result[1:4]),
       ROD = c(Min = min(x), Max = max(x),
               Lower = sum(x < -1e-10),
               Equal = sum(abs(x) <= 1e-10),
               Higher = sum(x > 1e-10)))
}

#------------------------------- parallel simulation ---------------------------------
settings = data.frame(n_dose = c(5, 5, 6, 6),
                      target_prob = c(0.2, 0.3, 0.2, 0.3))

cl = makeCluster(4, outfile = "")
OC_summary = tryCatch({
  parLapply(cl, seq_len(nrow(settings)), function(i, settings, run_random) {
    run_random(settings$n_dose[i], settings$target_prob[i])
  }, settings = settings, run_random = run_random)
}, finally = {
  stopCluster(cl)
})

PCS = c(
  mean(OC_J5p02$PCS_SKBD),
  mean(OC_J5p03$PCS_SKBD),
  mean(OC_J6p02$PCS_SKBD),
  mean(OC_J6p03$PCS_SKBD)
)

sprintf("%.1f", PCS)

names(OC_summary) = c("J5p02", "J5p03", "J6p02", "J6p03")
cat("\nAverage differences (SKBD - Keyboard):\n")
print(do.call(rbind, lapply(OC_summary, function(OC) OC$Difference)))
cat("\nROD comparison:\n")
print(do.call(rbind, lapply(OC_summary, function(OC) OC$ROD)))

#------------------------------- plot -------------------------------------------------
source("scripts/main_random_plot.R")
