rm(list = ls())

library(SKBD)

#--------------------------------------------------------------------#
#                 Scenario 16 of the KBD paper                       #
#--------------------------------------------------------------------#

target_prob = 0.3
cohort_size = 3
n_cohort = 10
n_dose = 5

# Observed DLT outcomes (one cohort per line)
DLT = c(0, 0, 0,
        1, 0, 0,
        0, 0, 0,
        1, 0, 0,
        0, 0, 0,
        1, 1, 0,
        1, 0, 0,
        1, 0, 0,
        1, 0, 0,
        1, 0, 0)

#--------------------------- Dose paths -------------------------------
# Replay the same cohort outcomes using the package's decision table.
replay_path = function(shared = TRUE) {
  d = 1
  y = n = rep(0, n_dose)
  is_eliminated = rep(FALSE, n_dose)
  path = rep(NA_integer_, n_cohort)
  for (i in seq_len(n_cohort)) {
    path[i] = d
    id = ((i-1)*cohort_size+1):(i*cohort_size)
    y[d] = y[d] + sum(DLT[id])
    n[d] = n[d] + cohort_size

    boundary = if (shared) {
      get_boundary_SKBD(target_prob = target_prob, d = d, y = y, n = n)
    } else {
      get_boundary_SKBD(target_prob = target_prob, d = d, y = y, n = n,
                        shared = FALSE)
    }
    action = boundary$decision_table[y[d] + 1, n[d]]
    if (action == "DU") {
      is_eliminated[d:n_dose] = TRUE
      if (d == 1) break
      d = d - 1
    } else if (action == "E" && d < n_dose) {
      if (!is_eliminated[d + 1]) d = d + 1
    } else if (action == "D" && d > 1) {
      d = d - 1
    }
  }
  path
}

cohort_Path_KBD = replay_path(shared = FALSE)
cohort_Path_SKBD = replay_path()

# Check that the submitted paths are reproduced.
stopifnot(all(cohort_Path_KBD == c(1,2,2,3,3,4,3,4,3,3)),
          all(cohort_Path_SKBD == c(1,2,2,3,3,4,3,3,3,3)))

dose_Path_KBD = rep(cohort_Path_KBD, each = cohort_size)
dose_Path_SKBD = rep(cohort_Path_SKBD, each = cohort_size)
DLT_Path_KBD = DLT_Path_SKBD = DLT

#--------------------------- Interim data -----------------------------
# After cohort 7, both designs have the same observations.
id = 1:(7*cohort_size)
d = 3
stopifnot(all(dose_Path_KBD[id] == dose_Path_SKBD[id]))
n = tabulate(dose_Path_SKBD[id], nbins = n_dose)
y = vapply(seq_len(n_dose), function(j) {
  sum(DLT[id][dose_Path_SKBD[id] == j])
}, numeric(1))
stopifnot(all(y == c(0,1,2,2,0)), all(n == c(3,6,9,3,0)))

#--------------------------- Decision boundaries ----------------------
# Keyboard uses only the current-dose data. Zeroing the other doses
# also preserves its unconditional first-column boundary.
y_KBD = n_KBD = rep(0, n_dose)
y_KBD[d] = y[d]
n_KBD[d] = n[d]

boundary_KBD = get_boundary_SKBD(
  target_prob = target_prob, d = d, y = y_KBD, n = n_KBD,
  shared = FALSE
)

boundary_SKBD = get_boundary_SKBD(
  target_prob = target_prob, d = d, y = y, n = n
)

# Twelve patients have been treated at the other doses.
n_max = n_cohort * cohort_size - sum(n[-d])
Tab_KBD = boundary_KBD$full_boundary_tab[, seq_len(n_max), drop = FALSE]
Tab_SKBD = boundary_SKBD$full_boundary_tab[, seq_len(n_max), drop = FALSE]

stopifnot(all(Tab_KBD[2:4, 9] == c(2,4,5)),
          all(Tab_SKBD[2:4, 9] == c(1,3,6)),
          isTRUE(all.equal(sum(boundary_SKBD$weight * n), as.numeric(n[d]))))

#--------------------------- Table 1 (LaTeX) --------------------------
format_rows = function(tab, header) {
  labels = c(header, "Escalate if \\#DLT $\\le$",
             "De-escalate if \\#DLT $\\ge$", "Eliminate if \\#DLT $\\ge$")
  vapply(seq_len(nrow(tab)), function(i) {
    paste0(paste(c(labels[i], ifelse(is.na(tab[i, ]), "NA", tab[i, ])),
                 collapse = " & "), " \\\\")
  }, character(1))
}

latex_rows = c(
  "\\toprule",
  "\\multicolumn{19}{l}{(a) Keyboard: $\\phi=0.3$, target key $(0.25,0.35)$} \\\\",
  "\\midrule",
  format_rows(Tab_KBD, "Number treated"),
  "\\midrule",
  "\\multicolumn{19}{l}{(b) SKBD: conditional table at $d=3$, $\\phi=0.3$} \\\\",
  "\\multicolumn{19}{l}{\\quad Other-dose data at the interim: $(y,n)=(0,3),(1,6),(2,3),(0,0)$ at doses $1,2,4,5$} \\\\",
  "\\midrule",
  format_rows(Tab_SKBD, "Number treated at dose 3"),
  "\\bottomrule"
)

dir.create("results", showWarnings = FALSE)
writeLines(latex_rows, "results/OC_illustration_table.tex")
cat(latex_rows, sep = "\n")

#--------------------------- Figure 3 ---------------------------------
dir.create("figures", showWarnings = FALSE)

pdf("figures/demo_path.pdf", width=12, height=12)
par(ps=16)
layout(matrix(c(1, 1, 2, 2, 3, 4), nrow = 3, byrow = TRUE), 
       heights = c(1,1,1.5))

#--------------------------- KBD -----------------------------------

plot(1:30, dose_Path_KBD, type = "l", 
     xlim = c(1, 30),
     ylim = c(0.8, 5.2),
     xlab = "Patient entry",
     ylab = "Dose level",
     main = "(a) Dose assignment under Keyboard")
points(1:30, dose_Path_KBD, pch = 21, cex = 2,
       col = "black", bg = ifelse(DLT_Path_KBD, "black", "white"))
rect(xleft = 21.5, ybottom = 0.5, xright = 24.5, ytop = 5.5, 
     col = adjustcolor("grey", alpha.f = 0.4), border = NA)
abline(h = 3, lty = 2)
legend(x=0.5, y=5, legend = c("No DLT", "DLT"), pt.bg = c("white", "black"),
       pch = 21, pt.cex = 1.5, bty = "n")

#--------------------------- SKBD -----------------------------------

plot(1:30, dose_Path_SKBD, type = "l", 
     xlim = c(1, 30),
     ylim = c(0.8, 5.2),
     xlab = "Patient entry",
     ylab = "Dose level",
     main = "(b) Dose assignment under Shared Keyboard")
points(1:30, dose_Path_SKBD, pch = 21, cex = 2,
       col = "black", bg = ifelse(DLT_Path_SKBD, "black", "white"))
rect(xleft = 21.5, ybottom = 0.5, xright = 24.5, ytop = 5.5, 
     col = adjustcolor("grey", alpha.f = 0.4), border = NA)
abline(h = 3, lty = 2)
legend(x=0.5, y=5, legend = c("No DLT", "DLT"), pt.bg = c("white", "black"),
       pch = 21, pt.cex = 1.5, bty = "n")

#--------------------------- KBD posterior -----------------------------------
shape1 = 1 + sum(boundary_KBD$weight * y_KBD)
shape2 = 1 + sum(boundary_KBD$weight * (n_KBD - y_KBD))
curve(expr = dbeta(x, shape1 = shape1, shape2 = shape2),
      from = 0.001, to = 0.999, 
      xlab = "DLT rate", ylab = "Density",
      main = "(c) Posterior under Keyboard after 21 patients")
for(i in 1:10) {
  lines(c(i*0.1-0.05, i*0.1-0.05), 
        c(0, dbeta(i*0.1-0.05, shape1 = shape1, shape2 = shape2)))
}
x_target = c(0.25, seq(0.25, 0.35, 0.01), 0.35)
y_target = c(0, dbeta(seq(0.25, 0.35, 0.01), shape1 = shape1, shape2 = shape2),0)
polygon(x_target, y_target, col = "black")
x_strongest = c(0.15, seq(0.15, 0.25, 0.001), 0.25)
y_strongest = c(0, dbeta(seq(0.15, 0.25, 0.001), shape1 = shape1, shape2 = shape2),0)
polygon(x_strongest, y_strongest, col = "grey")
arrows(x0 = 0.36, y0 = 2.6, x1 = 0.32, y1 = 2.6, length = 0.1, lwd = 1.2)
text(0.44, 2.6, labels = "Target key")
arrows(x0 = 0.12, y0 = 2.8, x1 = 0.16, y1 = 2.8, length = 0.1, lwd = 1.2)
text(0.05, 2.8, labels = "Strongest \n key")

#--------------------------- SKBD posterior -----------------------------------
weight = boundary_SKBD$weight
y_prime = sum(weight * y)
n_prime = sum(weight * n)
shape1 = 1 + y_prime
shape2 = 1 + n_prime - y_prime
curve(expr = dbeta(x, shape1 = shape1, shape2 = shape2),
      from = 0.001, to = 0.999, 
      xlab = "DLT rate", ylab = "Density",
      main = "(d) Posterior under Shared Keyboard after 21 patients")
for(i in 1:10) {
  lines(c(i*0.1-0.05, i*0.1-0.05), 
        c(0, dbeta(i*0.1-0.05, shape1 = shape1, shape2 = shape2)))
}
x_target = c(0.25, seq(0.25, 0.35, 0.001), 0.35)
y_target = c(0, dbeta(seq(0.25, 0.35, 0.001), shape1 = shape1, shape2 = shape2),0)
# The strongest key coincides with the target key.
polygon(x_target, y_target, col = "grey")
arrows(x0 = 0.47, y0 = 2.65, x1 = 0.32, y1 = 2.20,
       length = 0.1, lwd = 1.2)
text(0.58, 2.65, labels = "Target key =\nStrongest key")

dev.off()
