#------------------------------- scenarios ---------------------------------------------

Scenario_shape = rbind(
  # Target DLT rate = 0.2
  A1 = c(0.20, 0.55, 0.70, 0.80, 0.85),
  A2 = c(0.08, 0.20, 0.55, 0.70, 0.80),
  A3 = c(0.03, 0.08, 0.20, 0.55, 0.70),
  A4 = c(0.015, 0.03, 0.08, 0.20, 0.55),
  A5 = c(0.005, 0.01, 0.02, 0.03, 0.20),

  F1 = c(0.20, 0.24, 0.28, 0.32, 0.36),
  F2 = c(0.16, 0.20, 0.24, 0.28, 0.32),
  F3 = c(0.12, 0.16, 0.20, 0.24, 0.28),
  F4 = c(0.08, 0.12, 0.16, 0.20, 0.24),
  F5 = c(0.04, 0.08, 0.12, 0.16, 0.20),

  # Target DLT rate = 0.3
  A6 = c(0.30, 0.65, 0.80, 0.90, 0.95),
  A7 = c(0.15, 0.30, 0.65, 0.80, 0.90),
  A8 = c(0.05, 0.15, 0.30, 0.65, 0.80),
  A9 = c(0.025, 0.05, 0.15, 0.30, 0.65),
  A10 = c(0.005, 0.01, 0.02, 0.03, 0.30),

  F6 = c(0.30, 0.34, 0.38, 0.42, 0.46),
  F7 = c(0.26, 0.30, 0.34, 0.38, 0.42),
  F8 = c(0.22, 0.26, 0.30, 0.34, 0.38),
  F9 = c(0.18, 0.22, 0.26, 0.30, 0.34),
  F10 = c(0.14, 0.18, 0.22, 0.26, 0.30)
)

target_prob = rep(c(0.2, 0.3), each = 10)
true_MTD = rep(1:5, 4)
curve_shape = rep(rep(c("Abrupt-jump", "Flat"), each = 5), 2)

# Check scenario definitions and metadata alignment
stopifnot(
  nrow(Scenario_shape) == length(target_prob),
  nrow(Scenario_shape) == length(true_MTD),
  nrow(Scenario_shape) == length(curve_shape),
  all(Scenario_shape > 0 & Scenario_shape < 1),
  all(apply(Scenario_shape, 1, function(p) all(diff(p) > 0))),
  all(Scenario_shape[cbind(seq_len(nrow(Scenario_shape)), true_MTD)] == target_prob)
)
