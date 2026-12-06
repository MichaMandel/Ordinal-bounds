# ------------------------------------------------------------
# m-out-of-n bootstrap inference for the stroke-data bounds
# ------------------------------------------------------------
#
# This script reproduces the marginal analysis used in the paper and
# constructs one-sided 95% bootstrap confidence limits for every bound
# reported in the local-DTD table.
#
# Bootstrap scheme:
#   * Treatment and control arms are resampled separately.
#   * In each arm, m = round(2 * sqrt(n)).
#   * Because only category counts are needed, resampling individuals
#     with replacement is implemented equivalently by a multinomial draw
#     from the empirical distribution in that arm.
#   * Every bootstrap replicate is analyzed with the same
#     analyze_ordinal_marginals() function used for the point estimates.
#
# Confidence limits:
#   * lower-bound estimators: 5th percentile = one-sided 95% lower CL
#   * upper-bound estimators: 95th percentile = one-sided 95% upper CL
#
# Thus the script gives uncertainty for the ENDPOINTS of the identified
# intervals. It is not constructing a joint 95% confidence region for
# (eta, tau) or simultaneous confidence intervals across all DTD sets.
# ------------------------------------------------------------

# The function file should be in the same working directory.
source("analyze_ordinal_marginals.R")

# ------------------------------------------------------------
# 1. Stroke data
# ------------------------------------------------------------

# Data from Table S5 of the supplementary appendix.
# mRS 0 and 1 are combined because of small counts.
trt  <- c(27, 49, 43, 52, 13, 49)
ctrl <- c(16, 35, 44, 81, 32, 59)

# Reverse order so that a larger ordinal level means a better outcome.
trt.ord  <- trt[6:1]
ctrl.ord <- ctrl[6:1]

n.trt  <- sum(trt.ord)
n.ctrl <- sum(ctrl.ord)

p.trt  <- trt.ord / n.trt
p.ctrl <- ctrl.ord / n.ctrl

# Point estimates used in the paper.
res <- analyze_ordinal_marginals(
  p1 = p.trt,
  p0 = p.ctrl
)

# ------------------------------------------------------------
# 2. m-out-of-n choices
# ------------------------------------------------------------

m.trt  <- round(2 * sqrt(n.trt))
m.ctrl <- round(2 * sqrt(n.ctrl))

cat("Treatment arm: n =", n.trt, ", m =", m.trt, "\n")
cat("Control arm:   n =", n.ctrl, ", m =", m.ctrl, "\n")

# ------------------------------------------------------------
# 3. Bootstrap
# ------------------------------------------------------------

B <- 10000
set.seed(20261116)

n.DTD <- nrow(res$local_DTD_bounds)
DTD.labels <- res$local_DTD_bounds$assume_DTD_for

# One row per bootstrap sample; one column per DTD set.
boot.eta.L <- matrix(NA_real_, nrow = B, ncol = n.DTD)
boot.eta.U <- matrix(NA_real_, nrow = B, ncol = n.DTD)
boot.tau.L <- matrix(NA_real_, nrow = B, ncol = n.DTD)
boot.tau.U <- matrix(NA_real_, nrow = B, ncol = n.DTD)

colnames(boot.eta.L) <- DTD.labels
colnames(boot.eta.U) <- DTD.labels
colnames(boot.tau.L) <- DTD.labels
colnames(boot.tau.U) <- DTD.labels

for (b in seq_len(B)) {

  # Resampling with replacement within each arm.  For grouped categorical
  # data this multinomial draw is exactly equivalent to sampling m subjects
  # with replacement from the observed subjects in that arm.
  trt.star <- as.vector(
    rmultinom(1, size = m.trt, prob = p.trt)
  )

  ctrl.star <- as.vector(
    rmultinom(1, size = m.ctrl, prob = p.ctrl)
  )

  p.trt.star  <- trt.star / m.trt
  p.ctrl.star <- ctrl.star / m.ctrl

  res.star <- analyze_ordinal_marginals(
    p1 = p.trt.star,
    p0 = p.ctrl.star
  )

  dtd.star <- res.star$local_DTD_bounds

  boot.eta.L[b, ] <- dtd.star$eta_lower_open
  boot.eta.U[b, ] <- dtd.star$eta_upper_closed
  boot.tau.L[b, ] <- dtd.star$tau_lower_closed
  boot.tau.U[b, ] <- dtd.star$tau_upper_open
}

# ------------------------------------------------------------
# 4. One-sided 95% confidence limits
# ------------------------------------------------------------

# For a lower bound L, report a lower confidence limit for L.
eta.L.LCL <- apply(
  boot.eta.L, 2, quantile,
  probs = 0.05, na.rm = TRUE, names = FALSE
)

tau.L.LCL <- apply(
  boot.tau.L, 2, quantile,
  probs = 0.05, na.rm = TRUE, names = FALSE
)

# For an upper bound U, report an upper confidence limit for U.
eta.U.UCL <- apply(
  boot.eta.U, 2, quantile,
  probs = 0.95, na.rm = TRUE, names = FALSE
)

tau.U.UCL <- apply(
  boot.tau.U, 2, quantile,
  probs = 0.95, na.rm = TRUE, names = FALSE
)

point <- res$local_DTD_bounds

bootstrap_CI_table <- data.frame(
  DTD_set = point$assume_DTD_for,

  eta_L = point$eta_lower_open,
  eta_L_95_LCL = eta.L.LCL,

  eta_U = point$eta_upper_closed,
  eta_U_95_UCL = eta.U.UCL,

  tau_L = point$tau_lower_closed,
  tau_L_95_LCL = tau.L.LCL,

  tau_U = point$tau_upper_open,
  tau_U_95_UCL = tau.U.UCL,

  check.names = FALSE
)

# Display rounded results.
bootstrap_CI_table_round <- bootstrap_CI_table
num.cols <- vapply(bootstrap_CI_table_round, is.numeric, logical(1))
bootstrap_CI_table_round[num.cols] <- lapply(
  bootstrap_CI_table_round[num.cols],
  round,
  digits = 3
)

print(bootstrap_CI_table_round, row.names = FALSE)

# ------------------------------------------------------------
# 5. Optional compact table: confidence interval for each identified set
# ------------------------------------------------------------
#
# For each assumed DTD set, the point-identified interval is [L, U].
# The following table enlarges it using the one-sided 95% confidence
# limits for its endpoints.  These are endpoint-wise 95% limits, not a
# simultaneous 95% confidence interval for the partially identified
# causal parameter.

bootstrap_interval_table <- data.frame(
  DTD_set = point$assume_DTD_for,
  eta_point_L = point$eta_lower_open,
  eta_point_U = point$eta_upper_closed,
  eta_95_LCL = eta.L.LCL,
  eta_95_UCL = eta.U.UCL,
  tau_point_L = point$tau_lower_closed,
  tau_point_U = point$tau_upper_open,
  tau_95_LCL = tau.L.LCL,
  tau_95_UCL = tau.U.UCL,
  check.names = FALSE
)

bootstrap_interval_table_round <- bootstrap_interval_table
num.cols <- vapply(bootstrap_interval_table_round, is.numeric, logical(1))
bootstrap_interval_table_round[num.cols] <- lapply(
  bootstrap_interval_table_round[num.cols],
  round,
  digits = 3
)

# Uncomment to print the compact interval table.
# print(bootstrap_interval_table_round, row.names = FALSE)

# ------------------------------------------------------------
# 6. Save bootstrap results if desired
# ------------------------------------------------------------
#
# write.csv(
#   bootstrap_CI_table_round,
#   "stroke_m_out_of_n_bootstrap_CI.csv",
#   row.names = FALSE
# )
#
# saveRDS(
#   list(
#     B = B,
#     n.trt = n.trt,
#     n.ctrl = n.ctrl,
#     m.trt = m.trt,
#     m.ctrl = m.ctrl,
#     point_estimates = res,
#     bootstrap_CI_table = bootstrap_CI_table,
#     boot_eta_L = boot.eta.L,
#     boot_eta_U = boot.eta.U,
#     boot_tau_L = boot.tau.L,
#     boot_tau_U = boot.tau.U
#   ),
#   "stroke_m_out_of_n_bootstrap_results.rds"
# )
