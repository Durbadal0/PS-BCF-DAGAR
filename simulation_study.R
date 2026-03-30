# ==============================================================================
# Simulation Study: PS-BCF-DAGAR Method Verification
# ==============================================================================
#
# This script verifies that the PS-BCF-DAGAR implementation correctly:
#   1. Recovers true propensity scores (Stage 1 with DAGAR)
#   2. Recovers spatial correlation parameter rho (Stage 2)
#   3. Recovers error variance sigma^2 (Stage 2)
#   4. Recovers spatial random effects W (Stage 2)
#   5. Recovers heterogeneous treatment effect tau(X) (BCF)
#   6. Provides valid causal effect estimates with proper coverage
#
# ==============================================================================

rm(list = ls())
set.seed(42)

# Load implementation
source("ps_lnd_dagar.R")

cat("==============================================================================\n")
cat("PS-BCF-DAGAR Simulation Study\n")
cat("==============================================================================\n\n")

# ==============================================================================
# 1. SIMULATION PARAMETERS
# ==============================================================================

cat("1. Setting up simulation parameters...\n")

# Grid parameters for spatial structure
nrow_grid <- 5
ncol_grid <- 6
K <- nrow_grid * ncol_grid  # 30 clusters

# Sample sizes per cluster
n_per_cluster <- 50
n_i_vec <- rep(n_per_cluster, K)
N <- sum(n_i_vec)
cluster_id <- rep(1:K, times = n_i_vec)

cat("   K =", K, "clusters\n")
cat("   N =", N, "total subjects\n")
cat("   n_i =", n_per_cluster, "per cluster\n\n")

# ==============================================================================
# 2. CREATE ADJACENCY MATRIX (Grid)
# ==============================================================================

cat("2. Creating grid adjacency matrix...\n")

create_grid_adjacency <- function(nrow_grid, ncol_grid) {
  K <- nrow_grid * ncol_grid
  A <- matrix(0, K, K)
  for (i in 1:K) {
    r_i <- ceiling(i / ncol_grid)
    c_i <- i - (r_i - 1) * ncol_grid
    if (r_i > 1) {
      j <- (r_i - 2) * ncol_grid + c_i
      A[i, j] <- 1; A[j, i] <- 1
    }
    if (r_i < nrow_grid) {
      j <- r_i * ncol_grid + c_i
      A[i, j] <- 1; A[j, i] <- 1
    }
    if (c_i > 1) {
      j <- (r_i - 1) * ncol_grid + c_i - 1
      A[i, j] <- 1; A[j, i] <- 1
    }
    if (c_i < ncol_grid) {
      j <- (r_i - 1) * ncol_grid + c_i + 1
      A[i, j] <- 1; A[j, i] <- 1
    }
  }
  A
}

adj_matrix <- create_grid_adjacency(nrow_grid, ncol_grid)
n_edges <- sum(adj_matrix) / 2
cat("   Grid:", nrow_grid, "x", ncol_grid, "\n")
cat("   Edges:", n_edges, "\n\n")

# ==============================================================================
# 3. TRUE PARAMETER VALUES
# ==============================================================================

cat("3. Setting true parameter values...\n")

# Stage 1: Propensity score model with DAGAR spatial effects
# Z*_ij = b1(X_ij) + V_i + eps, V ~ DAGAR(rho_ps, tau_v)
rho_ps_true <- 0.5   # PS spatial correlation
tau_v_true <- 2.0     # PS spatial precision

# Stage 2: BCF outcome model with DAGAR
# log(T) = mu(X, e) + tau(X)*Z + W_i + eps
# W ~ DAGAR(rho, tau_w)
rho_true <- 0.6       # Outcome spatial correlation
sigma_true <- 1.2     # Error SD
tau_w_true <- 1.5     # Outcome spatial precision

cat("   PS model: rho_ps =", rho_ps_true, "| tau_v =", tau_v_true, "\n")
cat("   Outcome: rho =", rho_true, "| sigma =", sigma_true,
    "| tau_w =", tau_w_true, "\n\n")

# ==============================================================================
# 4. GENERATE DATA
# ==============================================================================

cat("4. Generating simulated data...\n")

# Generate covariates
X1 <- runif(N, 0, 1)
X2 <- rbeta(N, 2, 5)
X3 <- rbinom(N, 1, 0.6)
X <- cbind(X1, X2, X3)
colnames(X) <- c("X1", "X2", "X3")

# True propensity score function b1(X)
b1_true <- function(x) {
  0.5 * x[1] - 0.3 * x[2] + 0.2 * x[3] + 0.4 * x[1] * x[2]
}

# Generate PS spatial random effects using DAGAR
dagar_ps_true <- create_dagar_precision(adj_matrix, 1:K, rho_ps_true)
Q_ps_true <- dagar_ps_true$Q
Sigma_V <- solve(tau_v_true * Q_ps_true)
V_true <- as.numeric(mvrnorm(1, mu = rep(0, K), Sigma = Sigma_V))

# Generate treatment with spatial effects
ps_linear <- apply(X, 1, b1_true)
true_ps <- pnorm(ps_linear)  # Marginal PS (without spatial effect)
Z_star_latent <- ps_linear + V_true[cluster_id] + rnorm(N)
Z <- as.integer(Z_star_latent > 0)

cat("   Treated (Z=1):", sum(Z == 1), "\n")
cat("   Control (Z=0):", sum(Z == 0), "\n")
cat("   Mean true PS:", round(mean(true_ps), 3), "\n")
cat("   V_true range: [", round(min(V_true), 2), ",", round(max(V_true), 2), "]\n")

# Generate outcome spatial random effects using DAGAR
dagar_true <- create_dagar_precision(adj_matrix, 1:K, rho_true)
Q_true <- dagar_true$Q
Sigma_W <- solve(tau_w_true * Q_true)
W_true <- as.numeric(mvrnorm(1, mu = rep(0, K), Sigma = Sigma_W))

cat("   W_true range: [", round(min(W_true), 2), ",", round(max(W_true), 2), "]\n")
cat("   W_true SD:", round(sd(W_true), 3), "\n")

# True BCF functions
# mu(X, e): prognostic function (no treatment info)
mu_true <- function(x, e) {
  0.5 * x[1] - 0.3 * x[2] + 0.1 * sin(2 * pi * e)
}

# tau(X): heterogeneous treatment effect function
tau_true <- function(x) {
  1.5 + 0.2 * x[1]
}

# Generate survival times: log T = mu(X, e) + tau(X)*Z + W + eps
mu_vec <- numeric(N)
tau_vec <- numeric(N)
for (i in 1:N) {
  mu_vec[i] <- mu_true(X[i, ], true_ps[i])
  tau_vec[i] <- tau_true(X[i, ])
}
log_T <- rnorm(N, mean = mu_vec + tau_vec * Z + W_true[cluster_id], sd = sigma_true)
T_true <- exp(log_T)

# Generate censoring (exponential, ~25% censoring)
rate_censor <- 0.08
C <- rexp(N, rate = rate_censor)
time <- pmin(T_true, C)
status <- as.integer(T_true <= C)

censor_rate <- mean(status == 0)
cat("   Censoring rate:", round(100 * censor_rate, 1), "%\n")
cat("   Median survival time:", round(median(time), 1), "\n")
cat("   True mean tau(X):", round(mean(tau_vec), 3), "\n\n")

# ==============================================================================
# 5. COMPUTE TRUE CERM
# ==============================================================================

cat("5. Computing true CERM values...\n")

# True CERM under BCF:
# mu_1 = mu(X, e) + tau(X) + W, mu_0 = mu(X, e) + W
compute_true_cerm <- function(t_star, x, cluster_idx, e, W_true, sigma) {
  mu_x <- mu_true(x, e)
  tau_x <- tau_true(x)
  w <- W_true[cluster_idx]

  mu_1 <- mu_x + tau_x + w  # treated
  mu_0 <- mu_x + w          # control

  sigma2 <- sigma^2
  log_t <- log(t_star)

  z_1 <- (log_t - mu_1) / sigma
  z_0 <- (log_t - mu_0) / sigma

  RM_1 <- exp(mu_1 + sigma2/2) * pnorm(z_1 - sigma) + t_star * (1 - pnorm(z_1))
  RM_0 <- exp(mu_0 + sigma2/2) * pnorm(z_0 - sigma) + t_star * (1 - pnorm(z_0))

  RM_1 - RM_0
}

t_star_eval <- 50
true_cerm <- numeric(N)
for (i in 1:N) {
  true_cerm[i] <- compute_true_cerm(t_star_eval, X[i,], cluster_id[i],
                                     true_ps[i], W_true, sigma_true)
}

cat("   t* =", t_star_eval, "\n")
cat("   True CERM mean:", round(mean(true_cerm), 3), "\n")
cat("   True CERM range: [", round(min(true_cerm), 2), ",",
    round(max(true_cerm), 2), "]\n\n")

# ==============================================================================
# 6. FIT PS-BCF-DAGAR MODEL
# ==============================================================================

cat("6. Fitting PS-BCF-DAGAR model...\n")
cat("   (This may take a few minutes)\n\n")

fit <- ps_bcf_dagar(
  time = time,
  status = status,
  X = X,
  Z = Z,
  cluster_id = cluster_id,
  adj_matrix = adj_matrix,
  ordering = 1:K,
  n_mcmc_ps = 1500,
  burn_in_ps = 500,
  n_mcmc_out = 2000,
  burn_in_out = 500,
  thin = 5,
  num_tree_ps = 40,
  num_tree_mu = 40,
  num_tree_tau = 20,
  k_mu = 2,
  k_tau = 3,
  verbose = TRUE
)

cat("\n")

# ==============================================================================
# 7. EVALUATE PROPENSITY SCORE RECOVERY (Stage 1)
# ==============================================================================

cat("7. Evaluating propensity score recovery...\n")

e_hat <- fit$e_hat

ps_cor <- cor(e_hat, true_ps)
ps_mae <- mean(abs(e_hat - true_ps))
ps_rmse <- sqrt(mean((e_hat - true_ps)^2))

cat("   Correlation with true PS:", round(ps_cor, 4), "\n")
cat("   MAE:", round(ps_mae, 4), "\n")
cat("   RMSE:", round(ps_rmse, 4), "\n")
cat("   Estimated PS range: [", round(min(e_hat), 3), ",",
    round(max(e_hat), 3), "]\n")
cat("   True PS range: [", round(min(true_ps), 3), ",",
    round(max(true_ps), 3), "]\n")

# PS DAGAR spatial parameters
rho_ps_est <- mean(fit$ps_fit$rho_ps_samples)
tau_v_est <- mean(fit$ps_fit$tau_v_samples)
cat("   PS rho_ps: true =", rho_ps_true, "| est =", round(rho_ps_est, 3), "\n")
cat("   PS tau_v: true =", tau_v_true, "| est =", round(tau_v_est, 3), "\n\n")

# ==============================================================================
# 8. EVALUATE PARAMETER RECOVERY (Stage 2)
# ==============================================================================

cat("8. Evaluating parameter recovery...\n")

# Spatial correlation rho
rho_samples <- fit$out_fit$rho_samples
rho_mean <- mean(rho_samples)
rho_ci <- quantile(rho_samples, c(0.025, 0.975))
rho_covered <- (rho_true >= rho_ci[1]) && (rho_true <= rho_ci[2])

cat("\n   Spatial correlation (rho):\n")
cat("     True:", rho_true, "\n")
cat("     Estimated:", round(rho_mean, 3), "\n")
cat("     95% CI: [", round(rho_ci[1], 3), ",", round(rho_ci[2], 3), "]\n")
cat("     Covered:", rho_covered, "\n")

# Error SD sigma
sigma_samples <- sqrt(fit$out_fit$sigma2_samples)
sigma_mean <- mean(sigma_samples)
sigma_ci <- quantile(sigma_samples, c(0.025, 0.975))
sigma_covered <- (sigma_true >= sigma_ci[1]) && (sigma_true <= sigma_ci[2])

cat("\n   Error SD (sigma):\n")
cat("     True:", sigma_true, "\n")
cat("     Estimated:", round(sigma_mean, 3), "\n")
cat("     95% CI: [", round(sigma_ci[1], 3), ",", round(sigma_ci[2], 3), "]\n")
cat("     Covered:", sigma_covered, "\n")

# Spatial precision tau_w
tau_w_samples <- fit$out_fit$tau_w_samples
tau_w_mean <- mean(tau_w_samples)
tau_w_ci <- quantile(tau_w_samples, c(0.025, 0.975))
tau_w_covered <- (tau_w_true >= tau_w_ci[1]) && (tau_w_true <= tau_w_ci[2])

cat("\n   Spatial precision (tau_w):\n")
cat("     True:", tau_w_true, "\n")
cat("     Estimated:", round(tau_w_mean, 3), "\n")
cat("     95% CI: [", round(tau_w_ci[1], 3), ",", round(tau_w_ci[2], 3), "]\n")
cat("     Covered:", tau_w_covered, "\n")

# ==============================================================================
# 9. EVALUATE RANDOM EFFECTS RECOVERY
# ==============================================================================

cat("\n9. Evaluating spatial random effects recovery...\n")

W_samples <- fit$out_fit$w_samples
W_mean <- colMeans(W_samples)

w_cor <- cor(W_mean, W_true)
w_mae <- mean(abs(W_mean - W_true))
w_rmse <- sqrt(mean((W_mean - W_true)^2))

cat("   Correlation with true W:", round(w_cor, 4), "\n")
cat("   MAE:", round(w_mae, 4), "\n")
cat("   RMSE:", round(w_rmse, 4), "\n")

W_lower <- apply(W_samples, 2, quantile, 0.025)
W_upper <- apply(W_samples, 2, quantile, 0.975)
W_coverage <- mean((W_true >= W_lower) & (W_true <= W_upper))

cat("   Individual W coverage (target 95%):", round(100 * W_coverage, 1), "%\n")

# ==============================================================================
# 9b. EVALUATE TREATMENT EFFECT FUNCTION tau(X)
# ==============================================================================

cat("\n9b. Evaluating treatment effect function tau(X) recovery...\n")

tau_est <- colMeans(fit$out_fit$tau_samples)
tau_cor <- cor(tau_est, tau_vec)
tau_mae <- mean(abs(tau_est - tau_vec))
tau_bias <- mean(tau_est) - mean(tau_vec)

cat("   True mean tau(X):", round(mean(tau_vec), 3), "\n")
cat("   Estimated mean tau(X):", round(mean(tau_est), 3), "\n")
cat("   Correlation with true tau(X):", round(tau_cor, 4), "\n")
cat("   MAE:", round(tau_mae, 4), "\n")
cat("   Mean bias:", round(tau_bias, 4), "\n\n")

# ==============================================================================
# 10. EVALUATE CERM ESTIMATION
# ==============================================================================

cat("10. Evaluating CERM estimation...\n")

n_eval <- min(100, N)
eval_idx <- sample(1:N, n_eval)

cerm_est_mean <- numeric(n_eval)
cerm_est_lower <- numeric(n_eval)
cerm_est_upper <- numeric(n_eval)
cerm_true_eval <- numeric(n_eval)

cat("   Computing CERM for", n_eval, "subjects...\n")

for (j in 1:n_eval) {
  i <- eval_idx[j]

  cerm_result <- estimate_cerm(
    t_star = t_star_eval,
    x = X[i, ],
    county_id = cluster_id[i],
    e_hat = fit$e_hat[i],
    fit = fit$out_fit,
    orig_to_internal = fit$orig_to_internal
  )

  cerm_est_mean[j] <- cerm_result$mean
  cerm_est_lower[j] <- cerm_result$lower
  cerm_est_upper[j] <- cerm_result$upper
  cerm_true_eval[j] <- true_cerm[i]
}

cerm_cor <- cor(cerm_est_mean, cerm_true_eval)
cerm_mae <- mean(abs(cerm_est_mean - cerm_true_eval))
cerm_rmse <- sqrt(mean((cerm_est_mean - cerm_true_eval)^2))

cat("\n   CERM estimation quality:\n")
cat("     Correlation with true CERM:", round(cerm_cor, 4), "\n")
cat("     MAE:", round(cerm_mae, 4), "\n")
cat("     RMSE:", round(cerm_rmse, 4), "\n")

cerm_coverage <- mean((cerm_true_eval >= cerm_est_lower) &
                        (cerm_true_eval <= cerm_est_upper))
cat("     95% CI coverage (target 95%):", round(100 * cerm_coverage, 1), "%\n")

cerm_bias <- mean(cerm_est_mean - cerm_true_eval)
cat("     Mean bias:", round(cerm_bias, 4), "\n\n")

# ==============================================================================
# 11. EVALUATE COUNTY-LEVEL ACERM
# ==============================================================================

cat("11. Evaluating county-level ACERM...\n")

true_acerm <- numeric(K)
for (k in 1:K) {
  idx_k <- which(cluster_id == k)
  true_acerm[k] <- mean(true_cerm[idx_k])
}

est_acerm_mean <- numeric(K)
est_acerm_lower <- numeric(K)
est_acerm_upper <- numeric(K)

cat("   Computing ACERM for", K, "clusters...\n")

for (k in 1:K) {
  idx_k <- which(cluster_id == k)
  X_k <- X[idx_k, , drop = FALSE]
  e_hat_k <- fit$e_hat[idx_k]

  acerm_result <- estimate_county_acerm(
    t_star = t_star_eval,
    X_county = X_k,
    county_id = k,
    e_hat_vec = e_hat_k,
    fit = fit$out_fit,
    orig_to_internal = fit$orig_to_internal
  )

  est_acerm_mean[k] <- acerm_result$mean
  est_acerm_lower[k] <- acerm_result$lower
  est_acerm_upper[k] <- acerm_result$upper
}

acerm_cor <- cor(est_acerm_mean, true_acerm)
acerm_mae <- mean(abs(est_acerm_mean - true_acerm))
acerm_coverage <- mean((true_acerm >= est_acerm_lower) &
                         (true_acerm <= est_acerm_upper))

cat("\n   ACERM estimation quality:\n")
cat("     Correlation with true ACERM:", round(acerm_cor, 4), "\n")
cat("     MAE:", round(acerm_mae, 4), "\n")
cat("     95% CI coverage (target 95%):", round(100 * acerm_coverage, 1), "%\n\n")

# ==============================================================================
# 12. SUMMARY REPORT
# ==============================================================================

cat("==============================================================================\n")
cat("SIMULATION STUDY SUMMARY\n")
cat("==============================================================================\n\n")

cat("PASS/FAIL Criteria:\n")
cat("  - PS correlation > 0.8: ", ifelse(ps_cor > 0.8, "PASS", "FAIL"),
    " (", round(ps_cor, 3), ")\n", sep = "")
cat("  - rho covered by 95% CI: ", ifelse(rho_covered, "PASS", "FAIL"), "\n", sep = "")
cat("  - sigma covered by 95% CI: ", ifelse(sigma_covered, "PASS", "FAIL"), "\n", sep = "")
cat("  - W correlation > 0.7: ", ifelse(w_cor > 0.7, "PASS", "FAIL"),
    " (", round(w_cor, 3), ")\n", sep = "")
cat("  - W coverage in [85%, 100%]: ",
    ifelse(W_coverage >= 0.85 && W_coverage <= 1, "PASS", "FAIL"),
    " (", round(100*W_coverage, 1), "%)\n", sep = "")
cat("  - tau(X) correlation > 0.5: ", ifelse(tau_cor > 0.5, "PASS", "FAIL"),
    " (", round(tau_cor, 3), ")\n", sep = "")
cat("  - CERM correlation > 0.7: ", ifelse(cerm_cor > 0.7, "PASS", "FAIL"),
    " (", round(cerm_cor, 3), ")\n", sep = "")
cat("  - CERM coverage in [85%, 100%]: ",
    ifelse(cerm_coverage >= 0.85 && cerm_coverage <= 1, "PASS", "FAIL"),
    " (", round(100*cerm_coverage, 1), "%)\n", sep = "")
cat("  - ACERM coverage in [85%, 100%]: ",
    ifelse(acerm_coverage >= 0.85 && acerm_coverage <= 1, "PASS", "FAIL"),
    " (", round(100*acerm_coverage, 1), "%)\n", sep = "")

tests <- c(
  ps_cor > 0.8,
  rho_covered,
  sigma_covered,
  w_cor > 0.7,
  W_coverage >= 0.85 && W_coverage <= 1,
  tau_cor > 0.5,
  cerm_cor > 0.7,
  cerm_coverage >= 0.85 && cerm_coverage <= 1,
  acerm_coverage >= 0.85 && acerm_coverage <= 1
)
n_pass <- sum(tests)
n_total <- length(tests)

cat("\n")
cat("Overall: ", n_pass, "/", n_total, " tests passed\n", sep = "")

if (n_pass == n_total) {
  cat("\n*** ALL TESTS PASSED - Implementation appears correct! ***\n")
} else {
  cat("\n*** SOME TESTS FAILED - Review implementation ***\n")
}

cat("\n==============================================================================\n")

# ==============================================================================
# 13. SAVE RESULTS
# ==============================================================================

simulation_results <- list(
  # True values
  true_params = list(rho = rho_true, sigma = sigma_true, tau_w = tau_w_true,
                     rho_ps = rho_ps_true, tau_v = tau_v_true),
  true_ps = true_ps,
  true_W = W_true,
  true_V = V_true,
  true_tau = tau_vec,
  true_cerm = true_cerm,
  true_acerm = true_acerm,

  # Estimates
  fit = fit,
  e_hat = e_hat,
  W_mean = W_mean,
  tau_est = tau_est,
  cerm_est = data.frame(mean = cerm_est_mean, lower = cerm_est_lower,
                         upper = cerm_est_upper, true = cerm_true_eval),
  acerm_est = data.frame(mean = est_acerm_mean, lower = est_acerm_lower,
                          upper = est_acerm_upper, true = true_acerm),

  # Evaluation metrics
  metrics = list(
    ps_cor = ps_cor, ps_mae = ps_mae, ps_rmse = ps_rmse,
    rho_ps_est = rho_ps_est, tau_v_est = tau_v_est,
    rho_mean = rho_mean, rho_ci = rho_ci, rho_covered = rho_covered,
    sigma_mean = sigma_mean, sigma_ci = sigma_ci, sigma_covered = sigma_covered,
    tau_w_mean = tau_w_mean, tau_w_ci = tau_w_ci, tau_w_covered = tau_w_covered,
    w_cor = w_cor, w_mae = w_mae, w_coverage = W_coverage,
    tau_cor = tau_cor, tau_mae = tau_mae,
    cerm_cor = cerm_cor, cerm_mae = cerm_mae, cerm_coverage = cerm_coverage,
    acerm_cor = acerm_cor, acerm_mae = acerm_mae, acerm_coverage = acerm_coverage
  ),

  # Test results
  tests_passed = n_pass,
  tests_total = n_total
)

save(simulation_results, file = "simulation_results.RData")
cat("Results saved to: simulation_results.RData\n")

# ==============================================================================
# 14. DIAGNOSTIC PLOTS
# ==============================================================================

cat("Creating diagnostic plots...\n")

pdf("simulation_diagnostics.pdf", width = 14, height = 10)

par(mfrow = c(2, 4), mar = c(4, 4, 3, 1))

# Plot 1: PS estimated vs true
plot(true_ps, e_hat, pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.3),
     xlab = "True Propensity Score", ylab = "Estimated Propensity Score",
     main = paste0("Propensity Scores (r = ", round(ps_cor, 3), ")"))
abline(0, 1, col = "red", lwd = 2)

# Plot 2: W estimated vs true
plot(W_true, W_mean, pch = 16, cex = 1.2,
     xlab = "True W", ylab = "Estimated W",
     main = paste0("Spatial Random Effects (r = ", round(w_cor, 3), ")"))
abline(0, 1, col = "red", lwd = 2)
arrows(W_true, W_lower, W_true, W_upper, length = 0.02, angle = 90, code = 3,
       col = rgb(0, 0, 0, 0.5))

# Plot 3: rho trace
plot(rho_samples, type = "l", xlab = "Iteration", ylab = expression(rho),
     main = "Spatial Correlation Trace")
abline(h = rho_true, col = "red", lwd = 2, lty = 2)
abline(h = rho_mean, col = "blue", lwd = 2)
legend("topright", legend = c("True", "Mean"), col = c("red", "blue"),
       lty = c(2, 1), lwd = 2, bty = "n")

# Plot 4: sigma trace
plot(sigma_samples, type = "l", xlab = "Iteration", ylab = expression(sigma),
     main = "Error SD Trace")
abline(h = sigma_true, col = "red", lwd = 2, lty = 2)
abline(h = sigma_mean, col = "blue", lwd = 2)
legend("topright", legend = c("True", "Mean"), col = c("red", "blue"),
       lty = c(2, 1), lwd = 2, bty = "n")

# Plot 5: tau(X) estimated vs true
plot(tau_vec, tau_est, pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.3),
     xlab = "True tau(X)", ylab = "Estimated tau(X)",
     main = paste0("Treatment Effect tau(X) (r = ", round(tau_cor, 3), ")"))
abline(0, 1, col = "red", lwd = 2)

# Plot 6: CERM estimated vs true
plot(cerm_true_eval, cerm_est_mean, pch = 16, cex = 0.8,
     xlab = "True CERM", ylab = "Estimated CERM",
     main = paste0("Individual CERM (r = ", round(cerm_cor, 3), ")"))
abline(0, 1, col = "red", lwd = 2)
n_show <- min(30, n_eval)
show_idx <- order(cerm_true_eval)[seq(1, n_eval, length.out = n_show)]
arrows(cerm_true_eval[show_idx], cerm_est_lower[show_idx],
       cerm_true_eval[show_idx], cerm_est_upper[show_idx],
       length = 0.02, angle = 90, code = 3, col = rgb(0, 0, 0, 0.5))

# Plot 7: ACERM estimated vs true
plot(true_acerm, est_acerm_mean, pch = 16, cex = 1.2,
     xlab = "True ACERM", ylab = "Estimated ACERM",
     main = paste0("County ACERM (r = ", round(acerm_cor, 3), ")"))
abline(0, 1, col = "red", lwd = 2)
arrows(true_acerm, est_acerm_lower, true_acerm, est_acerm_upper,
       length = 0.02, angle = 90, code = 3, col = rgb(0, 0, 0, 0.5))

# Plot 8: PS rho trace
rho_ps_samples <- fit$ps_fit$rho_ps_samples
plot(rho_ps_samples, type = "l", xlab = "Iteration", ylab = expression(rho[ps]),
     main = "PS Spatial Correlation Trace")
abline(h = rho_ps_true, col = "red", lwd = 2, lty = 2)
abline(h = rho_ps_est, col = "blue", lwd = 2)
legend("topright", legend = c("True", "Mean"), col = c("red", "blue"),
       lty = c(2, 1), lwd = 2, bty = "n")

dev.off()

cat("Saved: simulation_diagnostics.pdf\n")
cat("\n==============================================================================\n")
cat("Simulation study complete.\n")
cat("==============================================================================\n")
