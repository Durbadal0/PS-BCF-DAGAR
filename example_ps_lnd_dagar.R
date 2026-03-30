# ==============================================================================
# Example Usage: PS-BCF-DAGAR Method
# ==============================================================================
#
# This script demonstrates how to use the ps_bcf_dagar implementation
# with a simple simulation study.
#
# Changes from v1:
#   - Propensity score model now uses DAGAR spatial prior (not equicorrelation)
#   - Outcome model uses BCF: mu(X, e) + tau(X)*Z + W + eps
#
# ==============================================================================

rm(list = ls())
set.seed(42)

# Source the implementation
source("ps_lnd_dagar.R")

# ==============================================================================
# 1. CREATE SIMULATION DATA
# ==============================================================================

cat("Creating simulation data...\n")

# Grid parameters
nrow_grid <- 5
ncol_grid <- 7
K <- nrow_grid * ncol_grid  # 35 clusters

# Create adjacency matrix for grid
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

# Sample sizes per cluster (varying)
n_i_vec <- sample(30:80, K, replace = TRUE)
N <- sum(n_i_vec)
cluster_id <- rep(1:K, times = n_i_vec)

cat("K =", K, "clusters, N =", N, "subjects\n")

# Generate covariates
X1 <- runif(N, 0, 1)
X2 <- rbeta(N, 2, 6)
X3 <- rbinom(N, 1, 0.8)
X4 <- rbinom(N, 1, 0.7)
X5 <- runif(N, 0, 10)
X <- cbind(X1, X2, X3, X4, X5)

# Generate treatment (propensity score model with spatial effects)
# True PS: e_ij = Phi(b1(X_ij)), with spatial random effects V_i in data generation
rho_ps_true <- 0.5
tau_v_true <- 2.0

dagar_ps_true <- create_dagar_precision(adj_matrix, 1:K, rho_ps_true)
Q_ps_true <- dagar_ps_true$Q
Sigma_V <- solve(tau_v_true * Q_ps_true)
V_true <- as.numeric(mvrnorm(1, mu = rep(0, K), Sigma = Sigma_V))

ps_linear <- 0.5 * X1 - 0.3 * X2 + 0.2 * X3 - 0.1 * X4 +
             0.05 * X2 * (X5 - 5.5) + X1 * X2
true_ps <- pnorm(ps_linear)
# Treatment assignment includes spatial random effect
Z_star_latent <- ps_linear + V_true[cluster_id] + rnorm(N)
Z <- as.integer(Z_star_latent > 0)

cat("Treated:", sum(Z == 1), "| Control:", sum(Z == 0), "\n")

# Generate spatial random effects for outcome using DAGAR
rho_true <- 0.7
tau_w_true <- 2.0

dagar_true <- create_dagar_precision(adj_matrix, 1:K, rho_true)
Q_true <- dagar_true$Q
Sigma_W <- solve(tau_w_true * Q_true)
W_true <- as.numeric(mvrnorm(1, mu = rep(0, K), Sigma = Sigma_W))

# True BCF outcome functions:
#   mu(X, e): prognostic function (no treatment effect)
#   tau(X): heterogeneous treatment effect
mu_true <- function(x, e) {
  x1 <- x[1]; x2 <- x[2]; x3 <- x[3]; x4 <- x[4]; x5 <- x[5]
  0.7 * x1 - 0.5 * x2 + 0.5 * x3 - 0.2 * x4 + 0.1 * x5 +
    0.4 * x1 * x2 * x3 + 0.3 * x2 * x4 +
    0.5 * sin(pi * x5 / 5) + 0.3 * e
}

tau_true <- function(x) {
  x1 <- x[1]; x2 <- x[2]
  1.0 + 0.3 * x1 - 0.2 * x2
}

# Generate survival times: log T = mu(X, e) + tau(X)*Z + W + eps
sigma_true <- sqrt(1.5)
mu_vec <- numeric(N)
tau_vec <- numeric(N)
for (i in 1:N) {
  mu_vec[i] <- mu_true(X[i, ], true_ps[i])
  tau_vec[i] <- tau_true(X[i, ])
}
log_T <- rnorm(N, mean = mu_vec + tau_vec * Z + W_true[cluster_id], sd = sigma_true)
T_true <- exp(log_T)

# Generate censoring (exponential)
C <- rexp(N, rate = 0.1)
time <- pmin(T_true, C)
status <- as.integer(T_true <= C)

cat("Censoring rate:", round(100 * mean(status == 0), 1), "%\n\n")

# ==============================================================================
# 2. FIT PS-BCF-DAGAR MODEL
# ==============================================================================

cat("Fitting PS-BCF-DAGAR model...\n\n")

# Use fewer iterations for demonstration (increase for real analysis)
fit <- ps_bcf_dagar(
  time = time,
  status = status,
  X = X,
  Z = Z,
  cluster_id = cluster_id,
  adj_matrix = adj_matrix,
  ordering = 1:K,
  n_mcmc_ps = 1000,    # Use 2000+ for real analysis
  burn_in_ps = 300,
  n_mcmc_out = 1000,   # Use 2000+ for real analysis
  burn_in_out = 300,
  thin = 2,
  num_tree_ps = 30,
  num_tree_mu = 30,
  num_tree_tau = 20,
  k_mu = 2,
  k_tau = 3,
  verbose = TRUE
)

# ==============================================================================
# 3. EXAMINE RESULTS
# ==============================================================================

cat("\n==================================================\n")
cat("RESULTS SUMMARY\n")
cat("==================================================\n\n")

# Propensity scores
cat("Propensity Score Estimation:\n")
cat("  Correlation with true PS:", round(cor(fit$e_hat, true_ps), 3), "\n")
cat("  Mean absolute error:", round(mean(abs(fit$e_hat - true_ps)), 4), "\n\n")

# Spatial parameters (PS model)
cat("PS Model Spatial Parameters:\n")
cat("  True rho_ps:", rho_ps_true, "| Estimated rho_ps:",
    round(mean(fit$ps_fit$rho_ps_samples), 3), "\n")
cat("  True tau_v:", tau_v_true, "| Estimated tau_v:",
    round(mean(fit$ps_fit$tau_v_samples), 3), "\n\n")

# Spatial parameters (outcome model)
cat("Outcome Model Spatial Parameters:\n")
cat("  True rho:", rho_true, "| Estimated rho:",
    round(mean(fit$out_fit$rho_samples), 3), "\n")
cat("  True sigma:", round(sigma_true, 3), "| Estimated sigma:",
    round(mean(sqrt(fit$out_fit$sigma2_samples)), 3), "\n\n")

# Random effects (outcome)
cat("Random Effects (W):\n")
W_est <- colMeans(fit$out_fit$w_samples)
cat("  Correlation with true W:", round(cor(W_est, W_true), 3), "\n\n")

# Treatment effect recovery (tau)
cat("Treatment Effect Function tau(X):\n")
tau_est <- colMeans(fit$out_fit$tau_samples)
cat("  True mean tau(X):", round(mean(tau_vec), 3),
    "| Estimated mean tau(X):", round(mean(tau_est), 3), "\n")
cat("  Correlation(true tau, estimated tau):", round(cor(tau_vec, tau_est), 3), "\n\n")

# ==============================================================================
# 4. ESTIMATE CAUSAL EFFECTS (CERM)
# ==============================================================================

cat("Estimating Causal Effects...\n\n")

t_star <- 10  # 10-year restricted mean

# Estimate ACERM for a few clusters
clusters_to_evaluate <- c(1, 10, 20)

cat("County-level Average CERM at t* =", t_star, "years:\n")
cat("--------------------------------------------------\n")

for (cid in clusters_to_evaluate) {
  idx_county <- which(cluster_id == cid)
  X_county <- X[idx_county, , drop = FALSE]
  e_hat_county <- fit$e_hat[idx_county]

  acerm <- estimate_county_acerm(t_star, X_county, cid, e_hat_county, fit$out_fit)

  cat(sprintf("  County %2d: ACERM = %6.3f (95%% CI: [%6.3f, %6.3f])\n",
              cid, acerm$mean, acerm$lower, acerm$upper))
}

# Individual CERM for first subject
cat("\nIndividual CERM for first subject:\n")
cerm_1 <- estimate_cerm(t_star, X[1, ], cluster_id[1], fit$e_hat[1], fit$out_fit)
cat(sprintf("  CERM = %6.3f (95%% CI: [%6.3f, %6.3f])\n",
            cerm_1$mean, cerm_1$lower, cerm_1$upper))

cat("\n==================================================\n")
cat("Example complete.\n")
cat("==================================================\n")
