rm(list = ls())
set.seed(42)
source("ps_lnd_dagar.R")

cat("=== PS-BCF-DAGAR: Single Replication Simulation ===\n\n")

# --- Grid and adjacency ---
nrow_grid <- 5; ncol_grid <- 6; K <- nrow_grid * ncol_grid
create_grid_adjacency <- function(nr, nc) {
  K <- nr * nc; A <- matrix(0, K, K)
  for (i in 1:K) {
    r <- ceiling(i / nc); c <- i - (r - 1) * nc
    if (r > 1) { j <- (r-2)*nc+c; A[i,j] <- 1; A[j,i] <- 1 }
    if (r < nr) { j <- r*nc+c; A[i,j] <- 1; A[j,i] <- 1 }
    if (c > 1) { j <- (r-1)*nc+c-1; A[i,j] <- 1; A[j,i] <- 1 }
    if (c < nc) { j <- (r-1)*nc+c+1; A[i,j] <- 1; A[j,i] <- 1 }
  }
  A
}
adj_matrix <- create_grid_adjacency(nrow_grid, ncol_grid)

# --- Data generation ---
n_per <- 50; N <- n_per * K
cluster_id <- rep(1:K, each = n_per)

X1 <- runif(N); X2 <- rbeta(N, 2, 5); X3 <- rbinom(N, 1, 0.6)
X <- cbind(X1, X2, X3)

# True parameters
rho_ps_true <- 0.5; tau_v_true <- 2.0
rho_true <- 0.6; sigma_true <- 1.2; tau_w_true <- 1.5

# PS spatial effects
dagar_ps <- create_dagar_precision(adj_matrix, 1:K, rho_ps_true)
V_true <- as.numeric(mvrnorm(1, rep(0, K), solve(tau_v_true * dagar_ps$Q)))

# Treatment
b1_true <- function(x) 0.5*x[1] - 0.3*x[2] + 0.2*x[3] + 0.4*x[1]*x[2]
ps_lin <- apply(X, 1, b1_true)
true_ps <- pnorm(ps_lin)
Z <- as.integer(ps_lin + V_true[cluster_id] + rnorm(N) > 0)

# Outcome spatial effects
dagar_out <- create_dagar_precision(adj_matrix, 1:K, rho_true)
W_true <- as.numeric(mvrnorm(1, rep(0, K), solve(tau_w_true * dagar_out$Q)))

# BCF true functions
mu_true_fn <- function(x, e) 0.5*x[1] - 0.3*x[2] + 0.1*sin(2*pi*e)
tau_true_fn <- function(x) 1.5 + 0.2*x[1]

mu_vec <- sapply(1:N, function(i) mu_true_fn(X[i,], true_ps[i]))
tau_vec <- sapply(1:N, function(i) tau_true_fn(X[i,]))
log_T <- rnorm(N, mu_vec + tau_vec*Z + W_true[cluster_id], sigma_true)
T_obs <- exp(log_T)

C <- rexp(N, 0.08)
time <- pmin(T_obs, C); status <- as.integer(T_obs <= C)

cat("N =", N, "| K =", K, "| Treated:", sum(Z==1), "| Censored:",
    round(100*mean(status==0),1), "%\n")
cat("True: rho_ps=", rho_ps_true, " rho=", rho_true, " sigma=", sigma_true,
    " tau_w=", tau_w_true, " mean_tau=", round(mean(tau_vec),3), "\n\n")

# --- Fit model (many iterations) ---
t0 <- proc.time()
fit <- ps_bcf_dagar(
  time = time, status = status, X = X, Z = Z,
  cluster_id = cluster_id, adj_matrix = adj_matrix,
  ordering = 1:K,
  n_mcmc_ps = 4000, burn_in_ps = 1500,
  n_mcmc_out = 5000, burn_in_out = 2000,
  thin = 5,
  num_tree_ps = 50, num_tree_mu = 50, num_tree_tau = 25,
  k_mu = 2, k_tau = 3,
  verbose = TRUE
)
elapsed <- (proc.time() - t0)[3]
cat("\nTotal elapsed:", round(elapsed/60, 1), "minutes\n\n")

# --- Evaluate ---
cat("============ RESULTS ============\n\n")

# PS recovery
e_hat <- fit$e_hat
cat("PROPENSITY SCORES:\n")
cat("  cor(e_hat, true_ps) =", round(cor(e_hat, true_ps), 4), "\n")
cat("  MAE =", round(mean(abs(e_hat - true_ps)), 4), "\n")
cat("  rho_ps: true=", rho_ps_true, " est=", round(mean(fit$ps_fit$rho_ps_samples), 3), "\n")
cat("  tau_v:  true=", tau_v_true, " est=", round(mean(fit$ps_fit$tau_v_samples), 3), "\n\n")

# Outcome spatial params
cat("OUTCOME SPATIAL PARAMETERS:\n")
rho_est <- mean(fit$out_fit$rho_samples)
rho_ci <- quantile(fit$out_fit$rho_samples, c(0.025, 0.975))
cat("  rho: true=", rho_true, " est=", round(rho_est,3),
    " 95%CI=[", round(rho_ci[1],3), ",", round(rho_ci[2],3), "]",
    ifelse(rho_true >= rho_ci[1] & rho_true <= rho_ci[2], " COVERED", " MISSED"), "\n")

sig_est <- mean(sqrt(fit$out_fit$sigma2_samples))
sig_ci <- quantile(sqrt(fit$out_fit$sigma2_samples), c(0.025, 0.975))
cat("  sigma: true=", sigma_true, " est=", round(sig_est,3),
    " 95%CI=[", round(sig_ci[1],3), ",", round(sig_ci[2],3), "]",
    ifelse(sigma_true >= sig_ci[1] & sigma_true <= sig_ci[2], " COVERED", " MISSED"), "\n")

tw_est <- mean(fit$out_fit$tau_w_samples)
tw_ci <- quantile(fit$out_fit$tau_w_samples, c(0.025, 0.975))
cat("  tau_w: true=", tau_w_true, " est=", round(tw_est,3),
    " 95%CI=[", round(tw_ci[1],3), ",", round(tw_ci[2],3), "]",
    ifelse(tau_w_true >= tw_ci[1] & tau_w_true <= tw_ci[2], " COVERED", " MISSED"), "\n\n")

# W recovery
W_est <- colMeans(fit$out_fit$w_samples)
W_lo <- apply(fit$out_fit$w_samples, 2, quantile, 0.025)
W_hi <- apply(fit$out_fit$w_samples, 2, quantile, 0.975)
W_cov <- mean(W_true >= W_lo & W_true <= W_hi)
cat("SPATIAL RANDOM EFFECTS W:\n")
cat("  cor(W_est, W_true) =", round(cor(W_est, W_true), 4), "\n")
cat("  RMSE =", round(sqrt(mean((W_est - W_true)^2)), 4), "\n")
cat("  95% coverage =", round(100*W_cov, 1), "%\n\n")

# tau(X) recovery
tau_est <- colMeans(fit$out_fit$tau_samples)
cat("TREATMENT EFFECT tau(X):\n")
cat("  true mean =", round(mean(tau_vec), 3), " | est mean =", round(mean(tau_est), 3), "\n")
cat("  cor(tau_est, tau_true) =", round(cor(tau_est, tau_vec), 4), "\n")
cat("  RMSE =", round(sqrt(mean((tau_est - tau_vec)^2)), 4), "\n\n")

# CERM
cat("CERM ESTIMATION (t*=50):\n")
t_star <- 50
compute_true_cerm <- function(i) {
  mx <- mu_true_fn(X[i,], true_ps[i]); tx <- tau_true_fn(X[i,])
  w <- W_true[cluster_id[i]]; s <- sigma_true; s2 <- s^2; lt <- log(t_star)
  mu1 <- mx + tx + w; mu0 <- mx + w
  z1 <- (lt-mu1)/s; z0 <- (lt-mu0)/s
  RM1 <- exp(mu1+s2/2)*pnorm(z1-s) + t_star*(1-pnorm(z1))
  RM0 <- exp(mu0+s2/2)*pnorm(z0-s) + t_star*(1-pnorm(z0))
  RM1 - RM0
}

set.seed(99)
n_eval <- 200
eval_idx <- sample(1:N, n_eval)
true_cerm <- sapply(eval_idx, compute_true_cerm)

cerm_res <- matrix(NA, n_eval, 3)
cat("  Evaluating", n_eval, "subjects...")
for (j in 1:n_eval) {
  i <- eval_idx[j]
  cr <- estimate_cerm(t_star, X[i,], cluster_id[i], e_hat[i], fit$out_fit,
                       fit$orig_to_internal)
  cerm_res[j,] <- c(cr$mean, cr$lower, cr$upper)
}
cat(" done.\n")

cerm_cor <- cor(cerm_res[,1], true_cerm)
cerm_cov <- mean(true_cerm >= cerm_res[,2] & true_cerm <= cerm_res[,3])
cerm_bias <- mean(cerm_res[,1] - true_cerm)
cat("  cor(est, true) =", round(cerm_cor, 4), "\n")
cat("  95% coverage =", round(100*cerm_cov, 1), "%\n")
cat("  mean bias =", round(cerm_bias, 4), "\n")
cat("  RMSE =", round(sqrt(mean((cerm_res[,1] - true_cerm)^2)), 4), "\n\n")

# ACERM
cat("COUNTY-LEVEL ACERM (t*=50):\n")
true_acerm <- tapply(sapply(1:N, compute_true_cerm), cluster_id, mean)
est_acerm <- matrix(NA, K, 3)
for (k in 1:K) {
  idx <- which(cluster_id == k)
  ac <- estimate_county_acerm(t_star, X[idx,,drop=FALSE], k, e_hat[idx],
                               fit$out_fit, fit$orig_to_internal)
  est_acerm[k,] <- c(ac$mean, ac$lower, ac$upper)
}
acerm_cor <- cor(est_acerm[,1], true_acerm)
acerm_cov <- mean(true_acerm >= est_acerm[,2] & true_acerm <= est_acerm[,3])
cat("  cor(est, true) =", round(acerm_cor, 4), "\n")
cat("  95% coverage =", round(100*acerm_cov, 1), "%\n")
cat("  mean bias =", round(mean(est_acerm[,1] - true_acerm), 4), "\n\n")

cat("============ DONE ============\n")
save.image("run_sim_once_results.RData")
