# ==============================================================================
# PS-BCF-DAGAR: Propensity Score Bayesian Causal Forest with DAGAR
# ==============================================================================
#
# Updated implementation incorporating:
#   1. DAGAR spatial prior in the propensity score model (replacing equicorrelation)
#   2. Bayesian Causal Forest (BCF) formulation for the outcome model
#
# This file contains:
#   1. scale_to_unit(), scale_new() - Covariate scaling for SoftBART
#   2. create_dagar_precision() - DAGAR precision matrix construction
#   3. fit_ps_dagar() - Stage 1: PS with SoftBART + DAGAR spatial effects
#   4. fit_outcome_bcf_dagar() - Stage 2: BCF outcome (mu + tau forests) + DAGAR
#   5. estimate_cerm(), estimate_county_acerm() - Causal effect estimation (BCF)
#   6. ps_bcf_dagar() - Main wrapper function
#
# ==============================================================================

library(SoftBart)
library(truncnorm)
library(MASS)

# ==============================================================================
# 1. SCALING FUNCTIONS
# ==============================================================================

#' Scale matrix columns to [0, 1]
#'
#' @param X Numeric matrix
#' @return List with scaled matrix and scaling parameters
scale_to_unit <- function(X) {
  X <- as.matrix(X)
  mins <- apply(X, 2, min)
  maxs <- apply(X, 2, max)
  ranges <- maxs - mins
  ranges[ranges == 0] <- 1  # avoid division by zero for constant columns
  X_scaled <- sweep(sweep(X, 2, mins), 2, ranges, "/")
  list(X_scaled = X_scaled, mins = mins, ranges = ranges)
}

#' Apply saved scaling to new data
#'
#' @param x Numeric matrix or vector (single row)
#' @param params Scaling parameters from scale_to_unit()
#' @return Scaled matrix
scale_new <- function(x, params) {
  x <- as.matrix(x)
  if (ncol(x) != length(params$mins)) {
    stop("Dimension mismatch: x has ", ncol(x), " columns but params has ",
         length(params$mins))
  }
  sweep(sweep(x, 2, params$mins), 2, params$ranges, "/")
}

# ==============================================================================
# 2. DAGAR PRECISION MATRIX CONSTRUCTION
# ==============================================================================

#' Create DAGAR precision matrix components
#'
#' @param adj_matrix K x K symmetric binary adjacency matrix
#' @param ordering Permutation of 1:K specifying DAGAR ordering
#' @param rho Spatial correlation parameter in [0, 1)
#' @return List with Q (precision), B, F_mat, L, N_pi, n_pi
create_dagar_precision <- function(adj_matrix, ordering, rho) {
  K <- nrow(adj_matrix)

  # Validate inputs
  if (!is.matrix(adj_matrix) || nrow(adj_matrix) != ncol(adj_matrix)) {
    stop("adj_matrix must be a square matrix")
  }
  if (!all(adj_matrix == t(adj_matrix))) {
    stop("adj_matrix must be symmetric")
  }
  if (rho < 0 || rho >= 1) {
    stop("rho must be in [0, 1)")
  }
  if (length(ordering) != K || !setequal(ordering, 1:K)) {
    stop("ordering must be a permutation of 1:K")
  }

  # Find directed neighbors for each node
  N_pi <- vector("list", K)
  n_pi <- integer(K)

  for (i in 1:K) {
    node <- ordering[i]  # node at position i in ordering
    neighbors <- unname(which(adj_matrix[node, ] == 1))
    # Directed neighbors: those appearing earlier in the ordering
    if (length(neighbors) == 0) {
      N_pi[[node]] <- integer(0)
      n_pi[node] <- 0
    } else {
      filter_mask <- sapply(neighbors, function(j) which(ordering == j) < i)
      directed_neighbors <- neighbors[filter_mask]
      N_pi[[node]] <- directed_neighbors
      n_pi[node] <- length(directed_neighbors)
    }
  }

  # Construct B matrix
  B <- matrix(0, K, K)
  for (i in 1:K) {
    node <- ordering[i]
    if (n_pi[node] > 0) {
      b_ij <- rho / (1 + (n_pi[node] - 1) * rho^2)
      B[node, N_pi[[node]]] <- b_ij
    }
  }

  # Construct F matrix (diagonal)
  tau_i <- (1 + (n_pi - 1) * rho^2) / (1 - rho^2)
  F_mat <- diag(tau_i)

  # Compute L and Q
  L <- diag(K) - B
  Q <- t(L) %*% F_mat %*% L

  list(Q = Q, B = B, F_mat = F_mat, L = L, N_pi = N_pi, n_pi = n_pi,
       ordering = ordering)
}

# ==============================================================================
# 3. STAGE 1: PROPENSITY SCORE MODEL WITH DAGAR
# ==============================================================================

#' Fit propensity score model using SoftBART with DAGAR spatial random effects
#'
#' Model: Z*_ij = b1(X_ij) + V_i + eps_ij
#'   where eps ~ N(0, 1), V ~ N(0, tau_v^{-1} Q_pi(rho_ps)^{-1})
#'   and e_ij = Phi(b1(X_ij))
#'
#' @param X Covariate matrix (n x p)
#' @param Z Binary treatment indicator
#' @param cluster_id Cluster assignments (1 to K)
#' @param adj_matrix K x K spatial adjacency matrix
#' @param ordering DAGAR ordering (default: 1:K)
#' @param n_mcmc Total MCMC iterations
#' @param burn_in Burn-in iterations
#' @param thin Thinning interval
#' @param num_tree Number of trees for SoftBART
#' @param rho_ps_init Initial spatial correlation for PS model
#' @param rho_ps_prop_sd Proposal SD for rho_ps MH updates
#' @param a_tau_ps, b_tau_ps Gamma prior parameters for tau_v
#' @param a_rho_ps, b_rho_ps Beta prior parameters for rho_ps
#' @param verbose Print progress
#' @return List with e_hat, ps_samples, V_samples, rho_ps_samples, tau_v_samples, forest
fit_ps_dagar <- function(X, Z, cluster_id, adj_matrix, ordering = NULL,
                          n_mcmc = 2000, burn_in = 500, thin = 5,
                          num_tree = 50,
                          rho_ps_init = 0.3, rho_ps_prop_sd = 0.05,
                          a_tau_ps = 1, b_tau_ps = 1,
                          a_rho_ps = 2, b_rho_ps = 2,
                          verbose = TRUE) {

  n <- length(Z)
  unique_clusters <- sort(unique(cluster_id))
  K <- length(unique_clusters)
  cluster_indices <- split(1:n, cluster_id)
  n_i_vec <- sapply(cluster_indices, length)

  # Default ordering
  if (is.null(ordering)) {
    ordering <- 1:K
  }

  # Standardize covariates
  X_scaled <- scale(X)
  X_scaled[is.nan(X_scaled)] <- 0
  X_scaled <- pmax(pmin(X_scaled, 10), -10)

  # Initialize SoftBART for probit (sigma = 1 fixed)
  y_init <- qnorm(pmax(0.01, pmin(0.99, mean(Z) + 0.1 * (Z - mean(Z)))))
  hypers <- Hypers(X = X_scaled, Y = y_init, k = 2, num_tree = num_tree,
                   sigma_hat = 1)
  opts <- Opts(update_sigma = FALSE, cache_trees = TRUE)
  forest <- MakeForest(hypers, opts, warn = FALSE)
  b1_current <- as.numeric(forest$do_predict(X_scaled))

  # Initialize latent probit variables
  Z_star <- numeric(n)
  for (j in 1:n) {
    if (Z[j] == 1) {
      Z_star[j] <- rtruncnorm(1, a = 0, b = Inf, mean = b1_current[j], sd = 1)
    } else {
      Z_star[j] <- rtruncnorm(1, a = -Inf, b = 0, mean = b1_current[j], sd = 1)
    }
  }

  # Initialize DAGAR spatial random effects for PS
  V <- rep(0, K)
  rho_ps <- rho_ps_init
  tau_v <- 1

  # Initial DAGAR precision for PS
  dagar_ps <- create_dagar_precision(adj_matrix, ordering, rho_ps)
  Q_ps <- dagar_ps$Q

  # Storage
  n_save <- floor((n_mcmc - burn_in) / thin)
  ps_samples <- matrix(0, nrow = n_save, ncol = n)
  V_samples <- matrix(0, nrow = n_save, ncol = K)
  rho_ps_samples <- numeric(n_save)
  tau_v_samples <- numeric(n_save)
  iter_indices_ps <- integer(n_save)
  sample_idx <- 1

  if (verbose) cat("Stage 1: Propensity Score Estimation (DAGAR)\n")

  for (iter in 1:n_mcmc) {

    # Step 1: Update Z* (latent probit variables)
    V_expanded <- V[cluster_id]
    mean_vec <- b1_current + V_expanded
    for (j in 1:n) {
      if (Z[j] == 1) {
        Z_star[j] <- rtruncnorm(1, a = 0, b = Inf,
                                 mean = mean_vec[j], sd = 1)
      } else {
        Z_star[j] <- rtruncnorm(1, a = -Inf, b = 0,
                                 mean = mean_vec[j], sd = 1)
      }
    }

    # Step 2: Update V (DAGAR spatial random effects)
    # Prior: V ~ N(0, tau_v^{-1} Q^{-1}), precision = tau_v * Q
    # Likelihood: Z*_ij | b1, V_i ~ N(b1(X_ij) + V_i, 1)
    # Posterior precision: diag(n_i) + tau_v * Q
    # Posterior mean solve: Prec_V^{-1} * b_vec
    b_vec_v <- numeric(K)
    for (i in seq_along(unique_clusters)) {
      clust_id <- unique_clusters[i]
      idx_i <- cluster_indices[[as.character(clust_id)]]
      b_vec_v[i] <- sum(Z_star[idx_i] - b1_current[idx_i])
    }
    Prec_V <- diag(n_i_vec) + tau_v * Q_ps
    Cov_V <- solve(Prec_V)
    mu_V <- Cov_V %*% b_vec_v
    V <- as.numeric(mvrnorm(1, mu = mu_V, Sigma = Cov_V))

    # Step 3: Update tau_v (spatial precision for PS)
    shape_tau_v <- a_tau_ps + K / 2
    rate_tau_v <- b_tau_ps + 0.5 * as.numeric(t(V) %*% Q_ps %*% V)
    tau_v <- rgamma(1, shape = shape_tau_v, rate = rate_tau_v)

    # Step 4: Update rho_ps via Metropolis-Hastings
    rho_ps_prop <- rho_ps + rnorm(1, 0, rho_ps_prop_sd)
    if (rho_ps_prop > 0 && rho_ps_prop < 1) {
      dagar_ps_prop <- create_dagar_precision(adj_matrix, ordering, rho_ps_prop)
      Q_ps_prop <- dagar_ps_prop$Q

      log_det_prop <- as.numeric(determinant(Q_ps_prop, logarithm = TRUE)$modulus)
      log_det_curr <- as.numeric(determinant(Q_ps, logarithm = TRUE)$modulus)

      log_lik_prop <- 0.5 * log_det_prop -
                      0.5 * tau_v * as.numeric(t(V) %*% Q_ps_prop %*% V)
      log_lik_curr <- 0.5 * log_det_curr -
                      0.5 * tau_v * as.numeric(t(V) %*% Q_ps %*% V)

      log_prior_prop <- (a_rho_ps - 1) * log(rho_ps_prop) +
                        (b_rho_ps - 1) * log(1 - rho_ps_prop)
      log_prior_curr <- (a_rho_ps - 1) * log(rho_ps) +
                        (b_rho_ps - 1) * log(1 - rho_ps)

      log_alpha <- (log_lik_prop + log_prior_prop) -
                   (log_lik_curr + log_prior_curr)

      if (log(runif(1)) < log_alpha) {
        rho_ps <- rho_ps_prop
        Q_ps <- Q_ps_prop
      }
    }

    # Step 5: Update b1 via SoftBART backfitting
    # Partial residual: Z* - V[cluster]
    y_for_sbart <- Z_star - V[cluster_id]
    forest$do_gibbs(X_scaled, y_for_sbart, X_scaled, 1)
    b1_current <- as.numeric(forest$do_predict(X_scaled))

    # Store samples
    if (iter > burn_in && ((iter - burn_in) %% thin == 0)) {
      ps_samples[sample_idx, ] <- pnorm(b1_current)
      V_samples[sample_idx, ] <- V
      rho_ps_samples[sample_idx] <- rho_ps
      tau_v_samples[sample_idx] <- tau_v
      iter_indices_ps[sample_idx] <- iter
      sample_idx <- sample_idx + 1
    }

    if (verbose && iter %% 500 == 0) {
      cat("  Iter", iter, "| rho_ps =", round(rho_ps, 3),
          "| tau_v =", round(tau_v, 3), "\n")
    }
  }

  # Posterior estimates
  e_hat <- colMeans(ps_samples)

  if (verbose) {
    cat("Stage 1 complete. Mean PS:", round(mean(e_hat), 3),
        "| rho_ps:", round(mean(rho_ps_samples), 3),
        "| tau_v:", round(mean(tau_v_samples), 3), "\n")
  }

  list(
    e_hat = e_hat,
    ps_samples = ps_samples,
    V_samples = V_samples,
    rho_ps_samples = rho_ps_samples,
    tau_v_samples = tau_v_samples,
    iter_indices_ps = iter_indices_ps,
    forest = forest,
    X_scaled = X_scaled
  )
}

# ==============================================================================
# 4. STAGE 2: BCF OUTCOME MODEL WITH DAGAR
# ==============================================================================

#' Fit BCF outcome model with DAGAR spatial random effects
#'
#' Model: log T_ij = mu(X_ij, e_hat_ij) + tau(X_ij) * Z_ij + W_i + eps_ij
#'   where mu(.) is the prognostic function (SoftBART forest 1)
#'         tau(.) is the treatment effect function (SoftBART forest 2)
#'         W ~ N(0, tau_w^{-1} Q_pi(rho)^{-1})  (DAGAR)
#'         eps ~ N(0, sigma^2)
#'
#' @param time Observed survival times
#' @param status Censoring indicator (1 = event, 0 = censored)
#' @param X Covariate matrix
#' @param Z Treatment indicator
#' @param e_hat Estimated propensity scores from Stage 1
#' @param cluster_id Cluster assignments (1 to K)
#' @param adj_matrix K x K spatial adjacency matrix
#' @param ordering DAGAR ordering (default: 1:K)
#' @param n_mcmc Total MCMC iterations
#' @param burn_in Burn-in iterations
#' @param thin Thinning interval
#' @param num_tree_mu Number of trees for prognostic SoftBART (mu)
#' @param num_tree_tau Number of trees for treatment effect SoftBART (tau)
#' @param k_mu Regularization parameter for mu forest
#' @param k_tau Regularization parameter for tau forest (larger = more regularized)
#' @param rho_init Initial spatial correlation
#' @param rho_prop_sd Proposal SD for rho MH updates
#' @param a_tau, b_tau Gamma prior parameters for tau_w
#' @param a_sigma, b_sigma Inverse-Gamma prior parameters for sigma^2
#' @param a_rho, b_rho Beta prior parameters for rho
#' @param verbose Print progress
#' @return List with all MCMC samples and both forest objects
fit_outcome_bcf_dagar <- function(time, status, X, Z, e_hat, cluster_id,
                                   adj_matrix, ordering = NULL,
                                   n_mcmc = 2000, burn_in = 500, thin = 5,
                                   num_tree_mu = 50, num_tree_tau = 25,
                                   k_mu = 2, k_tau = 3,
                                   rho_init = 0.5, rho_prop_sd = 0.02,
                                   a_tau = 1, b_tau = 1,
                                   a_sigma = 2, b_sigma = 1,
                                   a_rho = 2, b_rho = 2,
                                   verbose = TRUE) {

  n <- length(time)
  unique_clusters <- sort(unique(cluster_id))
  K <- length(unique_clusters)

  # Create cluster index mapping (ensure 1:K)
  cluster_map <- setNames(1:K, as.character(unique_clusters))
  cluster_idx <- cluster_map[as.character(cluster_id)]
  cluster_indices <- split(1:n, cluster_idx)
  n_i_vec <- sapply(cluster_indices, length)

  # Default ordering
  if (is.null(ordering)) {
    ordering <- 1:K
  }

  # Prepare log survival times
  time_adj <- time
  min_nonzero <- min(time[time > 0])
  zero_idx <- time <= 0
  if (any(zero_idx)) {
    time_adj[zero_idx] <- min_nonzero / 10
    if (verbose) {
      cat("  Note:", sum(zero_idx), "observations with time <= 0 adjusted\n")
    }
  }
  y_log <- log(time_adj)

  # --- Prepare covariates for the two forests ---

  # mu forest covariates: (X, e_hat) -- prognostic function
  X_mu <- cbind(X, e_hat)
  scaling_mu <- scale_to_unit(X_mu)
  X_mu_scaled <- scaling_mu$X_scaled

  # tau forest covariates: X only -- treatment effect heterogeneity
  scaling_tau <- scale_to_unit(as.matrix(X))
  X_tau_scaled <- scaling_tau$X_scaled

  # Treated and control indices
  treated_idx <- which(Z == 1)
  control_idx <- which(Z == 0)
  n_treated <- length(treated_idx)
  X_tau_treated <- X_tau_scaled[treated_idx, , drop = FALSE]

  # --- Initialize mu forest (all observations) ---
  hypers_mu <- Hypers(X = X_mu_scaled, Y = y_log, k = k_mu,
                       num_tree = num_tree_mu,
                       sigma_hat = sd(y_log), normalize_Y = FALSE)
  opts_mu <- Opts(update_sigma = FALSE, cache_trees = TRUE)
  forest_mu <- MakeForest(hypers_mu, opts_mu, warn = FALSE)
  mu_current <- as.numeric(forest_mu$do_predict(X_mu_scaled))

  # --- Initialize tau forest (trained on treated observations) ---
  # Initial tau estimate: difference in means between treated and control
  tau_init_val <- mean(y_log[treated_idx]) - mean(y_log[control_idx])
  y_tau_init <- rep(tau_init_val, n_treated)
  hypers_tau <- Hypers(X = X_tau_treated, Y = y_tau_init, k = k_tau,
                        num_tree = num_tree_tau,
                        sigma_hat = sd(y_log) / 2, normalize_Y = FALSE)
  opts_tau <- Opts(update_sigma = FALSE, cache_trees = TRUE)
  forest_tau <- MakeForest(hypers_tau, opts_tau, warn = FALSE)
  tau_current <- as.numeric(forest_tau$do_predict(X_tau_scaled))

  # --- Initialize other parameters ---
  sigma2 <- var(y_log)
  tau_w <- 1
  rho <- rho_init
  W <- rep(0, K)

  # Initial DAGAR precision
  dagar <- create_dagar_precision(adj_matrix, ordering, rho)
  Q <- dagar$Q

  # Initialize imputed times for censored observations
  tilde_y <- y_log
  mu_full <- mu_current + tau_current * Z + W[cluster_idx]
  censored_idx <- which(status == 0)
  for (j in censored_idx) {
    tilde_y[j] <- rtruncnorm(1, a = y_log[j], b = Inf,
                              mean = mu_full[j], sd = sqrt(sigma2))
  }

  # Storage
  n_save <- floor((n_mcmc - burn_in) / thin)
  mu_samples <- matrix(0, nrow = n_save, ncol = n)
  tau_samples <- matrix(0, nrow = n_save, ncol = n)
  w_samples <- matrix(0, nrow = n_save, ncol = K)
  sigma2_samples <- numeric(n_save)
  tau_w_samples <- numeric(n_save)
  rho_samples <- numeric(n_save)
  iter_indices <- integer(n_save)
  sample_idx <- 1

  if (verbose) cat("Stage 2: BCF Outcome Model with DAGAR\n")

  for (iter in 1:n_mcmc) {

    # Step 1: Impute censored log-times
    mu_full <- mu_current + tau_current * Z + W[cluster_idx]
    for (j in censored_idx) {
      tilde_y[j] <- rtruncnorm(1, a = y_log[j], b = Inf,
                                mean = mu_full[j], sd = sqrt(sigma2))
    }

    # Step 2: Update W (DAGAR random effects)
    # Partial residual for W: tilde_y - mu - tau*Z
    b_vec <- numeric(K)
    for (i in 1:K) {
      idx_i <- cluster_indices[[i]]
      b_vec[i] <- sum(tilde_y[idx_i] - mu_current[idx_i] -
                       tau_current[idx_i] * Z[idx_i]) / sigma2
    }
    Lik_prec <- diag(n_i_vec) / sigma2
    Prec_W <- Lik_prec + tau_w * Q
    Cov_W <- solve(Prec_W)
    mu_W <- Cov_W %*% b_vec
    W <- as.numeric(mvrnorm(1, mu = mu_W, Sigma = Cov_W))

    # Step 3: Update tau_w
    shape_tau <- a_tau + K / 2
    rate_tau <- b_tau + 0.5 * as.numeric(t(W) %*% Q %*% W)
    tau_w <- rgamma(1, shape = shape_tau, rate = rate_tau)

    # Step 4: Update rho via Metropolis-Hastings
    rho_prop <- rho + rnorm(1, 0, rho_prop_sd)
    if (rho_prop > 0 && rho_prop < 1) {
      dagar_prop <- create_dagar_precision(adj_matrix, ordering, rho_prop)
      Q_prop <- dagar_prop$Q

      log_det_prop <- as.numeric(determinant(Q_prop, logarithm = TRUE)$modulus)
      log_det_curr <- as.numeric(determinant(Q, logarithm = TRUE)$modulus)

      log_lik_prop <- 0.5 * log_det_prop -
                      0.5 * tau_w * as.numeric(t(W) %*% Q_prop %*% W)
      log_lik_curr <- 0.5 * log_det_curr -
                      0.5 * tau_w * as.numeric(t(W) %*% Q %*% W)

      log_prior_prop <- (a_rho - 1) * log(rho_prop) +
                        (b_rho - 1) * log(1 - rho_prop)
      log_prior_curr <- (a_rho - 1) * log(rho) +
                        (b_rho - 1) * log(1 - rho)

      log_alpha <- (log_lik_prop + log_prior_prop) -
                   (log_lik_curr + log_prior_curr)

      if (log(runif(1)) < log_alpha) {
        rho <- rho_prop
        Q <- Q_prop
      }
    }

    # Step 5: Update mu via SoftBART backfitting
    # Partial residual for mu: tilde_y - tau*Z - W
    R_mu <- tilde_y - tau_current * Z - W[cluster_idx]
    forest_mu$do_gibbs(X_mu_scaled, R_mu, X_mu_scaled, 1)
    mu_current <- as.numeric(forest_mu$do_predict(X_mu_scaled))

    # Step 6: Update tau via SoftBART backfitting (trained on treated only)
    # For treated: partial residual = tilde_y - mu - W, which equals tau(X) + eps
    R_tau_treated <- tilde_y[treated_idx] - mu_current[treated_idx] -
                     W[cluster_idx[treated_idx]]
    forest_tau$do_gibbs(X_tau_treated, R_tau_treated, X_tau_scaled, 1)
    tau_current <- as.numeric(forest_tau$do_predict(X_tau_scaled))

    # Step 7: Update sigma^2
    resid_all <- tilde_y - mu_current - tau_current * Z - W[cluster_idx]
    shape_sigma <- a_sigma + n / 2
    rate_sigma <- b_sigma + 0.5 * sum(resid_all^2)
    inv_sigma2 <- rgamma(1, shape = shape_sigma, rate = rate_sigma)
    sigma2 <- 1 / inv_sigma2

    # Store samples
    if (iter > burn_in && ((iter - burn_in) %% thin == 0)) {
      mu_samples[sample_idx, ] <- mu_current
      tau_samples[sample_idx, ] <- tau_current
      w_samples[sample_idx, ] <- W
      sigma2_samples[sample_idx] <- sigma2
      tau_w_samples[sample_idx] <- tau_w
      rho_samples[sample_idx] <- rho
      iter_indices[sample_idx] <- iter
      sample_idx <- sample_idx + 1
    }

    if (verbose && iter %% 500 == 0) {
      cat("  Iter", iter, "| sigma =", round(sqrt(sigma2), 3),
          "| rho =", round(rho, 3), "| tau_w =", round(tau_w, 3),
          "| mean_tau =", round(mean(tau_current), 3), "\n")
    }
  }

  if (verbose) {
    cat("Stage 2 complete. Mean sigma:", round(mean(sqrt(sigma2_samples)), 3),
        "| Mean rho:", round(mean(rho_samples), 3),
        "| Mean tau(x):", round(mean(tau_samples), 3), "\n")
  }

  list(
    forest_mu = forest_mu,
    forest_tau = forest_tau,
    mu_samples = mu_samples,
    tau_samples = tau_samples,
    w_samples = w_samples,
    sigma2_samples = sigma2_samples,
    tau_w_samples = tau_w_samples,
    rho_samples = rho_samples,
    scaling_mu = scaling_mu,
    scaling_tau = scaling_tau,
    cluster_map = cluster_map,
    iter_indices = iter_indices,
    n_save = n_save
  )
}

# ==============================================================================
# 5. CERM ESTIMATION (BCF VERSION)
# ==============================================================================

#' Compute CERM (Causal Effect on Restricted Mean) for one subject using BCF
#'
#' Under BCF: log T = mu(X, e) + tau(X)*Z + W + eps
#'   mu_1 = mu(X, e) + tau(X) + W   (treated)
#'   mu_0 = mu(X, e) + W            (control)
#'
#' @param t_star Restriction time
#' @param x Covariate vector for the subject
#' @param county_id Cluster/county ID (original, not mapped)
#' @param e_hat Propensity score for this subject
#' @param fit Output from fit_outcome_bcf_dagar()
#' @param orig_to_internal Optional mapping from original county IDs to internal indices
#' @return List with CERM mean, 95% CI, and draws
estimate_cerm <- function(t_star, x, county_id, e_hat, fit,
                          orig_to_internal = NULL) {

  n_draws <- fit$n_save
  CERM_draws <- numeric(n_draws)

  # Map county_id to internal index
  if (!is.null(orig_to_internal)) {
    county_idx <- orig_to_internal[as.character(county_id)]
  } else {
    county_idx <- fit$cluster_map[as.character(county_id)]
  }

  # Construct and scale mu forest input: (x, e_hat)
  x_mu <- matrix(c(x, e_hat), nrow = 1)
  x_mu_scaled <- scale_new(x_mu, fit$scaling_mu)

  # Construct and scale tau forest input: x only
  x_tau <- matrix(x, nrow = 1)
  x_tau_scaled <- scale_new(x_tau, fit$scaling_tau)

  for (m in 1:n_draws) {
    # Get mu and tau predictions at the saved MCMC iteration
    iter_m <- fit$iter_indices[m]
    mu_pred <- fit$forest_mu$predict_iteration(x_mu_scaled, iter = iter_m)
    tau_pred <- fit$forest_tau$predict_iteration(x_tau_scaled, iter = iter_m)

    # Spatial random effect and error variance
    W_m <- fit$w_samples[m, county_idx]
    sigma2_m <- fit$sigma2_samples[m]
    sigma_m <- sqrt(sigma2_m)

    # Full linear predictors under BCF
    mu_1 <- mu_pred + tau_pred + W_m   # treated
    mu_0 <- mu_pred + W_m              # control

    # E[min(T, t*) | Z=z] for log-normal
    log_t_star <- log(t_star)
    z_1 <- (log_t_star - mu_1) / sigma_m
    z_0 <- (log_t_star - mu_0) / sigma_m

    exp_arg_1 <- pmin(mu_1 + sigma2_m / 2, 700)
    exp_arg_0 <- pmin(mu_0 + sigma2_m / 2, 700)

    RM_1 <- exp(exp_arg_1) * pnorm(z_1 - sigma_m) +
            t_star * (1 - pnorm(z_1))
    RM_0 <- exp(exp_arg_0) * pnorm(z_0 - sigma_m) +
            t_star * (1 - pnorm(z_0))

    RM_1 <- pmin(RM_1, t_star)
    RM_0 <- pmin(RM_0, t_star)

    CERM_draws[m] <- RM_1 - RM_0
  }

  list(
    mean = mean(CERM_draws),
    lower = quantile(CERM_draws, 0.025),
    upper = quantile(CERM_draws, 0.975),
    draws = CERM_draws
  )
}

#' Compute Average CERM for a county (ACERM)
#'
#' @param t_star Restriction time
#' @param X_county Covariate matrix for subjects in county
#' @param county_id County ID
#' @param e_hat_vec Propensity scores for subjects in county
#' @param fit Output from fit_outcome_bcf_dagar()
#' @param orig_to_internal Optional mapping from original county IDs to internal indices
#' @return List with county ACERM mean, 95% CI, and draws
estimate_county_acerm <- function(t_star, X_county, county_id, e_hat_vec, fit,
                                   orig_to_internal = NULL) {

  X_county <- as.matrix(X_county)
  n_county <- nrow(X_county)
  n_draws <- fit$n_save

  CERM_matrix <- matrix(0, nrow = n_draws, ncol = n_county)

  for (j in 1:n_county) {
    cerm_j <- estimate_cerm(t_star, X_county[j, ], county_id, e_hat_vec[j], fit,
                             orig_to_internal)
    CERM_matrix[, j] <- cerm_j$draws
  }

  ACERM_draws <- rowMeans(CERM_matrix)

  list(
    mean = mean(ACERM_draws),
    lower = quantile(ACERM_draws, 0.025),
    upper = quantile(ACERM_draws, 0.975),
    draws = ACERM_draws
  )
}

# ==============================================================================
# 6. MAIN WRAPPER FUNCTION
# ==============================================================================

#' PS-BCF-DAGAR: Full two-stage causal inference method
#'
#' Stage 1: Propensity score estimation with SoftBART + DAGAR
#' Stage 2: BCF outcome model with mu(X,e) + tau(X)*Z + DAGAR random effects
#'
#' @param time Observed survival times
#' @param status Censoring indicator (1 = event, 0 = censored)
#' @param X Covariate matrix (n x p)
#' @param Z Binary treatment indicator
#' @param cluster_id Cluster/county assignments
#' @param adj_matrix K x K spatial adjacency matrix
#' @param ordering DAGAR ordering (default: 1:K)
#' @param n_mcmc_ps MCMC iterations for propensity score (Stage 1)
#' @param burn_in_ps Burn-in for Stage 1
#' @param n_mcmc_out MCMC iterations for outcome model (Stage 2)
#' @param burn_in_out Burn-in for Stage 2
#' @param thin Thinning interval
#' @param num_tree_ps Trees for propensity score SoftBART
#' @param num_tree_mu Trees for prognostic SoftBART (mu)
#' @param num_tree_tau Trees for treatment effect SoftBART (tau)
#' @param k_mu Regularization for mu forest
#' @param k_tau Regularization for tau forest
#' @param verbose Print progress
#' @param ... Additional arguments passed to Stage 1 and Stage 2 functions
#' @return List with Stage 1 and Stage 2 results
ps_bcf_dagar <- function(time, status, X, Z, cluster_id, adj_matrix,
                          ordering = NULL,
                          n_mcmc_ps = 2000, burn_in_ps = 500,
                          n_mcmc_out = 2000, burn_in_out = 500,
                          thin = 5,
                          num_tree_ps = 50,
                          num_tree_mu = 50, num_tree_tau = 25,
                          k_mu = 2, k_tau = 3,
                          verbose = TRUE, ...) {

  # Validate inputs
  n <- length(time)
  if (length(status) != n || length(Z) != n || length(cluster_id) != n) {
    stop("time, status, Z, and cluster_id must have the same length")
  }
  X <- as.matrix(X)
  if (nrow(X) != n) {
    stop("X must have same number of rows as length of time")
  }

  K_adj <- nrow(adj_matrix)
  unique_clusters <- sort(unique(cluster_id))
  K <- length(unique_clusters)

  if (any(cluster_id < 1) || any(cluster_id > K_adj)) {
    stop("cluster_id values must be between 1 and ", K_adj)
  }

  # If not all clusters have data, subset the adjacency matrix
  if (K < K_adj) {
    if (verbose) {
      cat("Note: Data has", K, "of", K_adj, "clusters with observations\n")
      cat("      Subsetting adjacency matrix to observed clusters\n")
    }
    adj_matrix <- adj_matrix[unique_clusters, unique_clusters]
    rownames(adj_matrix) <- NULL
    colnames(adj_matrix) <- NULL
    cluster_id_map <- setNames(1:K, as.character(unique_clusters))
    cluster_id_orig <- cluster_id
    cluster_id <- cluster_id_map[as.character(cluster_id)]
  } else {
    cluster_id_orig <- cluster_id
  }

  # Handle ordering
  if (is.null(ordering)) {
    ordering <- 1:K
  } else {
    if (length(ordering) == K_adj && K < K_adj) {
      ordering <- 1:K
      if (verbose) {
        cat("      Ordering adjusted to 1:", K, " for subsetted matrix\n")
      }
    } else if (length(ordering) != K) {
      stop("ordering must be a permutation of 1:", K)
    }
  }

  if (verbose) {
    cat("==================================================\n")
    cat("PS-BCF-DAGAR: Bayesian Causal Forest with Spatial Effects\n")
    cat("==================================================\n")
    cat("N =", n, "| K =", K, "clusters\n")
    cat("Treated:", sum(Z == 1), "| Control:", sum(Z == 0), "\n")
    cat("Censored:", sum(status == 0), "(", round(100*mean(status==0), 1), "%)\n")
    cat("BCF: mu forest (", num_tree_mu, "trees) + tau forest (",
        num_tree_tau, "trees)\n")
    cat("DAGAR spatial priors in both PS and outcome models\n\n")
  }

  # Stage 1: Propensity Score with DAGAR
  ps_fit <- fit_ps_dagar(X, Z, cluster_id, adj_matrix, ordering = ordering,
                          n_mcmc = n_mcmc_ps, burn_in = burn_in_ps, thin = thin,
                          num_tree = num_tree_ps, verbose = verbose, ...)
  e_hat <- ps_fit$e_hat

  if (verbose) cat("\n")

  # Stage 2: BCF Outcome Model with DAGAR
  out_fit <- fit_outcome_bcf_dagar(time, status, X, Z, e_hat, cluster_id,
                                    adj_matrix, ordering = ordering,
                                    n_mcmc = n_mcmc_out, burn_in = burn_in_out,
                                    thin = thin,
                                    num_tree_mu = num_tree_mu,
                                    num_tree_tau = num_tree_tau,
                                    k_mu = k_mu, k_tau = k_tau,
                                    verbose = verbose, ...)

  if (verbose) {
    cat("\n==================================================\n")
    cat("Estimation complete.\n")
    cat("Use estimate_cerm() or estimate_county_acerm() for causal effects.\n")
    cat("==================================================\n")
  }

  # Create mapping from original county IDs to internal IDs
  if (exists("cluster_id_map")) {
    orig_to_internal <- cluster_id_map
  } else {
    orig_to_internal <- setNames(1:K, as.character(1:K))
  }

  list(
    ps_fit = ps_fit,
    out_fit = out_fit,
    e_hat = e_hat,
    n = n,
    K = K,
    cluster_id = cluster_id,
    cluster_id_orig = cluster_id_orig,
    orig_to_internal = orig_to_internal,
    unique_clusters = unique_clusters
  )
}
