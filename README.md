# PS-BCF-DAGAR: Causal Inference for Spatially Associated Survival Data

R implementation for **"Estimation of cluster-specific causal effects on spatially associated survival data using SoftBART"** (AOAS v2).

## Method

A two-stage Bayesian framework combining:

- **Stage 1 (Propensity Score):** SoftBART probit model with DAGAR spatial random effects for treatment assignment
- **Stage 2 (Outcome):** Bayesian Causal Forest (BCF) decomposition of a log-normal AFT survival model with DAGAR spatial random effects

Key features:
- DAGAR (Directed Acyclic Graph Auto-Regressive) prior for spatial dependence
- BCF separation: prognostic function mu(X, e_hat) + heterogeneous treatment effect tau(X) * Z
- Causal Effect on Restricted Mean (CERM) survival time estimation
- County-level Average CERM (ACERM) with full posterior uncertainty

## Files

| File | Description |
|------|-------------|
| `ps_lnd_dagar.R` | Core implementation (all functions) |
| `example_ps_lnd_dagar.R` | Quick usage example with simulated data |
| `run_sim_once.R` | Single-replication simulation with full diagnostics |
| `simulation_study.R` | Multi-replication simulation study |
| `code_explanation.Rmd` | Line-by-line code documentation with manuscript notation |
| `code_explanation.html` | Rendered HTML documentation |

## Requirements

```r
install.packages(c("SoftBart", "MASS", "truncnorm"))
```

## Quick Start

```r
source("ps_lnd_dagar.R")

fit <- ps_bcf_dagar(
  time = time, status = status, X = X, Z = Z,
  cluster_id = cluster_id, adj_matrix = adj_matrix,
  ordering = 1:K,
  n_mcmc_ps = 2000, burn_in_ps = 500,
  n_mcmc_out = 2000, burn_in_out = 500,
  thin = 2, verbose = TRUE
)

# Individual causal effect on restricted mean survival
cerm <- estimate_cerm(t_star, X[i,], cluster_id[i], e_hat[i], fit$out_fit, fit$orig_to_internal)

# County-level average causal effect
acerm <- estimate_county_acerm(t_star, X_county, k, e_hat_county, fit$out_fit, fit$orig_to_internal)
```

## Citation

Ghosh, D. et al. "Estimation of cluster-specific causal effects on spatially associated survival data using SoftBART." *Annals of Applied Statistics* (submitted).
