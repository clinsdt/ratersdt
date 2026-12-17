# ==============================================================================
# Replication Script 1: 24-Condition ADEMP Monte Carlo Simulation for ratersdt
# ==============================================================================
# Requirements: R (>= 4.1.0), ratersdt (0.1.0), base package parallel.
# Usage:
#   Rscript 01_simulation.R
#   (Set environment variable RSDT_SIM_REPS=250 for full paper run, or smaller
#    value such as RSDT_SIM_REPS=20 for quick verification.)
# ==============================================================================

suppressPackageStartupMessages({
  library(parallel)
  library(ratersdt)
})

n_reps <- as.integer(Sys.getenv("RSDT_SIM_REPS", unset = "200"))
n_cores <- min(9L, max(1L, parallel::detectCores() - 1L))
out_dir <- "results_simulation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

true_pi <- 0.28
true_d <- c(3.4, 3.2, 2.9, 2.1, 2.6)
true_tau <- c(1.9, 1.8, 1.4, 1.2, 1.2)
true_mean_d <- mean(true_d)

grid <- expand.grid(
  mechanism = c("MCAR", "MNAR_uniform", "MNAR_opposite"),
  abstain_level = c("Moderate", "High"),
  clustering = c("Independent", "Clustered"),
  n_events = c(600L, 2500L),
  stringsAsFactors = FALSE
)
grid$cond_id <- seq_len(nrow(grid))

get_params <- function(row) {
  a0 <- if (row$abstain_level == "Moderate") {
    c(-3.3, -3.1, -2.8, -2.1, -2.5)
  } else {
    c(-1.9, -1.7, -1.4, -0.8, -1.1)
  }
  if (row$mechanism == "MCAR") {
    a1 <- rep(0, 5L); gp <- 0; gi <- 0
  } else if (row$mechanism == "MNAR_uniform") {
    a1 <- rep(1.3, 5L); gp <- -0.60; gi <- 0.50
  } else {
    a1 <- c(0.85, 0.75, -0.95, -1.05, -1.25); gp <- -0.60; gi <- 0.50
  }
  cl_sz <- if (row$clustering == "Clustered") 4.0 else 1.0
  icc <- if (row$clustering == "Clustered") 0.35 else 0.0
  list(alpha0 = a0, alpha1 = a1, gamma_phys = gp, gamma_it = gi,
       cluster_mean_size = cl_sz, icc_latent = icc)
}

run_rep <- function(crow, rep_id) {
  p <- get_params(crow)
  s <- 20261216L + crow$cond_id * 10000L + rep_id
  sim <- simulate_abstain(
    n_events = crow$n_events, n_raters = 5L, raters_per_event = 2L,
    prevalence = true_pi, d_prime = true_d, threshold = true_tau,
    alpha0 = p$alpha0, alpha1 = p$alpha1,
    gamma_phys = p$gamma_phys, gamma_it = p$gamma_it,
    beta_phys = 0.10, beta_it = -0.10, p_missing_abp = 0.55,
    cluster_mean_size = p$cluster_mean_size, icc_latent = p$icc_latent,
    link = "probit", seed = s
  )
  dat <- rsdt_prepare(
    sim$ratings, event = "event", rater = "rater", decision = "decision",
    cluster = "cluster", reference = "reference",
    covariates = c("snr_z", "missing_abp"), drop_anomalies = FALSE
  )
  fit_full <- tryCatch(
    abstain_fit(dat, covariates = c("snr_z", "missing_abp"),
                stage2_covariates = TRUE, mode = "latent", link = "probit",
                mnar = TRUE, vcov = "cluster", n_starts = 1L, max_iter = 100L,
                ridge = 0.05, seed = s),
    error = function(e) NULL
  )
  if (is.null(fit_full) || !fit_full$converged) {
    return(data.frame(converged = FALSE))
  }
  cmp <- tryCatch(
    abstain_compare(dat, fit = fit_full, covariates = c("snr_z", "missing_abp"),
                    mode = "latent", link = "probit", vcov = "cluster",
                    n_starts = 1L, ridge = 0.05, seed = s),
    error = function(e) NULL
  )
  if (is.null(cmp)) return(data.frame(converged = FALSE))

  ct <- fit_full$covariate_table
  gp_r <- ct[ct$stage == "Abstention (Stage 1)" & ct$covariate == "snr_z", ]
  gi_r <- ct[ct$stage == "Abstention (Stage 1)" & ct$covariate == "missing_abp", ]
  data.frame(
    converged = TRUE,
    kappa_inflation = cmp$kappa_inflation,
    cc_prev = cmp$model_table$prevalence[1L],
    ds_prev = cmp$model_table$prevalence[2L],
    rsdt_prev = fit_full$prevalence$estimate,
    cc_mean_d = cmp$model_table$mean_d_prime[1L],
    ds_mean_d = cmp$model_table$mean_d_prime[2L],
    rsdt_mean_d = mean(fit_full$rater_table$d_prime),
    cov_pi_mod = as.integer(abs(fit_full$prevalence$estimate - true_pi) <= 1.96 * fit_full$prevalence$se_model),
    cov_pi_cl = as.integer(abs(fit_full$prevalence$estimate - true_pi) <= 1.96 * fit_full$prevalence$se_cluster),
    cov_gp_mod = as.integer(abs(gp_r$estimate[1L] - p$gamma_phys) <= 1.96 * gp_r$se_model[1L]),
    cov_gp_cl = as.integer(abs(gp_r$estimate[1L] - p$gamma_phys) <= 1.96 * gp_r$se_cluster[1L]),
    cov_gi_mod = as.integer(abs(gi_r$estimate[1L] - p$gamma_it) <= 1.96 * gi_r$se_model[1L]),
    cov_gi_cl = as.integer(abs(gi_r$estimate[1L] - p$gamma_it) <= 1.96 * gi_r$se_cluster[1L]),
    rej_lrt = as.integer(fit_full$mnar_test$lrt_p < 0.05),
    rej_wald_cl = as.integer(fit_full$mnar_test$wald_p < 0.05)
  )
}

summaries <- vector("list", nrow(grid))
for (ci in seq_len(nrow(grid))) {
  crow <- grid[ci, , drop = FALSE]
  reps <- parallel::mclapply(seq_len(n_reps), function(r) run_rep(crow, r), mc.cores = n_cores)
  ok <- Filter(function(z) is.data.frame(z) && isTRUE(z$converged[1L]), reps)
  df <- do.call(rbind, ok)
  summaries[[ci]] <- data.frame(
    cond_id = crow$cond_id, mechanism = crow$mechanism,
    abstain_level = crow$abstain_level, clustering = crow$clustering,
    n_events = crow$n_events, n_converged = nrow(df),
    kappa_inflation = mean(df$kappa_inflation),
    pi_bias_cc = mean(df$cc_prev - true_pi),
    pi_bias_ds = mean(df$ds_prev - true_pi),
    pi_bias_rsdt = mean(df$rsdt_prev - true_pi),
    md_bias_cc = mean(df$cc_mean_d - true_mean_d),
    md_bias_ds = mean(df$ds_mean_d - true_mean_d),
    md_bias_rsdt = mean(df$rsdt_mean_d - true_mean_d),
    cov_pi_mod = mean(df$cov_pi_mod), cov_pi_cl = mean(df$cov_pi_cl),
    cov_gp_mod = mean(df$cov_gp_mod), cov_gp_cl = mean(df$cov_gp_cl),
    cov_gi_mod = mean(df$cov_gi_mod), cov_gi_cl = mean(df$cov_gi_cl),
    mnar_lrt_rej = mean(df$rej_lrt), mnar_wald_cl_rej = mean(df$rej_wald_cl),
    stringsAsFactors = FALSE
  )
}

res_df <- do.call(rbind, summaries)
write.csv(res_df, file.path(out_dir, "sim_24conditions_summary.csv"), row.names = FALSE)
print(res_df)
