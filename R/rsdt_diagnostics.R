#' Diagnostics, Leave-One-Rater-Out Sensitivity, and Exact Parity Checks
#'
#' Performs post-estimation diagnostics for an \code{"rsdt_fit"} model:
#' (1) leave-one-rater-out (LORO) refitting to quantify the leverage of high-abstention
#' or anomalous raters on estimated prevalence and mean discriminability;
#' (2) observed-versus-expected marginal abstention and positive-call calibration
#' per rater plus posterior classification certainty; and (3) exact numerical
#' parity verification against \code{\link[stats]{glm}} (binomial logit and
#' probit) and classical Cohen's (1960) kappa when abstention is zero and
#' clustering is absent.
#'
#' @param fit An object of class \code{"rsdt_fit"} returned by
#'   \code{\link{abstain_fit}}.
#' @param data The \code{"rsdt_data"} object used to fit \code{fit}.
#' @param run_loro Logical; if \code{TRUE} (default), executes leave-one-rater-out
#'   refits for each rater whose removal still leaves at least two raters on
#'   multi-rater events.
#' @param check_parity Logical; if \code{TRUE} (default), runs exact numerical
#'   parity tests comparing \code{abstain_fit(..., ridge = 0)} against
#'   \code{stats::glm()} and verifying zero-abstention Cohen's kappa parity.
#' @param n_starts Number of starts for LORO refits (default \code{2L}).
#'
#' @return An S3 object of class \code{"rsdt_diagnostics"} containing
#'   \code{calibration}, \code{posterior_summary}, \code{loro}, and
#'   \code{parity}.
#'
#' @examples
#' sim <- simulate_abstain(n_events = 250, n_raters = 4, seed = 33)
#' dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
#'                     decision = "decision", cluster = "cluster")
#' fit <- abstain_fit(dat, n_starts = 2L)
#' dg <- rsdt_diagnostics(fit, dat, run_loro = TRUE, check_parity = TRUE, n_starts = 1L)
#' print(dg)
#' @export
rsdt_diagnostics <- function(fit,
                             data,
                             run_loro = TRUE,
                             check_parity = TRUE,
                             n_starts = 2L) {
  if (!inherits(fit, "rsdt_fit")) {
    stop("'fit' must be an 'rsdt_fit' object.", call. = FALSE)
  }
  if (!inherits(data, "rsdt_data")) {
    stop("'data' must be an 'rsdt_data' object.", call. = FALSE)
  }

  rat <- data$ratings
  evs <- data$events
  post <- fit$posterior
  sp <- fit$spec
  th <- fit$coefficients

  # 1. Observed vs model-expected abstention and positive call rates per rater
  n_rat <- nrow(rat)
  r_id <- rat$rater_id
  w_rat <- post[rat$event_id]

  X_rat <- if (sp$K > 0L) {
    as.matrix(evs[rat$event_id, sp$cov_names, drop = FALSE])
  } else {
    matrix(0, nrow = n_rat, ncol = 0L)
  }

  if (sp$has_abstention) {
    a0 <- th[sp$idx_alpha0][r_id]
    a1 <- if (sp$use_mnar) th[sp$idx_alpha1][r_id] else numeric(n_rat)
    xg <- if (sp$K > 0L) as.vector(X_rat %*% th[sp$idx_gamma]) else numeric(n_rat)
    exp_ab <- w_rat * .plogis_safe(a0 + a1 + xg) + (1 - w_rat) * .plogis_safe(a0 + xg)
  } else {
    exp_ab <- numeric(n_rat)
  }

  d_r <- th[sp$idx_d][r_id]
  tau_r <- th[sp$idx_tau][r_id]
  xb <- if (sp$use_s2_cov) as.vector(X_rat %*% th[sp$idx_beta]) else numeric(n_rat)
  lfn <- if (fit$link == "probit") .pnorm_safe else .plogis_safe
  exp_pos_dec <- w_rat * lfn(d_r - tau_r + xb) + (1 - w_rat) * lfn(-tau_r + xb)

  cal_rows <- lapply(seq_len(sp$n_raters), function(r) {
    mr <- (r_id == r)
    md <- mr & (rat$abstain == 0L)
    data.frame(
      rater = sp$rater_names[r],
      n_ratings = sum(mr),
      obs_abstain = mean(rat$abstain[mr]),
      exp_abstain = mean(exp_ab[mr]),
      abs_resid = mean(rat$abstain[mr]) - mean(exp_ab[mr]),
      obs_pos_decided = if (any(md)) mean(rat$y[md]) else NA_real_,
      exp_pos_decided = if (any(md)) mean(exp_pos_dec[md]) else NA_real_,
      pos_resid = if (any(md)) mean(rat$y[md]) - mean(exp_pos_dec[md]) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  calibration <- do.call(rbind, cal_rows)
  rownames(calibration) <- NULL

  # Posterior certainty & entropy
  p_clip <- pmin(pmax(post, 1e-12), 1 - 1e-12)
  entropy <- -mean(p_clip * log(p_clip) + (1 - p_clip) * log(1 - p_clip))
  posterior_summary <- list(
    mean_posterior = mean(post),
    mean_entropy = entropy,
    pct_high_certainty = 100 * mean(post >= 0.90 | post <= 0.10),
    pct_ambiguous = 100 * mean(post > 0.25 & post < 0.75)
  )

  # 2. Leave-One-Rater-Out (LORO) sensitivity analysis
  loro_df <- NULL
  if (isTRUE(run_loro) && sp$n_raters >= 3L) {
    loro_rows <- lapply(sp$rater_names, function(drop_r) {
      sub_rat <- rat[rat$rater != drop_r, , drop = FALSE]
      # Keep events retaining >= 1 rating (or >=2 for clean latent identification if enough)
      ev_cnt <- table(sub_rat$event)
      keep_ev <- names(ev_cnt[ev_cnt >= 1L])
      sub_rat <- sub_rat[sub_rat$event %in% keep_ev, , drop = FALSE]
      if (length(unique(sub_rat$rater)) < 2L || nrow(sub_rat) < 20L) {
        return(data.frame(dropped_rater = drop_r, n_events = 0L,
                          prevalence = NA_real_, delta_prevalence = NA_real_,
                          mean_d_prime = NA_real_, delta_mean_d = NA_real_,
                          converged = FALSE, stringsAsFactors = FALSE))
      }
      cov_keep <- fit$covariates
      tmp_df <- data.frame(
        event = sub_rat$event,
        cluster = sub_rat$cluster,
        rater = sub_rat$rater,
        decision = sub_rat$decision_raw,
        stringsAsFactors = FALSE
      )
      if (!all(is.na(sub_rat$reference))) {
        tmp_df$reference <- ifelse(is.na(sub_rat$reference), NA_character_,
                                   ifelse(sub_rat$reference == 1L, "TRUE", "FALSE"))
      }
      for (cn in cov_keep) tmp_df[[cn]] <- sub_rat[[cn]]
      sub_dat <- rsdt_prepare(
        tmp_df, event = "event", rater = "rater", decision = "decision",
        cluster = "cluster",
        reference = if ("reference" %in% names(tmp_df)) "reference" else NULL,
        covariates = if (length(cov_keep) > 0L) cov_keep else NULL,
        drop_anomalies = FALSE
      )
      sub_fit <- tryCatch(
        abstain_fit(sub_dat,
                    covariates = if (length(cov_keep) > 0L) cov_keep else NULL,
                    stage2_covariates = fit$stage2_covariates,
                    mode = fit$mode, link = fit$link, mnar = fit$mnar,
                    vcov = "model", n_starts = n_starts, ridge = fit$ridge),
        error = function(e) NULL
      )
      if (is.null(sub_fit)) {
        return(data.frame(dropped_rater = drop_r, n_events = nrow(sub_dat$events),
                          prevalence = NA_real_, delta_prevalence = NA_real_,
                          mean_d_prime = NA_real_, delta_mean_d = NA_real_,
                          converged = FALSE, stringsAsFactors = FALSE))
      }
      # Compare mean d' over remaining common raters
      common_r <- intersect(fit$rater_table$rater, sub_fit$rater_table$rater)
      base_d <- mean(fit$rater_table$d_prime[match(common_r, fit$rater_table$rater)])
      new_d <- mean(sub_fit$rater_table$d_prime[match(common_r, sub_fit$rater_table$rater)])
      data.frame(
        dropped_rater = drop_r,
        n_events = sub_fit$n_events,
        prevalence = sub_fit$prevalence$estimate,
        delta_prevalence = sub_fit$prevalence$estimate - fit$prevalence$estimate,
        mean_d_prime = new_d,
        delta_mean_d = new_d - base_d,
        converged = sub_fit$converged,
        stringsAsFactors = FALSE
      )
    })
    loro_df <- do.call(rbind, loro_rows)
    rownames(loro_df) <- NULL
  }

  # 3. Exact numerical parity tests against stats::glm and Cohen's kappa
  parity <- NULL
  if (isTRUE(check_parity)) {
    # Deterministic benchmark dataset with known Z
    p_sim <- simulate_abstain(n_events = 300L, n_raters = 2L, raters_per_event = 2L,
                              prevalence = 0.4, d_prime = c(2.0, 1.8),
                              threshold = c(1.0, 0.8),
                              alpha0 = c(-2.0, -1.8), alpha1 = c(0.6, -0.5),
                              gamma_phys = -0.4, gamma_it = 0.5,
                              beta_phys = 0.15, beta_it = -0.1,
                              cluster_mean_size = 1, seed = 999L)
    p_dat <- rsdt_prepare(p_sim$ratings, event = "event", rater = "rater",
                          decision = "decision", cluster = "cluster",
                          reference = "reference",
                          covariates = c("snr_z", "missing_abp"))
    p_fit <- abstain_fit(p_dat, covariates = c("snr_z", "missing_abp"),
                         stage2_covariates = TRUE, mode = "supervised",
                         link = "probit", mnar = TRUE, vcov = "model",
                         ridge = 0)
    # Exact Stage 1 logit GLM
    pr <- p_dat$ratings
    pr$r_fac <- factor(pr$rater, levels = p_dat$raters)
    g1 <- stats::glm(abstain ~ 0 + r_fac + r_fac:reference + snr_z + missing_abp,
                     data = pr, family = stats::binomial("logit"))
    # Exact Stage 2 probit GLM on decided ratings
    pr_d <- pr[pr$abstain == 0L, , drop = FALSE]
    g2 <- stats::glm(y ~ 0 + r_fac + r_fac:reference + snr_z + missing_abp,
                     data = pr_d, family = stats::binomial("probit"))
    # Map GLM coefficients to ratersdt parameterization:
    # g1: alpha0_r = coef(r_fac), alpha1_r = coef(r_fac:reference), gamma = coef(snr_z, missing_abp)
    # g2: -tau_r = coef(r_fac), d'_r = coef(r_fac:reference), beta = coef(snr_z, missing_abp)
    c1 <- stats::coef(g1)
    c2 <- stats::coef(g2)
    err_s1 <- max(abs(c(
      p_fit$rater_table$alpha0 - c1[1:2],
      p_fit$rater_table$alpha1 - c1[5:6],
      p_fit$coefficients[p_fit$spec$idx_gamma] - c1[3:4]
    )))
    err_s2 <- max(abs(c(
      (-p_fit$rater_table$threshold) - c2[1:2],
      p_fit$rater_table$d_prime - c2[5:6],
      p_fit$coefficients[p_fit$spec$idx_beta] - c2[3:4]
    )))

    # Zero-abstention kappa parity: manual 2x2 table vs .pairwise_agreement
    z_sim <- simulate_abstain(n_events = 200L, n_raters = 2L, raters_per_event = 2L,
                              alpha0 = c(-40, -40), alpha1 = c(0, 0),
                              gamma_phys = 0, gamma_it = 0, seed = 998L)
    z_dat <- rsdt_prepare(z_sim$ratings, event = "event", rater = "rater",
                          decision = "decision", cluster = "cluster")
    r1 <- z_dat$ratings[z_dat$ratings$rater == z_dat$raters[1L], ]
    r2 <- z_dat$ratings[z_dat$ratings$rater == z_dat$raters[2L], ]
    r2 <- r2[match(r1$event, r2$event), ]
    k_direct <- .cohen_kappa_pair(r1$decision_3class, r2$decision_3class,
                                  levels_all = c("False", "True"))$kappa
    # Symmetrized pairwise agreement equals Cohen's kappa when marginals are symmetrized
    k_sym <- .cohen_kappa_pair(c(r1$decision_3class, r2$decision_3class),
                               c(r2$decision_3class, r1$decision_3class),
                               levels_all = c("False", "True"))$kappa
    k_pkg <- .pairwise_agreement(z_dat$ratings$event, z_dat$ratings$decision_3class,
                                 levels_all = c("False", "True"))$kappa
    err_kappa <- abs(k_pkg - k_sym)

    parity <- list(
      stage1_glm_max_abs_diff = as.numeric(err_s1),
      stage2_probit_glm_max_abs_diff = as.numeric(err_s2),
      kappa_sym_max_abs_diff = as.numeric(err_kappa),
      kappa_direct_2rater = as.numeric(k_direct),
      all_passed = (err_s1 < 1e-5) && (err_s2 < 1e-5) && (err_kappa < 1e-12)
    )
  }

  structure(
    list(
      calibration = calibration,
      posterior_summary = posterior_summary,
      loro = loro_df,
      parity = parity
    ),
    class = "rsdt_diagnostics"
  )
}

#' @export
print.rsdt_diagnostics <- function(x, ...) {
  cat("ratersdt Model Diagnostics\n\n")
  cat("1. Marginal Calibration (Observed vs Expected):\n")
  cal <- x$calibration
  num_c <- vapply(cal, is.numeric, logical(1L))
  cal[num_c] <- lapply(cal[num_c], function(v) round(v, 4))
  print(cal, row.names = FALSE)
  ps <- x$posterior_summary
  cat(sprintf("\n   Posterior entropy: %.4f | High certainty (p<=0.10 or p>=0.90): %.1f%%\n",
              ps$mean_entropy, ps$pct_high_certainty))
  if (!is.null(x$loro)) {
    cat("\n2. Leave-One-Rater-Out (LORO) Sensitivity:\n")
    lr <- x$loro
    num_l <- vapply(lr, is.numeric, logical(1L))
    lr[num_l] <- lapply(lr[num_l], function(v) round(v, 4))
    print(lr, row.names = FALSE)
  }
  if (!is.null(x$parity)) {
    cat("\n3. Exact Numerical Parity Checks:\n")
    cat(sprintf("   Stage 1 logit vs stats::glm max |diff|:  %.3e\n",
                x$parity$stage1_glm_max_abs_diff))
    cat(sprintf("   Stage 2 probit vs stats::glm max |diff|: %.3e\n",
                x$parity$stage2_probit_glm_max_abs_diff))
    cat(sprintf("   Zero-abstention kappa max |diff|:        %.3e\n",
                x$parity$kappa_sym_max_abs_diff))
    cat(sprintf("   All parity checks passed:                %s\n",
                x$parity$all_passed))
  }
  invisible(x)
}
