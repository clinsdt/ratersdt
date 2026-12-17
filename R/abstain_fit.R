#' Fit Two-Stage IRTree-SDT Model With Non-Ignorable Rater Abstention
#'
#' Estimates a two-stage item-response tree and signal detection theory
#' (IRTree-SDT) model for binary ratings when raters can abstain (e.g.,
#' \code{Uncertain}, \code{Reject}, or \code{Defer}). Stage 1 models the
#' probability of abstention as a logistic function of the latent binary event
#' class (capturing MNAR abstention) and event-level covariates (such as
#' physical waveform SNR or missing telemetry channels). Stage 2 models the
#' conditional positive classification probability given a decided response via
#' probit or logit SDT, decoupling rater discriminability (\eqn{d'_r}) from
#' decision threshold (\eqn{\tau_r}) and symmetric criterion (\eqn{c_r}).
#'
#' @param data An object of class \code{"rsdt_data"} produced by
#'   \code{\link{rsdt_prepare}}.
#' @param covariates Optional character vector of event-level covariate names
#'   in \code{data$events} to include in Stage 1 (abstention) and optionally
#'   Stage 2 (decision). If \code{NULL}, fits the covariate-free model.
#' @param stage2_covariates Logical; if \code{TRUE} (default when
#'   \code{covariates} is supplied), includes \code{covariates} in Stage 2
#'   decision linear predictors as well as Stage 1.
#' @param mode Estimation mode: \code{"latent"} (default; estimates latent
#'   class without using adjudicated reference labels), \code{"semisupervised"}
#'   (uses observed \code{data$events$reference} where non-missing and
#'   integrates over latent class elsewhere), or \code{"supervised"} (requires
#'   complete binary \code{reference} labels).
#' @param link Link function for Stage 2 SDT decision node: \code{"probit"}
#'   (default, yielding classical Gaussian SDT \eqn{d'}) or \code{"logit"}.
#' @param mnar Logical; if \code{TRUE} (default), estimates rater-specific
#'   true-class abstention slopes \eqn{\alpha_{r1}}. Setting \code{mnar = FALSE}
#'   constrains \eqn{\alpha_{r1} = 0} (nested MAR/MCAR abstention model).
#' @param vcov Variance-covariance estimator: \code{"cluster"} (default;
#'   patient/record-clustered Liang-Zeger sandwich estimator), \code{"model"}
#'   (inverse observed Fisher information), or \code{"bootstrap"} (cluster
#'   block bootstrap).
#' @param n_boot Number of cluster bootstrap replicates when
#'   \code{vcov = "bootstrap"}.
#' @param n_starts Number of random/structured starting points for multi-start
#'   EM optimization in latent mode (default \code{5L}).
#' @param max_iter Maximum EM iterations per start before BFGS marginal polish.
#' @param tol Convergence tolerance for EM log-likelihood increment.
#' @param ridge Small positive L2 penalty on slope/intercept parameters
#'   (default \code{1e-4}) to stabilize estimation under separation (e.g., when
#'   a rater has zero abstentions in one class). Set \code{ridge = 0} for
#'   unpenalized maximum likelihood parity verification.
#' @param seed Optional integer seed for reproducible multi-start or bootstrap
#'   sampling.
#'
#' @return An S3 object of class \code{"rsdt_fit"} containing parameter
#'   estimates, rater-level SDT and abstention tables, covariate effect tables,
#'   model-based and cluster-robust covariance matrices, event-level posterior
#'   probabilities \eqn{P(Z_i = 1 \mid Y_i, x_i)}, information criteria
#'   (AIC, BIC), and a likelihood-ratio test of MNAR abstention when
#'   \code{mnar = TRUE}.
#'
#' @examples
#' sim <- simulate_abstain(n_events = 400, n_raters = 4, seed = 101)
#' dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
#'                     decision = "decision", cluster = "cluster",
#'                     covariates = c("snr_z", "missing_abp"))
#' fit <- abstain_fit(dat, covariates = c("snr_z", "missing_abp"),
#'                    mode = "latent", vcov = "cluster", n_starts = 2L)
#' summary(fit)
#' @export
abstain_fit <- function(data,
                        covariates = NULL,
                        stage2_covariates = TRUE,
                        mode = c("latent", "semisupervised", "supervised"),
                        link = c("probit", "logit"),
                        mnar = TRUE,
                        vcov = c("cluster", "model", "bootstrap", "none"),
                        n_boot = 200L,
                        n_starts = 5L,
                        max_iter = 150L,
                        tol = 1e-7,
                        ridge = 0.05,
                        seed = NULL) {
  if (!inherits(data, "rsdt_data")) {
    stop("'data' must be an 'rsdt_data' object from rsdt_prepare().", call. = FALSE)
  }
  mode <- match.arg(mode)
  link <- match.arg(link)
  vcov_type <- match.arg(vcov)

  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else {
      NULL
    }
    on.exit({
      if (is.null(old_seed)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      } else {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }

  rat <- data$ratings
  evs <- data$events
  n_ev <- nrow(evs)
  n_raters <- length(data$raters)
  rater_names <- data$raters

  # Covariate design matrix (event-level and rating-level)
  cov_names <- if (is.null(covariates)) character(0) else as.character(covariates)
  if (length(cov_names) > 0L) {
    miss_c <- setdiff(cov_names, names(evs))
    if (length(miss_c) > 0L) {
      stop("Covariate(s) not found in prepared data: ",
           paste(miss_c, collapse = ", "), call. = FALSE)
    }
    X_ev <- as.matrix(evs[, cov_names, drop = FALSE])
    storage.mode(X_ev) <- "double"
    if (any(!is.finite(X_ev))) {
      stop("Non-finite values detected in covariates. Impute or filter before fitting.",
           call. = FALSE)
    }
    X_rat <- X_ev[rat$event_id, , drop = FALSE]
  } else {
    X_ev <- matrix(0, nrow = n_ev, ncol = 0L)
    X_rat <- matrix(0, nrow = nrow(rat), ncol = 0L)
  }
  K <- ncol(X_ev)
  use_s2_cov <- isTRUE(stage2_covariates) && K > 0L

  # Observed reference vector according to mode
  z_obs <- rep(NA_integer_, n_ev)
  if (mode == "supervised") {
    if (any(is.na(evs$reference))) {
      stop("Supervised mode requires complete binary reference labels.", call. = FALSE)
    }
    z_obs <- as.integer(evs$reference)
  } else if (mode == "semisupervised") {
    z_obs <- as.integer(evs$reference)
    if (all(is.na(z_obs))) {
      mode <- "latent"
    }
  }

  has_abstention <- any(rat$abstain == 1L)
  use_mnar <- isTRUE(mnar) && has_abstention

  # Parameter layout index map
  spec <- .build_param_spec(n_raters = n_raters, K = K,
                            has_abstention = has_abstention,
                            use_mnar = use_mnar,
                            use_s2_cov = use_s2_cov,
                            estimate_pi = (mode != "supervised"),
                            rater_names = rater_names,
                            cov_names = cov_names)

  # Precompute rating arrays, sign vectors, and fast event-summation layout
  r_masks <- lapply(seq_len(n_raters), function(r) which(rat$rater_id == r))
  # Check if events have constant rater count in contiguous sorted order for C-level colSums
  ev_counts_vec <- tabulate(rat$event_id, nbins = n_ev)
  const_m <- if (length(unique(ev_counts_vec)) == 1L &&
                 identical(rat$event_id, rep(seq_len(n_ev), each = ev_counts_vec[1L]))) {
    ev_counts_vec[1L]
  } else {
    0L
  }
  A_vec <- rat$abstain
  Y_vec <- ifelse(is.na(rat$y), 0L, rat$y)
  dec_mask <- (A_vec == 0L)
  dec_idx <- which(dec_mask)
  ctx <- list(
    n_ev = n_ev,
    n_rat = nrow(rat),
    n_raters = n_raters,
    ev_id = rat$event_id,
    const_m = const_m,
    r_id = rat$rater_id,
    r_masks = r_masks,
    cl_id = evs$cluster_id,
    n_clusters = length(data$clusters),
    A = A_vec,
    sA = 2 * A_vec - 1,
    Y = Y_vec,
    sY_dec = 2 * Y_vec[dec_idx] - 1,
    dec_mask = dec_mask,
    dec_idx = dec_idx,
    X_rat = X_rat,
    z_obs = z_obs,
    obs_mask = !is.na(z_obs),
    any_obs = any(!is.na(z_obs)),
    any_unobs = any(is.na(z_obs)),
    link = link,
    ridge = ridge,
    spec = spec
  )

  # Fit via exact analytic-gradient BFGS (multi-start in latent mode)
  fit_core <- .fit_ratersdt_core(ctx, n_starts = if (mode == "supervised") 1L else max(1L, as.integer(n_starts)),
                                 max_iter = max_iter, tol = tol)

  # Compute exact marginal log-likelihood, posterior, and optional covariance
  theta_hat <- fit_core$theta
  eval_hat <- .marg_loglik_and_scores(theta_hat, ctx, include_ridge = TRUE,
                                      need_scores_ev = (vcov_type != "none"))
  ll_unpen <- eval_hat$loglik_raw

  P <- ctx$n_clusters
  M <- length(theta_hat)
  V_boot <- NULL
  if (vcov_type == "none") {
    V_model <- matrix(NA_real_, nrow = M, ncol = M)
    V_cluster <- matrix(NA_real_, nrow = M, ncol = M)
    V_active <- V_model
  } else {
    H <- .hessian_from_grad(theta_hat, ctx, include_ridge = TRUE)
    V_model <- .safe_solve(H)
    V_model <- 0.5 * (V_model + t(V_model))

    S_ev <- eval_hat$scores_ev
    if (P < 2L) {
      if (vcov_type %in% c("cluster", "bootstrap")) {
        warning("Cluster-robust variance requires at least 2 clusters (found ",
                P, "); falling back to model-based inverse-Hessian covariance.",
                call. = FALSE)
        vcov_type <- "model"
      }
      V_cluster <- V_model
    } else {
      U_cl <- if (P < n_ev) rowsum(S_ev, group = ctx$cl_id, reorder = FALSE) else S_ev
      df_adj <- P / (P - 1L)
      meat <- crossprod(U_cl)
      V_cluster <- df_adj * (V_model %*% meat %*% V_model)
      V_cluster <- 0.5 * (V_cluster + t(V_cluster))
    }

    if (vcov_type == "bootstrap") {
      V_boot <- .cluster_bootstrap_vcov(data, covariates, stage2_covariates, mode,
                                        link, mnar, ridge, theta_hat, n_boot)
      V_active <- V_boot
    } else if (vcov_type == "cluster") {
      V_active <- V_cluster
    } else {
      V_active <- V_model
    }
  }

  names(theta_hat) <- spec$names
  dimnames(V_model) <- list(spec$names, spec$names)
  dimnames(V_cluster) <- list(spec$names, spec$names)
  dimnames(V_active) <- list(spec$names, spec$names)

  # Nested LRT for MNAR abstention (H0: alpha_{r1} = 0 for all r)
  mnar_test <- NULL
  if (use_mnar && vcov_type != "none") {
    spec_null <- .build_param_spec(n_raters = n_raters, K = K,
                                   has_abstention = has_abstention,
                                   use_mnar = FALSE,
                                   use_s2_cov = use_s2_cov,
                                   estimate_pi = (mode != "supervised"),
                                   rater_names = rater_names,
                                   cov_names = cov_names)
    ctx_null <- ctx
    ctx_null$spec <- spec_null
    fit_null <- .fit_ratersdt_core(ctx_null, n_starts = if (mode == "supervised") 1L else max(1L, min(3L, as.integer(n_starts))),
                                   max_iter = max_iter, tol = tol)
    ll_null_unpen <- .marg_loglik_and_scores(fit_null$theta, ctx_null, include_ridge = FALSE,
                                             need_scores_ev = FALSE)$loglik_raw
    lrt_stat <- max(0, 2 * (ll_unpen - ll_null_unpen))
    df_lrt <- n_raters
    p_lrt <- stats::pchisq(lrt_stat, df = df_lrt, lower.tail = FALSE)

    idx_a1 <- spec$idx_alpha1
    a1_hat <- theta_hat[idx_a1]
    V_a1 <- V_active[idx_a1, idx_a1, drop = FALSE]
    wald_stat <- as.numeric(t(a1_hat) %*% .safe_solve(V_a1) %*% a1_hat)
    p_wald <- stats::pchisq(max(0, wald_stat), df = df_lrt, lower.tail = FALSE)
    mnar_test <- list(
      lrt_stat = lrt_stat,
      df = df_lrt,
      lrt_p = p_lrt,
      wald_stat = max(0, wald_stat),
      wald_p = p_wald,
      null_loglik = ll_null_unpen
    )
  }

  # Build readable parameter tables with SEs
  tables <- .extract_param_tables(theta_hat, V_active, V_model, V_cluster,
                                  spec, link, z_obs)

  n_par <- length(theta_hat)
  aic <- -2 * ll_unpen + 2 * n_par
  bic <- -2 * ll_unpen + log(n_ev) * n_par

  structure(
    list(
      coefficients = theta_hat,
      vcov = V_active,
      vcov_model = V_model,
      vcov_cluster = V_cluster,
      vcov_boot = V_boot,
      vcov_type = vcov_type,
      prevalence = tables$prevalence,
      rater_table = tables$rater_table,
      covariate_table = tables$covariate_table,
      posterior = eval_hat$posterior,
      event_ids = evs$event,
      loglik = ll_unpen,
      loglik_penalized = eval_hat$loglik,
      npar = n_par,
      n_events = n_ev,
      n_clusters = P,
      n_raters = n_raters,
      aic = aic,
      bic = bic,
      mnar = use_mnar,
      mnar_test = mnar_test,
      mode = mode,
      link = link,
      covariates = cov_names,
      stage2_covariates = use_s2_cov,
      has_abstention = has_abstention,
      ridge = ridge,
      converged = fit_core$converged,
      max_grad = max(abs(eval_hat$grad)),
      spec = spec
    ),
    class = "rsdt_fit"
  )
}

# Build clean parameter vector indexing specification
.build_param_spec <- function(n_raters, K, has_abstention, use_mnar,
                              use_s2_cov, estimate_pi, rater_names, cov_names) {
  pos <- 0L
  names_vec <- character(0)
  pen_mask <- logical(0)

  idx_pi <- integer(0)
  if (estimate_pi) {
    pos <- pos + 1L
    idx_pi <- pos
    names_vec <- c(names_vec, "logit_pi")
    pen_mask <- c(pen_mask, FALSE)
  }

  idx_alpha0 <- integer(0)
  idx_alpha1 <- integer(0)
  idx_gamma <- integer(0)
  if (has_abstention) {
    idx_alpha0 <- seq.int(pos + 1L, pos + n_raters)
    pos <- pos + n_raters
    names_vec <- c(names_vec, paste0("alpha0_", rater_names))
    pen_mask <- c(pen_mask, rep(TRUE, n_raters))

    if (use_mnar) {
      idx_alpha1 <- seq.int(pos + 1L, pos + n_raters)
      pos <- pos + n_raters
      names_vec <- c(names_vec, paste0("alpha1_", rater_names))
      pen_mask <- c(pen_mask, rep(TRUE, n_raters))
    }

    if (K > 0L) {
      idx_gamma <- seq.int(pos + 1L, pos + K)
      pos <- pos + K
      names_vec <- c(names_vec, paste0("gamma_", cov_names))
      pen_mask <- c(pen_mask, rep(TRUE, K))
    }
  }

  idx_d <- seq.int(pos + 1L, pos + n_raters)
  pos <- pos + n_raters
  names_vec <- c(names_vec, paste0("dprime_", rater_names))
  pen_mask <- c(pen_mask, rep(TRUE, n_raters))

  idx_tau <- seq.int(pos + 1L, pos + n_raters)
  pos <- pos + n_raters
  names_vec <- c(names_vec, paste0("tau_", rater_names))
  pen_mask <- c(pen_mask, rep(TRUE, n_raters))

  idx_beta <- integer(0)
  if (use_s2_cov && K > 0L) {
    idx_beta <- seq.int(pos + 1L, pos + K)
    pos <- pos + K
    names_vec <- c(names_vec, paste0("beta_", cov_names))
    pen_mask <- c(pen_mask, rep(TRUE, K))
  }

  list(
    n_par = pos,
    n_raters = n_raters,
    K = K,
    rater_names = rater_names,
    cov_names = cov_names,
    has_abstention = has_abstention,
    use_mnar = use_mnar,
    use_s2_cov = use_s2_cov,
    estimate_pi = estimate_pi,
    idx_pi = idx_pi,
    idx_alpha0 = idx_alpha0,
    idx_alpha1 = idx_alpha1,
    idx_gamma = idx_gamma,
    idx_d = idx_d,
    idx_tau = idx_tau,
    idx_beta = idx_beta,
    names = names_vec,
    pen_mask = pen_mask
  )
}

# Exact marginal log-likelihood, posterior P(Z=1|Y,X), fast total gradient, and optional per-event scores
.marg_loglik_and_scores <- function(theta, ctx, include_ridge = TRUE,
                                    need_grad = TRUE, need_scores_ev = FALSE) {
  sp <- ctx$spec
  n_ev <- ctx$n_ev
  n_rat <- ctx$n_rat
  r_id <- ctx$r_id
  ev_id <- ctx$ev_id
  A <- ctx$A
  Y <- ctx$Y
  dec_mask <- ctx$dec_mask

  pi_val <- if (sp$estimate_pi) .plogis_safe(theta[sp$idx_pi]) else mean(ctx$z_obs)
  log_pi1 <- log(max(pi_val, 1e-15))
  log_pi0 <- log(max(1 - pi_val, 1e-15))

  # Stage 1 linear predictors & log-likelihoods (single C-level plogis via sA = 2A - 1)
  ll_tot0 <- numeric(n_rat)
  ll_tot1 <- numeric(n_rat)
  if (sp$has_abstention) {
    a0 <- theta[sp$idx_alpha0][r_id]
    a1 <- if (sp$use_mnar) theta[sp$idx_alpha1][r_id] else numeric(n_rat)
    xg <- if (sp$K > 0L) as.vector(ctx$X_rat %*% theta[sp$idx_gamma]) else numeric(n_rat)
    eta1_0 <- a0 + xg
    eta1_1 <- a0 + a1 + xg
    ll_tot0 <- stats::plogis(ctx$sA * eta1_0, log.p = TRUE)
    ll_tot1 <- stats::plogis(ctx$sA * eta1_1, log.p = TRUE)
  }

  # Stage 2 linear predictors & log-likelihoods (decided ratings only; single C-level call via sY_dec)
  d_r <- theta[sp$idx_d][r_id]
  tau_r <- theta[sp$idx_tau][r_id]
  xb <- if (sp$use_s2_cov) as.vector(ctx$X_rat %*% theta[sp$idx_beta]) else numeric(n_rat)
  dec_idx <- ctx$dec_idx
  sY_dec <- ctx$sY_dec
  eta2_0_d <- -tau_r[dec_idx] + xb[dec_idx]
  eta2_1_d <- d_r[dec_idx] - tau_r[dec_idx] + xb[dec_idx]

  if (ctx$link == "probit") {
    ll_tot0[dec_idx] <- ll_tot0[dec_idx] + stats::pnorm(sY_dec * eta2_0_d, log.p = TRUE)
    ll_tot1[dec_idx] <- ll_tot1[dec_idx] + stats::pnorm(sY_dec * eta2_1_d, log.p = TRUE)
  } else {
    ll_tot0[dec_idx] <- ll_tot0[dec_idx] + stats::plogis(sY_dec * eta2_0_d, log.p = TRUE)
    ll_tot1[dec_idx] <- ll_tot1[dec_idx] + stats::plogis(sY_dec * eta2_1_d, log.p = TRUE)
  }

  # Sum rating log-likelihoods to event level (C-level colSums when contiguous constant-m)
  if (ctx$const_m > 0L) {
    ev_ll0 <- colSums(matrix(ll_tot0, nrow = ctx$const_m, ncol = n_ev))
    ev_ll1 <- colSums(matrix(ll_tot1, nrow = ctx$const_m, ncol = n_ev))
  } else {
    ev_ll0 <- rowsum(ll_tot0, group = ev_id, reorder = TRUE)[, 1L]
    ev_ll1 <- rowsum(ll_tot1, group = ev_id, reorder = TRUE)[, 1L]
  }

  obs_mask <- ctx$obs_mask
  ev_marg <- numeric(n_ev)
  post <- numeric(n_ev)

  if (ctx$any_unobs) {
    if (!ctx$any_obs) {
      u0 <- log_pi0 + ev_ll0
      u1 <- log_pi1 + ev_ll1
      lse <- .log_sum_exp2(u0, u1)
      ev_marg <- lse
      post <- exp(u1 - lse)
    } else {
      u0 <- log_pi0 + ev_ll0[!obs_mask]
      u1 <- log_pi1 + ev_ll1[!obs_mask]
      lse <- .log_sum_exp2(u0, u1)
      ev_marg[!obs_mask] <- lse
      post[!obs_mask] <- exp(u1 - lse)
    }
  }
  if (ctx$any_obs) {
    zo <- ctx$z_obs[obs_mask]
    post[obs_mask] <- as.numeric(zo)
    if (sp$estimate_pi) {
      ev_marg[obs_mask] <- ifelse(zo == 1L, log_pi1 + ev_ll1[obs_mask],
                                  log_pi0 + ev_ll0[obs_mask])
    } else {
      ev_marg[obs_mask] <- ifelse(zo == 1L, ev_ll1[obs_mask], ev_ll0[obs_mask])
    }
  }

  ll_raw <- sum(ev_marg)
  pen_val <- if (include_ridge && ctx$ridge > 0) {
    0.5 * ctx$ridge * sum(theta[sp$pen_mask]^2)
  } else {
    0
  }

  if (!need_grad && !need_scores_ev) {
    return(list(loglik = ll_raw - pen_val, loglik_raw = ll_raw, posterior = post))
  }

  w_rat <- post[ev_id]
  M <- sp$n_par
  grad_total <- numeric(M)
  S_ev <- if (need_scores_ev) matrix(0, nrow = n_ev, ncol = M) else NULL

  if (sp$estimate_pi) {
    g_pi <- post - pi_val
    grad_total[sp$idx_pi] <- sum(g_pi)
    if (need_scores_ev) S_ev[, sp$idx_pi] <- g_pi
  }

  if (sp$has_abstention) {
    r1_0 <- A - .plogis_safe(eta1_0)
    r1_1 <- A - .plogis_safe(eta1_1)
    g_a0_rat <- w_rat * r1_1 + (1 - w_rat) * r1_0
    g_a1_rat <- w_rat * r1_1
    for (r in seq_len(sp$n_raters)) {
      mr <- ctx$r_masks[[r]]
      if (length(mr) > 0L) {
        grad_total[sp$idx_alpha0[r]] <- sum(g_a0_rat[mr])
        if (sp$use_mnar) grad_total[sp$idx_alpha1[r]] <- sum(g_a1_rat[mr])
        if (need_scores_ev) {
          ev_r <- ev_id[mr]
          S_ev[ev_r, sp$idx_alpha0[r]] <- S_ev[ev_r, sp$idx_alpha0[r]] + g_a0_rat[mr]
          if (sp$use_mnar) {
            S_ev[ev_r, sp$idx_alpha1[r]] <- S_ev[ev_r, sp$idx_alpha1[r]] + g_a1_rat[mr]
          }
        }
      }
    }
    if (sp$K > 0L) {
      grad_total[sp$idx_gamma] <- as.numeric(crossprod(ctx$X_rat, g_a0_rat))
      if (need_scores_ev) {
        S_ev[, sp$idx_gamma] <- rowsum(ctx$X_rat * g_a0_rat, group = ev_id, reorder = TRUE)
      }
    }
  }

  # Stage 2 score contributions (single Mills call via sY_dec)
  r2_0 <- numeric(n_rat)
  r2_1 <- numeric(n_rat)
  if (ctx$link == "probit") {
    r2_0[dec_idx] <- sY_dec * .mills_pos(sY_dec * eta2_0_d)
    r2_1[dec_idx] <- sY_dec * .mills_pos(sY_dec * eta2_1_d)
  } else {
    r2_0[dec_idx] <- Y[dec_idx] - .plogis_safe(eta2_0_d)
    r2_1[dec_idx] <- Y[dec_idx] - .plogis_safe(eta2_1_d)
  }
  g_d_rat <- w_rat * r2_1
  g_t_rat <- -(w_rat * r2_1 + (1 - w_rat) * r2_0)
  for (r in seq_len(sp$n_raters)) {
    mr <- ctx$r_masks[[r]]
    if (length(mr) > 0L) {
      grad_total[sp$idx_d[r]] <- sum(g_d_rat[mr])
      grad_total[sp$idx_tau[r]] <- sum(g_t_rat[mr])
      if (need_scores_ev) {
        ev_r <- ev_id[mr]
        S_ev[ev_r, sp$idx_d[r]] <- S_ev[ev_r, sp$idx_d[r]] + g_d_rat[mr]
        S_ev[ev_r, sp$idx_tau[r]] <- S_ev[ev_r, sp$idx_tau[r]] + g_t_rat[mr]
      }
    }
  }
  if (sp$use_s2_cov) {
    g_b_rat <- -g_t_rat
    grad_total[sp$idx_beta] <- as.numeric(crossprod(ctx$X_rat, g_b_rat))
    if (need_scores_ev) {
      S_ev[, sp$idx_beta] <- rowsum(ctx$X_rat * g_b_rat, group = ev_id, reorder = TRUE)
    }
  }

  if (include_ridge && ctx$ridge > 0) {
    pen_grad <- numeric(M)
    pen_grad[sp$pen_mask] <- ctx$ridge * theta[sp$pen_mask]
    grad_total <- grad_total - pen_grad
    if (need_scores_ev) {
      S_ev <- sweep(S_ev, 2L, pen_grad / n_ev, FUN = "-")
    }
  }

  list(
    loglik = ll_raw - pen_val,
    loglik_raw = ll_raw,
    posterior = post,
    scores_ev = S_ev,
    grad = grad_total
  )
}

# Build structured starting value from observed positive rates
.init_theta <- function(ctx, perturb = 0) {
  sp <- ctx$spec
  th <- numeric(sp$n_par)

  # Heuristic initial posterior per event
  if (all(!is.na(ctx$z_obs))) {
    z_init <- as.numeric(ctx$z_obs)
  } else {
    y_num <- ifelse(ctx$dec_mask, as.numeric(ctx$Y), NA_real_)
    ev_mean <- tapply(y_num, ctx$ev_id, function(v) {
      v <- v[!is.na(v)]
      if (length(v) == 0L) 0.5 else mean(v)
    })
    z_init <- as.numeric(ev_mean[as.character(seq_len(ctx$n_ev))])
    z_init[is.na(z_init)] <- 0.5
    obs_m <- !is.na(ctx$z_obs)
    z_init[obs_m] <- as.numeric(ctx$z_obs[obs_m])
  }
  pi0 <- min(max(mean(z_init), 0.05), 0.95)
  if (sp$estimate_pi) {
    th[sp$idx_pi] <- stats::qlogis(pi0) + perturb * stats::rnorm(1L, 0, 0.3)
  }

  if (sp$has_abstention) {
    for (r in seq_len(sp$n_raters)) {
      mr <- (ctx$r_id == r)
      p_ab <- min(max(mean(ctx$A[mr]), 0.005), 0.95)
      th[sp$idx_alpha0[r]] <- stats::qlogis(p_ab) + perturb * stats::rnorm(1L, 0, 0.25)
      if (sp$use_mnar) {
        th[sp$idx_alpha1[r]] <- perturb * stats::rnorm(1L, 0, 0.35)
      }
    }
    if (sp$K > 0L) {
      th[sp$idx_gamma] <- perturb * stats::rnorm(sp$K, 0, 0.15)
    }
  }

  for (r in seq_len(sp$n_raters)) {
    mr <- (ctx$r_id == r) & ctx$dec_mask
    if (any(mr)) {
      w_r <- z_init[ctx$ev_id[mr]]
      y_r <- ctx$Y[mr]
      hr <- min(max((sum(w_r * y_r) + 0.5) / (sum(w_r) + 1), 0.15), 0.98)
      far <- min(max((sum((1 - w_r) * y_r) + 0.5) / (sum(1 - w_r) + 1), 0.02), 0.85)
      if (ctx$link == "probit") {
        d0 <- max(stats::qnorm(hr) - stats::qnorm(far), 0.5)
        t0 <- -stats::qnorm(far)
      } else {
        d0 <- max(stats::qlogis(hr) - stats::qlogis(far), 0.8)
        t0 <- -stats::qlogis(far)
      }
    } else {
      d0 <- 2.0
      t0 <- 1.0
    }
    th[sp$idx_d[r]] <- max(0.3, d0 + perturb * stats::rnorm(1L, 0, 0.35))
    th[sp$idx_tau[r]] <- t0 + perturb * stats::rnorm(1L, 0, 0.35)
  }
  if (sp$use_s2_cov) {
    th[sp$idx_beta] <- perturb * stats::rnorm(sp$K, 0, 0.1)
  }
  th
}

# Fast multi-start exact analytic-gradient BFGS optimization
.fit_ratersdt_core <- function(ctx, n_starts = 5L, max_iter = 150L, tol = 1e-7) {
  sp <- ctx$spec
  obj_fn <- function(par) {
    res <- .marg_loglik_and_scores(par, ctx, include_ridge = TRUE,
                                   need_grad = FALSE, need_scores_ev = FALSE)
    val <- -res$loglik
    if (!is.finite(val)) 1e12 else val
  }
  grad_fn <- function(par) {
    res <- .marg_loglik_and_scores(par, ctx, include_ridge = TRUE,
                                   need_grad = TRUE, need_scores_ev = FALSE)
    g <- -res$grad
    g[!is.finite(g)] <- 0
    g
  }

  best <- NULL
  for (s in seq_len(n_starts)) {
    th <- .init_theta(ctx, perturb = if (s == 1L) 0 else 1)

    opt <- stats::optim(th, fn = obj_fn, gr = grad_fn, method = "BFGS",
                        control = list(maxit = max(250L, max_iter * 2L),
                                       reltol = if (ctx$ridge == 0) 1e-13 else 1e-10))
    th_fin <- opt$par

    # Enforce positive mean discriminability (identifiability orientation)
    if (sp$estimate_pi && mean(th_fin[sp$idx_d]) < 0) {
      th_fin[sp$idx_pi] <- -th_fin[sp$idx_pi]
      if (sp$use_mnar) {
        th_fin[sp$idx_alpha0] <- th_fin[sp$idx_alpha0] + th_fin[sp$idx_alpha1]
        th_fin[sp$idx_alpha1] <- -th_fin[sp$idx_alpha1]
      }
      th_fin[sp$idx_tau] <- th_fin[sp$idx_tau] - th_fin[sp$idx_d]
      th_fin[sp$idx_d] <- -th_fin[sp$idx_d]
      opt <- stats::optim(th_fin, fn = obj_fn, gr = grad_fn, method = "BFGS",
                          control = list(maxit = 150L, reltol = 1e-11))
      th_fin <- opt$par
    }

    ll_fin <- -opt$value
    if (is.null(best) || ll_fin > best$loglik) {
      best <- list(theta = th_fin, loglik = ll_fin,
                   converged = (opt$convergence == 0L))
    }
  }
  best
}

# Observed negative Hessian via central differences of exact analytic gradient (fast vector mode)
.hessian_from_grad <- function(theta, ctx, include_ridge = TRUE, eps = 1e-5) {
  M <- length(theta)
  H <- matrix(0, nrow = M, ncol = M)
  for (j in seq_len(M)) {
    step <- eps * max(1, abs(theta[j]))
    tp <- theta; tp[j] <- tp[j] + step
    tm <- theta; tm[j] <- tm[j] - step
    gp <- .marg_loglik_and_scores(tp, ctx, include_ridge = include_ridge,
                                  need_grad = TRUE, need_scores_ev = FALSE)$grad
    gm <- .marg_loglik_and_scores(tm, ctx, include_ridge = include_ridge,
                                  need_grad = TRUE, need_scores_ev = FALSE)$grad
    H[, j] <- -(gp - gm) / (2 * step)
  }
  0.5 * (H + t(H))
}

# Patient-cluster block bootstrap variance estimator
.cluster_bootstrap_vcov <- function(data, covariates, stage2_covariates, mode,
                                    link, mnar, ridge, theta_hat, n_boot) {
  cl_ids <- data$clusters
  n_cl <- length(cl_ids)
  ev_by_cl <- split(data$events$event, data$events$cluster)
  rat_by_ev <- split(seq_len(nrow(data$ratings)), data$ratings$event)
  ev_idx_map <- stats::setNames(seq_len(nrow(data$events)), data$events$event)

  M <- length(theta_hat)
  draws <- matrix(NA_real_, nrow = n_boot, ncol = M)

  for (b in seq_len(n_boot)) {
    samp_cl <- sample(cl_ids, size = n_cl, replace = TRUE)
    ev_rows <- list()
    rat_rows <- list()
    ev_counter <- 0L
    for (ci in seq_along(samp_cl)) {
      evs_c <- ev_by_cl[[samp_cl[ci]]]
      new_cl <- paste0("B", ci)
      for (ev_orig in evs_c) {
        ev_counter <- ev_counter + 1L
        new_ev <- paste0("E", ev_counter)
        er <- data$events[ev_idx_map[[ev_orig]], , drop = FALSE]
        er$event <- new_ev
        er$cluster <- new_cl
        er$cluster_id <- ci
        ev_rows[[ev_counter]] <- er

        rr <- data$ratings[rat_by_ev[[ev_orig]], , drop = FALSE]
        rr$event <- new_ev
        rr$cluster <- new_cl
        rr$event_id <- ev_counter
        rr$cluster_id <- ci
        rat_rows[[ev_counter]] <- rr
      }
    }
    b_data <- data
    b_data$events <- do.call(rbind, ev_rows)
    b_data$ratings <- do.call(rbind, rat_rows)
    b_data$clusters <- paste0("B", seq_len(n_cl))
    # Only fit if all raters appear in bootstrap draw
    if (length(unique(b_data$ratings$rater_id)) == length(data$raters)) {
      bf <- tryCatch(
        abstain_fit(b_data, covariates = covariates,
                    stage2_covariates = stage2_covariates,
                    mode = mode, link = link, mnar = mnar,
                    vcov = "model", n_starts = 1L, max_iter = 80L,
                    ridge = ridge),
        error = function(e) NULL
      )
      if (!is.null(bf) && length(bf$coefficients) == M) {
        draws[b, ] <- bf$coefficients
      }
    }
  }
  ok <- apply(draws, 1L, function(r) all(is.finite(r)))
  if (sum(ok) < 5L) {
    warning("Too few valid bootstrap replicates; returning NA covariance.", call. = FALSE)
    return(matrix(NA_real_, nrow = M, ncol = M))
  }
  stats::cov(draws[ok, , drop = FALSE])
}

# Extract interpretable parameter tables (rater SDT/abstention + covariates + prevalence)
.extract_param_tables <- function(theta, V, V_mod, V_cl, sp, link, z_obs) {
  se <- sqrt(pmax(diag(V), 0))
  se_mod <- sqrt(pmax(diag(V_mod), 0))
  se_cl <- sqrt(pmax(diag(V_cl), 0))

  if (sp$estimate_pi) {
    eta_pi <- theta[sp$idx_pi]
    pi_hat <- .plogis_safe(eta_pi)
    dpi <- pi_hat * (1 - pi_hat)
    pi_se <- dpi * se[sp$idx_pi]
    pi_se_mod <- dpi * se_mod[sp$idx_pi]
    pi_se_cl <- dpi * se_cl[sp$idx_pi]
  } else {
    pi_hat <- mean(z_obs)
    pi_se <- sqrt(pi_hat * (1 - pi_hat) / length(z_obs))
    pi_se_mod <- pi_se
    pi_se_cl <- pi_se
  }

  prev_list <- list(
    estimate = pi_hat,
    se = pi_se,
    se_model = pi_se_mod,
    se_cluster = pi_se_cl,
    ci_low = max(0, pi_hat - 1.96 * pi_se),
    ci_high = min(1, pi_hat + 1.96 * pi_se)
  )

  # Rater table
  R <- sp$n_raters
  d_hat <- theta[sp$idx_d]
  d_se <- se[sp$idx_d]
  tau_hat <- theta[sp$idx_tau]
  tau_se <- se[sp$idx_tau]
  c_sym <- tau_hat - 0.5 * d_hat
  c_se <- vapply(seq_len(R), function(r) {
    g <- c(1, -0.5)
    idx <- c(sp$idx_tau[r], sp$idx_d[r])
    sqrt(max(as.numeric(t(g) %*% V[idx, idx, drop = FALSE] %*% g), 0))
  }, numeric(1L))

  link_fn <- if (link == "probit") .pnorm_safe else .plogis_safe
  sens <- link_fn(d_hat - tau_hat)
  spec <- 1 - link_fn(-tau_hat)

  if (sp$has_abstention) {
    a0_hat <- theta[sp$idx_alpha0]
    a0_se <- se[sp$idx_alpha0]
    p_ab0 <- .plogis_safe(a0_hat)
    if (sp$use_mnar) {
      a1_hat <- theta[sp$idx_alpha1]
      a1_se <- se[sp$idx_alpha1]
      p_ab1 <- .plogis_safe(a0_hat + a1_hat)
    } else {
      a1_hat <- rep(0, R)
      a1_se <- rep(NA_real_, R)
      p_ab1 <- p_ab0
    }
  } else {
    a0_hat <- a0_se <- a1_hat <- a1_se <- rep(NA_real_, R)
    p_ab0 <- p_ab1 <- rep(0, R)
  }

  rater_table <- data.frame(
    rater = sp$rater_names,
    d_prime = as.numeric(d_hat),
    d_se = as.numeric(d_se),
    threshold = as.numeric(tau_hat),
    threshold_se = as.numeric(tau_se),
    criterion = as.numeric(c_sym),
    criterion_se = as.numeric(c_se),
    sensitivity = as.numeric(sens),
    specificity = as.numeric(spec),
    alpha0 = as.numeric(a0_hat),
    alpha0_se = as.numeric(a0_se),
    alpha1 = as.numeric(a1_hat),
    alpha1_se = as.numeric(a1_se),
    p_abstain_z0 = as.numeric(p_ab0),
    p_abstain_z1 = as.numeric(p_ab1),
    stringsAsFactors = FALSE
  )

  # Covariate table
  cov_rows <- list()
  if (length(sp$idx_gamma) > 0L) {
    est <- theta[sp$idx_gamma]
    s_v <- se[sp$idx_gamma]
    z_v <- est / s_v
    cov_rows[[length(cov_rows) + 1L]] <- data.frame(
      stage = "Abstention (Stage 1)",
      covariate = sp$cov_names,
      estimate = as.numeric(est),
      se = as.numeric(s_v),
      se_model = as.numeric(se_mod[sp$idx_gamma]),
      se_cluster = as.numeric(se_cl[sp$idx_gamma]),
      z = as.numeric(z_v),
      p_value = as.numeric(2 * stats::pnorm(-abs(z_v))),
      stringsAsFactors = FALSE
    )
  }
  if (length(sp$idx_beta) > 0L) {
    est <- theta[sp$idx_beta]
    s_v <- se[sp$idx_beta]
    z_v <- est / s_v
    cov_rows[[length(cov_rows) + 1L]] <- data.frame(
      stage = "Decision (Stage 2)",
      covariate = sp$cov_names,
      estimate = as.numeric(est),
      se = as.numeric(s_v),
      se_model = as.numeric(se_mod[sp$idx_beta]),
      se_cluster = as.numeric(se_cl[sp$idx_beta]),
      z = as.numeric(z_v),
      p_value = as.numeric(2 * stats::pnorm(-abs(z_v))),
      stringsAsFactors = FALSE
    )
  }
  cov_table <- if (length(cov_rows) > 0L) {
    do.call(rbind, cov_rows)
  } else {
    data.frame(stage = character(0), covariate = character(0),
               estimate = numeric(0), se = numeric(0), se_model = numeric(0),
               se_cluster = numeric(0), z = numeric(0), p_value = numeric(0),
               stringsAsFactors = FALSE)
  }
  rownames(cov_table) <- NULL

  list(prevalence = prev_list, rater_table = rater_table, covariate_table = cov_table)
}

#' @export
coef.rsdt_fit <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.rsdt_fit <- function(object, type = c("active", "cluster", "model"), ...) {
  type <- match.arg(type)
  switch(type,
         active = object$vcov,
         cluster = object$vcov_cluster,
         model = object$vcov_model)
}

#' @export
logLik.rsdt_fit <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- object$npar
  attr(val, "nobs") <- object$n_events
  class(val) <- "logLik"
  val
}

#' @export
print.rsdt_fit <- function(x, ...) {
  cat(sprintf("Two-stage IRTree-SDT fit (%s mode, %s link, %s SE)\n",
              x$mode, x$link, x$vcov_type))
  cat(sprintf("  Events: %d | Clusters: %d | Raters: %d | Params: %d\n",
              x$n_events, x$n_clusters, x$n_raters, x$npar))
  cat(sprintf("  Prevalence: %.4f (SE = %.4f, 95%% CI [%.4f, %.4f])\n",
              x$prevalence$estimate, x$prevalence$se,
              x$prevalence$ci_low, x$prevalence$ci_high))
  cat(sprintf("  LogLik: %.2f | AIC: %.2f | BIC: %.2f | Converged: %s\n",
              x$loglik, x$aic, x$bic, x$converged))
  if (!is.null(x$mnar_test)) {
    cat(sprintf("  MNAR abstention LRT: chi2(%d) = %.2f, p = %.4g (Wald chi2 = %.2f, p = %.4g)\n",
                x$mnar_test$df, x$mnar_test$lrt_stat, x$mnar_test$lrt_p,
                x$mnar_test$wald_stat, x$mnar_test$wald_p))
  }
  invisible(x)
}

#' @export
summary.rsdt_fit <- function(object, ...) {
  print(object)
  cat("\nRater SDT and abstention parameters:\n")
  rt <- object$rater_table
  num_c <- vapply(rt, is.numeric, logical(1L))
  rt_p <- rt
  rt_p[num_c] <- lapply(rt_p[num_c], function(v) round(v, 3))
  print(rt_p, row.names = FALSE)
  if (nrow(object$covariate_table) > 0L) {
    cat("\nCovariate effects:\n")
    ct <- object$covariate_table
    num_c2 <- vapply(ct, is.numeric, logical(1L))
    ct_p <- ct
    ct_p[num_c2] <- lapply(ct_p[num_c2], function(v) round(v, 4))
    print(ct_p, row.names = FALSE)
  }
  invisible(object)
}

#' @export
plot.rsdt_fit <- function(x, type = c("sdt", "abstention"), covariate = NULL, ...) {
  type <- match.arg(type)
  rt <- x$rater_table
  if (type == "sdt") {
    xlim <- range(c(rt$criterion - 1.96 * rt$criterion_se,
                    rt$criterion + 1.96 * rt$criterion_se), na.rm = TRUE)
    ylim <- range(c(rt$d_prime - 1.96 * rt$d_se,
                    rt$d_prime + 1.96 * rt$d_se), na.rm = TRUE)
    xlim <- xlim + c(-0.15, 0.15) * max(diff(xlim), 0.5)
    ylim <- ylim + c(-0.15, 0.15) * max(diff(ylim), 0.5)
    graphics::plot(rt$criterion, rt$d_prime, xlim = xlim, ylim = ylim,
                   pch = 19, col = "#1B4F72",
                   xlab = "Symmetric response criterion (c)",
                   ylab = "Discriminability (d')", ...)
    graphics::grid(col = "#D5DBDB", lty = 3)
    graphics::abline(v = 0, lty = 2, col = "#7F8C8D")
    graphics::segments(rt$criterion - 1.96 * rt$criterion_se, rt$d_prime,
                       rt$criterion + 1.96 * rt$criterion_se, rt$d_prime,
                       col = "#1B4F72")
    graphics::segments(rt$criterion, rt$d_prime - 1.96 * rt$d_se,
                       rt$criterion, rt$d_prime + 1.96 * rt$d_se,
                       col = "#1B4F72")
    graphics::text(rt$criterion, rt$d_prime, labels = rt$rater, pos = 3, cex = 0.85)
  } else {
    if (!x$has_abstention) {
      stop("Model contains no abstention stage to plot.", call. = FALSE)
    }
    if (!is.null(covariate) && covariate %in% x$covariates) {
      g_idx <- which(x$covariates == covariate)
      g_hat <- x$coefficients[x$spec$idx_gamma[g_idx]]
      x_seq <- seq(-2.5, 2.5, length.out = 100L)
      a0_med <- stats::median(rt$alpha0, na.rm = TRUE)
      a1_med <- stats::median(rt$alpha1, na.rm = TRUE)
      p0 <- .plogis_safe(a0_med + g_hat * x_seq)
      p1 <- .plogis_safe(a0_med + a1_med + g_hat * x_seq)
      ymax <- min(1, max(c(p0, p1)) * 1.25)
      graphics::plot(x_seq, p0, type = "l", lwd = 2, col = "#2874A6",
                     ylim = c(0, ymax),
                     xlab = covariate, ylab = "Abstention probability", ...)
      graphics::lines(x_seq, p1, lwd = 2, lty = 2, col = "#B03A2E")
      graphics::grid(col = "#D5DBDB", lty = 3)
      graphics::legend("topright", legend = c("Z = 0 (False alarm)", "Z = 1 (True event)"),
                       col = c("#2874A6", "#B03A2E"), lty = c(1, 2), lwd = 2, bty = "n")
    } else {
      mat <- rbind(rt$p_abstain_z0, rt$p_abstain_z1)
      colnames(mat) <- rt$rater
      graphics::barplot(mat, beside = TRUE, col = c("#2874A6", "#B03A2E"),
                        ylab = "Abstention probability", xlab = "Rater",
                        legend.text = c("Z = 0", "Z = 1"),
                        args.legend = list(bty = "n"), ...)
    }
  }
  invisible(x)
}
