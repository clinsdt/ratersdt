#' Compare Complete-Case, Nominal-3-Class, Standard Dawid-Skene, and IRTree-SDT Models
#'
#' Benchmarks four analytical treatments of binary ratings with rater abstention
#' on the same prepared dataset: (1) complete-case binary agreement and SDT
#' (discarding events with any abstention), (2) 3-class nominal agreement
#' (treating abstention as a third nominal category), (3) ignorable-abstention
#' Dawid-Skene (two-stage model with \eqn{\alpha_{r1} = 0} and no abstention
#' covariates, equivalent to standard conditional-independence latent-class
#' modeling under ignorable abstention), and (4) the full non-ignorable
#' two-stage IRTree-SDT model via \code{\link{abstain_fit}}.
#'
#' @param data An object of class \code{"rsdt_data"} from
#'   \code{\link{rsdt_prepare}}.
#' @param fit Optional pre-fitted \code{"rsdt_fit"} object. If \code{NULL},
#'   \code{abstain_fit()} is called with the remaining arguments.
#' @param covariates Optional character vector of event-level covariates passed
#'   to \code{abstain_fit()} when \code{fit} is \code{NULL}.
#' @param mode Estimation mode (\code{"latent"}, \code{"semisupervised"}, or
#'   \code{"supervised"}).
#' @param link Stage 2 link (\code{"probit"} or \code{"logit"}).
#' @param vcov Variance estimator (\code{"cluster"} or \code{"model"}).
#' @param n_starts Number of random starts for latent-class estimation.
#' @param ridge L2 ridge regularization parameter passed to \code{abstain_fit()}.
#' @param seed Optional integer seed.
#'
#' @return An S3 object of class \code{"rsdt_compare"} containing:
#'   \itemize{
#'     \item \code{agreement_table}: Comparison of complete-case binary and
#'       3-class nominal agreement (\eqn{P_o}, Cohen's \eqn{\kappa}, SE,
#'       discarded events, and discarded true positives if reference labels exist).
#'     \item \code{model_table}: Likelihood, AIC, BIC, prevalence, and mean
#'       discriminability comparison between ignorable Dawid-Skene and
#'       non-ignorable IRTree-SDT.
#'     \item \code{rater_comparison}: Per-rater comparison of complete-case
#'       sensitivity/specificity/\eqn{d'} (when reference labels exist),
#'       ignorable Dawid-Skene estimates, and non-ignorable IRTree-SDT estimates.
#'     \item \code{lrt_vs_ignorable}: Likelihood-ratio test of the full
#'       non-ignorable model against the ignorable baseline.
#'     \item \code{fit_full}, \code{fit_ignorable}: Fitted \code{"rsdt_fit"}
#'       objects.
#'   }
#'
#' @examples
#' sim <- simulate_abstain(n_events = 300, n_raters = 4, seed = 7)
#' dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
#'                     decision = "decision", cluster = "cluster",
#'                     reference = "reference")
#' cmp <- abstain_compare(dat, n_starts = 2L)
#' print(cmp)
#' @export
abstain_compare <- function(data,
                            fit = NULL,
                            covariates = NULL,
                            mode = c("latent", "semisupervised", "supervised"),
                            link = c("probit", "logit"),
                            vcov = c("cluster", "model"),
                            n_starts = 3L,
                            ridge = 0.05,
                            seed = NULL) {
  if (!inherits(data, "rsdt_data")) {
    stop("'data' must be an 'rsdt_data' object from rsdt_prepare().", call. = FALSE)
  }
  mode <- match.arg(mode)
  link <- match.arg(link)
  vcov <- match.arg(vcov)

  evs <- data$events
  rat <- data$ratings

  # 1. Complete-case binary agreement (discarding events with >=1 abstention)
  cc_events <- evs$event[!evs$any_abstain]
  rat_cc <- rat[rat$event %in% cc_events, , drop = FALSE]
  ag_cc <- .pairwise_agreement(rat_cc$event, rat_cc$decision_3class,
                               levels_all = c("False", "True"))

  # 2. 3-class nominal agreement (True, False, Abstain)
  ag_3c <- .pairwise_agreement(rat$event, rat$decision_3class,
                               levels_all = c("False", "True", "Abstain"))

  # Discarded events and discarded true positives (if reference available)
  n_discarded <- sum(evs$any_abstain)
  has_ref <- !all(is.na(evs$reference))
  discarded_tp <- if (has_ref) {
    sum(evs$any_abstain & !is.na(evs$reference) & evs$reference == 1L)
  } else {
    NA_integer_
  }
  total_tp <- if (has_ref) sum(evs$reference == 1L, na.rm = TRUE) else NA_integer_
  cc_prev <- mean(rat_cc$y == 1L, na.rm = TRUE)

  agreement_table <- data.frame(
    method = c("Complete-case binary", "Three-class nominal"),
    n_events = c(length(cc_events), nrow(evs)),
    discarded_events = c(n_discarded, 0L),
    discarded_true_pos = c(discarded_tp, 0L),
    observed_agreement = c(ag_cc$po, ag_3c$po),
    kappa = c(ag_cc$kappa, ag_3c$kappa),
    kappa_se = c(ag_cc$se, ag_3c$se),
    stringsAsFactors = FALSE
  )

  # 3. Ignorable-abstention baseline (standard Dawid-Skene: mnar = FALSE, no covariates)
  fit_ig <- abstain_fit(data, covariates = NULL, stage2_covariates = FALSE,
                        mode = mode, link = link, mnar = FALSE, vcov = vcov,
                        n_starts = n_starts, ridge = ridge, seed = seed)

  # 4. Full non-ignorable IRTree-SDT model
  if (is.null(fit)) {
    fit_full <- abstain_fit(data, covariates = covariates,
                            stage2_covariates = !is.null(covariates),
                            mode = mode, link = link, mnar = TRUE, vcov = vcov,
                            n_starts = n_starts, ridge = ridge, seed = seed)
  } else {
    fit_full <- fit
  }

  # Also fit complete-case latent/supervised binary SDT (dropping abstained events)
  ev_cc_df <- evs[!evs$any_abstain, , drop = FALSE]
  rat_cc_raw <- rat[rat$event %in% cc_events, , drop = FALSE]
  cc_data <- rsdt_prepare(
    data.frame(
      event = rat_cc_raw$event,
      cluster = rat_cc_raw$cluster,
      rater = rat_cc_raw$rater,
      decision = ifelse(rat_cc_raw$y == 1L, "TRUE", "FALSE"),
      reference = ifelse(is.na(rat_cc_raw$reference), NA_character_,
                         ifelse(rat_cc_raw$reference == 1L, "TRUE", "FALSE")),
      stringsAsFactors = FALSE
    ),
    event = "event", rater = "rater", decision = "decision",
    cluster = "cluster",
    reference = if (has_ref) "reference" else NULL,
    drop_anomalies = FALSE
  )
  fit_cc_sdt <- tryCatch(
    abstain_fit(cc_data, covariates = NULL, mode = mode, link = link,
                mnar = FALSE, vcov = vcov, n_starts = max(1L, min(2L, n_starts)),
                ridge = ridge, seed = seed),
    error = function(e) NULL
  )

  # LRT of full vs ignorable baseline
  df_diff <- max(1L, fit_full$npar - fit_ig$npar)
  lrt_stat <- max(0, 2 * (fit_full$loglik - fit_ig$loglik))
  lrt_p <- stats::pchisq(lrt_stat, df = df_diff, lower.tail = FALSE)

  model_table <- data.frame(
    model = c("Complete-case binary SDT",
              "Ignorable Dawid-Skene (MAR/MCAR)",
              "Non-ignorable IRTree-SDT (ratersdt)"),
    n_events = c(nrow(ev_cc_df), fit_ig$n_events, fit_full$n_events),
    npar = c(if (is.null(fit_cc_sdt)) NA_integer_ else fit_cc_sdt$npar,
             fit_ig$npar, fit_full$npar),
    loglik = c(if (is.null(fit_cc_sdt)) NA_real_ else fit_cc_sdt$loglik,
               fit_ig$loglik, fit_full$loglik),
    aic = c(if (is.null(fit_cc_sdt)) NA_real_ else fit_cc_sdt$aic,
            fit_ig$aic, fit_full$aic),
    bic = c(if (is.null(fit_cc_sdt)) NA_real_ else fit_cc_sdt$bic,
            fit_ig$bic, fit_full$bic),
    prevalence = c(if (is.null(fit_cc_sdt)) cc_prev else fit_cc_sdt$prevalence$estimate,
                   fit_ig$prevalence$estimate, fit_full$prevalence$estimate),
    mean_d_prime = c(if (is.null(fit_cc_sdt)) NA_real_ else mean(fit_cc_sdt$rater_table$d_prime),
                     mean(fit_ig$rater_table$d_prime),
                     mean(fit_full$rater_table$d_prime)),
    stringsAsFactors = FALSE
  )

  # Per-rater comparison table
  rt_full <- fit_full$rater_table
  rt_ig <- fit_ig$rater_table
  cc_d <- rep(NA_real_, nrow(rt_full))
  cc_sens <- rep(NA_real_, nrow(rt_full))
  cc_spec <- rep(NA_real_, nrow(rt_full))
  if (!is.null(fit_cc_sdt)) {
    m_idx <- match(rt_full$rater, fit_cc_sdt$rater_table$rater)
    cc_d <- fit_cc_sdt$rater_table$d_prime[m_idx]
    cc_sens <- fit_cc_sdt$rater_table$sensitivity[m_idx]
    cc_spec <- fit_cc_sdt$rater_table$specificity[m_idx]
  }
  rater_comparison <- data.frame(
    rater = rt_full$rater,
    d_complete_case = cc_d,
    d_ignorable = rt_ig$d_prime,
    d_irtree_sdt = rt_full$d_prime,
    sens_complete_case = cc_sens,
    sens_ignorable = rt_ig$sensitivity,
    sens_irtree_sdt = rt_full$sensitivity,
    spec_complete_case = cc_spec,
    spec_ignorable = rt_ig$specificity,
    spec_irtree_sdt = rt_full$specificity,
    alpha1_irtree = rt_full$alpha1,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      agreement_table = agreement_table,
      kappa_inflation = ag_cc$kappa - ag_3c$kappa,
      discarded_true_pos = discarded_tp,
      total_true_pos = total_tp,
      model_table = model_table,
      rater_comparison = rater_comparison,
      lrt_vs_ignorable = list(stat = lrt_stat, df = df_diff, p_value = lrt_p),
      fit_full = fit_full,
      fit_ignorable = fit_ig,
      fit_complete_case = fit_cc_sdt
    ),
    class = "rsdt_compare"
  )
}

#' @export
print.rsdt_compare <- function(x, ...) {
  cat("Model and Agreement Comparison Under Rater Abstention\n\n")
  cat("1. Classical Agreement Indices:\n")
  at <- x$agreement_table
  at$observed_agreement <- round(at$observed_agreement, 4)
  at$kappa <- round(at$kappa, 4)
  at$kappa_se <- round(at$kappa_se, 4)
  print(at, row.names = FALSE)
  cat(sprintf("   Complete-case kappa shift vs 3-class nominal: %+.4f\n",
              x$kappa_inflation))
  if (!is.na(x$discarded_true_pos)) {
    cat(sprintf("   True positive events discarded by complete-case: %d / %d (%.2f%%)\n",
                x$discarded_true_pos, x$total_true_pos,
                100 * x$discarded_true_pos / x$total_true_pos))
  }
  cat("\n2. Latent/SDT Model Fit Comparison:\n")
  mt <- x$model_table
  for (cn in c("loglik", "aic", "bic")) mt[[cn]] <- round(mt[[cn]], 2)
  for (cn in c("prevalence", "mean_d_prime")) mt[[cn]] <- round(mt[[cn]], 4)
  print(mt, row.names = FALSE)
  cat(sprintf("   LRT (Non-ignorable vs Ignorable): chi2(%d) = %.2f, p = %.4g\n",
              x$lrt_vs_ignorable$df, x$lrt_vs_ignorable$stat,
              x$lrt_vs_ignorable$p_value))
  invisible(x)
}

#' @export
summary.rsdt_compare <- function(object, ...) {
  print(object)
  cat("\n3. Per-Rater Parameter Comparison:\n")
  rc <- object$rater_comparison
  num_c <- vapply(rc, is.numeric, logical(1L))
  rc[num_c] <- lapply(rc[num_c], function(v) round(v, 3))
  print(rc, row.names = FALSE)
  invisible(object)
}
