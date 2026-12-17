#' Compare Human Raters and Automated Classifiers on a Common SDT Metric
#'
#' Evaluates an automated classifier (given predicted positive probabilities)
#' alongside human raters on identical signal detection metrics
#' (\eqn{d'}, symmetric criterion \eqn{c}, sensitivity, specificity, AUC,
#' calibration slope, and Brier score), overall and across physical signal
#' quality or telemetry availability strata. Supports selective algorithmic
#' deferral (gray-zone abstention band \eqn{[p_L, p_U]}) and patient-clustered
#' bootstrap confidence intervals for human-versus-algorithm differences.
#'
#' @param data An object of class \code{"rsdt_data"} from
#'   \code{\link{rsdt_prepare}}.
#' @param ai_prob Numeric vector of predicted positive probabilities aligned
#'   with \code{data$events$event} (either named by event ID or in exact row
#'   order of \code{data$events}).
#' @param threshold Classification probability cutoff when the algorithm makes
#'   a binary decision (default \code{0.5}).
#' @param abstention_band Optional numeric vector \code{c(p_low, p_high)}
#'   defining an algorithmic deferral zone: events with
#'   \code{p_low <= ai_prob <= p_high} are coded as algorithmic abstentions.
#' @param strata Optional character name of a stratification column in
#'   \code{data$events} (or a vector of length \code{nrow(data$events)}) for
#'   stratified signal-quality or telemetry-channel evaluation.
#' @param reference Optional binary vector of reference labels (0/1). If
#'   \code{NULL}, uses \code{data$events$reference} if complete, or posterior
#'   classifications from \code{fit} if supplied.
#' @param fit Optional \code{"rsdt_fit"} object whose posterior probabilities
#'   can be used when adjudicated reference labels are unavailable.
#' @param ai_label Character label for the automated classifier (default
#'   \code{"Automated_Classifier"}).
#' @param n_boot Number of cluster bootstrap replicates for human-vs-algorithm
#'   \eqn{\Delta d'} and \eqn{\Delta c} standard errors (default \code{200L}).
#' @param seed Optional integer seed.
#'
#' @return An S3 object of class \code{"rsdt_ai_human"} containing overall
#'   comparison metrics (\code{overall}), calibration diagnostics
#'   (\code{calibration}), human-vs-algorithm agreement (\code{agreement}),
#'   cluster-bootstrap contrasts (\code{contrasts}), and stratified tables
#'   (\code{by_stratum}).
#'
#' @examples
#' sim <- simulate_abstain(n_events = 300, n_raters = 4, ai_d_prime = 2.0, seed = 11)
#' dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
#'                     decision = "decision", cluster = "cluster",
#'                     reference = "reference",
#'                     covariates = c("snr_z", "missing_abp"))
#' cmp_ai <- rsdt_ai_human(dat, ai_prob = sim$events$ai_prob,
#'                         abstention_band = c(0.35, 0.65), n_boot = 50L, seed = 11)
#' print(cmp_ai)
#' @export
rsdt_ai_human <- function(data,
                          ai_prob,
                          threshold = 0.5,
                          abstention_band = NULL,
                          strata = NULL,
                          reference = NULL,
                          fit = NULL,
                          ai_label = "Automated_Classifier",
                          n_boot = 200L,
                          seed = NULL) {
  if (!inherits(data, "rsdt_data")) {
    stop("'data' must be an 'rsdt_data' object from rsdt_prepare().", call. = FALSE)
  }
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

  evs <- data$events
  rat <- data$ratings
  n_ev <- nrow(evs)

  # Align ai_prob to evs$event
  if (!is.null(names(ai_prob))) {
    p_ai <- as.numeric(ai_prob[evs$event])
  } else {
    if (length(ai_prob) != n_ev) {
      stop("'ai_prob' length must match nrow(data$events) or be named by event ID.",
           call. = FALSE)
    }
    p_ai <- as.numeric(ai_prob)
  }
  if (any(!is.finite(p_ai))) {
    stop("'ai_prob' contains missing or non-finite probabilities.", call. = FALSE)
  }
  p_ai <- pmin(pmax(p_ai, 1e-6), 1 - 1e-6)

  # Determine reference binary state
  if (!is.null(reference)) {
    ref <- as.integer(reference)
  } else if (!all(is.na(evs$reference))) {
    ref <- as.integer(evs$reference)
  } else if (!is.null(fit) && inherits(fit, "rsdt_fit")) {
    ref <- as.integer(fit$posterior >= 0.5)
  } else {
    stop("Provide 'reference' labels, an 'rsdt_data' with reference, or a 'fit' object.",
         call. = FALSE)
  }

  # Encode classifier binary decision and optional selective deferral
  ai_abstain <- rep(0L, n_ev)
  if (!is.null(abstention_band)) {
    if (length(abstention_band) != 2L || abstention_band[1L] > abstention_band[2L]) {
      stop("'abstention_band' must be c(p_low, p_high) with p_low <= p_high.",
           call. = FALSE)
    }
    ai_abstain <- as.integer(p_ai >= abstention_band[1L] & p_ai <= abstention_band[2L])
  }
  ai_dec <- ifelse(ai_abstain == 1L, NA_integer_, as.integer(p_ai >= threshold))

  # Compute SDT metrics helper
  eval_subset <- function(ev_idx, label_str = "Overall") {
    ev_sub <- evs$event[ev_idx]
    r_sub <- rat[rat$event %in% ev_sub, , drop = FALSE]
    ref_ev <- ref[ev_idx]
    p_sub <- p_ai[ev_idx]
    a_abs <- ai_abstain[ev_idx]
    a_dec <- ai_dec[ev_idx]

    # Pooled human ratings on subset
    ref_rat <- ref[match(r_sub$event, evs$event)]
    ok_h <- !is.na(ref_rat)
    r_sub <- r_sub[ok_h, , drop = FALSE]
    ref_rat <- ref_rat[ok_h]
    h_abs_rate <- mean(r_sub$abstain == 1L)
    h_dec <- r_sub[r_sub$abstain == 0L, , drop = FALSE]
    h_ref <- ref_rat[r_sub$abstain == 0L]
    h_sdt <- .binary_sdt_from_counts(
      tp = sum(h_dec$y == 1L & h_ref == 1L),
      fn = sum(h_dec$y == 0L & h_ref == 1L),
      fp = sum(h_dec$y == 1L & h_ref == 0L),
      tn = sum(h_dec$y == 0L & h_ref == 0L)
    )

    # Automated classifier (all-decide and selective if abstention_band given)
    ok_a <- !is.na(ref_ev)
    a_all_dec <- as.integer(p_sub[ok_a] >= threshold)
    a_all_sdt <- .binary_sdt_from_counts(
      tp = sum(a_all_dec == 1L & ref_ev[ok_a] == 1L),
      fn = sum(a_all_dec == 0L & ref_ev[ok_a] == 1L),
      fp = sum(a_all_dec == 1L & ref_ev[ok_a] == 0L),
      tn = sum(a_all_dec == 0L & ref_ev[ok_a] == 0L)
    )
    auc_val <- .roc_auc(ref_ev[ok_a], p_sub[ok_a])
    brier_val <- mean((p_sub[ok_a] - ref_ev[ok_a])^2)

    # Selective classifier metrics (excluding deferred events)
    sel_mask <- ok_a & (a_abs == 0L)
    a_sel_sdt <- .binary_sdt_from_counts(
      tp = sum(a_dec[sel_mask] == 1L & ref_ev[sel_mask] == 1L),
      fn = sum(a_dec[sel_mask] == 0L & ref_ev[sel_mask] == 1L),
      fp = sum(a_dec[sel_mask] == 1L & ref_ev[sel_mask] == 0L),
      tn = sum(a_dec[sel_mask] == 0L & ref_ev[sel_mask] == 0L)
    )
    a_abs_rate <- mean(a_abs[ok_a] == 1L)

    # Human vs classifier pairwise agreement on decided ratings
    ai_map_3c <- stats::setNames(
      ifelse(a_abs == 1L, "Abstain", ifelse(a_dec == 1L, "True", "False")),
      ev_sub
    )
    ai_for_rat <- ai_map_3c[r_sub$event]
    ag3 <- .cohen_kappa_pair(r_sub$decision_3class, ai_for_rat,
                             levels_all = c("False", "True", "Abstain"))
    both_dec <- (r_sub$abstain == 0L) & (ai_for_rat != "Abstain")
    ag2 <- .cohen_kappa_pair(r_sub$decision_3class[both_dec], ai_for_rat[both_dec],
                             levels_all = c("False", "True"))

    rows <- list(
      data.frame(
        stratum = label_str,
        evaluator = "Human_Pooled",
        n_events = length(ev_idx),
        n_assessments = nrow(r_sub),
        abstain_rate = h_abs_rate,
        sensitivity = h_sdt$sensitivity,
        specificity = h_sdt$specificity,
        d_prime = h_sdt$d_prime,
        criterion = h_sdt$criterion,
        auc = NA_real_,
        brier = NA_real_,
        stringsAsFactors = FALSE
      ),
      data.frame(
        stratum = label_str,
        evaluator = paste0(ai_label, "_Forced"),
        n_events = sum(ok_a),
        n_assessments = sum(ok_a),
        abstain_rate = 0,
        sensitivity = a_all_sdt$sensitivity,
        specificity = a_all_sdt$specificity,
        d_prime = a_all_sdt$d_prime,
        criterion = a_all_sdt$criterion,
        auc = auc_val,
        brier = brier_val,
        stringsAsFactors = FALSE
      )
    )
    if (!is.null(abstention_band)) {
      rows[[3L]] <- data.frame(
        stratum = label_str,
        evaluator = paste0(ai_label, "_Selective"),
        n_events = sum(ok_a),
        n_assessments = sum(sel_mask),
        abstain_rate = a_abs_rate,
        sensitivity = a_sel_sdt$sensitivity,
        specificity = a_sel_sdt$specificity,
        d_prime = a_sel_sdt$d_prime,
        criterion = a_sel_sdt$criterion,
        auc = .roc_auc(ref_ev[sel_mask], p_sub[sel_mask]),
        brier = mean((p_sub[sel_mask] - ref_ev[sel_mask])^2),
        stringsAsFactors = FALSE
      )
    }
    list(
      table = do.call(rbind, rows),
      agreement = data.frame(
        stratum = label_str,
        n_pairs_binary = ag2$n,
        po_binary = ag2$po,
        kappa_binary = ag2$kappa,
        n_pairs_3class = ag3$n,
        po_3class = ag3$po,
        kappa_3class = ag3$kappa,
        delta_d_forced = a_all_sdt$d_prime - h_sdt$d_prime,
        delta_c_forced = a_all_sdt$criterion - h_sdt$criterion,
        delta_d_selective = if (!is.null(abstention_band)) a_sel_sdt$d_prime - h_sdt$d_prime else NA_real_,
        delta_c_selective = if (!is.null(abstention_band)) a_sel_sdt$criterion - h_sdt$criterion else NA_real_,
        stringsAsFactors = FALSE
      )
    )
  }

  ov <- eval_subset(seq_len(n_ev), "Overall")

  # Logistic calibration of ai_prob: logit(P(Z=1)) = a + b * logit(ai_prob)
  ok_cal <- !is.na(ref)
  lp <- stats::qlogis(p_ai[ok_cal])
  cal_fit <- suppressWarnings(stats::glm(ref[ok_cal] ~ lp, family = stats::binomial("logit")))
  cal_cf <- stats::coef(cal_fit)
  calibration <- list(
    auc = .roc_auc(ref[ok_cal], p_ai[ok_cal]),
    brier = mean((p_ai[ok_cal] - ref[ok_cal])^2),
    calibration_intercept = as.numeric(cal_cf[1L]),
    calibration_slope = as.numeric(cal_cf[2L]),
    mean_predicted = mean(p_ai[ok_cal]),
    observed_prevalence = mean(ref[ok_cal])
  )

  # Cluster-bootstrap contrasts (delta d' and delta c)
  cl_groups <- split(seq_len(n_ev), evs$cluster_id)
  n_cl <- length(cl_groups)
  boot_mat <- matrix(NA_real_, nrow = n_boot, ncol = 4L)
  colnames(boot_mat) <- c("delta_d_forced", "delta_c_forced",
                          "delta_d_selective", "delta_c_selective")
  if (n_boot >= 10L && n_cl >= 5L) {
    rat_by_ev <- split(seq_len(nrow(rat)), rat$event_id)
    for (b in seq_len(n_boot)) {
      b_cl <- sample.int(n_cl, size = n_cl, replace = TRUE)
      b_ev <- unlist(cl_groups[b_cl], use.names = FALSE)
      b_rat_idx <- unlist(rat_by_ev[b_ev], use.names = FALSE)
      br <- rat[b_rat_idx, , drop = FALSE]
      bref_rat <- ref[br$event_id]
      hd <- br[br$abstain == 0L & !is.na(bref_rat), , drop = FALSE]
      href <- bref_rat[br$abstain == 0L & !is.na(bref_rat)]
      h_s <- .binary_sdt_from_counts(
        sum(hd$y == 1L & href == 1L), sum(hd$y == 0L & href == 1L),
        sum(hd$y == 1L & href == 0L), sum(hd$y == 0L & href == 0L)
      )
      ref_b <- ref[b_ev]
      ok_b <- !is.na(ref_b)
      ad_f <- as.integer(p_ai[b_ev][ok_b] >= threshold)
      af_s <- .binary_sdt_from_counts(
        sum(ad_f == 1L & ref_b[ok_b] == 1L), sum(ad_f == 0L & ref_b[ok_b] == 1L),
        sum(ad_f == 1L & ref_b[ok_b] == 0L), sum(ad_f == 0L & ref_b[ok_b] == 0L)
      )
      boot_mat[b, 1L] <- af_s$d_prime - h_s$d_prime
      boot_mat[b, 2L] <- af_s$criterion - h_s$criterion
      if (!is.null(abstention_band)) {
        sm <- ok_b & (ai_abstain[b_ev] == 0L)
        ad_s <- ai_dec[b_ev][sm]
        as_s <- .binary_sdt_from_counts(
          sum(ad_s == 1L & ref_b[sm] == 1L), sum(ad_s == 0L & ref_b[sm] == 1L),
          sum(ad_s == 1L & ref_b[sm] == 0L), sum(ad_s == 0L & ref_b[sm] == 0L)
        )
        boot_mat[b, 3L] <- as_s$d_prime - h_s$d_prime
        boot_mat[b, 4L] <- as_s$criterion - h_s$criterion
      }
    }
  }
  pt_est <- c(ov$agreement$delta_d_forced, ov$agreement$delta_c_forced,
              ov$agreement$delta_d_selective, ov$agreement$delta_c_selective)
  contrasts <- data.frame(
    contrast = colnames(boot_mat),
    estimate = pt_est,
    se_cluster = apply(boot_mat, 2L, stats::sd, na.rm = TRUE),
    ci_low = apply(boot_mat, 2L, stats::quantile, probs = 0.025, na.rm = TRUE),
    ci_high = apply(boot_mat, 2L, stats::quantile, probs = 0.975, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  rownames(contrasts) <- NULL

  # Stratified analysis if requested
  by_stratum <- NULL
  agreement_by_stratum <- NULL
  if (!is.null(strata)) {
    st_vec <- if (is.character(strata) && length(strata) == 1L && strata %in% names(evs)) {
      as.character(evs[[strata]])
    } else if (length(strata) == n_ev) {
      as.character(strata)
    } else {
      stop("'strata' must be a column name in data$events or a vector of length nrow(data$events).",
           call. = FALSE)
    }
    u_st <- sort(unique(st_vec[!is.na(st_vec)]))
    st_res <- lapply(u_st, function(sv) eval_subset(which(st_vec == sv), sv))
    by_stratum <- do.call(rbind, lapply(st_res, function(z) z$table))
    agreement_by_stratum <- do.call(rbind, lapply(st_res, function(z) z$agreement))
    rownames(by_stratum) <- NULL
    rownames(agreement_by_stratum) <- NULL
  }

  structure(
    list(
      overall = ov$table,
      agreement = ov$agreement,
      calibration = calibration,
      contrasts = contrasts,
      by_stratum = by_stratum,
      agreement_by_stratum = agreement_by_stratum,
      threshold = threshold,
      abstention_band = abstention_band
    ),
    class = "rsdt_ai_human"
  )
}

#' @export
print.rsdt_ai_human <- function(x, ...) {
  cat("Human vs Automated Classifier SDT Comparison\n\n")
  ov <- x$overall
  num_c <- vapply(ov, is.numeric, logical(1L))
  ov[num_c] <- lapply(ov[num_c], function(v) round(v, 3))
  print(ov, row.names = FALSE)
  cat(sprintf("\nClassifier calibration: AUC = %.3f | Brier = %.4f | Intercept = %.3f | Slope = %.3f\n",
              x$calibration$auc, x$calibration$brier,
              x$calibration$calibration_intercept, x$calibration$calibration_slope))
  cat(sprintf("Human-AI agreement: binary kappa = %.3f (Po = %.3f) | 3-class kappa = %.3f\n",
              x$agreement$kappa_binary, x$agreement$po_binary,
              x$agreement$kappa_3class))
  invisible(x)
}

#' @export
summary.rsdt_ai_human <- function(object, ...) {
  print(object)
  cat("\nCluster-bootstrap SDT contrasts (Classifier - Human):\n")
  ct <- object$contrasts
  num_c <- vapply(ct, is.numeric, logical(1L))
  ct[num_c] <- lapply(ct[num_c], function(v) round(v, 3))
  print(ct, row.names = FALSE)
  if (!is.null(object$by_stratum)) {
    cat("\nStratified evaluation:\n")
    bs <- object$by_stratum
    num_c2 <- vapply(bs, is.numeric, logical(1L))
    bs[num_c2] <- lapply(bs[num_c2], function(v) round(v, 3))
    print(bs, row.names = FALSE)
  }
  invisible(object)
}
