#' Clinical Alarm Triage Frontier Under Indeterminate Escalation Protocols
#'
#' Computes the operational trade-off between additional adjudication or
#' critical-care review workload (reviews per 100 alarms) and clinical safety
#' (missed true events per 100 alarms, missed-event share among true cases, and
#' false-alarm pass-through per 100 alarms). Evaluates discrete escalation
#' protocols (discard abstentions, escalate \code{Reject} only, escalate
#' \code{Uncertain} only, escalate all abstentions, escalate abstentions plus
#' disagreement, or escalate by missing telemetry/low SNR) alongside a smooth
#' selective-deferral frontier when automated classifier probabilities or model
#' posteriors are supplied.
#'
#' @param data An object of class \code{"rsdt_data"} from
#'   \code{\link{rsdt_prepare}}.
#' @param fit Optional \code{"rsdt_fit"} object. When \code{reference} is not
#'   provided, posterior probabilities \eqn{P(Z_i = 1 \mid Y_i, x_i)} from
#'   \code{fit} are used to compute model-implied expected missed true events.
#' @param ai_prob Optional numeric vector of automated classifier probabilities
#'   aligned with \code{data$events$event}. Enables continuous selective-deferral
#'   and hybrid human-algorithm triage frontiers.
#' @param reference Optional binary reference labels (0/1). Defaults to
#'   \code{data$events$reference} if complete, otherwise falls back to
#'   \code{fit$posterior}.
#' @param snr_col Optional covariate column name in \code{data$events} for
#'   physical signal quality (low-SNR escalation rule triggers below
#'   \code{snr_cutoff}).
#' @param snr_cutoff Numeric threshold below which physical SNR triggers
#'   escalation (default first quartile of \code{snr_col}).
#' @param missing_channel_col Optional binary indicator column in
#'   \code{data$events} (e.g., \code{"missing_abp"}) for telemetry-informed
#'   escalation.
#' @param review_accuracy Assumed sensitivity/specificity of adjudicated review
#'   for escalated events (default \code{1.0}, representing reference-standard
#'   adjudication).
#' @param ai_threshold Binary decision cutoff for non-escalated automated
#'   decisions (default \code{0.5}).
#' @param disagreement_rule Baseline decision rule applied to non-escalated
#'   decided events when two raters disagree: \code{"any_positive"} (default,
#'   safety-first clinical alarm rule triggering positive if any decided rater
#'   flags true) or \code{"strict"} (requiring unanimous positive agreement).
#'   All discrete escalation protocols share the same baseline rule, ensuring
#'   strict monotonicity in missed true events as escalation scope expands.
#' @param band_widths Numeric vector of half-widths \eqn{\delta} around
#'   \code{ai_threshold} defining algorithmic deferral zones
#'   \eqn{[t - \delta, t + \delta]} for the continuous triage frontier.
#'
#' @return An S3 object of class \code{"rsdt_triage"} containing
#'   \code{protocols} (discrete clinical triage table), \code{frontier}
#'   (continuous selective-deferral Pareto table when \code{ai_prob} is
#'   supplied), and \code{evaluation_source} (\code{"reference"} or
#'   \code{"latent_posterior"}).
#'
#' @examples
#' sim <- simulate_abstain(n_events = 300, n_raters = 4, ai_d_prime = 2.0, seed = 21)
#' dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
#'                     decision = "decision", cluster = "cluster",
#'                     reference = "reference",
#'                     covariates = c("snr_z", "missing_abp"))
#' tf <- triage_frontier(dat, ai_prob = sim$events$ai_prob,
#'                       snr_col = "snr_z", missing_channel_col = "missing_abp")
#' print(tf)
#' @export
triage_frontier <- function(data,
                            fit = NULL,
                            ai_prob = NULL,
                            reference = NULL,
                            snr_col = NULL,
                            snr_cutoff = NULL,
                            missing_channel_col = NULL,
                            review_accuracy = 1.0,
                            ai_threshold = 0.5,
                            disagreement_rule = c("any_positive", "strict"),
                            band_widths = seq(0, 0.45, by = 0.05)) {
  if (!inherits(data, "rsdt_data")) {
    stop("'data' must be an 'rsdt_data' object from rsdt_prepare().", call. = FALSE)
  }
  disagreement_rule <- match.arg(disagreement_rule)
  evs <- data$events
  rat <- data$ratings
  n_ev <- nrow(evs)

  # Determine probability weights w_i = P(Z_i = 1) (exact 0/1 reference or model posterior)
  if (!is.null(reference)) {
    w_true <- as.numeric(reference)
    eval_src <- "reference"
  } else if (!is.null(fit) && inherits(fit, "rsdt_fit")) {
    w_true <- as.numeric(fit$posterior)
    eval_src <- "latent_posterior"
  } else if (!all(is.na(evs$reference))) {
    w_true <- as.numeric(evs$reference)
    eval_src <- "reference"
  } else {
    stop("Provide 'reference', 'data' with reference labels, or a fitted 'rsdt_fit'.",
         call. = FALSE)
  }

  # Event-level summary of human initial ratings
  ev_idx_list <- split(seq_len(nrow(rat)), rat$event_id)
  has_uncertain <- logical(n_ev)
  has_reject <- logical(n_ev)
  has_disagree <- logical(n_ev)
  human_pos_any <- logical(n_ev)
  human_pos_maj <- logical(n_ev)

  for (i in seq_len(n_ev)) {
    sub <- rat[ev_idx_list[[i]], , drop = FALSE]
    at <- tolower(sub$abstain_type)
    has_uncertain[i] <- any(at == "uncertain")
    has_reject[i] <- any(at == "reject")
    dec_y <- sub$y[sub$abstain == 0L]
    if (length(dec_y) >= 2L) {
      has_disagree[i] <- (length(unique(dec_y)) > 1L)
    }
    if (length(dec_y) > 0L) {
      human_pos_any[i] <- any(dec_y == 1L)
      human_pos_maj[i] <- (mean(dec_y == 1L) >= 0.5)
    }
  }
  has_any_abs <- evs$any_abstain

  # Helper to score any escalation rule (esc: logical vector) + default call (call_pos)
  score_rule <- function(name, esc, call_pos, discard_mask = rep(FALSE, n_ev)) {
    esc <- as.logical(esc)
    call_pos <- as.logical(call_pos)
    discard_mask <- as.logical(discard_mask)

    # For escalated events: adjudicated with review_accuracy
    # For discarded events (complete-case): alarm not escalated/classified as negative
    # For non-escalated decided events: follows call_pos
    p_fn_ev <- ifelse(
      esc, w_true * (1 - review_accuracy),
      ifelse(discard_mask, w_true,
             ifelse(call_pos, 0, w_true))
    )
    p_fp_ev <- ifelse(
      esc, (1 - w_true) * (1 - review_accuracy),
      ifelse(discard_mask, 0,
             ifelse(call_pos, 1 - w_true, 0))
    )

    tot_true <- sum(w_true, na.rm = TRUE)
    tot_false <- sum(1 - w_true, na.rm = TRUE)
    reviews_per_100 <- 100 * mean(esc)
    missed_per_100 <- 100 * mean(p_fn_ev)
    fp_per_100 <- 100 * mean(p_fp_ev)
    missed_vt_pct <- if (tot_true > 0) 100 * sum(p_fn_ev) / tot_true else NA_real_
    sens_eff <- if (tot_true > 0) 1 - sum(p_fn_ev) / tot_true else NA_real_
    spec_eff <- if (tot_false > 0) 1 - sum(p_fp_ev) / tot_false else NA_real_

    # Patient-clustered SE for reviews_per_100 and missed_per_100
    cl_n <- rowsum(rep(1, n_ev), evs$cluster_id, reorder = FALSE)[, 1L]
    cl_rev <- rowsum(as.numeric(esc), evs$cluster_id, reorder = FALSE)[, 1L]
    cl_fn <- rowsum(p_fn_ev, evs$cluster_id, reorder = FALSE)[, 1L]
    P <- length(cl_n)
    se_rev <- if (P > 1L) {
      r_bar <- sum(cl_rev) / sum(cl_n)
      100 * sqrt((P / (P - 1L)) * sum((cl_rev - r_bar * cl_n)^2) / (sum(cl_n)^2))
    } else NA_real_
    se_fn <- if (P > 1L) {
      f_bar <- sum(cl_fn) / sum(cl_n)
      100 * sqrt((P / (P - 1L)) * sum((cl_fn - f_bar * cl_n)^2) / (sum(cl_n)^2))
    } else NA_real_

    data.frame(
      protocol = name,
      reviews_per_100 = reviews_per_100,
      reviews_se = se_rev,
      missed_true_per_100 = missed_per_100,
      missed_se = se_fn,
      missed_true_pct = missed_vt_pct,
      false_pass_per_100 = fp_per_100,
      effective_sensitivity = sens_eff,
      effective_specificity = spec_eff,
      stringsAsFactors = FALSE
    )
  }

  # Discrete human/clinical escalation protocols
  # Consistent baseline decision rule across all discrete protocols guarantees
  # strict monotonicity as escalation scope expands:
  #   - "any_positive": safety-first ICU rule (any decided positive triggers alarm;
  #     unescalated abstained events are dropped under complete-case deletion)
  #   - "strict": unanimous positive agreement required (disagreements & abstentions
  #     default to negative unless escalated)
  base_human_strict <- human_pos_any & !has_disagree & !has_any_abs
  base_human_anypos <- human_pos_any & !has_any_abs
  base_call <- if (disagreement_rule == "any_positive") base_human_anypos else base_human_strict
  base_discard_dis <- if (disagreement_rule == "strict") has_disagree else rep(FALSE, n_ev)

  prot_list <- list(
    score_rule("Discard abstentions (complete-case)",
               esc = rep(FALSE, n_ev),
               call_pos = base_call,
               discard_mask = has_any_abs | base_discard_dis),
    score_rule("Escalate Reject only",
               esc = has_reject,
               call_pos = base_call,
               discard_mask = (has_any_abs & !has_reject) | base_discard_dis),
    score_rule("Escalate Uncertain only",
               esc = has_uncertain,
               call_pos = base_call,
               discard_mask = (has_any_abs & !has_uncertain) | base_discard_dis),
    score_rule("Escalate all abstentions",
               esc = has_any_abs,
               call_pos = base_call,
               discard_mask = base_discard_dis),
    score_rule("Escalate abstentions + rater disagreement",
               esc = has_any_abs | has_disagree,
               call_pos = base_call)
  )

  if (!is.null(missing_channel_col) && missing_channel_col %in% names(evs)) {
    miss_ch <- as.logical(evs[[missing_channel_col]] == 1)
    prot_list[[length(prot_list) + 1L]] <- score_rule(
      paste0("Escalate abstentions + ", missing_channel_col),
      esc = has_any_abs | miss_ch,
      call_pos = base_call,
      discard_mask = base_discard_dis & !miss_ch
    )
  }

  if (!is.null(snr_col) && snr_col %in% names(evs)) {
    snr_v <- as.numeric(evs[[snr_col]])
    cut_v <- if (is.null(snr_cutoff)) stats::quantile(snr_v, 0.25, na.rm = TRUE) else snr_cutoff
    low_snr <- !is.na(snr_v) & (snr_v < cut_v)
    prot_list[[length(prot_list) + 1L]] <- score_rule(
      "Escalate abstentions + low physical SNR (Q1)",
      esc = has_any_abs | low_snr,
      call_pos = base_call,
      discard_mask = base_discard_dis & !low_snr
    )
  }

  # Continuous selective-deferral frontier (if ai_prob provided)
  frontier_df <- NULL
  if (!is.null(ai_prob)) {
    p_ai <- if (!is.null(names(ai_prob))) as.numeric(ai_prob[evs$event]) else as.numeric(ai_prob)
    ai_call <- p_ai >= ai_threshold

    f_rows <- lapply(band_widths, function(bw) {
      p_lo <- max(0, ai_threshold - bw)
      p_hi <- min(1, ai_threshold + bw)
      esc_ai <- (bw > 0) & (p_ai >= p_lo) & (p_ai <= p_hi)
      r <- score_rule(sprintf("AI selective deferral [%.2f, %.2f]", p_lo, p_hi),
                      esc = esc_ai, call_pos = ai_call)
      r$p_low <- p_lo
      r$p_high <- p_hi
      r$mode <- "AI_only"
      r
    })

    # Hybrid human-AI deferral: automated pre-screen defers events in [p_lo, p_hi]
    # OR where human and automated classifier disagree (or human abstained), while
    # preserving human-AI consensus on non-escalated events.
    h_rows <- lapply(band_widths, function(bw) {
      p_lo <- max(0, ai_threshold - bw)
      p_hi <- min(1, ai_threshold + bw)
      esc_hyb <- has_any_abs | ((bw > 0) & (p_ai >= p_lo) & (p_ai <= p_hi))
      r <- score_rule(sprintf("Hybrid abstention + AI band [%.2f, %.2f]", p_lo, p_hi),
                      esc = esc_hyb, call_pos = base_call,
                      discard_mask = base_discard_dis & !esc_hyb)
      r$p_low <- p_lo
      r$p_high <- p_hi
      r$mode <- "Hybrid"
      r
    })
    frontier_df <- do.call(rbind, c(f_rows, h_rows))
    rownames(frontier_df) <- NULL

    # Also add AI-only no-deferral and Hybrid mid-band (ai_threshold +/- 0.10) to discrete summary
    gz_lo <- max(0, ai_threshold - 0.10)
    gz_hi <- min(1, ai_threshold + 0.10)
    prot_list[[length(prot_list) + 1L]] <- score_rule(
      "Automated classifier only (no deferral)",
      esc = rep(FALSE, n_ev),
      call_pos = ai_call
    )
    esc_gz <- has_any_abs | (p_ai >= gz_lo & p_ai <= gz_hi)
    prot_list[[length(prot_list) + 1L]] <- score_rule(
      sprintf("Hybrid: human abstentions + AI gray zone [%.2f, %.2f]", gz_lo, gz_hi),
      esc = esc_gz,
      call_pos = base_call,
      discard_mask = base_discard_dis & !esc_gz
    )
  }

  protocols <- do.call(rbind, prot_list)
  rownames(protocols) <- NULL

  structure(
    list(
      protocols = protocols,
      frontier = frontier_df,
      evaluation_source = eval_src,
      n_events = n_ev,
      n_clusters = length(data$clusters),
      prevalence = mean(w_true, na.rm = TRUE)
    ),
    class = "rsdt_triage"
  )
}

#' @export
print.rsdt_triage <- function(x, ...) {
  cat(sprintf("Clinical Alarm Triage Frontier (%d events, %d clusters, source: %s)\n\n",
              x$n_events, x$n_clusters, x$evaluation_source))
  pr <- x$protocols
  num_c <- vapply(pr, is.numeric, logical(1L))
  pr[num_c] <- lapply(pr[num_c], function(v) round(v, 2))
  print(pr[, c("protocol", "reviews_per_100", "missed_true_per_100",
               "missed_true_pct", "false_pass_per_100",
               "effective_sensitivity")], row.names = FALSE)
  invisible(x)
}

#' @export
plot.rsdt_triage <- function(x, ...) {
  pr <- x$protocols
  fr <- x$frontier
  x_all <- c(pr$reviews_per_100, if (!is.null(fr)) fr$reviews_per_100)
  y_all <- c(pr$missed_true_per_100, if (!is.null(fr)) fr$missed_true_per_100)
  graphics::plot(NA, xlim = c(0, max(x_all, na.rm = TRUE) * 1.1),
                 ylim = c(0, max(y_all, na.rm = TRUE) * 1.15),
                 xlab = "Additional adjudication workload (reviews per 100 alarms)",
                 ylab = "Missed true events (per 100 alarms)", ...)
  graphics::grid(col = "#D5DBDB", lty = 3)
  if (!is.null(fr)) {
    f_ai <- fr[fr$mode == "AI_only", , drop = FALSE]
    f_hy <- fr[fr$mode == "Hybrid", , drop = FALSE]
    graphics::lines(f_ai$reviews_per_100, f_ai$missed_true_per_100,
                    lwd = 2, col = "#2874A6", type = "b", pch = 16)
    graphics::lines(f_hy$reviews_per_100, f_hy$missed_true_per_100,
                    lwd = 2, lty = 2, col = "#117A65", type = "b", pch = 17)
  }
  graphics::points(pr$reviews_per_100, pr$missed_true_per_100,
                   pch = 15, col = "#B03A2E", cex = 1.1)
  invisible(x)
}
