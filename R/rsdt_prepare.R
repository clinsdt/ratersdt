#' Prepare and Validate Clustered Multi-Rater Data With Abstention
#'
#' Validates long-format rating records, separates initial assessments from
#' adjudication entries, detects duplicate-rater or extra-row anomalies, encodes
#' binary decisions alongside operational abstention categories, and tracks
#' patient or record-level clustering.
#'
#' @param data A \code{data.frame} containing long-format rating rows.
#' @param event Character string giving the event identifier column name.
#' @param rater Character string giving the rater identifier column name.
#' @param decision Character string giving the rater decision column name.
#' @param cluster Optional character string giving the cluster (e.g., patient
#'   or recording) identifier column name. If \code{NULL}, each event forms its
#'   own cluster.
#' @param is_adjudication Optional character string giving a logical or
#'   binary column indicating adjudication rows (\code{TRUE}/\code{1}) versus
#'   initial independent ratings (\code{FALSE}/\code{0}).
#' @param reference Optional character string (a column in \code{data}) or a
#'   two-column \code{data.frame} with columns \code{event} and \code{reference}
#'   supplying adjudicated or external binary reference labels.
#' @param covariates Optional character vector of event-level covariate column
#'   names present in \code{data} (or merged separately).
#' @param expected_raters Optional integer specifying the expected number of
#'   distinct initial raters per event (e.g., \code{2L} for paired rating
#'   designs). When \code{NULL}, only duplicate rater IDs within an event are
#'   flagged as anomalies.
#' @param true_values Character vector of decision labels mapped to positive
#'   (\code{1}).
#' @param false_values Character vector of decision labels mapped to negative
#'   (\code{0}).
#' @param abstain_values Character vector of decision labels mapped to
#'   abstention (\code{abstain = 1}, \code{y = NA}). Any unrecognized non-empty
#'   label not in \code{true_values} or \code{false_values} is also treated as
#'   abstention and preserved in \code{abstain_type}.
#' @param drop_anomalies Logical; if \code{TRUE} (default), events flagged with
#'   duplicate rater IDs or unexpected initial row counts are excluded from the
#'   modeling table and stored in \code{$anomalies}.
#'
#' @return An object of class \code{"rsdt_data"} containing validated long-format
#'   initial ratings (\code{ratings}), event-level metadata (\code{events}),
#'   adjudication rows (\code{adjudication}), anomaly audit records
#'   (\code{anomalies}), rater summary table (\code{rater_summary}), and
#'   clustering metrics (\code{cluster_summary}).
#'
#' @examples
#' sim <- simulate_abstain(n_events = 200, n_raters = 4, seed = 42)
#' dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
#'                     decision = "decision", cluster = "cluster",
#'                     reference = "reference",
#'                     covariates = c("snr_z", "missing_abp"))
#' summary(dat)
#' @export
rsdt_prepare <- function(data,
                         event = "event",
                         rater = "rater",
                         decision = "decision",
                         cluster = NULL,
                         is_adjudication = NULL,
                         reference = NULL,
                         covariates = NULL,
                         expected_raters = NULL,
                         true_values = c("TRUE", "True", "true", "1", "Yes", "yes"),
                         false_values = c("FALSE", "False", "false", "0", "No", "no"),
                         abstain_values = c("Uncertain", "Reject", "Save for Later",
                                            "Defer", "Abstain", "Indeterminate"),
                         drop_anomalies = TRUE) {
  if (!is.data.frame(data)) {
    stop("'data' must be a data.frame.", call. = FALSE)
  }
  req_cols <- c(event, rater, decision)
  miss_cols <- setdiff(req_cols, names(data))
  if (length(miss_cols) > 0L) {
    stop("Missing required column(s): ", paste(miss_cols, collapse = ", "),
         call. = FALSE)
  }
  if (!is.null(cluster) && !(cluster %in% names(data))) {
    stop("Cluster column not found: ", cluster, call. = FALSE)
  }
  if (!is.null(is_adjudication) && !(is_adjudication %in% names(data))) {
    stop("Adjudication indicator column not found: ", is_adjudication, call. = FALSE)
  }
  if (!is.null(covariates)) {
    miss_cov <- setdiff(covariates, names(data))
    if (length(miss_cov) > 0L) {
      stop("Covariate column(s) not found: ", paste(miss_cov, collapse = ", "),
           call. = FALSE)
    }
  }

  df <- data
  df$.event <- trimws(as.character(df[[event]]))
  df$.rater <- trimws(as.character(df[[rater]]))
  df$.decision_raw <- trimws(as.character(df[[decision]]))
  if (is.null(cluster)) {
    df$.cluster <- df$.event
    n_blank_cl <- 0L
  } else {
    cl_raw <- trimws(as.character(df[[cluster]]))
    blank_cl <- is.na(cl_raw) | !nzchar(cl_raw)
    n_blank_cl <- sum(blank_cl)
    cl_raw[blank_cl] <- df$.event[blank_cl]
    df$.cluster <- cl_raw
  }

  # Separate adjudication rows from initial ratings
  if (!is.null(is_adjudication)) {
    adj_raw <- df[[is_adjudication]]
    if (is.logical(adj_raw)) {
      is_adj <- !is.na(adj_raw) & adj_raw
    } else {
      is_adj <- tolower(trimws(as.character(adj_raw))) %in% c("true", "1", "t", "yes")
    }
  } else {
    is_adj <- rep(FALSE, nrow(df))
  }

  adj_df <- df[is_adj, , drop = FALSE]
  ini_df <- df[!is_adj, , drop = FALSE]

  if (nrow(ini_df) == 0L) {
    stop("No initial rating rows remain after excluding adjudication rows.",
         call. = FALSE)
  }

  # Detect anomalous events in initial ratings
  ev_counts <- table(ini_df$.event)
  ev_uniq_raters <- tapply(ini_df$.rater, ini_df$.event, function(x) length(unique(x)))
  ev_names <- names(ev_counts)
  dup_rater_ev <- ev_names[as.integer(ev_uniq_raters[ev_names]) < as.integer(ev_counts[ev_names])]
  wrong_cnt_ev <- character(0)
  if (!is.null(expected_raters)) {
    expected_raters <- as.integer(expected_raters)
    wrong_cnt_ev <- ev_names[as.integer(ev_counts[ev_names]) != expected_raters |
                               as.integer(ev_uniq_raters[ev_names]) != expected_raters]
  }
  anom_events <- sort(unique(c(dup_rater_ev, wrong_cnt_ev)))
  anomalies <- if (length(anom_events) > 0L) {
    a_sub <- ini_df[ini_df$.event %in% anom_events,
                    c(".event", ".cluster", ".rater", ".decision_raw"), drop = FALSE]
    names(a_sub) <- c("event", "cluster", "rater", "decision")
    a_sub$reason <- ifelse(a_sub$event %in% dup_rater_ev & a_sub$event %in% wrong_cnt_ev,
                           "duplicate_rater_and_row_count",
                           ifelse(a_sub$event %in% dup_rater_ev,
                                  "duplicate_rater", "unexpected_row_count"))
    rownames(a_sub) <- NULL
    a_sub
  } else {
    data.frame(event = character(0), cluster = character(0), rater = character(0),
               decision = character(0), reason = character(0),
               stringsAsFactors = FALSE)
  }

  if (isTRUE(drop_anomalies) && length(anom_events) > 0L) {
    ini_df <- ini_df[!(ini_df$.event %in% anom_events), , drop = FALSE]
  }

  # Encode decisions
  dec_str <- ini_df$.decision_raw
  is_t <- dec_str %in% true_values
  is_f <- dec_str %in% false_values
  is_a <- is.na(dec_str) | dec_str == "" | dec_str %in% abstain_values | (!is_t & !is_f)

  y_bin <- rep(NA_integer_, nrow(ini_df))
  y_bin[is_t] <- 1L
  y_bin[is_f] <- 0L
  abstain <- as.integer(is_a)
  abstain_type <- rep("Decided", nrow(ini_df))
  abstain_type[is_a] <- ifelse(is.na(dec_str[is_a]) | dec_str[is_a] == "",
                               "Missing", dec_str[is_a])
  decision_3class <- ifelse(abstain == 1L, "Abstain",
                            ifelse(y_bin == 1L, "True", "False"))

  # Build clean ratings table
  ratings <- data.frame(
    event = ini_df$.event,
    cluster = ini_df$.cluster,
    rater = ini_df$.rater,
    decision_raw = dec_str,
    decision_3class = decision_3class,
    y = y_bin,
    abstain = abstain,
    abstain_type = abstain_type,
    stringsAsFactors = FALSE
  )

  # Map reference labels if provided
  ref_map <- NULL
  if (!is.null(reference)) {
    if (is.character(reference) && length(reference) == 1L) {
      if (!(reference %in% names(data))) {
        stop("Reference column not found: ", reference, call. = FALSE)
      }
      ref_raw <- trimws(as.character(ini_df[[reference]]))
      ref_val <- rep(NA_integer_, length(ref_raw))
      ref_val[ref_raw %in% true_values] <- 1L
      ref_val[ref_raw %in% false_values] <- 0L
      ref_tab <- stats::aggregate(ref_val ~ ini_df$.event, FUN = function(z) {
        z <- z[!is.na(z)]
        if (length(z) == 0L) NA_integer_ else z[1L]
      }, na.action = stats::na.pass)
      ref_map <- stats::setNames(ref_tab[[2L]], ref_tab[[1L]])
    } else if (is.data.frame(reference)) {
      if (ncol(reference) < 2L) {
        stop("Reference data.frame must have at least two columns (event, label).",
             call. = FALSE)
      }
      ev_col <- if (event %in% names(reference)) event else names(reference)[1L]
      lb_col <- if ("decision" %in% names(reference)) "decision" else names(reference)[2L]
      ref_raw <- trimws(as.character(reference[[lb_col]]))
      ref_val <- rep(NA_integer_, length(ref_raw))
      ref_val[ref_raw %in% true_values] <- 1L
      ref_val[ref_raw %in% false_values] <- 0L
      ref_map <- stats::setNames(ref_val, as.character(reference[[ev_col]]))
    } else {
      stop("'reference' must be a column name or a data.frame.", call. = FALSE)
    }
  }

  # Build event-level table
  first_idx <- !duplicated(ratings$event)
  events <- data.frame(
    event = ratings$event[first_idx],
    cluster = ratings$cluster[first_idx],
    stringsAsFactors = FALSE
  )
  n_raters_ev <- tapply(ratings$rater, ratings$event, length)
  n_abstain_ev <- tapply(ratings$abstain, ratings$event, sum)
  events$n_raters <- as.integer(n_raters_ev[events$event])
  events$n_abstain <- as.integer(n_abstain_ev[events$event])
  events$any_abstain <- events$n_abstain > 0L

  if (!is.null(ref_map)) {
    events$reference <- as.integer(ref_map[events$event])
    ratings$reference <- as.integer(ref_map[ratings$event])
  } else {
    events$reference <- NA_integer_
    ratings$reference <- NA_integer_
  }

  if (!is.null(covariates) && length(covariates) > 0L) {
    cov_first <- ini_df[first_idx, covariates, drop = FALSE]
    for (cn in covariates) {
      events[[cn]] <- as.numeric(cov_first[[cn]])
      ratings[[cn]] <- as.numeric(ini_df[[cn]])
    }
  }

  # Order raters naturally (numeric if all numeric, else alphabetical)
  u_raters <- unique(ratings$rater)
  num_try <- suppressWarnings(as.numeric(u_raters))
  if (all(!is.na(num_try))) {
    u_raters <- u_raters[order(num_try)]
  } else {
    u_raters <- sort(u_raters)
  }
  ratings$rater_id <- match(ratings$rater, u_raters)
  ratings$event_id <- match(ratings$event, events$event)
  u_clusters <- unique(events$cluster)
  events$cluster_id <- match(events$cluster, u_clusters)
  ratings$cluster_id <- match(ratings$cluster, u_clusters)

  # Rater summary
  r_list <- lapply(u_raters, function(rr) {
    sub <- ratings[ratings$rater == rr, , drop = FALSE]
    n_tot <- nrow(sub)
    n_abs <- sum(sub$abstain == 1L)
    n_dec <- n_tot - n_abs
    has_ref <- !all(is.na(sub$reference))
    ab_pos <- ab_neg <- sens <- spec <- NA_real_
    if (has_ref) {
      s1 <- sub[!is.na(sub$reference) & sub$reference == 1L, , drop = FALSE]
      s0 <- sub[!is.na(sub$reference) & sub$reference == 0L, , drop = FALSE]
      if (nrow(s1) > 0L) ab_pos <- mean(s1$abstain == 1L)
      if (nrow(s0) > 0L) ab_neg <- mean(s0$abstain == 1L)
      d1 <- s1[s1$abstain == 0L, , drop = FALSE]
      d0 <- s0[s0$abstain == 0L, , drop = FALSE]
      if (nrow(d1) > 0L) sens <- mean(d1$y == 1L)
      if (nrow(d0) > 0L) spec <- mean(d0$y == 0L)
    }
    data.frame(
      rater = rr,
      n_ratings = n_tot,
      n_decided = n_dec,
      n_abstain = n_abs,
      abstain_rate = n_abs / n_tot,
      abstain_given_pos = ab_pos,
      abstain_given_neg = ab_neg,
      sensitivity_ref = sens,
      specificity_ref = spec,
      stringsAsFactors = FALSE
    )
  })
  rater_summary <- do.call(rbind, r_list)
  rownames(rater_summary) <- NULL

  # Cluster summary
  cl_sizes <- as.integer(table(events$cluster))
  cluster_summary <- list(
    n_events = nrow(events),
    n_ratings = nrow(ratings),
    n_raters = length(u_raters),
    n_clusters = length(u_clusters),
    n_multi_event_clusters = sum(cl_sizes >= 2L),
    pct_multi_event_clusters = 100 * mean(cl_sizes >= 2L),
    mean_cluster_size = mean(cl_sizes),
    max_cluster_size = max(cl_sizes),
    n_events_any_abstain = sum(events$any_abstain),
    pct_events_any_abstain = 100 * mean(events$any_abstain),
    n_adjudication_rows = nrow(adj_df),
    n_adjudication_events = length(unique(adj_df$.event)),
    n_anomalous_events = length(anom_events),
    n_blank_cluster_rows = n_blank_cl
  )

  # Clean adjudication table
  if (nrow(adj_df) > 0L) {
    adjudication <- data.frame(
      event = adj_df$.event,
      cluster = adj_df$.cluster,
      rater = adj_df$.rater,
      decision = adj_df$.decision_raw,
      stringsAsFactors = FALSE
    )
  } else {
    adjudication <- data.frame(event = character(0), cluster = character(0),
                               rater = character(0), decision = character(0),
                               stringsAsFactors = FALSE)
  }

  rownames(ratings) <- NULL
  rownames(events) <- NULL

  structure(
    list(
      ratings = ratings,
      events = events,
      raters = u_raters,
      clusters = u_clusters,
      covariates = covariates %||% character(0),
      adjudication = adjudication,
      anomalies = anomalies,
      rater_summary = rater_summary,
      cluster_summary = cluster_summary,
      abstain_breakdown = table(ratings$abstain_type[ratings$abstain == 1L])
    ),
    class = "rsdt_data"
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' @export
print.rsdt_data <- function(x, ...) {
  cs <- x$cluster_summary
  cat("Prepared ratersdt dataset\n")
  cat(sprintf("  Events: %d | Initial ratings: %d | Raters: %d | Clusters: %d\n",
              cs$n_events, cs$n_ratings, cs$n_raters, cs$n_clusters))
  cat(sprintf("  Multi-event clusters: %d (%.1f%%; max %d events/cluster)\n",
              cs$n_multi_event_clusters, cs$pct_multi_event_clusters,
              cs$max_cluster_size))
  cat(sprintf("  Events with >=1 abstention: %d (%.2f%%) | Anomalous events flagged: %d\n",
              cs$n_events_any_abstain, cs$pct_events_any_abstain,
              cs$n_anomalous_events))
  if (length(x$covariates) > 0L) {
    cat("  Event covariates:", paste(x$covariates, collapse = ", "), "\n")
  }
  invisible(x)
}

#' @export
summary.rsdt_data <- function(object, ...) {
  print(object)
  cat("\nPer-rater summary:\n")
  rs <- object$rater_summary
  num_cols <- vapply(rs, is.numeric, logical(1L))
  rs_p <- rs
  rs_p[num_cols] <- lapply(rs_p[num_cols], function(v) round(v, 4))
  print(rs_p, row.names = FALSE)
  if (length(object$abstain_breakdown) > 0L) {
    cat("\nAbstention categories:\n")
    print(object$abstain_breakdown)
  }
  invisible(object)
}
