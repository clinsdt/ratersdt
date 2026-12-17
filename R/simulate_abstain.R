#' Simulate Patient-Clustered Multi-Rater Data With Non-Ignorable Abstention
#'
#' Generates Monte Carlo rating datasets under the two-stage IRTree-SDT
#' abstention model with optional patient-level clustering (latent intraclass
#' correlation in event status and signal quality), physical waveform SNR
#' covariates, missing telemetry channel indicators, MCAR or MNAR abstention
#' mechanisms (including opposite-sign true-class slopes across raters), and
#' optional automated classifier probability scores.
#'
#' @param n_events Integer number of alarm events to simulate.
#' @param n_raters Integer number of distinct raters in the rater pool
#'   (default \code{5L}).
#' @param raters_per_event Integer number of raters assigned per event
#'   (default \code{2L}, mimicking paired assessment designs such as VTaC).
#' @param prevalence True marginal positive event prevalence \eqn{\pi \in (0,1)}.
#' @param d_prime Optional numeric vector of length \code{n_raters} specifying
#'   true discriminability \eqn{d'_r}.
#' @param threshold Optional numeric vector of length \code{n_raters} specifying
#'   Stage 2 probit decision thresholds \eqn{\tau_r}.
#' @param alpha0 Optional numeric vector of length \code{n_raters} specifying
#'   Stage 1 baseline abstention log-odds intercepts.
#' @param alpha1 Optional numeric vector of length \code{n_raters} specifying
#'   Stage 1 MNAR true-class abstention slopes \eqn{\alpha_{r1}}.
#' @param gamma_phys Numeric slope of standardized physical SNR (\code{snr_z})
#'   on Stage 1 abstention log-odds (typically negative: lower SNR raises
#'   abstention).
#' @param gamma_it Numeric slope of missing telemetry channel
#'   (\code{missing_abp}) on Stage 1 abstention log-odds (typically positive).
#' @param beta_phys Numeric slope of \code{snr_z} on Stage 2 decision probit.
#' @param beta_it Numeric slope of \code{missing_abp} on Stage 2 decision probit.
#' @param p_missing_abp Probability that the \code{ABP} telemetry channel is
#'   absent for an event (default \code{0.55}).
#' @param cluster_mean_size Mean number of events per patient cluster
#'   (\code{1} yields independent events; \code{> 1} simulates clustered
#'   patient records with varying sizes).
#' @param icc_latent Intraclass correlation \eqn{\in [0, 0.8]} inducing shared
#'   patient-level correlation in latent event status and waveform quality.
#' @param link Stage 2 link (\code{"probit"} or \code{"logit"}).
#' @param ai_d_prime Optional discriminability \eqn{d'} for a simulated
#'   automated classifier; if non-\code{NULL}, generates calibrated out-of-fold
#'   probabilities \code{ai_prob} in \code{$events}.
#' @param seed Optional integer random seed.
#'
#' @return A list containing:
#'   \itemize{
#'     \item \code{ratings}: Long-format \code{data.frame} ready for
#'       \code{\link{rsdt_prepare}}.
#'     \item \code{events}: Event-level \code{data.frame} with true latent state
#'       \code{reference}, \code{snr_z}, \code{missing_abp}, and optional
#'       \code{ai_prob}.
#'     \item \code{truth}: List of true generating parameters.
#'   }
#'
#' @examples
#' sim <- simulate_abstain(n_events = 200, n_raters = 4, cluster_mean_size = 3,
#'                         icc_latent = 0.30, ai_d_prime = 2.0, seed = 123)
#' head(sim$ratings)
#' @export
simulate_abstain <- function(n_events = 1000L,
                             n_raters = 5L,
                             raters_per_event = 2L,
                             prevalence = 0.28,
                             d_prime = NULL,
                             threshold = NULL,
                             alpha0 = NULL,
                             alpha1 = NULL,
                             gamma_phys = -0.55,
                             gamma_it = 0.45,
                             beta_phys = 0.15,
                             beta_it = -0.15,
                             p_missing_abp = 0.55,
                             cluster_mean_size = 1,
                             icc_latent = 0,
                             link = c("probit", "logit"),
                             ai_d_prime = NULL,
                             seed = NULL) {
  link <- match.arg(link)
  n_events <- as.integer(n_events)
  n_raters <- as.integer(n_raters)
  raters_per_event <- min(as.integer(raters_per_event), n_raters)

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

  # Defaults reflecting realistic clinical rater heterogeneity
  if (is.null(d_prime)) {
    d_prime <- seq(3.2, 2.0, length.out = n_raters)
  }
  if (is.null(threshold)) {
    threshold <- seq(1.7, 1.1, length.out = n_raters)
  }
  if (is.null(alpha0)) {
    alpha0 <- seq(-3.2, -1.6, length.out = n_raters)
  }
  if (is.null(alpha1)) {
    # Opposite-sign MNAR pattern by default
    alpha1 <- rep(c(0.7, -0.9), length.out = n_raters)
  }
  stopifnot(length(d_prime) == n_raters, length(threshold) == n_raters,
            length(alpha0) == n_raters, length(alpha1) == n_raters)

  # Assign patient clusters
  if (cluster_mean_size <= 1) {
    cl_id <- seq_len(n_events)
    n_cl <- n_events
  } else {
    cl_sizes <- integer(0)
    tot <- 0L
    while (tot < n_events) {
      # Geometric / negative-binomial-like patient alarm burden (>= 1 alarm/patient)
      sz <- 1L + stats::rbinom(1L, size = max(1L, round((cluster_mean_size - 1) * 4)),
                               prob = 0.25)
      if (tot + sz > n_events) sz <- n_events - tot
      cl_sizes <- c(cl_sizes, sz)
      tot <- tot + sz
    }
    n_cl <- length(cl_sizes)
    cl_id <- rep(seq_len(n_cl), times = cl_sizes)
  }
  cl_labels <- sprintf("P%04d", cl_id)
  ev_labels <- sprintf("E%05d", seq_len(n_events))

  # Generate clustered latent binary state Z_i via probit liability with exact marginal prevalence
  icc_c <- min(max(icc_latent, 0), 0.85)
  z_cut <- stats::qnorm(1 - prevalence)
  u_z <- stats::rnorm(n_cl, 0, sqrt(icc_c))
  eps_z <- stats::rnorm(n_events, 0, sqrt(1 - icc_c))
  z_lat <- as.integer((u_z[cl_id] + eps_z) > z_cut)

  # Generate clustered physical SNR covariate (standardized) and missing ABP indicator
  u_snr <- stats::rnorm(n_cl, 0, sqrt(icc_c))
  eps_snr <- stats::rnorm(n_events, 0, sqrt(1 - icc_c))
  snr_z <- u_snr[cl_id] + eps_snr

  # Missing ABP is largely patient/monitor-level (high patient persistence when clustered)
  if (cluster_mean_size > 1 && icc_c > 0) {
    abp_cl <- stats::rbinom(n_cl, 1L, p_missing_abp)
    flip <- stats::rbinom(n_events, 1L, 0.10)
    missing_abp <- ifelse(flip == 1L, 1L - abp_cl[cl_id], abp_cl[cl_id])
  } else {
    missing_abp <- stats::rbinom(n_events, 1L, p_missing_abp)
  }

  # Optional automated classifier scores calibrated to true prevalence
  ai_prob <- rep(NA_real_, n_events)
  if (!is.null(ai_d_prime)) {
    # Signal score s ~ N(d' * Z + 0.25 * snr_z * (2Z-1), 1)
    s_raw <- ai_d_prime * z_lat + stats::rnorm(n_events, 0, 1)
    # Exact Bayes posterior under Gaussian equal-variance SDT
    log_odds_ai <- stats::qlogis(prevalence) + ai_d_prime * s_raw - 0.5 * ai_d_prime^2
    ai_prob <- .plogis_safe(log_odds_ai)
  }

  # Assign raters to events (balanced overlapping pairs/tuples)
  rater_names <- paste0("R", seq_len(n_raters))
  all_combos <- utils::combn(n_raters, raters_per_event)
  n_combos <- ncol(all_combos)
  combo_idx <- rep(seq_len(n_combos), length.out = n_events)
  combo_idx <- sample(combo_idx)

  ev_rep <- rep(seq_len(n_events), each = raters_per_event)
  r_assign <- as.integer(all_combos[, combo_idx])
  z_rep <- z_lat[ev_rep]
  snr_rep <- snr_z[ev_rep]
  abp_rep <- missing_abp[ev_rep]

  # Stage 1: Abstention probability (logit)
  eta1 <- alpha0[r_assign] + alpha1[r_assign] * z_rep +
    gamma_phys * snr_rep + gamma_it * abp_rep
  p_abs <- .plogis_safe(eta1)
  abs_draw <- stats::rbinom(length(ev_rep), 1L, p_abs)

  # Stage 2: Conditional binary decision (probit or logit)
  eta2 <- d_prime[r_assign] * z_rep - threshold[r_assign] +
    beta_phys * snr_rep + beta_it * abp_rep
  p_pos <- if (link == "probit") .pnorm_safe(eta2) else .plogis_safe(eta2)
  y_draw <- stats::rbinom(length(ev_rep), 1L, p_pos)

  # Operational abstention categories: lower SNR more likely "Reject", else "Uncertain"
  p_rej <- .plogis_safe(-1.5 - 0.8 * snr_rep)
  is_rej <- stats::rbinom(length(ev_rep), 1L, p_rej) == 1L
  dec_str <- ifelse(abs_draw == 1L,
                    ifelse(is_rej, "Reject", "Uncertain"),
                    ifelse(y_draw == 1L, "TRUE", "FALSE"))

  ratings <- data.frame(
    event = ev_labels[ev_rep],
    cluster = cl_labels[ev_rep],
    rater = rater_names[r_assign],
    decision = dec_str,
    reference = ifelse(z_rep == 1L, "TRUE", "FALSE"),
    snr_z = snr_rep,
    missing_abp = abp_rep,
    stringsAsFactors = FALSE
  )

  events <- data.frame(
    event = ev_labels,
    cluster = cl_labels,
    reference = z_lat,
    snr_z = snr_z,
    missing_abp = missing_abp,
    ai_prob = ai_prob,
    stringsAsFactors = FALSE
  )

  list(
    ratings = ratings,
    events = events,
    truth = list(
      prevalence = prevalence,
      realized_prevalence = mean(z_lat),
      d_prime = stats::setNames(d_prime, rater_names),
      threshold = stats::setNames(threshold, rater_names),
      criterion = stats::setNames(threshold - 0.5 * d_prime, rater_names),
      alpha0 = stats::setNames(alpha0, rater_names),
      alpha1 = stats::setNames(alpha1, rater_names),
      gamma = c(snr_z = gamma_phys, missing_abp = gamma_it),
      beta = c(snr_z = beta_phys, missing_abp = beta_it),
      cluster_mean_size = cluster_mean_size,
      icc_latent = icc_c
    )
  )
}
