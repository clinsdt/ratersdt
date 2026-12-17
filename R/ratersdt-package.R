#' Internal mathematical and statistical utilities for ratersdt
#' @keywords internal
"_PACKAGE"

# Numerically stable logistic probability and log-probabilities
.plogis_safe <- function(eta) {
  stats::plogis(pmax(pmin(eta, 35), -35))
}

.log_plogis <- function(eta) {
  stats::plogis(eta, log.p = TRUE)
}

.log1m_plogis <- function(eta) {
  stats::plogis(-eta, log.p = TRUE)
}

# Numerically stable probit probability, log-probabilities, and Mills ratios
.pnorm_safe <- function(eta) {
  stats::pnorm(pmax(pmin(eta, 8.2), -8.2))
}

.log_pnorm <- function(eta) {
  stats::pnorm(eta, log.p = TRUE)
}

.log1m_pnorm <- function(eta) {
  stats::pnorm(-eta, log.p = TRUE)
}

# Stable d(log Phi(eta))/d(eta) = phi(eta) / Phi(eta)
.mills_pos <- function(eta) {
  out <- numeric(length(eta))
  hi <- eta > -20
  if (any(hi)) {
    e <- eta[hi]
    out[hi] <- exp(stats::dnorm(e, log = TRUE) - stats::pnorm(e, log.p = TRUE))
  }
  if (any(!hi)) {
    e <- eta[!hi]
    # Asymptotic expansion for large negative eta: -e - 1/e + 2/e^3
    out[!hi] <- -e - 1 / e + 2 / (e^3)
  }
  out
}

# Stable d(log(1 - Phi(eta)))/d(eta) = -phi(eta) / (1 - Phi(eta))
.mills_neg <- function(eta) {
  -.mills_pos(-eta)
}

# Log-sum-exp for two vectors log_a, log_b
.log_sum_exp2 <- function(a, b) {
  m <- pmax(a, b)
  m + log(exp(a - m) + exp(b - m))
}

# Exact pairwise Cohen's kappa for a factor/character vector pair (x, y)
.cohen_kappa_pair <- function(x, y, levels_all = NULL) {
  ok <- !is.na(x) & !is.na(y)
  x <- as.character(x[ok])
  y <- as.character(y[ok])
  n <- length(x)
  if (n == 0L) {
    return(list(n = 0L, po = NA_real_, pe = NA_real_, kappa = NA_real_,
                se = NA_real_))
  }
  if (is.null(levels_all)) {
    levels_all <- sort(unique(c(x, y)))
  }
  fx <- factor(x, levels = levels_all)
  fy <- factor(y, levels = levels_all)
  tab <- table(fx, fy)
  p <- tab / n
  po <- sum(diag(p))
  r_m <- rowSums(p)
  c_m <- colSums(p)
  pe <- sum(r_m * c_m)
  kappa <- if (abs(1 - pe) < 1e-12) NA_real_ else (po - pe) / (1 - pe)
  # Fleiss-Cohen-Everitt asymptotic SE under non-null
  k_len <- length(levels_all)
  se <- NA_real_
  if (!is.na(kappa) && n > 1L) {
    diag_p <- diag(p)
    p1 <- sum(diag_p * (1 - (r_m + c_m) * (1 - kappa))^2)
    p2 <- 0
    for (i in seq_len(k_len)) {
      for (j in seq_len(k_len)) {
        if (i != j) {
          p2 <- p2 + p[i, j] * (c_m[i] + r_m[j])^2
        }
      }
    }
    p2 <- (1 - kappa)^2 * p2
    p3 <- (kappa - pe * (1 - kappa))^2
    var_k <- (p1 + p2 - p3) / (n * (1 - pe)^2)
    se <- sqrt(max(var_k, 0))
  }
  list(n = n, po = po, pe = pe, kappa = kappa, se = se, table = tab)
}

# Pairwise agreement across events with >= 2 raters (uses all ordered/unordered pairs per event)
.pairwise_agreement <- function(events, decisions, levels_all = NULL) {
  split_d <- split(as.character(decisions), events)
  x_vec <- character(0)
  y_vec <- character(0)
  for (vals in split_d) {
    m <- length(vals)
    if (m == 2L) {
      x_vec <- c(x_vec, vals[1L])
      y_vec <- c(y_vec, vals[2L])
    } else if (m > 2L) {
      idx <- utils::combn(m, 2L)
      x_vec <- c(x_vec, vals[idx[1L, ]])
      y_vec <- c(y_vec, vals[idx[2L, ]])
    }
  }
  # Symmetrize pairs so unordered rater pairs give invariant marginals
  .cohen_kappa_pair(c(x_vec, y_vec), c(y_vec, x_vec), levels_all = levels_all)
}

# Compute exact binary SDT (d', threshold tau, symmetric c, sens, spec) with log-linear edge guard
.binary_sdt_from_counts <- function(tp, fn, fp, tn, correction = 0.5) {
  n_pos <- tp + fn
  n_neg <- fp + tn
  if (n_pos == 0 || n_neg == 0) {
    return(list(sensitivity = NA_real_, specificity = NA_real_,
                d_prime = NA_real_, threshold = NA_real_, criterion = NA_real_))
  }
  sens <- tp / n_pos
  spec <- tn / n_neg
  far <- 1 - spec
  hr_adj <- if (tp == 0 || fn == 0) (tp + correction) / (n_pos + 2 * correction) else sens
  far_adj <- if (fp == 0 || tn == 0) (fp + correction) / (n_neg + 2 * correction) else far
  z_hr <- stats::qnorm(hr_adj)
  z_far <- stats::qnorm(far_adj)
  d_prime <- z_hr - z_far
  threshold <- -z_far
  criterion <- -0.5 * (z_hr + z_far)
  list(sensitivity = sens, specificity = spec,
       d_prime = d_prime, threshold = threshold, criterion = criterion)
}

# AUC via Mann-Whitney U (rank statistic) in pure base R
.roc_auc <- function(y_true, score) {
  ok <- !is.na(y_true) & !is.na(score)
  y <- as.integer(y_true[ok])
  s <- as.numeric(score[ok])
  n1 <- sum(y == 1L)
  n0 <- sum(y == 0L)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  r <- rank(s, ties.method = "average")
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Safe matrix inversion with tiny ridge fallback if near-singular
.safe_solve <- function(mat) {
  res <- tryCatch(solve(mat), error = function(e) NULL)
  if (!is.null(res) && all(is.finite(res))) return(res)
  p <- nrow(mat)
  eig <- eigen(0.5 * (mat + t(mat)), symmetric = TRUE)
  vals <- pmax(eig$values, max(eig$values, 1e-8) * 1e-7)
  eig$vectors %*% (t(eig$vectors) / vals)
}
