#' Extract Physical Waveform Signal-Quality Indices and Telemetry Integrity
#'
#' Pure base-R reader for standard 16-bit WFDB binary waveform files
#' (\code{.hea} and \code{.dat}) without external C or WFDB dependencies.
#' Computes physical signal-quality indices (ECG spectral signal-to-noise ratio,
#' baseline wander standard deviation, high-frequency noise fraction, QRS
#' kurtosis, ventricular-rate spectral power, and pulsatile PPG/ABP
#' pulsatility) together with telemetry channel-availability covariates
#' (channel counts, lead counts, and missing \code{ABP}/\code{PLETH} flags).
#'
#' @param hea_file Character vector of one or more paths to WFDB \code{.hea}
#'   header files.
#' @param dat_file Optional character vector of paths to corresponding
#'   \code{.dat} files. If \code{NULL}, the \code{.dat} file is located in the
#'   same directory as each \code{.hea} file using the filename declared in the
#'   header (or replacing \code{.hea} with \code{.dat}).
#' @param window_sec Numeric vector of length 2 giving the analysis window
#'   \code{c(start_sec, end_sec)} in seconds (default \code{c(294, 302)} around
#'   the 300 s alarm onset in VTaC). Set to \code{NULL} to analyze the entire
#'   available binary file.
#' @param pre_sliced Logical; if \code{TRUE}, indicates that the \code{.dat}
#'   file on disk already contains only the requested peri-alarm segment rather
#'   than the full recording declared in the \code{.hea} header. When
#'   \code{FALSE} (default), the function checks whether the on-disk file size
#'   is smaller than the full header length and automatically reads all
#'   available frames if pre-sliced.
#'
#' @return A \code{data.frame} of class \code{c("rsdt_sqi", "data.frame")} with
#'   one row per event containing physical signal-quality metrics and telemetry
#'   channel-integrity indicators.
#'
#' @examples
#' # Create a minimal synthetic 16-bit WFDB pair in tempdir() to verify pure-R decoding
#' td <- tempdir()
#' fs <- 250
#' n_s <- 1000
#' t_sec <- seq(0, by = 1 / fs, length.out = n_s)
#' ecg_mv <- 0.8 * sin(2 * pi * 8 * t_sec) * (sin(2 * pi * 1.2 * t_sec)^4) +
#'   0.05 * sin(2 * pi * 0.2 * t_sec)
#' ppg_nu <- 0.5 + 0.3 * sin(2 * pi * 1.2 * t_sec)
#' raw_mat <- rbind(as.integer(round(ecg_mv * 200)), as.integer(round(ppg_nu * 1000)))
#' dat_p <- file.path(td, "demo_ev.dat")
#' hea_p <- file.path(td, "demo_ev.hea")
#' con <- file(dat_p, "wb")
#' writeBin(as.integer(raw_mat), con, size = 2L, endian = "little")
#' close(con)
#' writeLines(c(
#'   sprintf("demo_ev 2 %d %d", fs, n_s),
#'   "demo_ev.dat 16 200.0(0)/mV 16 0 0 0 0 II",
#'   "demo_ev.dat 16 1000.0(0)/NU 16 0 0 0 0 PLETH"
#' ), hea_p)
#' sqi <- rsdt_wf_sqi(hea_p, window_sec = NULL)
#' print(sqi)
#' unlink(c(dat_p, hea_p))
#' @export
rsdt_wf_sqi <- function(hea_file,
                        dat_file = NULL,
                        window_sec = c(294, 302),
                        pre_sliced = FALSE) {
  hea_file <- as.character(hea_file)
  n_files <- length(hea_file)
  if (!is.null(dat_file)) {
    dat_file <- as.character(dat_file)
    if (length(dat_file) != n_files) {
      stop("'dat_file' must have the same length as 'hea_file'.", call. = FALSE)
    }
  }
  rows <- vector("list", n_files)
  for (i in seq_len(n_files)) {
    df_p <- if (is.null(dat_file)) NULL else dat_file[i]
    rows[[i]] <- .parse_single_wfdb(hea_file[i], df_p, window_sec, pre_sliced)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  class(out) <- c("rsdt_sqi", "data.frame")
  out
}

# Parse gain(baseline)/units token in WFDB header line
.parse_wfdb_gain <- function(tok) {
  tok_clean <- sub("/.*$", "", tok)
  baseline <- 0
  if (grepl("\\(", tok_clean)) {
    b_str <- sub("^.*\\(([^)]+)\\).*$", "\\1", tok_clean)
    baseline <- suppressWarnings(as.numeric(b_str))
    if (is.na(baseline)) baseline <- 0
    g_str <- sub("\\(.*$", "", tok_clean)
  } else {
    g_str <- tok_clean
  }
  gain <- suppressWarnings(as.numeric(g_str))
  if (is.na(gain) || gain == 0) gain <- 200
  list(gain = gain, baseline = baseline)
}

# Compute ECG spectral and morphological SQI for one 1-D vector at sampling rate fs
.ecg_channel_sqi <- function(x, fs) {
  valid <- is.finite(x)
  miss_frac <- 1 - mean(valid)
  if (sum(valid) < max(64L, as.integer(fs))) {
    return(list(snr_db = NA_real_, drift_sd = NA_real_, hf_ratio = NA_real_,
                kurtosis = NA_real_, flat_frac = 1, dom_freq_hz = NA_real_,
                vt_power_ratio = NA_real_, autocorr_peak = NA_real_,
                miss_frac = miss_frac))
  }
  xv <- x[valid]
  n <- length(xv)
  xc <- xv - mean(xv)
  sd_x <- stats::sd(xc)
  if (!is.finite(sd_x) || sd_x < 1e-9) {
    return(list(snr_db = -30, drift_sd = 0, hf_ratio = 0,
                kurtosis = 0, flat_frac = 1, dom_freq_hz = 0,
                vt_power_ratio = 0, autocorr_peak = 0,
                miss_frac = miss_frac))
  }

  # Flatline fraction (consecutive near-identical samples)
  dx <- abs(diff(xc))
  flat_frac <- mean(dx < (1e-4 * sd_x + 1e-8))

  # Hann-windowed one-sided power spectrum via base stats::fft
  w <- 0.5 * (1 - cos(2 * pi * (seq_len(n) - 1) / (n - 1)))
  spec <- Mod(stats::fft(xc * w))^2 / (n * sum(w^2))
  n_half <- floor(n / 2)
  freqs <- (seq_len(n_half) - 1) * (fs / n)
  pwr <- spec[seq_len(n_half)]
  pwr[1L] <- 0 # exclude DC

  tot_pwr <- sum(pwr) + 1e-18
  # Standard ECG bands: QRS (5-15 Hz), baseline wander (< 0.5 Hz), HF noise (> 40 Hz),
  # cardiac fundamental (0.6-5.0 Hz), VT rate band (1.67-5.0 Hz = 100-300 bpm)
  p_qrs <- sum(pwr[freqs >= 5 & freqs <= 15])
  p_cardiac <- sum(pwr[freqs >= 0.8 & freqs <= 40])
  p_base <- sum(pwr[freqs > 0 & freqs < 0.5])
  p_hf <- sum(pwr[freqs > 40])
  p_noise <- p_base + p_hf + 1e-18
  snr_db <- 10 * log10((p_qrs + 1e-18) / p_noise)
  snr_db <- max(min(snr_db, 40), -30)

  # Baseline wander SD via low-pass FFT (< 0.5 Hz)
  f_full <- c((seq_len(n_half) - 1), -rev(seq_len(n - n_half))) * (fs / n)
  F_raw <- stats::fft(xc)
  F_low <- F_raw
  F_low[abs(f_full) >= 0.5] <- 0
  drift_sig <- Re(stats::fft(F_low, inverse = TRUE)) / n
  drift_sd <- stats::sd(drift_sig)

  # Band-passed ECG (0.5-40 Hz) for kurtosis and autocorrelation
  F_bp <- F_raw
  F_bp[abs(f_full) < 0.5 | abs(f_full) > 40] <- 0
  bp_sig <- Re(stats::fft(F_bp, inverse = TRUE)) / n
  bp_sd <- stats::sd(bp_sig)
  kurt <- if (is.finite(bp_sd) && bp_sd > 1e-9) {
    mean(((bp_sig - mean(bp_sig)) / bp_sd)^4)
  } else {
    0
  }

  # Dominant cardiac frequency & VT-band power ratio (1.67-5.0 Hz vs 0.6-5.0 Hz)
  card_idx <- which(freqs >= 0.6 & freqs <= 5.0)
  dom_freq <- if (length(card_idx) > 0L && any(pwr[card_idx] > 0)) {
    freqs[card_idx[which.max(pwr[card_idx])]]
  } else {
    NA_real_
  }
  p_rhythm <- sum(pwr[freqs >= 0.6 & freqs <= 5.0]) + 1e-18
  p_vt <- sum(pwr[freqs >= 1.67 & freqs <= 5.0])
  vt_power_ratio <- p_vt / p_rhythm

  # Autocorrelation regularity in lag window 0.20s to 1.20s (50-300 bpm)
  ac_peak <- NA_real_
  lag_min <- max(1L, as.integer(round(0.20 * fs)))
  lag_max <- min(n - 2L, as.integer(round(1.20 * fs)))
  if (lag_max > lag_min && is.finite(bp_sd) && bp_sd > 1e-9) {
    z <- bp_sig - mean(bp_sig)
    denom <- sum(z^2)
    lags <- seq.int(lag_min, lag_max, by = max(1L, as.integer(round(fs / 50))))
    ac_vals <- vapply(lags, function(L) {
      sum(z[seq_len(n - L)] * z[seq.int(L + 1L, n)]) / denom
    }, numeric(1L))
    ac_peak <- max(ac_vals, na.rm = TRUE)
  }

  list(
    snr_db = snr_db,
    drift_sd = drift_sd,
    hf_ratio = p_hf / tot_pwr,
    kurtosis = min(kurt, 100),
    flat_frac = flat_frac,
    dom_freq_hz = dom_freq,
    vt_power_ratio = vt_power_ratio,
    autocorr_peak = ac_peak,
    miss_frac = miss_frac,
    cardiac_power_ratio = p_cardiac / tot_pwr
  )
}

# Compute pulsatile (PLETH / ABP) SQI and pulsatility
.pulsatile_channel_sqi <- function(x, fs) {
  valid <- is.finite(x)
  if (sum(valid) < max(64L, as.integer(fs))) {
    return(list(pulsatility = NA_real_, snr_db = NA_real_, vt_ratio = NA_real_))
  }
  xv <- x[valid]
  n <- length(xv)
  xc <- xv - mean(xv)
  sd_x <- stats::sd(xc)
  if (!is.finite(sd_x) || sd_x < 1e-9) {
    return(list(pulsatility = 0, snr_db = -30, vt_ratio = 0))
  }
  w <- 0.5 * (1 - cos(2 * pi * (seq_len(n) - 1) / (n - 1)))
  spec <- Mod(stats::fft(xc * w))^2 / (n * sum(w^2))
  n_half <- floor(n / 2)
  freqs <- (seq_len(n_half) - 1) * (fs / n)
  pwr <- spec[seq_len(n_half)]
  pwr[1L] <- 0

  # Pulsatile cardiac band (0.6-3.5 Hz) vs noise (> 10 Hz + < 0.4 Hz)
  p_pulse <- sum(pwr[freqs >= 0.6 & freqs <= 3.5])
  p_noise <- sum(pwr[freqs < 0.4 | freqs > 10]) + 1e-18
  snr_db <- max(min(10 * log10((p_pulse + 1e-18) / p_noise), 40), -30)

  # Pulsatility: normalized interquartile range / pulse excursion
  q <- stats::quantile(xv, probs = c(0.05, 0.95), names = FALSE)
  pulsatility <- p_pulse / (sum(pwr) + 1e-18)
  # Also capture rapid pulsatile fraction (1.67-4.0 Hz)
  vt_ratio <- sum(pwr[freqs >= 1.67 & freqs <= 4.0]) / (sum(pwr[freqs >= 0.6 & freqs <= 4.0]) + 1e-18)
  list(pulsatility = pulsatility, snr_db = snr_db, vt_ratio = vt_ratio, range90 = q[2L] - q[1L])
}

.parse_single_wfdb <- function(hea_path, dat_path, window_sec, pre_sliced) {
  if (!file.exists(hea_path)) {
    stop("Header file not found: ", hea_path, call. = FALSE)
  }
  lines <- readLines(hea_path, warn = FALSE)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  if (length(lines) < 2L) {
    stop("Malformed WFDB header: ", hea_path, call. = FALSE)
  }
  hdr <- strsplit(lines[1L], "\\s+")[[1L]]
  ev_name <- hdr[1L]
  n_sig <- as.integer(hdr[2L])
  fs <- as.numeric(sub("/.*$", "", hdr[3L]))
  n_samp_hdr <- if (length(hdr) >= 4L) as.integer(hdr[4L]) else NA_integer_

  sig_lines <- lines[seq.int(2L, min(length(lines), n_sig + 1L))]
  ch_names <- character(n_sig)
  gains <- numeric(n_sig)
  baselines <- numeric(n_sig)
  adc_zeros <- numeric(n_sig)
  dat_declared <- character(n_sig)

  for (j in seq_len(n_sig)) {
    toks <- strsplit(sig_lines[j], "\\s+")[[1L]]
    dat_declared[j] <- toks[1L]
    gb <- .parse_wfdb_gain(toks[3L])
    gains[j] <- gb$gain
    baselines[j] <- gb$baseline
    adc_zeros[j] <- if (length(toks) >= 5L) suppressWarnings(as.numeric(toks[5L])) else 0
    if (is.na(adc_zeros[j])) adc_zeros[j] <- 0
    ch_names[j] <- if (length(toks) >= 9L) paste(toks[9L:length(toks)], collapse = " ") else paste0("CH", j)
  }

  # Telemetry channel classification
  ch_up <- toupper(trimws(ch_names))
  is_abp <- grepl("^(ABP|ART|AR1|AR2|IBP)", ch_up)
  is_pleth <- grepl("^(PLETH|PPG|SPO2)", ch_up)
  is_resp <- grepl("^(RESP|CO2|CVP|PAP|ICP)", ch_up)
  is_ecg <- !is_abp & !is_pleth & !is_resp

  if (is.null(dat_path)) {
    cand1 <- file.path(dirname(hea_path), dat_declared[1L])
    cand2 <- sub("\\.hea$", ".dat", hea_path, ignore.case = TRUE)
    dat_path <- if (file.exists(cand1)) cand1 else cand2
  }

  # Initialize signal metrics as NA in case .dat is absent
  ecg_snr_db <- ecg_drift_sd <- ecg_hf_ratio <- ecg_kurtosis <- NA_real_
  ecg_flat_frac <- ecg_dom_freq_hz <- ecg_vt_power_ratio <- NA_real_
  ecg_autocorr_peak <- ecg_snr_min_db <- NA_real_
  pleth_pulsatility <- abp_pulsatility <- pulsatile_snr_db <- pulsatile_vt_ratio <- NA_real_
  missing_fraction <- NA_real_
  samples_read <- 0L

  if (!is.null(dat_path) && file.exists(dat_path)) {
    fsize <- file.info(dat_path)$size
    total_frames_disk <- as.integer(floor(fsize / (n_sig * 2L)))
    is_full_file <- !isTRUE(pre_sliced) && !is.na(n_samp_hdr) && (total_frames_disk >= n_samp_hdr)

    con <- file(dat_path, "rb")
    on.exit(close(con), add = TRUE)

    if (!is.null(window_sec) && is_full_file) {
      s_start <- max(0L, as.integer(round(window_sec[1L] * fs)))
      s_end <- min(total_frames_disk, as.integer(round(window_sec[2L] * fs)))
      n_read_frames <- max(0L, s_end - s_start)
      if (s_start > 0L) {
        seek(con, where = s_start * n_sig * 2L, origin = "start")
      }
    } else {
      n_read_frames <- total_frames_disk
    }

    if (n_read_frames > 0L) {
      raw_int <- readBin(con, what = "integer", n = n_read_frames * n_sig,
                         size = 2L, signed = TRUE, endian = "little")
      actual_frames <- as.integer(length(raw_int) %/% n_sig)
      if (actual_frames > 0L) {
        samples_read <- actual_frames
        mat <- matrix(raw_int[seq_len(actual_frames * n_sig)],
                      nrow = n_sig, ncol = actual_frames)
        # WFDB format 16 missing/invalid value sentinel is -32768
        is_miss <- (mat == -32768L)
        missing_fraction <- mean(is_miss)
        phys <- matrix(NA_real_, nrow = n_sig, ncol = actual_frames)
        for (j in seq_len(n_sig)) {
          vals <- as.numeric(mat[j, ])
          vals[is_miss[j, ]] <- NA_real_
          offset <- if (baselines[j] != 0) baselines[j] else adc_zeros[j]
          phys[j, ] <- (vals - offset) / gains[j]
        }

        ecg_idx <- which(is_ecg)
        if (length(ecg_idx) > 0L) {
          ecg_res <- lapply(ecg_idx, function(j) .ecg_channel_sqi(phys[j, ], fs))
          snrs <- vapply(ecg_res, function(z) z$snr_db, numeric(1L))
          ecg_snr_db <- mean(snrs, na.rm = TRUE)
          ecg_snr_min_db <- if (any(is.finite(snrs))) min(snrs, na.rm = TRUE) else NA_real_
          ecg_drift_sd <- mean(vapply(ecg_res, function(z) z$drift_sd, numeric(1L)), na.rm = TRUE)
          ecg_hf_ratio <- mean(vapply(ecg_res, function(z) z$hf_ratio, numeric(1L)), na.rm = TRUE)
          ecg_kurtosis <- mean(vapply(ecg_res, function(z) z$kurtosis, numeric(1L)), na.rm = TRUE)
          ecg_flat_frac <- mean(vapply(ecg_res, function(z) z$flat_frac, numeric(1L)), na.rm = TRUE)
          ecg_dom_freq_hz <- stats::median(vapply(ecg_res, function(z) z$dom_freq_hz, numeric(1L)), na.rm = TRUE)
          ecg_vt_power_ratio <- mean(vapply(ecg_res, function(z) z$vt_power_ratio, numeric(1L)), na.rm = TRUE)
          ecg_autocorr_peak <- mean(vapply(ecg_res, function(z) z$autocorr_peak, numeric(1L)), na.rm = TRUE)
        }

        p_snrs <- numeric(0)
        p_vts <- numeric(0)
        pleth_idx <- which(is_pleth)
        if (length(pleth_idx) > 0L) {
          pr <- .pulsatile_channel_sqi(phys[pleth_idx[1L], ], fs)
          pleth_pulsatility <- pr$pulsatility
          p_snrs <- c(p_snrs, pr$snr_db)
          p_vts <- c(p_vts, pr$vt_ratio)
        }
        abp_idx <- which(is_abp)
        if (length(abp_idx) > 0L) {
          ar <- .pulsatile_channel_sqi(phys[abp_idx[1L], ], fs)
          abp_pulsatility <- ar$pulsatility
          p_snrs <- c(p_snrs, ar$snr_db)
          p_vts <- c(p_vts, ar$vt_ratio)
        }
        if (length(p_snrs) > 0L && any(is.finite(p_snrs))) {
          pulsatile_snr_db <- mean(p_snrs, na.rm = TRUE)
          pulsatile_vt_ratio <- mean(p_vts, na.rm = TRUE)
        }
      }
    }
  }

  data.frame(
    event = ev_name,
    fs = fs,
    samples_read = samples_read,
    n_channels = n_sig,
    n_ecg_leads = sum(is_ecg),
    has_abp = as.integer(any(is_abp)),
    has_pleth = as.integer(any(is_pleth)),
    missing_abp = as.integer(!any(is_abp)),
    missing_pleth = as.integer(!any(is_pleth)),
    missing_fraction = missing_fraction,
    ecg_snr_db = ecg_snr_db,
    ecg_snr_min_db = ecg_snr_min_db,
    ecg_drift_sd = ecg_drift_sd,
    ecg_hf_ratio = ecg_hf_ratio,
    ecg_kurtosis = ecg_kurtosis,
    ecg_flat_frac = ecg_flat_frac,
    ecg_dom_freq_hz = ecg_dom_freq_hz,
    ecg_vt_power_ratio = ecg_vt_power_ratio,
    ecg_autocorr_peak = ecg_autocorr_peak,
    pleth_pulsatility = pleth_pulsatility,
    abp_pulsatility = abp_pulsatility,
    pulsatile_snr_db = pulsatile_snr_db,
    pulsatile_vt_ratio = pulsatile_vt_ratio,
    stringsAsFactors = FALSE
  )
}

#' @export
print.rsdt_sqi <- function(x, ...) {
  cat(sprintf("ratersdt waveform SQI summary (%d event%s)\n",
              nrow(x), if (nrow(x) == 1L) "" else "s"))
  cat(sprintf("  Channels: median %.1f (range %d-%d) | Missing ABP: %.1f%% | Missing PLETH: %.1f%%\n",
              stats::median(x$n_channels, na.rm = TRUE),
              min(x$n_channels, na.rm = TRUE), max(x$n_channels, na.rm = TRUE),
              100 * mean(x$missing_abp, na.rm = TRUE),
              100 * mean(x$missing_pleth, na.rm = TRUE)))
  if (any(is.finite(x$ecg_snr_db))) {
    cat(sprintf("  ECG SNR (dB): mean %.2f (SD %.2f) | Baseline drift SD: mean %.3f mV\n",
                mean(x$ecg_snr_db, na.rm = TRUE), stats::sd(x$ecg_snr_db, na.rm = TRUE),
                mean(x$ecg_drift_sd, na.rm = TRUE)))
  }
  invisible(x)
}
