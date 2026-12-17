\name{rsdt_wf_sqi}
\alias{rsdt_wf_sqi}
\alias{print.rsdt_sqi}
\title{Extract Physical Waveform Stimulus Signal-Quality Covariates and Channel Integrity}
\description{
Pure base-R stimulus-covariate extractor for 16-bit WFDB binary waveform files
(\code{.hea} and \code{.dat}) requiring no compiled code or external WFDB
libraries. Computes continuous perceptual signal-to-noise ratio (SNR), baseline
wander, high-frequency noise ratio, kurtosis, band-specific spectral power,
autocorrelation periodicity, pulsatility, and multi-channel telemetry
availability indicators for Stage 1 and Stage 2 IRTree-SDT rater models.
}
\usage{
rsdt_wf_sqi(hea_file, dat_file = NULL, window_sec = c(294, 302),
  pre_sliced = FALSE)

\method{print}{rsdt_sqi}(x, ...)
}
\arguments{
  \item{hea_file}{Character vector of path(s) to WFDB \code{.hea} header files.}
  \item{dat_file}{Optional character vector of path(s) to matching \code{.dat}
    binary signal files.}
  \item{window_sec}{Numeric vector \code{c(start_sec, end_sec)} defining the
    analysis window in seconds, or \code{NULL} to analyze the entire file.}
  \item{pre_sliced}{Logical indicating whether the on-disk \code{.dat} file
    already contains only the requested time segment.}
  \item{x}{An object of class \code{"rsdt_sqi"}.}
  \item{...}{Additional arguments (unused).}
}
\value{
A \code{data.frame} of class \code{c("rsdt_sqi", "data.frame")} with one row
per event containing physical waveform quality metrics and telemetry
channel-integrity indicators.
}
\examples{
td <- tempdir()
fs <- 250
n_s <- 1000
t_sec <- seq(0, by = 1 / fs, length.out = n_s)
ecg_mv <- 0.8 * sin(2 * pi * 8 * t_sec) * (sin(2 * pi * 1.2 * t_sec)^4)
ppg_nu <- 0.5 + 0.3 * sin(2 * pi * 1.2 * t_sec)
raw_mat <- rbind(as.integer(round(ecg_mv * 200)), as.integer(round(ppg_nu * 1000)))
dat_p <- file.path(td, "demo_ev.dat")
hea_p <- file.path(td, "demo_ev.hea")
con <- file(dat_p, "wb")
writeBin(as.integer(raw_mat), con, size = 2L, endian = "little")
close(con)
writeLines(c(
  sprintf("demo_ev 2 \%d \%d", fs, n_s),
  "demo_ev.dat 16 200.0(0)/mV 16 0 0 0 0 II",
  "demo_ev.dat 16 1000.0(0)/NU 16 0 0 0 0 PLETH"
), hea_p)
sqi <- rsdt_wf_sqi(hea_p, window_sec = NULL)
print(sqi)
unlink(c(dat_p, hea_p))
}
