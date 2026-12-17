\name{triage_frontier}
\alias{triage_frontier}
\alias{print.rsdt_triage}
\alias{plot.rsdt_triage}
\title{Decision Triage Frontier Under Indeterminate Rating Escalation Protocols}
\description{
Evaluates the psychometric and operational trade-off between second-stage
adjudication workload (reviews per 100 rated events) and missed true positives
(per 100 events and share of true cases) across discrete indeterminate-rating
escalation protocols (e.g., constructed-response re-scoring or critical-care
alarm review) and continuous human-automated selective-deferral frontiers.
}
\usage{
triage_frontier(data, fit = NULL, ai_prob = NULL, reference = NULL,
  snr_col = NULL, snr_cutoff = NULL, missing_channel_col = NULL,
  review_accuracy = 1.0, ai_threshold = 0.5,
  disagreement_rule = c("any_positive", "strict"),
  band_widths = seq(0, 0.45, by = 0.05))

\method{print}{rsdt_triage}(x, ...)

\method{plot}{rsdt_triage}(x, ...)
}
\arguments{
  \item{data}{An \code{"rsdt_data"} object from \code{\link{rsdt_prepare}}.}
  \item{fit}{Optional \code{"rsdt_fit"} object providing posterior
    probabilities when \code{reference} is \code{NULL}.}
  \item{ai_prob}{Optional numeric vector of automated classifier probabilities.}
  \item{reference}{Optional binary reference vector (0/1).}
  \item{snr_col}{Optional physical SNR covariate column name in \code{data$events}.}
  \item{snr_cutoff}{Threshold below which low SNR triggers escalation.}
  \item{missing_channel_col}{Optional binary missing-channel column name.}
  \item{review_accuracy}{Assumed accuracy of adjudicated clinical review.}
  \item{ai_threshold}{Binary cutoff for automated decisions outside the deferral zone.}
  \item{disagreement_rule}{Baseline rule for non-escalated rater disagreements:
    \code{"any_positive"} (default clinical safety-first) or \code{"strict"}
    (unanimous positive).}
  \item{band_widths}{Numeric vector of deferral half-widths around \code{ai_threshold}.}
  \item{x}{An object of class \code{"rsdt_triage"}.}
  \item{...}{Additional graphical arguments.}
}
\value{
An S3 object of class \code{"rsdt_triage"} containing \code{protocols},
\code{frontier}, \code{evaluation_source}, \code{n_events},
\code{n_clusters}, and \code{prevalence}.
}
\examples{
sim <- simulate_abstain(n_events = 250, n_raters = 4, ai_d_prime = 2.0, seed = 21)
dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
                    decision = "decision", cluster = "cluster",
                    reference = "reference",
                    covariates = c("snr_z", "missing_abp"))
tf <- triage_frontier(dat, ai_prob = sim$events$ai_prob,
                      snr_col = "snr_z", missing_channel_col = "missing_abp")
print(tf)
}
