\name{rsdt_ai_human}
\alias{rsdt_ai_human}
\alias{print.rsdt_ai_human}
\alias{summary.rsdt_ai_human}
\title{Compare Human Raters and Automated Classifiers on a Common SDT Metric}
\description{
Places human raters and an automated classifier on the same signal detection
scale (\eqn{d'}, symmetric criterion \eqn{c}, sensitivity, specificity, AUC,
Brier score, and logistic calibration), supports algorithmic selective deferral
via an abstention probability band, stratifies performance across physical
signal quality or telemetry availability strata, and computes patient-clustered
bootstrap confidence intervals for human-versus-classifier contrasts.
}
\usage{
rsdt_ai_human(data, ai_prob, threshold = 0.5, abstention_band = NULL,
  strata = NULL, reference = NULL, fit = NULL,
  ai_label = "Automated_Classifier", n_boot = 200L, seed = NULL)

\method{print}{rsdt_ai_human}(x, ...)

\method{summary}{rsdt_ai_human}(object, ...)
}
\arguments{
  \item{data}{An \code{"rsdt_data"} object from \code{\link{rsdt_prepare}}.}
  \item{ai_prob}{Numeric vector of predicted positive probabilities aligned
    with \code{data$events$event}.}
  \item{threshold}{Classification cutoff for forced binary decisions.}
  \item{abstention_band}{Optional numeric vector \code{c(p_low, p_high)}
    defining a selective algorithmic deferral band.}
  \item{strata}{Optional stratification column name in \code{data$events} or
    character vector of length \code{nrow(data$events)}.}
  \item{reference}{Optional binary reference vector (0/1).}
  \item{fit}{Optional \code{"rsdt_fit"} object for latent posterior fallback.}
  \item{ai_label}{Character label identifying the automated classifier.}
  \item{n_boot}{Number of cluster bootstrap replicates for SDT contrasts.}
  \item{seed}{Optional integer random seed.}
  \item{x, object}{An object of class \code{"rsdt_ai_human"}.}
  \item{...}{Additional arguments (unused).}
}
\value{
An S3 object of class \code{"rsdt_ai_human"} containing \code{overall},
\code{agreement}, \code{calibration}, \code{contrasts}, \code{by_stratum},
and \code{agreement_by_stratum}.
}
\examples{
sim <- simulate_abstain(n_events = 250, n_raters = 4, ai_d_prime = 2.0, seed = 11)
dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
                    decision = "decision", cluster = "cluster",
                    reference = "reference",
                    covariates = c("snr_z", "missing_abp"))
cmp_ai <- rsdt_ai_human(dat, ai_prob = sim$events$ai_prob,
                        abstention_band = c(0.35, 0.65), n_boot = 40L, seed = 11)
print(cmp_ai)
}
