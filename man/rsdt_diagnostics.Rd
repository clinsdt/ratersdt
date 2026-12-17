\name{rsdt_diagnostics}
\alias{rsdt_diagnostics}
\alias{print.rsdt_diagnostics}
\title{Diagnostics, Leave-One-Rater-Out Sensitivity, and Exact Parity Checks}
\description{
Assesses marginal calibration (observed versus model-expected abstention and
positive-call rates), posterior classification certainty, leave-one-rater-out
(LORO) sensitivity, and exact numerical parity against \code{\link[stats]{glm}}
(logit and probit) and zero-abstention Cohen's kappa.
}
\usage{
rsdt_diagnostics(fit, data, run_loro = TRUE, check_parity = TRUE,
  n_starts = 2L)

\method{print}{rsdt_diagnostics}(x, ...)
}
\arguments{
  \item{fit}{An \code{"rsdt_fit"} object returned by \code{\link{abstain_fit}}.}
  \item{data}{The \code{"rsdt_data"} object used to estimate \code{fit}.}
  \item{run_loro}{Logical; whether to run leave-one-rater-out refits.}
  \item{check_parity}{Logical; whether to verify exact numerical parity with
    \code{stats::glm()} and Cohen's kappa.}
  \item{n_starts}{Number of optimization starts for LORO refits.}
  \item{x}{An object of class \code{"rsdt_diagnostics"}.}
  \item{...}{Additional arguments (unused).}
}
\value{
An S3 object of class \code{"rsdt_diagnostics"} containing \code{calibration},
\code{posterior_summary}, \code{loro}, and \code{parity}.
}
\examples{
sim <- simulate_abstain(n_events = 200, n_raters = 4, seed = 33)
dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
                    decision = "decision", cluster = "cluster")
fit <- abstain_fit(dat, n_starts = 2L)
dg <- rsdt_diagnostics(fit, dat, run_loro = TRUE, check_parity = TRUE,
                       n_starts = 1L)
print(dg)
}
