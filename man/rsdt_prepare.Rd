\name{rsdt_prepare}
\alias{rsdt_prepare}
\alias{print.rsdt_data}
\alias{summary.rsdt_data}
\title{Prepare and Validate Clustered Multi-Rater Data With Abstention}
\description{
Validates long-format rating records, separates initial independent ratings
from adjudication rows, flags duplicate-rater or unexpected-row anomalies,
encodes binary outcomes alongside operational abstention categories, and tracks
patient- or record-level clustering.
}
\usage{
rsdt_prepare(data, event = "event", rater = "rater", decision = "decision",
  cluster = NULL, is_adjudication = NULL, reference = NULL,
  covariates = NULL, expected_raters = NULL,
  true_values = c("TRUE", "True", "true", "1", "Yes", "yes"),
  false_values = c("FALSE", "False", "false", "0", "No", "no"),
  abstain_values = c("Uncertain", "Reject", "Save for Later", "Defer",
                     "Abstain", "Indeterminate"),
  drop_anomalies = TRUE)

\method{print}{rsdt_data}(x, ...)

\method{summary}{rsdt_data}(object, ...)
}
\arguments{
  \item{data}{A \code{data.frame} containing long-format rating rows.}
  \item{event}{Character name of the event identifier column.}
  \item{rater}{Character name of the rater identifier column.}
  \item{decision}{Character name of the rater decision column.}
  \item{cluster}{Optional character name of the patient/record cluster column.}
  \item{is_adjudication}{Optional logical or binary column flagging adjudication rows.}
  \item{reference}{Optional column name in \code{data} or two-column
    \code{data.frame} supplying binary reference labels.}
  \item{covariates}{Optional character vector of event-level covariate columns.}
  \item{expected_raters}{Optional integer specifying expected distinct initial raters per event.}
  \item{true_values}{Character labels mapped to positive (\code{1}).}
  \item{false_values}{Character labels mapped to negative (\code{0}).}
  \item{abstain_values}{Character labels mapped to abstention.}
  \item{drop_anomalies}{Logical; if \code{TRUE}, removes anomalous events from
    modeling tables and records them in \code{$anomalies}.}
  \item{x, object}{An object of class \code{"rsdt_data"}.}
  \item{...}{Additional arguments (unused).}
}
\value{
An S3 object of class \code{"rsdt_data"} containing \code{ratings},
\code{events}, \code{raters}, \code{clusters}, \code{covariates},
\code{adjudication}, \code{anomalies}, \code{rater_summary},
\code{cluster_summary}, and \code{abstain_breakdown}.
}
\examples{
sim <- simulate_abstain(n_events = 150, n_raters = 4, seed = 42)
dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
                    decision = "decision", cluster = "cluster",
                    reference = "reference",
                    covariates = c("snr_z", "missing_abp"))
summary(dat)
}
