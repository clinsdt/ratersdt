\name{abstain_compare}
\alias{abstain_compare}
\alias{print.rsdt_compare}
\alias{summary.rsdt_compare}
\title{Compare Complete-Case, Nominal-3-Class, Standard Dawid-Skene, and IRTree-SDT Models}
\description{
Compares four analytical strategies for ratings with abstention on the same
dataset: complete-case binary agreement/SDT, three-class nominal agreement,
ignorable-abstention Dawid-Skene, and the full non-ignorable two-stage
IRTree-SDT model.
}
\usage{
abstain_compare(data, fit = NULL, covariates = NULL,
  mode = c("latent", "semisupervised", "supervised"),
  link = c("probit", "logit"), vcov = c("cluster", "model"),
  n_starts = 3L, ridge = 0.05, seed = NULL)

\method{print}{rsdt_compare}(x, ...)

\method{summary}{rsdt_compare}(object, ...)
}
\arguments{
  \item{data}{An \code{"rsdt_data"} object from \code{\link{rsdt_prepare}}.}
  \item{fit}{Optional pre-fitted \code{"rsdt_fit"} object.}
  \item{covariates}{Optional character vector of event covariates.}
  \item{mode}{Estimation mode passed to \code{\link{abstain_fit}}.}
  \item{link}{Stage 2 link function.}
  \item{vcov}{Covariance estimator.}
  \item{n_starts}{Number of optimization starts.}
  \item{ridge}{L2 ridge penalty.}
  \item{seed}{Optional integer random seed.}
  \item{x, object}{An object of class \code{"rsdt_compare"}.}
  \item{...}{Additional arguments (unused).}
}
\value{
An S3 object of class \code{"rsdt_compare"} with components
\code{agreement_table}, \code{kappa_inflation}, \code{discarded_true_pos},
\code{model_table}, \code{rater_comparison}, and \code{lrt_vs_ignorable}.
}
\examples{
sim <- simulate_abstain(n_events = 250, n_raters = 4, seed = 7)
dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
                    decision = "decision", cluster = "cluster",
                    reference = "reference")
cmp <- abstain_compare(dat, n_starts = 2L)
print(cmp)
}
