\name{abstain_fit}
\alias{abstain_fit}
\alias{print.rsdt_fit}
\alias{summary.rsdt_fit}
\alias{coef.rsdt_fit}
\alias{logLik.rsdt_fit}
\alias{vcov.rsdt_fit}
\alias{plot.rsdt_fit}
\title{Fit Two-Stage IRTree-SDT Model With Non-Ignorable Rater Abstention}
\description{
Estimates a two-stage item-response tree and signal detection theory
(IRTree-SDT) model via marginal maximum likelihood (EM warm-start with exact
analytic-gradient BFGS optimization). Supports latent-class, semi-supervised,
and supervised estimation modes, event-level covariates in abstention and
decision stages, and model-based, patient-clustered sandwich, or cluster
block-bootstrap covariance estimation.
}
\usage{
abstain_fit(data, covariates = NULL, stage2_covariates = TRUE,
  mode = c("latent", "semisupervised", "supervised"),
  link = c("probit", "logit"), mnar = TRUE,
  vcov = c("cluster", "model", "bootstrap", "none"),
  n_boot = 200L, n_starts = 5L, max_iter = 150L, tol = 1e-7,
  ridge = 0.05, seed = NULL)

\method{print}{rsdt_fit}(x, ...)

\method{summary}{rsdt_fit}(object, ...)

\method{coef}{rsdt_fit}(object, ...)

\method{logLik}{rsdt_fit}(object, ...)

\method{vcov}{rsdt_fit}(object, type = c("active", "cluster", "model"), ...)

\method{plot}{rsdt_fit}(x, type = c("sdt", "abstention"), covariate = NULL, ...)
}
\arguments{
  \item{data}{An \code{"rsdt_data"} object produced by \code{\link{rsdt_prepare}}.}
  \item{covariates}{Optional character vector of event-level covariate names.}
  \item{stage2_covariates}{Logical; include \code{covariates} in Stage 2 decision node.}
  \item{mode}{One of \code{"latent"}, \code{"semisupervised"}, or \code{"supervised"}.}
  \item{link}{Stage 2 link function: \code{"probit"} or \code{"logit"}.}
  \item{mnar}{Logical; if \code{TRUE}, estimates rater-specific class-dependent
    abstention slopes \eqn{\alpha_{r1}}.}
  \item{vcov}{Covariance estimator: \code{"cluster"}, \code{"model"}, or \code{"bootstrap"}.}
  \item{n_boot}{Cluster bootstrap replicates when \code{vcov = "bootstrap"}.}
  \item{n_starts}{Number of multi-start initializations in latent mode.}
  \item{max_iter}{Maximum EM stabilization iterations.}
  \item{tol}{Log-likelihood convergence tolerance.}
  \item{ridge}{Small L2 penalty on slope/intercept parameters (\code{0} for unpenalized MLE).}
  \item{seed}{Optional integer random seed.}
  \item{x, object}{An object of class \code{"rsdt_fit"}.}
  \item{type}{For \code{vcov}: covariance matrix type; for \code{plot}: \code{"sdt"} or \code{"abstention"}.}
  \item{covariate}{Optional covariate name for plotting abstention probability curves.}
  \item{...}{Additional graphical or generic arguments.}
}
\value{
An S3 object of class \code{"rsdt_fit"} containing \code{coefficients},
\code{vcov}, \code{vcov_model}, \code{vcov_cluster}, \code{prevalence},
\code{rater_table}, \code{covariate_table}, \code{posterior}, \code{loglik},
\code{aic}, \code{bic}, and \code{mnar_test}.
}
\examples{
sim <- simulate_abstain(n_events = 300, n_raters = 4, seed = 101)
dat <- rsdt_prepare(sim$ratings, event = "event", rater = "rater",
                    decision = "decision", cluster = "cluster",
                    covariates = c("snr_z", "missing_abp"))
fit <- abstain_fit(dat, covariates = c("snr_z", "missing_abp"),
                   mode = "latent", vcov = "cluster", n_starts = 2L)
summary(fit)
}
