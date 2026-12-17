\name{simulate_abstain}
\alias{simulate_abstain}
\title{Simulate Clustered Multi-Rater Binary Data With Non-Ignorable Abstention}
\description{
Generates Monte Carlo multi-rater binary datasets under the two-stage
IRTree-SDT non-ignorable abstention model with optional cluster dependence
(across examinees, stimuli, or patient recordings), continuous stimulus SNR
covariates, missing-channel indicators, and calibrated automated scorer
probabilities.
}
\usage{
simulate_abstain(n_events = 1000L, n_raters = 5L, raters_per_event = 2L,
  prevalence = 0.28, d_prime = NULL, threshold = NULL, alpha0 = NULL,
  alpha1 = NULL, gamma_phys = -0.55, gamma_it = 0.45, beta_phys = 0.15,
  beta_it = -0.15, p_missing_abp = 0.55, cluster_mean_size = 1,
  icc_latent = 0, link = c("probit", "logit"), ai_d_prime = NULL,
  seed = NULL)
}
\arguments{
  \item{n_events}{Integer number of events to generate.}
  \item{n_raters}{Integer size of the rater pool.}
  \item{raters_per_event}{Integer raters assigned per event.}
  \item{prevalence}{True marginal positive event prevalence.}
  \item{d_prime}{Optional numeric vector of true rater \eqn{d'_r}.}
  \item{threshold}{Optional numeric vector of Stage 2 thresholds \eqn{\tau_r}.}
  \item{alpha0}{Optional numeric vector of Stage 1 abstention intercepts.}
  \item{alpha1}{Optional numeric vector of Stage 1 MNAR true-class slopes.}
  \item{gamma_phys}{Stage 1 slope of standardized physical SNR (\code{snr_z}).}
  \item{gamma_it}{Stage 1 slope of missing telemetry channel (\code{missing_abp}).}
  \item{beta_phys}{Stage 2 slope of \code{snr_z}.}
  \item{beta_it}{Stage 2 slope of \code{missing_abp}.}
  \item{p_missing_abp}{Marginal probability of missing \code{ABP} channel.}
  \item{cluster_mean_size}{Mean number of events per patient cluster.}
  \item{icc_latent}{Latent intraclass correlation across events within a cluster.}
  \item{link}{Stage 2 link function (\code{"probit"} or \code{"logit"}).}
  \item{ai_d_prime}{Optional \eqn{d'} for simulated automated classifier probabilities.}
  \item{seed}{Optional integer random seed.}
}
\value{
A list with components \code{ratings}, \code{events}, and \code{truth}.
}
\examples{
sim <- simulate_abstain(n_events = 200, n_raters = 4, cluster_mean_size = 3,
                        icc_latent = 0.30, ai_d_prime = 2.0, seed = 123)
head(sim$ratings)
}
