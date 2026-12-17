\name{ratersdt-package}
\alias{ratersdt-package}
\alias{ratersdt}
\docType{package}
\title{Two-Stage IRTree and Signal Detection Modeling With Non-Ignorable Abstention}
\description{
Pure base-R psychometric toolkit for analyzing clustered binary perceptual,
educational, and diagnostic multi-rater tasks in which raters may abstain
(e.g., \code{Uncertain}, \code{Ungradable}, \code{Reject}, or
\code{Save for Later}), observations are nested within examinees, stimuli, or
patient recordings, and stimulus signal-quality or channel-completeness
covariates drive rater uncertainty.
}
\details{
The package implements a two-stage item-response tree and signal detection
theory (IRTree-SDT) framework:
\enumerate{
  \item \strong{Stage 1 (Non-ignorable abstention node):}
    \deqn{P(A_{ir} = 1 \mid Z_i = z, x_i) = \mathrm{logit}^{-1}(\alpha_{r0} + \alpha_{r1} z + \gamma^\top x_i)}{P(A_ir = 1 | Z_i = z, x_i) = logit^-1(alpha_r0 + alpha_r1 z + gamma' x_i)}
    where \eqn{\alpha_{r1} \ne 0}{alpha_r1 != 0} captures class-dependent (MNAR) abstention
    and \eqn{\gamma}{gamma} captures physical signal-quality and telemetry covariates.
  \item \strong{Stage 2 (Conditional SDT decision node):}
    Given \eqn{A_{ir} = 0}{A_ir = 0},
    \deqn{P(Y_{ir} = 1 \mid A_{ir} = 0, Z_i = z, x_i) = \Phi(d'_r z - \tau_r + \beta^\top x_i)}{P(Y_ir = 1 | A_ir = 0, Z_i = z, x_i) = Phi(d'_r z - tau_r + beta' x_i)}
    separating rater discriminability \eqn{d'_r} from decision threshold
    \eqn{\tau_r} and symmetric criterion \eqn{c_r = \tau_r - d'_r / 2}.
}
Core exported functions are \code{\link{rsdt_prepare}},
\code{\link{rsdt_wf_sqi}}, \code{\link{abstain_fit}},
\code{\link{abstain_compare}}, \code{\link{rsdt_ai_human}},
\code{\link{triage_frontier}}, \code{\link{rsdt_diagnostics}}, and
\code{\link{simulate_abstain}}.
}
\keyword{package}
