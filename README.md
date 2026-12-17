# ratersdt

Two-stage item-response tree and signal detection theory (IRTree-SDT)
modeling for clustered binary ratings with non-ignorable rater abstention.

In perceptual, educational, and diagnostic binary rating protocols, raters
are often permitted to abstain via operational categories such as
`Uncertain`, `Ungradable`, or `Reject`. Discarding abstentions biases latent
prevalence and inflates agreement when uncertainty depends on the true state
or physical stimulus quality, whereas collapsing abstention into a third
nominal class conflates hesitation with classification error. `ratersdt`
separates Stage 1 covariate-driven abstention from Stage 2 conditional
signal detection (`d'` and criterion `c`) under clustered observations.

| Function | Purpose |
|---|---|
| `rsdt_prepare()` | Validate multi-rater tables, separate adjudication rows, flag anomalies, and track abstention categories |
| `abstain_fit()` | Fit latent, semi-supervised, or supervised two-stage IRTree-SDT models with cluster-robust sandwich SEs and MNAR tests |
| `abstain_compare()` | Contrast complete-case SDT/kappa, three-class kappa, ignorable Dawid-Skene, and `abstain_fit()` |
| `rsdt_ai_human()` | Benchmark automated scorers (forced or selective deferral) against human raters across stimulus-quality strata |
| `triage_frontier()` | Map second-stage adjudication workload per 100 events against missed true positives |
| `rsdt_wf_sqi()` | Extract physical stimulus SNR, baseline drift, and missing-channel indicators from 16-bit WFDB `.hea`/`.dat` waveforms |
| `rsdt_diagnostics()` | Run leave-one-rater-out sensitivity checks and `stats::glm()` / Cohen's kappa parity verification |
| `simulate_abstain()` | Generate clustered binary ratings with configurable MNAR abstention, stimulus covariates, and automated scores |

## Installation

```r
# install.packages("remotes")
remotes::install_github("clinsdt/ratersdt")
```

The package depends exclusively on base R (`stats`, `graphics`, `utils`)
with no compiled C/C++ code and runs on Windows, macOS, and Linux under
R 4.1.0 or later.

## Example

```r
library(ratersdt)

# Simulate 1,000 clustered events across 4 raters with opposite-sign MNAR
sim <- simulate_abstain(
  n_events = 1000L, n_raters = 4L, raters_per_event = 2L,
  prevalence = 0.30,
  d_prime = c(3.2, 2.9, 2.4, 2.1),
  threshold = c(1.6, 1.5, 1.2, 1.1),
  alpha0 = c(-2.8, -2.4, -1.8, -1.5),
  alpha1 = c(0.8, 0.7, -0.9, -1.0),
  gamma_phys = -0.6, gamma_it = 0.5,
  cluster_mean_size = 3, icc_latent = 0.40,
  seed = 2026L
)

dat <- rsdt_prepare(
  sim$ratings, event = "event", rater = "rater", decision = "decision",
  cluster = "cluster", reference = "reference",
  covariates = c("snr_z", "missing_abp")
)

fit <- abstain_fit(
  dat, covariates = c("snr_z", "missing_abp"),
  mode = "latent", link = "probit", mnar = TRUE,
  vcov = "cluster", n_starts = 3L, seed = 2026L
)
summary(fit)

cmp <- abstain_compare(dat, fit = fit)
summary(cmp)
```

## Documentation, sample data, and replication material

* `docs/ratersdt_manual.pdf` provides the full 13-page reference manual.
* `tests/test_ratersdt.R` contains the 29 base-R unit tests.
* `inst/extdata/` contains the sample input (`ratersdt_sample_input.csv`)
  and reference console/parameter outputs (`ratersdt_sample_output.txt`,
  `ratersdt_sample_output_params.csv`).
* `inst/replication/` contains `01_simulation.R` (24-condition Monte Carlo
  study) and `02_vtac.R` (PhysioNet VTaC 1.1 empirical workflow; raw VTaC
  1.1 recordings are hosted by PhysioNet under CC BY-SA 4.0).

## License

BSD 3-Clause (`BSD_3_clause + file LICENSE`).
