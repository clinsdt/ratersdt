# ==============================================================================
# Replication Script 2: Empirical Analysis on PhysioNet VTaC 1.1
# ==============================================================================
# Data source: Lehman et al. (2023, 2026), PhysioNet VTaC v1.1
#   https://doi.org/10.13026/jg2e-tf67 (CC BY-SA 4.0)
# Place event_labels.csv, event_label_per_annotator.csv,
# benchmark_data_split.csv, and optional WFDB waveforms/ directory under
# VTAC_DATA_DIR (default: "vtac_data").
# ==============================================================================

library(ratersdt)
set.seed(20261216L)

vtac_dir <- Sys.getenv("VTAC_DATA_DIR", unset = "vtac_data")
el <- read.csv(file.path(vtac_dir, "event_labels.csv"), stringsAsFactors = FALSE)
ea <- read.csv(file.path(vtac_dir, "event_label_per_annotator.csv"), stringsAsFactors = FALSE)

# Repair blank record fields in event_label_per_annotator.csv from event_labels.csv
rec_map <- setNames(el$record, el$event)
ea$record_repaired <- ifelse(trimws(ea$record) == "" | is.na(ea$record),
                             rec_map[ea$event], trimws(ea$record))

# 1. Prepare and validate full corpus (5,032 clean paired events, 2,259 patients)
dat_full <- rsdt_prepare(
  ea, event = "event", rater = "annotator", decision = "decision",
  cluster = "record_repaired", is_adjudication = "is_adjudication",
  reference = el[, c("event", "decision")], expected_raters = 2L,
  drop_anomalies = TRUE
)
summary(dat_full)

# 2. Pure latent and supervised IRTree-SDT estimation with patient-clustered SE
fit_lat <- abstain_fit(dat_full, mode = "latent", link = "probit",
                       mnar = TRUE, vcov = "cluster", n_starts = 5L,
                       ridge = 0.05, seed = 20261216L)
summary(fit_lat)

fit_sup <- abstain_fit(dat_full, mode = "supervised", link = "probit",
                       mnar = TRUE, vcov = "cluster", ridge = 0.05)
summary(fit_sup)

# 3. Complete-case vs 3-class nominal vs ignorable Dawid-Skene vs IRTree-SDT
cmp <- abstain_compare(dat_full, fit = fit_lat, mode = "latent",
                       link = "probit", vcov = "cluster", n_starts = 3L,
                       ridge = 0.05, seed = 20261216L)
summary(cmp)

# 4. Diagnostics: marginal calibration, LORO sensitivity, exact GLM/kappa parity
dg <- rsdt_diagnostics(fit_lat, dat_full, run_loro = TRUE,
                       check_parity = TRUE, n_starts = 2L)
print(dg)

# 5. Clinical alarm triage frontier across all 5,032 ICU events
tf_full <- triage_frontier(dat_full, reference = dat_full$events$reference)
print(tf_full)

# 6. Optional waveform SQI extraction + human-vs-classifier evaluation if waveforms/ exists
wf_dir <- file.path(vtac_dir, "waveforms")
if (dir.exists(wf_dir)) {
  hea_files <- sort(list.files(wf_dir, pattern = "\\.hea$", full.names = TRUE))
  if (length(hea_files) > 0L) {
    sqi <- rsdt_wf_sqi(hea_files, window_sec = c(295, 301))
    print(sqi)
  }
}
