# Comprehensive base-R unit test suite for ratersdt (zero external test dependencies)
library(ratersdt)

check_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("FAILED: ", msg, call. = FALSE)
  cat("[PASS] ", msg, "\n", sep = "")
}

# 1. rsdt_prepare(): anomaly detection, adjudication separation, cluster metrics
raw_df <- data.frame(
  event = c("e1", "e1", "e2", "e2", "e2", "e3", "e3", "e4", "e4", "e1"),
  cluster = c("p1", "p1", "p1", "p1", "p1", "p2", "p2", "p3", "p3", "p1"),
  rater = c("1", "2", "1", "2", "3", "1", "1", "2", "3", "1"),
  decision = c("TRUE", "Uncertain", "FALSE", "FALSE", "TRUE", "TRUE", "FALSE", "FALSE", "Reject", "TRUE"),
  is_adjudication = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
  stringsAsFactors = FALSE
)
prep <- rsdt_prepare(raw_df, event = "event", rater = "rater", decision = "decision",
                     cluster = "cluster", is_adjudication = "is_adjudication",
                     expected_raters = 2L, drop_anomalies = TRUE)
check_true(nrow(prep$events) == 2L, "rsdt_prepare removes both extra-row (e2) and duplicate-rater (e3) anomalies")
check_true(nrow(prep$adjudication) == 1L, "rsdt_prepare separates adjudication rows cleanly")
check_true(prep$cluster_summary$n_anomalous_events == 2L, "rsdt_prepare counts anomalous events accurately")
check_true(sum(prep$ratings$abstain) == 2L, "rsdt_prepare encodes Uncertain and Reject as abstentions")
check_true(all(c("Reject", "Uncertain") %in% names(prep$abstain_breakdown)),
           "rsdt_prepare preserves distinct operational abstention categories")

# 2. rsdt_wf_sqi(): pure-R binary 16-bit WFDB decoding & SNR/telemetry extraction
td <- tempdir()
fs <- 250
n_s <- 2000
t_sec <- seq(0, by = 1 / fs, length.out = n_s)
clean_ecg <- 1.0 * sin(2 * pi * 10 * t_sec) * (sin(2 * pi * 1.2 * t_sec)^4)
noisy_ecg <- clean_ecg + 0.6 * sin(2 * pi * 0.2 * t_sec) + 0.5 * sin(2 * pi * 60 * t_sec)
ppg <- 0.5 + 0.4 * sin(2 * pi * 1.2 * t_sec)

write_demo_wf <- function(stem, ecg_vec, include_abp = FALSE) {
  ch_list <- list(ecg_vec * 200, ppg * 1000)
  lines <- c(
    sprintf("%s %d %d %d", stem, if (include_abp) 3L else 2L, fs, n_s),
    sprintf("%s.dat 16 200.0(0)/mV 16 0 0 0 0 II", stem),
    sprintf("%s.dat 16 1000.0(0)/NU 16 0 0 0 0 PLETH", stem)
  )
  if (include_abp) {
    ch_list[[3L]] <- (80 + 25 * sin(2 * pi * 1.2 * t_sec)) * 10
    lines <- c(lines, sprintf("%s.dat 16 10.0(0)/mmHg 16 0 0 0 0 ABP", stem))
  }
  raw_mat <- do.call(rbind, lapply(ch_list, function(v) as.integer(round(v))))
  dat_p <- file.path(td, paste0(stem, ".dat"))
  hea_p <- file.path(td, paste0(stem, ".hea"))
  con <- file(dat_p, "wb")
  writeBin(as.integer(raw_mat), con, size = 2L, endian = "little")
  close(con)
  writeLines(lines, hea_p)
  hea_p
}
h_clean <- write_demo_wf("wf_clean", clean_ecg, include_abp = TRUE)
h_noisy <- write_demo_wf("wf_noisy", noisy_ecg, include_abp = FALSE)
sqi_df <- rsdt_wf_sqi(c(h_clean, h_noisy), window_sec = NULL)
check_true(nrow(sqi_df) == 2L, "rsdt_wf_sqi processes vectorized .hea inputs")
check_true(sqi_df$ecg_snr_db[1L] > sqi_df$ecg_snr_db[2L] + 5,
           "rsdt_wf_sqi assigns substantially higher ECG SNR to clean signal than noisy signal")
check_true(sqi_df$ecg_drift_sd[2L] > sqi_df$ecg_drift_sd[1L] * 3,
           "rsdt_wf_sqi detects 0.2 Hz baseline wander accurately")
check_true(sqi_df$missing_abp[1L] == 0L && sqi_df$missing_abp[2L] == 1L,
           "rsdt_wf_sqi identifies present vs missing ABP channel accurately")
unlink(file.path(td, c("wf_clean.hea", "wf_clean.dat", "wf_noisy.hea", "wf_noisy.dat")))

# 3. Exact numerical parity against stats::glm (logit + probit) & zero-abstention kappa
sim_par <- simulate_abstain(n_events = 400L, n_raters = 2L, raters_per_event = 2L,
                            prevalence = 0.35, d_prime = c(2.1, 1.7),
                            threshold = c(1.1, 0.8), alpha0 = c(-2.1, -1.7),
                            alpha1 = c(0.8, -0.7), gamma_phys = -0.5, gamma_it = 0.6,
                            beta_phys = 0.2, beta_it = -0.15, seed = 2026L)
dat_par <- rsdt_prepare(sim_par$ratings, event = "event", rater = "rater",
                        decision = "decision", cluster = "cluster",
                        reference = "reference",
                        covariates = c("snr_z", "missing_abp"))
fit_sup <- abstain_fit(dat_par, covariates = c("snr_z", "missing_abp"),
                       stage2_covariates = TRUE, mode = "supervised",
                       link = "probit", mnar = TRUE, vcov = "model", ridge = 0)
dg_par <- rsdt_diagnostics(fit_sup, dat_par, run_loro = FALSE, check_parity = TRUE)
check_true(dg_par$parity$all_passed,
           "Exact parity with stats::glm (Stage 1 logit, Stage 2 probit) and Cohen's kappa")
check_true(dg_par$parity$stage1_glm_max_abs_diff < 1e-6,
           "Stage 1 logit parity < 1e-6")
check_true(dg_par$parity$stage2_probit_glm_max_abs_diff < 1e-6,
           "Stage 2 probit parity < 1e-6")

# 4. Latent-class recovery under opposite-sign MNAR + covariates + patient clustering
sim_lat <- simulate_abstain(n_events = 1500L, n_raters = 5L, raters_per_event = 2L,
                            prevalence = 0.28,
                            d_prime = c(3.4, 3.2, 2.9, 2.1, 2.6),
                            threshold = c(1.9, 1.8, 1.4, 1.2, 1.2),
                            alpha0 = c(-3.0, -2.8, -2.3, -1.2, -1.8),
                            alpha1 = c(0.8, 0.7, -1.0, -0.9, -1.2),
                            gamma_phys = -0.7, gamma_it = 0.6,
                            beta_phys = 0.1, beta_it = -0.1,
                            cluster_mean_size = 4, icc_latent = 0.40,
                            ai_d_prime = 2.1, seed = 777L)
dat_lat <- rsdt_prepare(sim_lat$ratings, event = "event", rater = "rater",
                        decision = "decision", cluster = "cluster",
                        reference = "reference",
                        covariates = c("snr_z", "missing_abp"))
fit_lat <- abstain_fit(dat_lat, covariates = c("snr_z", "missing_abp"),
                       mode = "latent", link = "probit", mnar = TRUE,
                       vcov = "cluster", n_starts = 3L, seed = 777L)
check_true(fit_lat$converged, "Latent MNAR model converges cleanly")
check_true(abs(fit_lat$prevalence$estimate - sim_lat$truth$realized_prevalence) < 2.5 * fit_lat$prevalence$se_cluster,
           "Latent prevalence recovered within 2.5 clustered SE of realized prevalence")
check_true(all(abs(fit_lat$rater_table$d_prime - sim_lat$truth$d_prime) < 3.5 * fit_lat$rater_table$d_se),
           "Latent rater d' recovered within sampling error across all 5 raters")
check_true(fit_lat$mnar_test$lrt_p < 0.01,
           "MNAR LRT detects opposite-sign class-dependent abstention (p < 0.01)")
check_true(fit_lat$prevalence$se_cluster > fit_lat$prevalence$se_model,
           "Cluster-robust sandwich SE exceeds model-based SE under patient clustering (ICC = 0.40)")
check_true(length(coef(fit_lat)) == fit_lat$npar &&
             is.numeric(as.numeric(logLik(fit_lat))) &&
             all(dim(vcov(fit_lat)) == c(fit_lat$npar, fit_lat$npar)),
           "S3 methods coef(), logLik(), and vcov() return valid outputs")

# 5. abstain_compare(), rsdt_ai_human(), triage_frontier(), and LORO diagnostics
cmp <- abstain_compare(dat_lat, fit = fit_lat, n_starts = 2L, seed = 777L)
check_true(nrow(cmp$agreement_table) == 2L && nrow(cmp$model_table) == 3L,
           "abstain_compare produces agreement and model comparison tables")
check_true(cmp$lrt_vs_ignorable$p_value < 0.01,
           "abstain_compare LRT rejects ignorable Dawid-Skene under MNAR")

dat_lat$events$snr_stratum <- ifelse(dat_lat$events$snr_z < 0, "Low_SNR", "High_SNR")
ai_cmp <- rsdt_ai_human(dat_lat, ai_prob = sim_lat$events$ai_prob,
                        abstention_band = c(0.35, 0.65),
                        strata = "snr_stratum", n_boot = 30L, seed = 777L)
check_true(nrow(ai_cmp$overall) == 3L && nrow(ai_cmp$by_stratum) == 6L,
           "rsdt_ai_human evaluates forced, selective, and stratified human-AI SDT")
check_true(ai_cmp$calibration$auc > 0.80,
           "rsdt_ai_human computes accurate ROC AUC")

tf <- triage_frontier(dat_lat, fit = fit_lat, ai_prob = sim_lat$events$ai_prob,
                      snr_col = "snr_z", missing_channel_col = "missing_abp")
check_true(nrow(tf$protocols) >= 7L && nrow(tf$frontier) >= 10L,
           "triage_frontier produces discrete clinical protocols and continuous deferral frontier")
# Verify monotonicity: wider deferral band increases or maintains reviews and decreases or maintains missed true events
f_ai <- tf$frontier[tf$frontier$mode == "AI_only", ]
check_true(all(diff(f_ai$reviews_per_100) >= -1e-9),
           "triage_frontier review workload is non-decreasing with deferral band width")
check_true(all(diff(f_ai$missed_true_per_100) <= 1e-9),
           "triage_frontier missed true rate is non-increasing with deferral band width")
# Verify monotonicity across nested discrete clinical escalation protocols
disc_m <- tf$protocols$missed_true_per_100[tf$protocols$protocol == "Discard abstentions (complete-case)"]
all_m  <- tf$protocols$missed_true_per_100[tf$protocols$protocol == "Escalate all abstentions"]
dis_m  <- tf$protocols$missed_true_per_100[tf$protocols$protocol == "Escalate abstentions + rater disagreement"]
check_true(disc_m >= all_m - 1e-9 && all_m >= dis_m - 1e-9,
           "triage_frontier discrete protocols are strictly monotone in missed true events")

dg_lat <- rsdt_diagnostics(fit_lat, dat_lat, run_loro = TRUE, check_parity = FALSE, n_starts = 1L)
check_true(nrow(dg_lat$loro) == 5L && all(dg_lat$loro$converged),
           "rsdt_diagnostics LORO refits converge for all raters")

# 6. Test plot methods on null PDF device
pdf_tmp <- tempfile(fileext = ".pdf")
grDevices::pdf(pdf_tmp)
plot(fit_lat, type = "sdt")
plot(fit_lat, type = "abstention", covariate = "snr_z")
plot(fit_lat, type = "abstention")
plot(tf)
grDevices::dev.off()
check_true(file.exists(pdf_tmp) && file.info(pdf_tmp)$size > 0,
           "S3 plot methods for rsdt_fit and rsdt_triage render cleanly")
unlink(pdf_tmp)

# 7. Single-cluster guard: vcov = "cluster" warns and falls back cleanly to model SE
one_cl_df <- sim_par$ratings
one_cl_df$cluster <- "single_patient"
dat_1cl <- rsdt_prepare(one_cl_df, event = "event", rater = "rater",
                        decision = "decision", cluster = "cluster")
warned_1cl <- FALSE
fit_1cl <- withCallingHandlers(
  abstain_fit(dat_1cl, mode = "latent", vcov = "cluster", n_starts = 1L, seed = 2026L),
  warning = function(w) {
    warned_1cl <<- grepl("at least 2 clusters", conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
check_true(warned_1cl && fit_1cl$vcov_type == "model" &&
             abs(fit_1cl$prevalence$se_cluster - fit_1cl$prevalence$se_model) < 1e-12 &&
             fit_1cl$prevalence$se_model > 1e-3,
           "Single-cluster vcov = 'cluster' warns and falls back to model-based SE")

cat("\nALL RATERSDT UNIT TESTS PASSED SUCCESSFULLY.\n")
