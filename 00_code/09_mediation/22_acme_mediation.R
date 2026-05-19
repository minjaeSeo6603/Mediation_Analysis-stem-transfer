# Imai-Keele-Yamamoto Average Causal Mediation Effect

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table", "mediation"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T38  <- file.path(TAB_DIR,
                      "table38_acme.txt")

d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]

ba[, log_fam_inc   := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f        := factor(dem_race)]
ba[, region_f      := factor(ses_region_1997)]
ba[, sex_f         := factor(dem_female)]
ba[, hourly_year_f := factor(hourly_year)]

keep <- c("log_hourly", "trt_transfer", "psych_mhi5_2004",
          "ability_afqt_pctile", "ability_hs_gpa",
          "dem_female", "dem_race", "ses_region_1997", "log_fam_inc",
          "psych_behav_prob_1997", "hourly_year")
cc <- ba[complete.cases(ba[, ..keep])]
N <- nrow(cc)
cat(sprintf("\n[22] ACME analytic sample: N = %d\n", N))

# --- Mediator model (Equation 2 of Section 3.3) ----------------------------
m_model <- lm(psych_mhi5_2004 ~ trt_transfer +
                                  ability_afqt_pctile + ability_hs_gpa +
                                  sex_f + race_f + region_f + log_fam_inc +
                                  psych_behav_prob_1997 + hourly_year_f,
              data = cc)

# --- Outcome model (Equation 3 of Section 3.3) -----------------------------
y_model <- lm(log_hourly ~ trt_transfer + psych_mhi5_2004 +
                            ability_afqt_pctile + ability_hs_gpa +
                            sex_f + race_f + region_f + log_fam_inc +
                            psych_behav_prob_1997 + hourly_year_f,
              data = cc)

# --- ACME estimation (Imai-Keele-Yamamoto 2010) ----------------------------
# sims=500 for speed; production paper would use sims=1000 or 5000.
set.seed(20260514)
acme_out <- mediation::mediate(model.m = m_model, model.y = y_model,
                                treat   = "trt_transfer",
                                mediator = "psych_mhi5_2004",
                                sims    = 500,
                                boot    = FALSE)

sink(OUT_T38, split = TRUE)
cat("=================================================================\n")
cat(" ACME (Imai-Keele-Yamamoto 2010) MEDIATION ANALYSIS\n")
cat(" Mediator: MHI-5 2004 (cleanest post-treatment measure)\n")
cat(" Pre-treatment confounder set: M5-equivalent + Achenbach 1997\n")
cat(sprintf(" Analytic sample: N = %d\n", N))
cat("=================================================================\n\n")
print(summary(acme_out))

# Pull point estimates and quasi-Bayesian 95% CIs
acme_d0  <- acme_out$d0;  acme_d0_ci <- acme_out$d0.ci   # ACME under control
acme_d1  <- acme_out$d1;  acme_d1_ci <- acme_out$d1.ci   # ACME under treated
ade_z0   <- acme_out$z0;  ade_z0_ci  <- acme_out$z0.ci    # ADE under control
ade_z1   <- acme_out$z1;  ade_z1_ci  <- acme_out$z1.ci    # ADE under treated
tau      <- acme_out$tau.coef; tau_ci <- acme_out$tau.ci  # Total effect
prop     <- acme_out$n0;  prop_ci    <- acme_out$n0.ci    # Mediation share

cat("\n--- INTERPRETATION ---\n")
cat(sprintf("Total effect c     : %+.4f  (95%% CI [%+.4f, %+.4f])\n",
            tau, tau_ci[1], tau_ci[2]))
cat(sprintf("Direct effect c'   : %+.4f  (95%% CI [%+.4f, %+.4f])\n",
            ade_z0, ade_z0_ci[1], ade_z0_ci[2]))
cat(sprintf("Indirect (ACME)    : %+.4f  (95%% CI [%+.4f, %+.4f])\n",
            acme_d0, acme_d0_ci[1], acme_d0_ci[2]))
cat(sprintf("Mediation share    : %+.1f%% (95%% CI [%+.1f%%, %+.1f%%])\n",
            100*prop, 100*prop_ci[1], 100*prop_ci[2]))

# --- Sensitivity analysis: what rho would drive ACME to zero? --------------
cat("\n--- SENSITIVITY ANALYSIS (medsens) ---\n")
cat("rho* is the correlation between the residuals of the mediator and outcome\n")
cat("equations that would drive ACME to zero. Larger |rho*| = more robust to\n")
cat("violations of sequential ignorability.\n\n")

sens <- mediation::medsens(acme_out, rho.by = 0.05, sims = 200)
print(summary(sens))

sink()

cat(sprintf("\n[22] Wrote %s\n", basename(OUT_T38)))
cat("[22] Done.\n")
