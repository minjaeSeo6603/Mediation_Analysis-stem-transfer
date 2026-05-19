# Stage 15: Bootstrap CIs for PSM ATT

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","MatchIt"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T24  <- file.path(TAB_DIR, "table24_bootstrap.txt")
OUT_T25  <- file.path(TAB_DIR, "table25_bootstrap_dist.csv")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

set.seed(20260502)
N_BOOT <- 1000

# ----- 1. data prep (same as Stage 10) -------------------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]
ba[, log_fam_inc       := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f            := factor(dem_race)]
ba[, region_age12_f    := factor(ses_region_age12)]
ba[, msa_age12_f       := factor(geo_msa_age12)]
ba[, sex_f             := factor(dem_female)]

# Drop borderline-post-treatment psych_mental_health_2000 from PS and outcome
# (timing ambiguity makes it a risky matching covariate). Achenbach 1997
# remains as the only pre-treatment behavioral covariate.
psm_vars <- c("log_hourly", "trt_transfer", "hourly_year",
              "ability_afqt_pctile", "ability_hs_gpa",
              "dem_female", "dem_race", "dem_birth_year",
              "log_fam_inc", "ses_max_parent_ed", "ses_first_gen",
              "geo_rural_age12", "geo_msa_age12", "ses_region_age12",
              "psych_behav_prob_1997")
cc <- ba[complete.cases(ba[, ..psm_vars])]
cc[, race_f         := factor(dem_race)]
cc[, region_age12_f := factor(ses_region_age12)]
cc[, msa_age12_f    := factor(geo_msa_age12)]
cc[, sex_f          := factor(dem_female)]
cc[, hourly_year_f  := factor(hourly_year)]

ps_formula <- trt_transfer ~ ability_afqt_pctile + I(ability_afqt_pctile^2) +
                              ability_hs_gpa +
                              sex_f + race_f + dem_birth_year +
                              log_fam_inc + ses_max_parent_ed + ses_first_gen +
                              geo_rural_age12 + msa_age12_f + region_age12_f +
                              psych_behav_prob_1997

cat(sprintf("\n========== STAGE 15: Bootstrap PSM ATT (B=%d) ==========\n", N_BOOT))
cat(sprintf("Complete-case analytic sample: N = %d\n", nrow(cc)))

# ----- 2. one-rep helper ---------------------------------------------------
one_boot <- function(seed_idx) {
  idx <- sample.int(nrow(cc), nrow(cc), replace = TRUE)
  bs  <- cc[idx]
  m   <- tryCatch(
    MatchIt::matchit(ps_formula, data = bs,
                     method = "nearest", distance = "glm",
                     caliper = 0.2, std.caliper = TRUE,
                     replace = TRUE, ratio = 1),
    error = function(e) NULL)
  if (is.null(m)) return(NA_real_)
  md <- MatchIt::match.data(m)
  fit <- tryCatch(
    lm(log_hourly ~ trt_transfer + hourly_year_f +
                     ability_afqt_pctile + ability_hs_gpa +
                     sex_f + race_f + log_fam_inc + ses_max_parent_ed +
                     psych_behav_prob_1997,
       data = md, weights = weights),
    error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  s <- summary(fit)$coefficients
  if ("trt_transfer" %in% rownames(s))
    return(unname(s["trt_transfer", "Estimate"]))
  NA_real_
}

# ----- 3. run bootstrap (with progress every 100) --------------------------
boots <- numeric(N_BOOT)
t0 <- Sys.time()
for (b in seq_len(N_BOOT)) {
  boots[b] <- one_boot(b)
  if (b %% 100 == 0)
    cat(sprintf("  ... %4d/%d (elapsed %.1fs)\n", b, N_BOOT,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
cat(sprintf("Bootstrap finished in %.1f sec; %d valid replicates\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")),
            sum(!is.na(boots))))

# ----- 4. summary statistics ----------------------------------------------
boots_clean <- boots[!is.na(boots)]
beta_mean <- mean(boots_clean)
beta_sd   <- sd(boots_clean)
ci_low    <- quantile(boots_clean, 0.025)
ci_high   <- quantile(boots_clean, 0.975)
ci_50     <- quantile(boots_clean, c(0.25, 0.75))

# point estimate from full sample
m_full <- MatchIt::matchit(ps_formula, data = cc,
                            method = "nearest", distance = "glm",
                            caliper = 0.2, std.caliper = TRUE,
                            replace = TRUE, ratio = 1)
md_full <- MatchIt::match.data(m_full)
fit_full <- lm(log_hourly ~ trt_transfer + hourly_year_f +
                             ability_afqt_pctile + ability_hs_gpa +
                             sex_f + race_f + log_fam_inc +
                             ses_max_parent_ed + psych_behav_prob_1997,
               data = md_full, weights = weights)
co_full <- summary(fit_full)$coefficients["trt_transfer", ]

# convert to dollars at median FTE wage
fte_2024 <- median(exp(cc$log_hourly), na.rm = TRUE) * 2080

# ----- 5. write report ---------------------------------------------------
sink(OUT_T24, split = TRUE)
cat("=================================================================\n")
cat(sprintf(" STAGE 15: Bootstrap CIs for PSM 1:1 NN ATT  (B = %d)\n", N_BOOT))
cat("=================================================================\n\n")
cat(sprintf("Sample (BA + complete cases): N = %d\n", nrow(cc)))
cat(sprintf("Median FTE wage (2024 $)    : $%.0f\n\n", fte_2024))

cat("--- Point estimates (full sample, 1:1 NN, caliper 0.2 SD) ---\n")
cat(sprintf("Beta (log)        : %+.4f\n", co_full["Estimate"]))
cat(sprintf("Asymptotic SE     : %.4f\n", co_full["Std. Error"]))
cat(sprintf("Asymptotic p      : %.4f\n", co_full["Pr(>|t|)"]))
cat(sprintf("Approx $/yr       : $%+.0f\n",
            co_full["Estimate"] * fte_2024))

cat(sprintf("\n--- Bootstrap distribution (%d reps) ---\n", length(boots_clean)))
cat(sprintf("Bootstrap mean    : %+.4f log  ($%+.0f/yr)\n",
            beta_mean, beta_mean * fte_2024))
cat(sprintf("Bootstrap SE      : %.4f\n", beta_sd))
cat(sprintf("Bootstrap 95%% CI : [%+.4f, %+.4f] log  [$%+.0f, $%+.0f]/yr\n",
            ci_low, ci_high,
            ci_low * fte_2024, ci_high * fte_2024))
cat(sprintf("Bootstrap 50%% CI : [%+.4f, %+.4f] log\n",
            ci_50[1], ci_50[2]))

cat("\n--- Compare bootstrap CI to Miller's RD LATE -$7,000/yr ---\n")
cat(sprintf("Miller (2026) point estimate     : $-7,000/yr\n"))
cat(sprintf("Our PSM bootstrap 95%% CI         : [$%+.0f, $%+.0f]/yr\n",
            ci_low * fte_2024, ci_high * fte_2024))
miller_in_ci <- (ci_low * fte_2024 <= -7000) && (-7000 <= ci_high * fte_2024)
cat(sprintf("Miller's $-7,000 inside our 95%% CI? %s\n",
            ifelse(miller_in_ci, "YES (results converge)", "NO (results diverge)")))

cat("\n--- Significance tests ---\n")
sig_5 <- (ci_low < 0 && ci_high < 0)
cat(sprintf("ATT significantly < 0 at 95%% (CI doesn't cross 0)? %s\n",
            ifelse(sig_5, "YES", "NO")))
sig_10 <- (quantile(boots_clean, 0.05) < 0 &&
           quantile(boots_clean, 0.95) < 0)
cat(sprintf("ATT significantly < 0 at 90%% (CI doesn't cross 0)? %s\n",
            ifelse(sig_10, "YES", "NO")))
sink()

# ----- 6. CSV with full bootstrap distribution -----------------------------
fwrite(data.table(rep = seq_along(boots), beta = boots), OUT_T25)

cat(sprintf("\n[15] Wrote %s + %s\n", basename(OUT_T24), basename(OUT_T25)))
cat("[15] Done.\n")
