# Heckman-style 2-factor latent-skill model

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table", "broom"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_RDS  <- file.path(PROC_DIR, "skill_factors.rds")
OUT_T42  <- file.path(TAB_DIR, "table42_latent_ladder.txt")

d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)

# 1. Build the factor scores (PCA on each indicator pair)
# Reverse-code Achenbach so higher = better non-cognitive (lower behavior
# problems): use the negative of the standardized score.
keep_cog <- complete.cases(d[, .(ability_afqt_pctile, ability_hs_gpa)])
keep_nc  <- complete.cases(d[, .(psych_behav_prob_1997, psych_optimism_1997)])

cat("\n========== STAGE 22: Latent skill factors (Heckman framework) ==========\n")
cat(sprintf("Cognitive indicators non-missing  : %d / %d\n",
            sum(keep_cog), nrow(d)))
cat(sprintf("Non-cog indicators non-missing    : %d / %d\n",
            sum(keep_nc), nrow(d)))

# PCA: cognitive (AFQT + GPA)
cog_mat <- cbind(z_afqt = as.numeric(scale(d$ability_afqt_pctile)),
                 z_gpa  = as.numeric(scale(d$ability_hs_gpa)))
pca_cog <- prcomp(cog_mat[keep_cog, ], scale. = FALSE)
cog_pc1 <- rep(NA_real_, nrow(d))
cog_pc1[keep_cog] <- pca_cog$x[, 1]
cat(sprintf("Cognitive PC1 explains  : %.1f%% of variance\n",
            100 * pca_cog$sdev[1]^2 / sum(pca_cog$sdev^2)))
cat(sprintf("Cognitive PC1 loadings  : AFQT=%.3f  GPA=%.3f\n",
            pca_cog$rotation[1, 1], pca_cog$rotation[2, 1]))

# PCA: non-cognitive (-Achenbach + Optimism so both load positive on "good NC")
nc_mat <- cbind(z_ach = as.numeric(-scale(d$psych_behav_prob_1997)),
                z_opt = as.numeric(scale(d$psych_optimism_1997)))
pca_nc <- prcomp(nc_mat[keep_nc, ], scale. = FALSE)
nc_pc1 <- rep(NA_real_, nrow(d))
nc_pc1[keep_nc] <- pca_nc$x[, 1]
cat(sprintf("Non-cog PC1 explains   : %.1f%% of variance\n",
            100 * pca_nc$sdev[1]^2 / sum(pca_nc$sdev^2)))
cat(sprintf("Non-cog PC1 loadings   : -Achenbach=%.3f  Optimism=%.3f\n",
            pca_nc$rotation[1, 1], pca_nc$rotation[2, 1]))

# Save factor scores for paper use
factors <- data.table(
  id_pubid    = d$id_pubid,
  cog_factor  = as.numeric(cog_pc1),
  nc_factor   = as.numeric(nc_pc1)
)
saveRDS(factors, OUT_RDS)
cat(sprintf("\nSaved factor scores to: %s\n\n", basename(OUT_RDS)))

# 2. Re-run the natural-sample ladder with the latent factors
d[, cog_factor := cog_pc1]
d[, nc_factor  := nc_pc1]

ba <- d[samp_has_ba == 1L]
ba[, log_fam_inc   := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f        := factor(dem_race)]
ba[, region_f      := factor(ses_region_1997)]
ba[, sex_f         := factor(dem_female)]
ba[, hourly_year_f := factor(hourly_year)]

# Natural-sample ladder: each spec on its own complete-case
controls_year <- "hourly_year_f"
specs_nat <- list(
  M1_raw         = paste("log_hourly ~ trt_transfer +", controls_year),
  M2a_AFQT_GPA   = paste("log_hourly ~ trt_transfer +", controls_year,
                          "+ ability_afqt_pctile + ability_hs_gpa"),
  M2b_cog_factor = paste("log_hourly ~ trt_transfer +", controls_year,
                          "+ cog_factor"),
  M3_demog       = paste("log_hourly ~ trt_transfer +", controls_year,
                          "+ cog_factor + sex_f + race_f + region_f"),
  M4_ses         = paste("log_hourly ~ trt_transfer +", controls_year,
                          "+ cog_factor + sex_f + race_f + region_f",
                          "+ log_fam_inc"),
  M5a_Achenbach  = paste("log_hourly ~ trt_transfer +", controls_year,
                          "+ cog_factor + sex_f + race_f + region_f",
                          "+ log_fam_inc + psych_behav_prob_1997"),
  M5b_nc_factor  = paste("log_hourly ~ trt_transfer +", controls_year,
                          "+ cog_factor + sex_f + race_f + region_f",
                          "+ log_fam_inc + nc_factor"),
  M6_parentEd    = paste("log_hourly ~ trt_transfer +", controls_year,
                          "+ cog_factor + sex_f + race_f + region_f",
                          "+ log_fam_inc + nc_factor + ses_max_parent_ed")
)

ms_nat <- lapply(specs_nat, function(f) lm(as.formula(f), data = ba))
beta_t_nat <- sapply(ms_nat, function(m) {
  s <- summary(m)$coefficients
  s["trt_transfer", c("Estimate", "Std. Error", "Pr(>|t|)")]
})
n_used_nat <- sapply(ms_nat, function(m) length(m$residuals))

# Common-sample ladder for the latent-factor comparison
keep_vars_cs <- c("log_hourly", "trt_transfer", "hourly_year",
                  "cog_factor", "nc_factor",
                  "dem_female", "dem_race", "ses_region_1997",
                  "log_fam_inc", "ses_max_parent_ed",
                  "psych_behav_prob_1997", "ability_afqt_pctile", "ability_hs_gpa")
cc <- ba[complete.cases(ba[, ..keep_vars_cs])]

ms_cs <- lapply(specs_nat, function(f) lm(as.formula(f), data = cc))
beta_t_cs <- sapply(ms_cs, function(m) {
  s <- summary(m)$coefficients
  s["trt_transfer", c("Estimate", "Std. Error", "Pr(>|t|)")]
})
n_used_cs <- sapply(ms_cs, function(m) length(m$residuals))

# 3. Report
fte_2024 <- median(exp(ba$log_hourly), na.rm = TRUE) * 2080

sink(OUT_T42, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 22: Latent-skill ladder vs single-indicator ladder\n")
cat(" Pre-treatment factors: cog_factor (AFQT + HS GPA),\n")
cat("                        nc_factor  (-Achenbach + Optimism)\n")
cat("=================================================================\n\n")
cat(sprintf("Median FTE wage (2024 $): $%.0f\n\n", fte_2024))

cat("---  NATURAL-SAMPLE ladder (single + latent indicators)  ---\n\n")
cat(sprintf("%-20s %12s %12s %10s %8s %12s\n",
            "Spec", "beta_log", "SE", "p", "N", "$/yr"))
for (m in names(specs_nat))
  cat(sprintf("%-20s %+12.4f %12.4f %10.4f %8d %+12.0f\n",
              m,
              beta_t_nat["Estimate", m],
              beta_t_nat["Std. Error", m],
              beta_t_nat["Pr(>|t|)", m],
              n_used_nat[m],
              beta_t_nat["Estimate", m] * fte_2024))

cat(sprintf("\n---  COMMON-SAMPLE ladder (N = %d held fixed)  ---\n\n", nrow(cc)))
cat(sprintf("%-20s %12s %12s %10s %8s %12s\n",
            "Spec", "beta_log", "SE", "p", "N", "$/yr"))
for (m in names(specs_nat))
  cat(sprintf("%-20s %+12.4f %12.4f %10.4f %8d %+12.0f\n",
              m,
              beta_t_cs["Estimate", m],
              beta_t_cs["Std. Error", m],
              beta_t_cs["Pr(>|t|)", m],
              n_used_cs[m],
              beta_t_cs["Estimate", m] * fte_2024))

# Compare attenuation: single Achenbach vs latent NC factor (common sample)
m1_cs <- beta_t_cs["Estimate", "M1_raw"]
m4_cs <- beta_t_cs["Estimate", "M4_ses"]
m5a_cs <- beta_t_cs["Estimate", "M5a_Achenbach"]
m5b_cs <- beta_t_cs["Estimate", "M5b_nc_factor"]
att_single_NC <- (abs(m4_cs) - abs(m5a_cs)) / abs(m1_cs)
att_latent_NC <- (abs(m4_cs) - abs(m5b_cs)) / abs(m1_cs)
cat(sprintf("\n--- Non-cognitive attenuation share (common sample) ---\n"))
cat(sprintf("  Single-indicator Achenbach        : %5.1f%%\n", 100 * att_single_NC))
cat(sprintf("  Latent NC factor (-Ach + Optimism): %5.1f%%\n", 100 * att_latent_NC))
cat(sprintf("  Difference                        : %+5.1f pp\n",
            100 * (att_latent_NC - att_single_NC)))

# Compare cognitive: single AFQT+GPA vs latent cog factor (common sample)
m2a_cs <- beta_t_cs["Estimate", "M2a_AFQT_GPA"]
m2b_cs <- beta_t_cs["Estimate", "M2b_cog_factor"]
att_single_cog <- (abs(m1_cs) - abs(m2a_cs)) / abs(m1_cs)
att_latent_cog <- (abs(m1_cs) - abs(m2b_cs)) / abs(m1_cs)
cat(sprintf("\n--- Cognitive attenuation share (common sample) ---\n"))
cat(sprintf("  Single-indicator AFQT + HS GPA    : %5.1f%%\n", 100 * att_single_cog))
cat(sprintf("  Latent cog factor (PC1)           : %5.1f%%\n", 100 * att_latent_cog))
cat(sprintf("  Difference                        : %+5.1f pp\n",
            100 * (att_latent_cog - att_single_cog)))

sink()
cat(sprintf("\n[22] Wrote %s\n", basename(OUT_T42)))
cat("[22] Done.\n")
