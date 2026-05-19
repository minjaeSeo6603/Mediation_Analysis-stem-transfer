# Common-sample M1-M7 ladder

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table", "broom"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T37  <- file.path(TAB_DIR, "table37_common_sample_ladder.txt")

d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]

ba[, log_fam_inc   := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f        := factor(dem_race)]
ba[, region_f      := factor(ses_region_1997)]
ba[, sex_f         := factor(dem_female)]
ba[, msa_age12_f   := factor(geo_msa_age12)]
ba[, hourly_year_f := factor(hourly_year)]

# Identify the common complete-case sample for the most-controlled M7
keep_vars <- c("log_hourly", "trt_transfer", "hourly_year",
               "ability_afqt_pctile", "ability_hs_gpa",
               "dem_female", "dem_race", "ses_region_1997",
               "log_fam_inc", "psych_behav_prob_1997",
               "ses_max_parent_ed", "geo_rural_age12", "geo_msa_age12")
cc <- ba[complete.cases(ba[, ..keep_vars])]
N_common <- nrow(cc)

# Spec ladder, all fit on the same cc sample
controls_year       <- "hourly_year_f"
controls_ability    <- "ability_afqt_pctile + ability_hs_gpa"
controls_demog      <- "sex_f + race_f + region_f"
controls_confounder <- "psych_behav_prob_1997"

base <- paste("log_hourly ~ trt_transfer +", controls_year)
specs <- list(
  M1_raw          = base,
  M2_ability      = paste(base, "+", controls_ability),
  M3_demographics = paste(base, "+", controls_ability, "+", controls_demog),
  M4_ses          = paste(base, "+", controls_ability, "+", controls_demog,
                                 "+ log_fam_inc"),
  M5_achenbach    = paste(base, "+", controls_ability, "+", controls_demog,
                                 "+ log_fam_inc +", controls_confounder),
  M6_parentEd     = paste(base, "+", controls_ability, "+", controls_demog,
                                 "+ log_fam_inc +", controls_confounder,
                                 "+ ses_max_parent_ed"),
  M7_geog_a12     = paste(base, "+", controls_ability, "+", controls_demog,
                                 "+ log_fam_inc +", controls_confounder,
                                 "+ ses_max_parent_ed",
                                 "+ geo_rural_age12 + msa_age12_f")
)

ms <- lapply(specs, function(f) lm(as.formula(f), data = cc))
beta_t <- sapply(ms, function(m) {
  s <- summary(m)$coefficients
  s["trt_transfer", c("Estimate", "Std. Error", "Pr(>|t|)")]
})
n_used <- sapply(ms, function(m) length(m$residuals))

median_hourly <- median(cc$hourly_dollars_2024 <- exp(cc$log_hourly), na.rm = TRUE)
median_annual <- median_hourly * 2080
beta_log      <- beta_t["Estimate", ]
dollar_yr     <- beta_log * median_annual

abs_b   <- unname(abs(beta_log)); names(abs_b) <- names(beta_log)
raw_eff <- abs_b["M1_raw"]
share <- c(
  ability      = unname((abs_b["M1_raw"]          - abs_b["M2_ability"])     / raw_eff),
  demog        = unname((abs_b["M2_ability"]      - abs_b["M3_demographics"])/ raw_eff),
  ses          = unname((abs_b["M3_demographics"] - abs_b["M4_ses"])         / raw_eff),
  achenbach    = unname((abs_b["M4_ses"]          - abs_b["M5_achenbach"])   / raw_eff),
  parentEd     = unname((abs_b["M5_achenbach"]    - abs_b["M6_parentEd"])    / raw_eff),
  geog         = unname((abs_b["M6_parentEd"]     - abs_b["M7_geog_a12"])    / raw_eff),
  residual     = unname(abs_b["M7_geog_a12"]                                  / raw_eff)
)

sink(OUT_T37, split = TRUE)
cat("=================================================================\n")
cat(" COMMON-SAMPLE M1-M7 LADDER\n")
cat(" All specifications fit on a single complete-case sample of N =", N_common, "\n")
cat(" (held fixed across M1 to M7 so that coefficient movement\n")
cat("  reflects only the conditioning set, not sample composition)\n")
cat("=================================================================\n\n")
cat(sprintf("Median FTE annual wage in common sample: $%.0f\n\n", median_annual))

cat(sprintf("%-22s %12s %12s %12s %10s %12s\n",
            "Spec", "beta_log", "SE", "p", "N", "$/yr"))
for (m in names(specs))
  cat(sprintf("%-22s %+12.4f %12.4f %12.4f %10d %+12.0f\n",
              m, beta_t["Estimate", m], beta_t["Std. Error", m],
              beta_t["Pr(>|t|)", m], n_used[m], dollar_yr[m]))

cat("\n---  COMMON-SAMPLE DECOMPOSITION  ---\n\n")
cat(sprintf("Ability (M1 -> M2)                      : %5.1f%%\n", 100 * share["ability"]))
cat(sprintf("Demographics (M2 -> M3)                 : %5.1f%%\n", 100 * share["demog"]))
cat(sprintf("Family income (M3 -> M4)                : %5.1f%%\n", 100 * share["ses"]))
cat(sprintf("Achenbach 1997 (M4 -> M5)               : %5.1f%%\n", 100 * share["achenbach"]))
cat(sprintf("Parent education (M5 -> M6)             : %5.1f%%\n", 100 * share["parentEd"]))
cat(sprintf("Age-12 geography (M6 -> M7)             : %5.1f%%\n", 100 * share["geog"]))
cat(sprintf("RESIDUAL (|M7| / |M1|)                  : %5.1f%%\n", 100 * share["residual"]))
sink()

cat(sprintf("\n[21] Wrote %s\n", basename(OUT_T37)))
cat("[21] Done.\n")
