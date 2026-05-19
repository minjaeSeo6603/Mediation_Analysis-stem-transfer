# Stage 4: Replicate Miller (2026) within NLSY97

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom"))

# ----- 0. paths -------------------------------------------------------------
ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T3   <- file.path(TAB_DIR, "table3_miller_comparison.txt")
OUT_T4   <- file.path(TAB_DIR, "table4_decomposition.csv")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# ----- 1. load + build CPI-deflated wage ------------------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)            # helper: CPI deflation
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]

cat("\n========== STAGE 4: Miller replication ==========\n")
cat(sprintf("BA holders with hourly data: %d of %d\n",
            sum(!is.na(ba$hourly_dollars_2024)), nrow(ba)))
cat(sprintf("Median NOMINAL hourly      : $%.2f\n",
            median(ba$hourly_dollars_nom, na.rm = TRUE)))
cat(sprintf("Median DEFLATED to 2024 $  : $%.2f\n",
            median(ba$hourly_dollars_2024, na.rm = TRUE)))
cat("Year breakdown of earnings observation:\n")
print(table(ba$hourly_year, useNA = "ifany"))

cat("\nYear x transfer-status breakdown (group balance check):\n")
print(table(hourly_year = ba$hourly_year,
            transfer    = ba$trt_transfer, useNA = "no"))

# ----- 2. prepare regression covariates -------------------------------------
ba[, race_f       := factor(dem_race)]
ba[, region_f     := factor(ses_region_1997)]
ba[, sex_f        := factor(dem_female)]
ba[, msa_age12_f  := factor(geo_msa_age12)]
ba[, log_fam_inc  := log(pmax(ses_fam_income_earliest, 1))]
ba[, hourly_year_f := factor(hourly_year)]

# ----- 3. SPEC LADDER  M1 (raw) -> M7 (fully adjusted) ----------------------
# Each spec adds ONE block of controls. The decomposition reports how much
# of the raw penalty (M1) is absorbed by adding each block.
# All specs include factor(hourly_year) to absorb measurement-year cohort
# effects (most-recent wage observed in 2017/2019/2021/2023; transfers may
# differ in which year's wage is observed). This is a calendar adjustment,
# not a selection control, so it appears in every spec including M1.
#
# IMPORTANT: psych block is now SPLIT into two methodologically distinct
# variables, each entering the ladder as its own step:
#   M5a (confounder) : Achenbach 1997 (psych_behav_prob_1997)
#                      Measured at age 12-17, BEFORE college entry. This is
#                      a pre-treatment behavioral confounder. Including it
#                      removes selection bias on pre-college non-cognitive
#                      skills (Heckman channel).
#   M5b (mediator)   : MHI-5 2004 (psych_mhi5_2004)
#                      Measured at age 20-24, AFTER transfer decision for
#                      most respondents. This is a candidate post-treatment
#                      mediator. Including it net of M5a tests whether
#                      transfer harms wages by harming mental health.
# psych_mental_health_2000 is DROPPED from main ladder because its 2000
# measurement (age 16-20) has ambiguous post/pre-treatment status. It is
# kept available as a sensitivity check elsewhere.
controls_year       <- "hourly_year_f"
controls_ability    <- "ability_afqt_pctile + ability_hs_gpa"
controls_demog      <- "sex_f + race_f + region_f"
controls_confounder <- "psych_behav_prob_1997"
controls_mediator   <- "psych_mhi5_2004"

base <- paste("log_hourly ~ trt_transfer +", controls_year)
specs <- list(
  M1_raw          = base,
  M2_ability      = paste(base, "+", controls_ability),
  M3_demographics = paste(base, "+", controls_ability,
                                "+", controls_demog),
  M4_ses          = paste(base, "+", controls_ability,
                                "+", controls_demog,
                                "+ log_fam_inc"),
  M5a_confounder  = paste(base, "+", controls_ability,
                                "+", controls_demog,
                                "+ log_fam_inc +", controls_confounder),
  M5b_mediator    = paste(base, "+", controls_ability,
                                "+", controls_demog,
                                "+ log_fam_inc +", controls_confounder,
                                "+", controls_mediator),
  M6_parentEd     = paste(base, "+", controls_ability,
                                "+", controls_demog,
                                "+ log_fam_inc +", controls_confounder,
                                "+", controls_mediator,
                                "+ ses_max_parent_ed"),
  M7_geog_a12     = paste(base, "+", controls_ability,
                                "+", controls_demog,
                                "+ log_fam_inc +", controls_confounder,
                                "+", controls_mediator,
                                "+ ses_max_parent_ed",
                                "+ geo_rural_age12 + msa_age12_f")
)

models <- lapply(specs, function(f) lm(as.formula(f), data = ba))
beta_t <- sapply(models, function(m) {
  s <- summary(m)$coefficients
  if ("trt_transfer" %in% rownames(s))
    s["trt_transfer", c("Estimate","Std. Error","Pr(>|t|)")]
  else c(NA, NA, NA)
})
n_used <- sapply(models, function(m) length(m$residuals))

# ----- 4. translate to dollar terms & decomposition -------------------------
median_hourly <- median(ba$hourly_dollars_2024, na.rm = TRUE)
median_annual <- median_hourly * 2080
beta_log      <- beta_t["Estimate", ]
dollar_yr     <- beta_log * median_annual

# share of raw |M1| penalty absorbed by adding each block.
# unname() prevents R from inheriting the model-name onto each share entry.
abs_b   <- unname(abs(beta_log))
names(abs_b) <- names(beta_log)
raw_eff <- abs_b["M1_raw"]
share <- c(
  ability             = unname((abs_b["M1_raw"]          - abs_b["M2_ability"])     / raw_eff),
  demog               = unname((abs_b["M2_ability"]      - abs_b["M3_demographics"])/ raw_eff),
  ses                 = unname((abs_b["M3_demographics"] - abs_b["M4_ses"])         / raw_eff),
  achenbach_confound  = unname((abs_b["M4_ses"]          - abs_b["M5a_confounder"]) / raw_eff),
  mhi5_2004_mediator  = unname((abs_b["M5a_confounder"]  - abs_b["M5b_mediator"])   / raw_eff),
  parentEd            = unname((abs_b["M5b_mediator"]    - abs_b["M6_parentEd"])    / raw_eff),
  geog_a12            = unname((abs_b["M6_parentEd"]     - abs_b["M7_geog_a12"])    / raw_eff),
  residual            = unname(abs_b["M7_geog_a12"]                                  / raw_eff)
)

# ----- 5. write report ------------------------------------------------------
sink(OUT_T3, split = TRUE)
cat("===========================================================\n")
cat(" Miller (2026) Replication: NLSY97 BA holders, M1 -> M7\n")
cat("===========================================================\n\n")
cat(sprintf("DV     : log(hourly wage, 2024 dollars)\n"))
cat(sprintf("Sample : N = %d (M1) ... N = %d (M7)\n",
            n_used["M1_raw"], n_used["M7_geog_a12"]))
cat(sprintf("Median FTE annual wage (2024 $): $%.0f\n\n", median_annual))

cat("---  Stepped log-wage regressions  ---\n")
cat(sprintf("%-22s %12s %12s %12s %10s %12s\n",
            "Model","beta(log)","SE","p","N","approx $/yr*"))
for (m in names(specs))
  cat(sprintf("%-22s %+12.4f %12.4f %12.4f %10d %+12.0f\n",
      m, beta_t["Estimate", m], beta_t["Std. Error", m],
      beta_t["Pr(>|t|)", m], n_used[m], dollar_yr[m]))
cat("\n* approx $/yr = beta(log) x median FTE annual.  Rough sanity check.\n\n")

cat("---  Side-by-side: Miller (2026) vs. our NLSY97 estimate  ---\n\n")
cat(sprintf("                                 Miller(2026)    NLSY97\n"))
cat(sprintf("Raw transfer penalty             -$7,000/yr      %+.0f$/yr (M1)\n",  dollar_yr["M1_raw"]))
cat(sprintf("After ability (mismatch story)   --              %+.0f$/yr (M2)\n",  dollar_yr["M2_ability"]))
cat(sprintf("After + demog + SES              --              %+.0f$/yr (M4)\n",  dollar_yr["M4_ses"]))
cat(sprintf("After + Achenbach 1997           --              %+.0f$/yr (M5a)\n", dollar_yr["M5a_confounder"]))
cat(sprintf("After + MHI-5 2004 (mediator)    --              %+.0f$/yr (M5b)\n", dollar_yr["M5b_mediator"]))
cat(sprintf("After + parent education         --              %+.0f$/yr (M6)\n",  dollar_yr["M6_parentEd"]))
cat(sprintf("After + geog at age 12           --              %+.0f$/yr (M7)\n\n",dollar_yr["M7_geog_a12"]))

cat("---  Decomposition: where does the raw penalty go?  ---\n")
cat("    NOTE the methodological distinction below:\n")
cat("       * 'Confounder' = pre-treatment variable that absorbs SELECTION bias.\n")
cat("       * 'Mediator'   = post-treatment variable that captures a MECHANISM.\n")
cat("       Achenbach 1997 (age 12-17) is pre-treatment, so confounder.\n")
cat("       MHI-5 2004     (age 20-24) is post-treatment, so candidate mediator.\n\n")
cat(sprintf("Academic ability (AFQT+GPA, Miller mismatch)        : %5.1f%%\n", 100*share["ability"]))
cat(sprintf("Demographics (sex/race/region)                      : %5.1f%%\n", 100*share["demog"]))
cat(sprintf("Family income (log fam_inc)                         : %5.1f%%\n", 100*share["ses"]))
cat(sprintf("Achenbach 1997 (pre-treatment confounder, Heckman)  : %5.1f%%\n", 100*share["achenbach_confound"]))
cat(sprintf("MHI-5 2004 (post-treatment candidate mediator)      : %5.1f%%\n", 100*share["mhi5_2004_mediator"]))
cat(sprintf("Parent education                                    : %5.1f%%\n", 100*share["parentEd"]))
cat(sprintf("Geography at age 12                                 : %5.1f%%\n", 100*share["geog_a12"]))
cat(sprintf("RESIDUAL                                            : %5.1f%%\n", 100*share["residual"]))

cat("\n===========================================================\n")
cat(" Interpretation\n")
cat("===========================================================\n")
cat("If ABILITY explains a large share, this aligns with Miller's\n")
cat("'academic mismatch' interpretation -- transfers underperform\n")
cat("because they were under-prepared, not because transfer per se hurts.\n\n")
cat("RESIDUAL after all observables = unexplained slice that Miller's\n")
cat("RD LATE captures and that the dissertation positions as the space\n")
cat("for psychological / parental / institutional mechanisms.\n")
sink()

# ----- 6. CSV export --------------------------------------------------------
fwrite(data.table(
  factor    = names(specs),
  beta_log  = unname(beta_log),
  se        = unname(beta_t["Std. Error", ]),
  p         = unname(beta_t["Pr(>|t|)", ]),
  approx_dollar_yr = unname(dollar_yr),
  N         = unname(n_used)
), OUT_T4)

cat(sprintf("\n[04] Wrote %s  +  %s\n", basename(OUT_T3), basename(OUT_T4)))
cat("[04] Done.\n")
