# Stage 3: descriptive tables + stepped OLS

source(here::here("00_code", "00_helpers", "_helpers.R"))

IN_RDS       <- file.path(PROC_DIR, "analysis_ready.rds")
OUT_TAB1     <- file.path(TAB_DIR, "table1_descriptives.csv")
OUT_TAB2     <- file.path(TAB_DIR, "table2_regressions.txt")
stopifnot(file.exists(IN_RDS))

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(broom)
})

# ----- 1. load + restrict to BA holders -------------------------------------
d  <- as.data.table(readRDS(IN_RDS))
ba <- d[samp_has_ba == 1L]
message(sprintf("[03] All:%d  BA-only:%d  with-AFQT:%d",
                nrow(d), nrow(ba), sum(!is.na(ba$ability_afqt_pctile))))

# ----- 2. TABLE 1: descriptives split by transfer ---------------------------
race_lbl <- c("1"="Black","2"="Hispanic","3"="Mixed","4"="Non-B Non-H")
ba[, race_lbl := race_lbl[as.character(dem_race)]]
ba[, sex_lbl  := ifelse(dem_female == 1L, "Female", "Male")]

vars_num <- c("ability_afqt_pctile", "ability_hs_gpa",
              "ses_fam_income_earliest",
              "ses_father_ed", "ses_mother_ed", "ses_max_parent_ed",
              "ses_first_gen", "geo_rural_age12", "geo_msa_age12",
              "out_wks_since_age20", "out_wks_employed",
              "out_wks_unemp_strict", "out_wks_olf",
              "out_wks_observed", "out_employment_rate",
              "psych_behav_prob_1997", "psych_mental_health_2000",
              "psych_optimism_1997")

mean_sd <- function(x) {
  x <- x[!is.na(x)]; if (!length(x)) return(c(mean=NA, sd=NA, n=0))
  c(mean=mean(x), sd=sd(x), n=length(x))
}
tab1 <- lapply(vars_num, function(v) {
  s_all <- mean_sd(ba[[v]])
  s_ctl <- mean_sd(ba[trt_transfer == 0L][[v]])
  s_trt <- mean_sd(ba[trt_transfer == 1L][[v]])
  data.table(variable      = v,
             mean_all      = round(s_all["mean"], 3),
             mean_nontrans = round(s_ctl["mean"], 3),
             mean_transfer = round(s_trt["mean"], 3),
             diff          = round(s_trt["mean"] - s_ctl["mean"], 3),
             sd_all        = round(s_all["sd"],   3),
             n_all         = s_all["n"])
}) |> rbindlist()
tab1[, p_value := sapply(variable, function(v) {
  x0 <- ba[trt_transfer == 0L][[v]]; x1 <- ba[trt_transfer == 1L][[v]]
  if (sum(!is.na(x0)) < 2 || sum(!is.na(x1)) < 2) NA_real_ else
    tryCatch(t.test(x0, x1)$p.value, error = function(e) NA_real_)
})]
cat("\nTable 1 -- Means by transfer status (BA holders):\n")
print(tab1)
fwrite(tab1, OUT_TAB1)

# ----- 3. TABLE 2: stepped OLS (7 models) -----------------------------------
ba[, log_cum_wks  := log(out_wks_since_age20 + 1)]
ba[, log_fam_inc  := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f       := factor(dem_race)]
ba[, region_f     := factor(ses_region_1997)]
ba[, sex_f        := factor(dem_female)]
ba[, msa_age12_f  := factor(geo_msa_age12)]

specs <- list(
  M1_raw       = "~ trt_transfer",
  M2_ability   = "~ trt_transfer + ability_afqt_pctile + ability_hs_gpa",
  M3_demogr    = "~ trt_transfer + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f",
  M4_ses_inc   = "~ trt_transfer + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc",
  M5_psych     = "~ trt_transfer + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997 + psych_mental_health_2000",
  M6_parentEd  = "~ trt_transfer + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997 + psych_mental_health_2000 + ses_max_parent_ed",
  M7_geog_a12  = "~ trt_transfer + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997 + psych_mental_health_2000 + ses_max_parent_ed + geo_rural_age12 + msa_age12_f"
)

run_specs <- function(y, label) {
  cat(sprintf("\n----- DV: %s (%s) -----\n", y, label))
  res <- lapply(specs, function(rhs) lm(as.formula(paste(y, rhs)), data = ba))
  for (nm in names(res)) {
    s  <- summary(res[[nm]]); co <- s$coefficients
    if ("trt_transfer" %in% rownames(co)) {
      r <- co["trt_transfer", ]
      cat(sprintf("  %-15s beta = %+8.4f  SE=%.4f  t=%5.2f  p=%.4f  N=%d  R2=%.3f\n",
          nm, r["Estimate"], r["Std. Error"], r["t value"],
          r["Pr(>|t|)"], length(res[[nm]]$residuals), s$r.squared))
    }
  }
  invisible(res)
}

sink(OUT_TAB2, split = TRUE)
cat("===========================================================\n")
cat(" Transfer Penalty (NLSY97 BA holders, merged extracts)  M1-M7\n")
cat("===========================================================\n")
cat("M1: bivariate              | M2: + AFQT/GPA       (Miller mismatch)\n")
cat("M3: + sex/race/region      | M4: + log(family income)\n")
cat("M5: + psych                | M6: + parent education (NEW)\n")
cat("M7: + geography age 12 (NEW)\n\n")

run_specs("out_wks_unemp_strict", "weeks unemployed, lifetime")
run_specs("out_employment_rate",  "share of obs weeks employed")
run_specs("log_cum_wks",          "log(cumulative weeks worked + 1)")

# ----- 4. INTERACTIONS: low-SES, first-gen ----------------------------------
med_inc <- median(ba$ses_fam_income_earliest, na.rm = TRUE)
ba[, dem_low_ses := as.integer(ses_fam_income_earliest < med_inc)]

cat("\n===========================================================\n")
cat(" Heterogeneity by family income (above/below median) \n")
cat("===========================================================\n")
cat(sprintf("Median baseline family income = $%.0f\n\n", med_inc))
m_h1 <- lm(out_wks_unemp_strict ~ trt_transfer * dem_low_ses
            + ability_afqt_pctile + ability_hs_gpa
            + sex_f + race_f + region_f
            + psych_behav_prob_1997 + psych_mental_health_2000
            + ses_max_parent_ed,
            data = ba)
print(broom::tidy(m_h1) |>
      filter(grepl("trt_transfer|dem_low_ses|max_parent", term)) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("\nKey: trt_transfer:dem_low_ses > 0 = low-SES transfers face EXTRA penalty\n")

cat("\n===========================================================\n")
cat(" Heterogeneity by FIRST-GENERATION status (NEW)\n")
cat("===========================================================\n")
m_h2 <- lm(out_wks_unemp_strict ~ trt_transfer * ses_first_gen
            + ability_afqt_pctile + ability_hs_gpa
            + sex_f + race_f + region_f
            + log_fam_inc
            + psych_behav_prob_1997 + psych_mental_health_2000,
            data = ba)
print(broom::tidy(m_h2) |>
      filter(grepl("trt_transfer|first_gen", term)) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("\nKey: trt_transfer:ses_first_gen > 0 = first-gen transfers face EXTRA penalty\n")
cat("     (= NLSY's most direct test of the parental-information mechanism)\n")

# log-wage version of the same
ba[, log_hourly_proxy := log(out_employment_rate + 0.01)]   # NOT real wage; for shape check
sink()

cat(sprintf("\n[03] Wrote %s\n", basename(OUT_TAB1)))
cat(sprintf("[03] Wrote %s\n", basename(OUT_TAB2)))
cat("[03] Done.\n")
