# Who survives to complete-case?

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T38  <- file.path(TAB_DIR, "table38_missingness.txt")

d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]

# Define complete-case indicator: T=1 if BA holder is in M7 complete-case sample
keep_vars <- c("log_hourly", "trt_transfer",
               "ability_afqt_pctile", "ability_hs_gpa",
               "dem_female", "dem_race", "ses_region_1997",
               "ses_fam_income_earliest", "psych_behav_prob_1997",
               "ses_max_parent_ed", "geo_rural_age12", "geo_msa_age12",
               "hourly_year")
ba[, in_cc := as.integer(complete.cases(ba[, ..keep_vars]))]

cat("\n=================================================================\n")
cat(" MISSINGNESS DIAGNOSTIC: Who survives to complete-case (N=740)?\n")
cat("=================================================================\n\n")
cat(sprintf("BA holders total      : %d\n", nrow(ba)))
cat(sprintf("Complete-case sample  : %d  (%.1f%%)\n",
            sum(ba$in_cc), 100 * mean(ba$in_cc)))
cat(sprintf("Dropped due to missingness: %d  (%.1f%%)\n\n",
            sum(ba$in_cc == 0L), 100 * mean(ba$in_cc == 0L)))

# Compare means by complete-case status
compare_var <- function(varname, label) {
  v <- ba[[varname]]
  if (is.numeric(v) || is.integer(v)) {
    m_cc <- mean(v[ba$in_cc == 1L], na.rm = TRUE)
    m_no <- mean(v[ba$in_cc == 0L], na.rm = TRUE)
    sd_cc <- sd(v[ba$in_cc == 1L], na.rm = TRUE)
    smd <- (m_cc - m_no) / sd_cc
    data.table(variable = label,
               in_cc = round(m_cc, 3),
               not_in_cc = round(m_no, 3),
               diff = round(m_cc - m_no, 3),
               std_diff = round(smd, 3))
  } else NULL
}

out <- rbindlist(list(
  compare_var("trt_transfer",                "Transfer share"),
  compare_var("ability_afqt_pctile",         "AFQT percentile"),
  compare_var("ability_hs_gpa",              "HS GPA"),
  compare_var("dem_female",                  "Female share"),
  compare_var("ses_fam_income_earliest",     "Family income (1997 $)"),
  compare_var("ses_max_parent_ed",           "Max parent ed (years)"),
  compare_var("psych_behav_prob_1997",       "Achenbach 1997 score"),
  compare_var("geo_rural_age12",             "Rural at age 12"),
  compare_var("log_hourly",                  "Log hourly wage")
), fill = TRUE)

cat("--- COVARIATE MEANS by complete-case status ---\n\n")
print(out, row.names = FALSE)

# Probability of being in complete case as function of transfer status
cat("\n--- LPM: Pr(in_cc) ~ transfer + ability + ses ---\n")
m_cc <- lm(in_cc ~ trt_transfer + ability_afqt_pctile + ability_hs_gpa +
                    factor(dem_female) + factor(dem_race),
           data = ba)
co <- summary(m_cc)$coefficients
cat(sprintf("  Transfer coefficient : %+.4f  (SE %.4f, p %.3f)\n",
            co["trt_transfer", "Estimate"],
            co["trt_transfer", "Std. Error"],
            co["trt_transfer", "Pr(>|t|)"]))
cat(sprintf("  AFQT coefficient     : %+.4f  (SE %.4f, p %.3f)\n",
            co["ability_afqt_pctile", "Estimate"],
            co["ability_afqt_pctile", "Std. Error"],
            co["ability_afqt_pctile", "Pr(>|t|)"]))
cat(sprintf("  HS GPA coefficient   : %+.4f  (SE %.4f, p %.3f)\n",
            co["ability_hs_gpa", "Estimate"],
            co["ability_hs_gpa", "Std. Error"],
            co["ability_hs_gpa", "Pr(>|t|)"]))

# Save
sink(OUT_T38, split = FALSE)
cat("=================================================================\n")
cat(" MISSINGNESS DIAGNOSTIC: Who survives to complete-case (N=740)?\n")
cat("=================================================================\n\n")
cat(sprintf("BA holders total      : %d\n", nrow(ba)))
cat(sprintf("Complete-case sample  : %d  (%.1f%%)\n",
            sum(ba$in_cc), 100 * mean(ba$in_cc)))
cat(sprintf("Dropped due to missingness: %d  (%.1f%%)\n\n",
            sum(ba$in_cc == 0L), 100 * mean(ba$in_cc == 0L)))
cat("--- COVARIATE MEANS by complete-case status ---\n\n")
print(out, row.names = FALSE)
cat(sprintf("\nTransfer share in cc: %.3f, not in cc: %.3f, diff = %+.3f\n",
            out[variable == "Transfer share", in_cc],
            out[variable == "Transfer share", not_in_cc],
            out[variable == "Transfer share", diff]))
sink()

cat(sprintf("\n[22] Wrote %s\n", basename(OUT_T38)))
cat("[22] Done.\n")
