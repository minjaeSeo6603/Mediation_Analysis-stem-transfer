# Stage 18: Major as bad control diagnostic

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T30  <- file.path(TAB_DIR,
                       "table30_major_endogeneity.txt")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# ----- 1. data prep --------------------------------------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)

# Most recent major
maj_cols <- grep("^YSCH-21300-COD", names(d_raw), value = TRUE)
maj_cols <- maj_cols[order(year_from_colname(maj_cols), decreasing = TRUE)]
maj_m    <- as.matrix(d_raw[, ..maj_cols])
last_major <- apply(maj_m, 1L, function(x){
  v <- x[!is.na(x) & x != 999]; if (length(v)) v[1] else NA_integer_
})
last_major_grp <- cip_to_group(last_major)
STEM_CODES <- c(11, 14, 15, 26, 27, 28, 29, 40, 41)
is_stem <- as.integer(last_major %in% STEM_CODES)
is_stem[is.na(last_major)] <- NA
high_pay_major <- as.integer(last_major_grp %in% c(1L, 2L, 3L))
high_pay_major[is.na(last_major_grp)] <- NA

maj_dt <- data.table(id_pubid = d_raw$PUBID_1997,
                     last_major = last_major,
                     last_major_grp = last_major_grp,
                     is_stem = is_stem,
                     high_pay_major = high_pay_major)
d <- merge(d, maj_dt, by = "id_pubid", all.x = TRUE)

ba <- d[samp_has_ba == 1L]
ba[, log_fam_inc   := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f        := factor(dem_race)]
ba[, region_f      := factor(ses_region_age12)]
ba[, sex_f         := factor(dem_female)]
ba[, hourly_year_f := factor(hourly_year)]
ba[, major_grp_f   := factor(last_major_grp)]

# ----- 2. one common complete-case sample for A/B/C/D ---------------------
keep_vars <- c("log_hourly","trt_transfer","hourly_year",
               "ability_afqt_pctile","ability_hs_gpa",
               "dem_female","dem_race","ses_region_age12","log_fam_inc",
               "psych_behav_prob_1997","ses_max_parent_ed",
               "last_major_grp","is_stem")
cc <- ba[complete.cases(ba[, ..keep_vars])]
cc[, race_f        := factor(dem_race)]
cc[, region_f      := factor(ses_region_age12)]
cc[, sex_f         := factor(dem_female)]
cc[, hourly_year_f := factor(hourly_year)]
cc[, major_grp_f   := factor(last_major_grp)]

# ----- 3. fit four specs on identical N -----------------------------------
base_rhs <- "trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997 + ses_max_parent_ed"

m_A <- lm(as.formula(paste("log_hourly ~", base_rhs)),                       data = cc)
m_B <- lm(as.formula(paste("log_hourly ~", base_rhs, "+ major_grp_f")),      data = cc)
m_C <- lm(as.formula(paste("log_hourly ~", base_rhs, "+ is_stem")),          data = cc)
m_D <- lm(as.formula(paste("log_hourly ~ trt_transfer * is_stem +",
                            sub("trt_transfer \\+ ", "", base_rhs))),       data = cc)

extract <- function(m, term = "trt_transfer") {
  s <- summary(m)$coefficients
  if (term %in% rownames(s)) s[term, c("Estimate","Std. Error","Pr(>|t|)")]
  else c(NA_real_, NA_real_, NA_real_)
}
res_T  <- sapply(list(A = m_A, B = m_B, C = m_C, D = m_D), extract, "trt_transfer")
res_TS <- sapply(list(D = m_D), extract, "trt_transfer:is_stem")
n_used <- sapply(list(A = m_A, B = m_B, C = m_C, D = m_D),
                 function(m) length(m$residuals))

# ----- 4. report -----------------------------------------------------------
sink(OUT_T30, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 18: Major-as-control vs Major-as-outcome diagnostic\n")
cat("=================================================================\n\n")
cat(sprintf("Common complete-case sample: N = %d\n", nrow(cc)))
cat(sprintf("  of which transfer (T=1)   : %d (%.1f%%)\n",
            sum(cc$trt_transfer == 1L),
            100*mean(cc$trt_transfer)))
cat(sprintf("  STEM rate (overall)       : %.1f%%\n",
            100*mean(cc$is_stem)))
cat(sprintf("  STEM rate among transfers : %.1f%%\n",
            100*mean(cc$is_stem[cc$trt_transfer == 1L])))
cat(sprintf("  STEM rate among non-trans : %.1f%%\n\n",
            100*mean(cc$is_stem[cc$trt_transfer == 0L])))

fte_2024 <- median(exp(cc$log_hourly), na.rm = TRUE) * 2080

cat("--- Side-by-side: beta(transfer) on log wage, identical sample ---\n\n")
cat(sprintf("%-30s %12s %10s %8s %10s\n",
            "Spec","beta_log","SE","p","approx $/yr"))
spec_labels <- c(
  A = "A: no major control",
  B = "B: + 7 major-group FE",
  C = "C: + STEM dummy alone",
  D = "D: + STEM dummy + interaction"
)
for (k in c("A","B","C","D")) {
  cat(sprintf("%-30s %+12.4f %10.4f %8.3f %+10.0f\n",
              spec_labels[k],
              res_T["Estimate", k], res_T["Std. Error", k],
              res_T["Pr(>|t|)", k],
              res_T["Estimate", k] * fte_2024))
}

# Spec D extra row: STEM-shield interaction
cat(sprintf("\n  Spec D (T x STEM)         : beta = %+.4f (SE %.4f, p %.3f)\n",
            res_TS["Estimate", "D"], res_TS["Std. Error", "D"],
            res_TS["Pr(>|t|)", "D"]))

# ----- 5. coefficient deltas vs Spec A ------------------------------------
cat("\n--- DELTA: how much does beta(transfer) shift relative to Spec A? ---\n")
delta_B <- res_T["Estimate","B"] - res_T["Estimate","A"]
delta_C <- res_T["Estimate","C"] - res_T["Estimate","A"]
cat(sprintf("  B - A (adding 7 major FE)     : %+.4f log-points = %+.0f $/yr\n",
            delta_B, delta_B * fte_2024))
cat(sprintf("  C - A (adding STEM dummy)     : %+.4f log-points = %+.0f $/yr\n",
            delta_C, delta_C * fte_2024))
cat("\nIf delta is large and positive (penalty shrinks toward zero), the\n")
cat("transfer wage gap operates partly through major sorting. If delta is\n")
cat("near zero, the penalty is INDEPENDENT of major channel.\n")
cat("\nCAVEAT (Altonji-Blom-Meghir 2012): conditioning on major induces\n")
cat("collider bias if motivation/network/preferences (unobserved) affect\n")
cat("BOTH major choice AND wages. The delta is descriptive, not a causal\n")
cat("decomposition.\n")

# ----- 6. Heckman cross-check: does Achenbach predict high-pay major? -----
cat("\n--- Heckman channel: does pre-treatment behavior predict major? ---\n\n")
hp_dt <- ba[!is.na(high_pay_major) &
            !is.na(psych_behav_prob_1997) &
            !is.na(ability_afqt_pctile)]
m_E <- lm(high_pay_major ~ psych_behav_prob_1997 + ability_afqt_pctile +
                           ability_hs_gpa + sex_f + race_f + region_f +
                           log_fam_inc + ses_max_parent_ed,
          data = hp_dt)
print(broom::tidy(m_E) |>
      filter(term %in% c("psych_behav_prob_1997","ability_afqt_pctile",
                          "ability_hs_gpa","ses_max_parent_ed")) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
co_ach <- summary(m_E)$coefficients["psych_behav_prob_1997", ]
cat(sprintf("\n  Achenbach 1997 -> Pr(high-pay major):\n"))
cat(sprintf("    beta = %+.4f (SE %.4f, p %.3f)\n",
            co_ach["Estimate"], co_ach["Std. Error"], co_ach["Pr(>|t|)"]))
cat("\n  Higher Achenbach (more behavioral problems at age 12-17) SHOULD\n")
cat("  predict less likely to enter STEM/Bus/Health (negative coefficient)\n")
cat("  if non-cognitive skills sort respondents into demanding majors.\n")
cat("  This is the Heckman channel for major selection (ABM 2012).\n")

# ----- 7. summary statement ------------------------------------------------
cat("\n=================================================================\n")
cat(" SUMMARY: Major as control or outcome?\n")
cat("=================================================================\n")
absA <- abs(res_T["Estimate","A"])
absB <- abs(res_T["Estimate","B"])
shrinkB <- 100 * (absA - absB) / absA
cat(sprintf("\n  Spec A (no major)       : beta = %+.4f  (~ %+.0f $/yr)\n",
            res_T["Estimate","A"], res_T["Estimate","A"] * fte_2024))
cat(sprintf("  Spec B (+ major FE)     : beta = %+.4f  (~ %+.0f $/yr)\n",
            res_T["Estimate","B"], res_T["Estimate","B"] * fte_2024))
cat(sprintf("  |beta| shrinks by         : %+.1f%% when major FE is added\n",
            shrinkB))
cat("\n  Interpretation depends on the timing of major declaration:\n")
cat("    - If major is post-treatment (most NLSY97 BA holders), then\n")
cat("      Spec B is conditioning on a MEDIATOR. Spec A captures the\n")
cat("      TOTAL transfer effect (the policy-relevant quantity).\n")
cat("    - The shrinkage from A to B is suggestive of a major-sorting\n")
cat("      channel, but not identified causally (ABM 2012 collider).\n")
cat("\n  Recommended primary spec: A (no major control).\n")
cat("  Report B as a within-major descriptive comparison only.\n")
sink()

cat(sprintf("\n[18] Wrote %s\n", basename(OUT_T30)))
cat("[18] Done.\n")
