# Stage 5: Does mental health mediate the

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T5   <- file.path(TAB_DIR, "table5_mental_health.txt")
OUT_T6   <- file.path(TAB_DIR, "table6_mediation.csv")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# ----- 1. load + build CPI-deflated wage (helper) ---------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]

# regression-ready transformations
ba[, log_fam_inc   := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f        := factor(dem_race)]
ba[, region_f      := factor(ses_region_1997)]
ba[, sex_f         := factor(dem_female)]
ba[, hourly_year_f := factor(hourly_year)]

sink(OUT_T5, split = TRUE)
cat("=================================================================\n")
cat(" Mental Health and the Transfer Earnings Penalty (NLSY97)\n")
cat("=================================================================\n")
cat(sprintf("DV         : log(hourly wage, 2024 dollars)\n"))
cat(sprintf("Sample     : NLSY97 BA holders (samp_has_ba == 1)\n"))
cat(sprintf("Main MH var: psych_mhi5_2004  (5-20, higher = better)\n"))
cat(sprintf("Robustness : psych_mhi5_2006, psych_mhi5_2008, psych_mental_health_2000\n\n"))

# ----- EVIDENCE 1: Does mental health predict earnings? ---------------------
e1 <- lm(log_hourly ~ psych_mhi5_2004 + ability_afqt_pctile +
                      ability_hs_gpa + sex_f + race_f + region_f +
                      hourly_year_f,
         data = ba)
b_mh <- summary(e1)$coefficients["psych_mhi5_2004", ]
cat("--- EVIDENCE 1: Does MHI-5 2004 predict earnings? ---\n")
cat(sprintf("  beta(MHI-5 2004) = %+.4f  (SE=%.4f, p=%.4f, N=%d)\n",
            b_mh["Estimate"], b_mh["Std. Error"], b_mh["Pr(>|t|)"],
            length(e1$residuals)))
cat(sprintf("  Interpretation: each 1-point higher MHI-5 score\n"))
cat(sprintf("    -> %+.1f%% higher hourly wage (controlling for ability + demog + year)\n",
            100 * b_mh["Estimate"]))
cat("  Positive significant -> mental health DOES matter for wages.\n\n")

# ----- EVIDENCE 2: Do transfers have lower mental health? -------------------
e2 <- lm(psych_mhi5_2004 ~ trt_transfer + ability_afqt_pctile +
                            ability_hs_gpa + sex_f + race_f + region_f,
         data = ba)
b_t2 <- summary(e2)$coefficients["trt_transfer", ]
cat("--- EVIDENCE 2: Do transfers have lower MHI-5 2004 (treatment effect)? ---\n")
cat(sprintf("  beta(transfer on MHI-5 2004) = %+.4f  (SE=%.4f, p=%.4f, N=%d)\n",
            b_t2["Estimate"], b_t2["Std. Error"], b_t2["Pr(>|t|)"],
            length(e2$residuals)))
cat(sprintf("  Interpretation: transfers' MHI-5 2004 differs by %+.2f points\n",
            b_t2["Estimate"]))
cat("  Negative + significant -> evidence transfer worsens mental health.\n\n")

# ----- EVIDENCE 3: Decompose -- Achenbach (confounder) vs MHI-5 (mediator) -
specs5 <- list(
  M4_no_psych        = "log_hourly ~ trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc",
  M5a_achenbach_only = "log_hourly ~ trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997",
  M5b_mhi2004_only   = "log_hourly ~ trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_mhi5_2004",
  M5c_both           = "log_hourly ~ trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997 + psych_mhi5_2004"
)
ms <- lapply(specs5, function(f) lm(as.formula(f), data = ba))
beta_t5 <- sapply(ms, function(m) {
  s <- summary(m)$coefficients
  if ("trt_transfer" %in% rownames(s)) s["trt_transfer", c("Estimate","Std. Error","Pr(>|t|)")]
  else c(NA, NA, NA)
})
n_used5 <- sapply(ms, function(m) length(m$residuals))

cat("--- EVIDENCE 3: Confounder vs Mediator decomposition ---\n")
cat("  M4   = no psych\n")
cat("  M5a  = + Achenbach 1997   (pre-treatment CONFOUNDER, age 12-17)\n")
cat("  M5b  = + MHI-5 2004        (post-treatment MEDIATOR,  age 20-24)\n")
cat("  M5c  = + both\n\n")
cat(sprintf("  %-22s %12s %12s %12s %8s\n", "Spec", "beta_log", "SE", "p", "N"))
for (m in names(specs5))
  cat(sprintf("  %-22s %+12.4f %12.4f %12.4f %8d\n",
              m, beta_t5["Estimate", m], beta_t5["Std. Error", m],
              beta_t5["Pr(>|t|)", m], n_used5[m]))
delta_achenbach <- beta_t5["Estimate","M4_no_psych"] - beta_t5["Estimate","M5a_achenbach_only"]
delta_mhi2004   <- beta_t5["Estimate","M4_no_psych"] - beta_t5["Estimate","M5b_mhi2004_only"]
delta_added_mhi <- beta_t5["Estimate","M5a_achenbach_only"] - beta_t5["Estimate","M5c_both"]
cat(sprintf("\n  Coefficient shift, Achenbach alone (M4 -> M5a): %+.4f log-points\n",  delta_achenbach))
cat(sprintf("  Coefficient shift, MHI-5 2004 alone (M4 -> M5b): %+.4f log-points\n", delta_mhi2004))
cat(sprintf("  Incremental shift, MHI on top of Achenbach (M5a -> M5c): %+.4f log-points\n",
            delta_added_mhi))
cat("  -> Incremental shift on top of Achenbach is the cleanest test of\n")
cat("     mediation: it isolates the post-treatment MH channel net of\n")
cat("     the pre-treatment behavioral confounder.\n\n")

# ----- EVIDENCE 4: MEDIATION analysis (Baron-Kenny) ------------------------
# Total effect c  = beta(transfer) without MHI 2004    (M5a, with Achenbach)
# Direct effect c'= beta(transfer) with    MHI 2004    (M5c, with both)
# Indirect (mediated by MHI 2004) = c - c'
# % mediated      = (c - c') / c
total_eff   <- beta_t5["Estimate", "M5a_achenbach_only"]
direct_eff  <- beta_t5["Estimate", "M5c_both"]
indirect    <- total_eff - direct_eff
pct_med     <- if (total_eff != 0) indirect / total_eff else NA_real_

cat("--- EVIDENCE 4: Baron-Kenny mediation via MHI-5 2004 ---\n")
cat("    (Net of pre-treatment confounder Achenbach 1997)\n\n")
cat(sprintf("  Total c  (M5a, ach. only)  = %+.4f log-points (~ %+.1f%% wage)\n",
            total_eff, 100*total_eff))
cat(sprintf("  Direct c'(M5c, ach.+MHI)   = %+.4f log-points (~ %+.1f%% wage)\n",
            direct_eff, 100*direct_eff))
cat(sprintf("  Indirect c - c'            = %+.4f log-points\n", indirect))
cat(sprintf("  Mediation share via MHI-5 2004 = %+.1f%% of penalty\n",
            100 * pct_med))
cat("\n  Sign convention: positive % = mediation reduces |penalty| in expected\n")
cat("  direction. Caveat: OLS-correlational, not causal absent IV for MH.\n\n")

# ----- ROBUSTNESS panel: 2006, 2008, plus original 2000 ---------------------
robust_panel <- function(mh_var, lbl) {
  if (!mh_var %in% names(ba)) return(NULL)
  fA <- as.formula(paste("log_hourly ~ trt_transfer + hourly_year_f +",
                          "ability_afqt_pctile + ability_hs_gpa +",
                          "sex_f + race_f + region_f + log_fam_inc +",
                          "psych_behav_prob_1997"))
  fB <- as.formula(paste("log_hourly ~ trt_transfer + hourly_year_f +",
                          "ability_afqt_pctile + ability_hs_gpa +",
                          "sex_f + race_f + region_f + log_fam_inc +",
                          "psych_behav_prob_1997 +", mh_var))
  mA <- lm(fA, data = ba); mB <- lm(fB, data = ba)
  cA <- coef(mA)["trt_transfer"];  cB <- coef(mB)["trt_transfer"]
  share <- (cA - cB) / cA
  data.table(mh_measure = lbl,
             total_c   = cA,
             direct_cp = cB,
             indirect  = cA - cB,
             pct_med   = share,
             N         = length(mB$residuals))
}
cat("--- ROBUSTNESS: mediation share by alternative MH timing ---\n")
robust <- rbind(
  robust_panel("psych_mhi5_2004",          "MHI-5 2004 (main, age 20-24)"),
  robust_panel("psych_mhi5_2006",          "MHI-5 2006 (age 22-26)"),
  robust_panel("psych_mhi5_2008",          "MHI-5 2008 (age 24-28)"),
  robust_panel("psych_mental_health_2000", "MH 2000   (orig, age 16-20)")
)
print(robust[, .(mh_measure,
                 total_c   = round(total_c,   4),
                 direct_cp = round(direct_cp, 4),
                 indirect  = round(indirect,  4),
                 pct_med   = sprintf("%.1f%%", 100*pct_med),
                 N)])

# ----- EVIDENCE 5: Heterogeneity by baseline MHI-5 2004 --------------------
median_mh <- median(ba$psych_mhi5_2004, na.rm = TRUE)
ba[, low_mhi5_2004 := as.integer(psych_mhi5_2004 < median_mh)]
e5 <- lm(log_hourly ~ trt_transfer * low_mhi5_2004 + hourly_year_f +
                      ability_afqt_pctile + ability_hs_gpa +
                      sex_f + race_f + region_f + log_fam_inc,
         data = ba)
cat("\n--- EVIDENCE 5: Does the transfer penalty depend on baseline MHI-5 2004? ---\n")
cat(sprintf("  Median MHI-5 2004 in BA sample = %.1f (cut: low_mhi5_2004 = MHI < median)\n",
            median_mh))
print(broom::tidy(e5) |>
      filter(term %in% c("trt_transfer","low_mhi5_2004",
                         "trt_transfer:low_mhi5_2004")) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("\n  > 0 on trt_transfer:low_mhi5_2004 = low-MH transfers face EXTRA penalty.\n")

# ----- TIMING NOTE ----------------------------------------------------------
cat("\n--- TIMING NOTE for identification ---\n")
ages_2004 <- 2004 - ba$dem_birth_year
cat(sprintf("  In 2004 (when MHI-5 was measured), BA-holders' age range:\n"))
cat(sprintf("    min=%d, median=%d, max=%d  (cohort born %d-%d)\n",
            min(ages_2004, na.rm=TRUE), median(ages_2004, na.rm=TRUE),
            max(ages_2004, na.rm=TRUE),
            min(ba$dem_birth_year, na.rm=TRUE), max(ba$dem_birth_year, na.rm=TRUE)))
cat("  Most college transfer decisions happen at age 19-21. By 2004,\n")
cat("  ALL respondents are post-transfer-decision and most are post-BA.\n")
cat("  This gives a clean post-treatment mental health window.\n")
sink()

# ----- save mediation table -------------------------------------------------
fwrite(rbind(
  data.table(metric    = c("Total effect (M5a, with Achenbach only)",
                            "Direct effect (M5c, +MHI 2004)",
                            "Indirect (mediated by MHI 2004)",
                            "% mediated by MHI-5 2004"),
             log_pts          = c(total_eff, direct_eff, indirect, NA),
             approx_pct_wage  = c(100*total_eff, 100*direct_eff, 100*indirect, NA),
             share            = c(NA, NA, NA, 100*pct_med)),
  data.table(metric           = paste("Robustness:", robust$mh_measure),
             log_pts          = robust$indirect,
             approx_pct_wage  = 100 * robust$indirect,
             share            = 100 * robust$pct_med)
), OUT_T6)

cat(sprintf("\n[05] Wrote %s\n", basename(OUT_T5)))
cat(sprintf("[05] Wrote %s\n", basename(OUT_T6)))
cat("[05] Done.\n")
