# Stage 10: Propensity Score Matching

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom",
                  "MatchIt","cobalt","Matching","rbounds","ggplot2"))

# ----- 0. paths -------------------------------------------------------------
ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T14  <- file.path(TAB_DIR, "table14_psm_main.txt")
OUT_T15  <- file.path(TAB_DIR, "table15_psm_balance.csv")
FIG_DENS <- file.path(FIG_DIR, "fig_psm_density.pdf")
FIG_LOVE <- file.path(FIG_DIR, "fig_psm_loveplot.pdf")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# STEP 1.  Build complete-case analytic sample
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]

# log + factor preps
ba[, log_fam_inc       := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f            := factor(dem_race)]
ba[, region_age12_f    := factor(ses_region_age12)]
ba[, msa_age12_f       := factor(geo_msa_age12)]
ba[, sex_f             := factor(dem_female)]

# the variables we need for matching + outcome
psm_vars <- c(
  # outcomes
  "log_hourly", "out_wks_unemp_strict", "hourly_year",
  # treatment
  "trt_transfer",
  # covariates that go into the propensity score (Achenbach only;
  # MH 2000 dropped due to borderline post-treatment timing)
  "ability_afqt_pctile", "ability_hs_gpa",
  "dem_female", "dem_race", "dem_birth_year",
  "log_fam_inc", "ses_max_parent_ed", "ses_first_gen",
  "geo_rural_age12", "geo_msa_age12", "ses_region_age12",
  "psych_behav_prob_1997"
)
cc <- ba[complete.cases(ba[, ..psm_vars])]
cc[, race_f         := factor(dem_race)]
cc[, region_age12_f := factor(ses_region_age12)]
cc[, msa_age12_f    := factor(geo_msa_age12)]
cc[, sex_f          := factor(dem_female)]
cc[, hourly_year_f  := factor(hourly_year)]

cat("\n========== STAGE 10: PSM ANALYSIS ==========\n")
cat(sprintf("BA holders                  : %d\n", nrow(ba)))
cat(sprintf("Complete-case PSM sample (N): %d\n", nrow(cc)))
cat(sprintf("  of which transfer (T=1)   : %d\n",
            sum(cc$trt_transfer == 1L, na.rm = TRUE)))
cat(sprintf("  of which non-transfer (T=0): %d\n",
            sum(cc$trt_transfer == 0L, na.rm = TRUE)))

# STEP 2.  Logit propensity score
ps_formula <- trt_transfer ~ ability_afqt_pctile + I(ability_afqt_pctile^2) +
                              ability_hs_gpa +
                              sex_f + race_f + dem_birth_year +
                              log_fam_inc + ses_max_parent_ed + ses_first_gen +
                              geo_rural_age12 + msa_age12_f + region_age12_f +
                              psych_behav_prob_1997

ps_logit <- glm(ps_formula, data = cc, family = binomial(link = "logit"))
cc[, pscore := predict(ps_logit, type = "response")]
cc[, logit_p := log(pscore / (1 - pscore))]

cat("\n--- Logit propensity-score model summary ---\n")
print(broom::tidy(ps_logit) |> mutate(across(where(is.numeric), \(x) round(x,4))))
cat(sprintf("\nMcFadden pseudo-R^2: %.3f\n",
            1 - ps_logit$deviance / ps_logit$null.deviance))

# STEP 3.  Common support diagnostic
cs_summary <- cc[, .(min = min(pscore), q25 = quantile(pscore, 0.25),
                     median = median(pscore), q75 = quantile(pscore, 0.75),
                     max = max(pscore)),
                  by = .(trt_transfer)][order(trt_transfer)]
cat("\n--- Common support: propensity score by group ---\n")
print(cs_summary[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])

# overlap region
overlap_min <- max(min(cc$pscore[cc$trt_transfer == 1L]),
                   min(cc$pscore[cc$trt_transfer == 0L]))
overlap_max <- min(max(cc$pscore[cc$trt_transfer == 1L]),
                   max(cc$pscore[cc$trt_transfer == 0L]))
cat(sprintf("Common support region: [%.3f, %.3f]\n", overlap_min, overlap_max))
cc[, in_support := as.integer(pscore >= overlap_min & pscore <= overlap_max)]
cat(sprintf("Sample after common-support trim: %d (%.1f%% retained)\n",
            sum(cc$in_support == 1L),
            100 * sum(cc$in_support == 1L) / nrow(cc)))

# density plot
suppressMessages({
  pdf(FIG_DENS, width = 8, height = 5)
  on.exit(if (dev.cur() > 1L) dev.off(), add = TRUE)
  print(
    ggplot2::ggplot(cc, ggplot2::aes(x = pscore,
                                     fill = factor(trt_transfer))) +
      ggplot2::geom_density(alpha = 0.45) +
      ggplot2::labs(title = "Propensity score densities by treatment",
                    x = "Propensity score (P(transfer | X))",
                    y = "Density",
                    fill = "Transfer") +
      ggplot2::theme_minimal()
  )
  dev.off()
})
cat(sprintf("[10] Wrote %s\n", basename(FIG_DENS)))

# STEP 4.  PRIMARY MATCHING -- 1:1 nearest neighbor with caliper 0.2 SD
cat("\n--- PRIMARY MATCHING: 1:1 NN with replacement, caliper = 0.2 SD ---\n")
m1 <- MatchIt::matchit(ps_formula, data = cc,
                       method   = "nearest",
                       distance = "glm",          # = our logit
                       caliper  = 0.2,            # in SD of logit(p)
                       std.caliper = TRUE,
                       replace  = TRUE,
                       ratio    = 1)
print(summary(m1)$nn)

# STEP 5.  Balance diagnostics
cat("\n--- BALANCE: standardized mean diffs (pre vs post matching) ---\n")
bt <- cobalt::bal.tab(m1, un = TRUE, m.threshold = 0.10,
                      v.threshold = 2.0)
print(bt)

# Love plot
suppressMessages({
  pdf(FIG_LOVE, width = 8, height = 6)
  print(cobalt::love.plot(m1, threshold = 0.10,
                          var.order = "unadjusted",
                          stars = "raw"))
  dev.off()
})
cat(sprintf("[10] Wrote %s\n", basename(FIG_LOVE)))

# STEP 6.  ATT estimation -- on matched data with frequency weights
cat("\n--- ATT (PRIMARY): log(hourly wage 2024$) ---\n")
md <- MatchIt::match.data(m1)
fit_logwage <- lm(log_hourly ~ trt_transfer + hourly_year_f +
                    ability_afqt_pctile + ability_hs_gpa +
                    sex_f + race_f + log_fam_inc +
                    ses_max_parent_ed + psych_behav_prob_1997,
                  data = md, weights = weights)
co_lw <- summary(fit_logwage)$coefficients["trt_transfer", ]
cat(sprintf("ATT (log wage): %+.4f  SE = %.4f  p = %.4f  N_matched = %d\n",
            co_lw["Estimate"], co_lw["Std. Error"], co_lw["Pr(>|t|)"], nrow(md)))

# convert to dollars
median_hr_2024 <- median(cc$hourly_dollars_2024 <- exp(cc$log_hourly), na.rm = TRUE)
fte_2024       <- median_hr_2024 * 2080
dollar_att     <- co_lw["Estimate"] * fte_2024
cat(sprintf("Approx $/yr at median FTE wage: %+.0f $/yr\n", dollar_att))

cat("\n--- ATT (SECONDARY): weeks unemployed strict ---\n")
fit_unemp <- lm(out_wks_unemp_strict ~ trt_transfer +
                  ability_afqt_pctile + ability_hs_gpa +
                  sex_f + race_f + log_fam_inc +
                  ses_max_parent_ed + psych_behav_prob_1997,
                data = md, weights = weights)
co_un <- summary(fit_unemp)$coefficients["trt_transfer", ]
cat(sprintf("ATT (wks unemp): %+.4f  SE = %.4f  p = %.4f  N_matched = %d\n",
            co_un["Estimate"], co_un["Std. Error"], co_un["Pr(>|t|)"], nrow(md)))

# STEP 7.  ROBUSTNESS -- 1:3 NN matching + IPW
cat("\n--- ROBUSTNESS: 1:3 NN matching ---\n")
m3 <- MatchIt::matchit(ps_formula, data = cc, method = "nearest",
                       distance = "glm", caliper = 0.2, std.caliper = TRUE,
                       replace = TRUE, ratio = 3)
md3 <- MatchIt::match.data(m3)
fit_lw_3 <- lm(log_hourly ~ trt_transfer + hourly_year_f +
                 ability_afqt_pctile + ability_hs_gpa +
                 sex_f + race_f + log_fam_inc +
                 ses_max_parent_ed + psych_behav_prob_1997,
               data = md3, weights = weights)
co_lw3 <- summary(fit_lw_3)$coefficients["trt_transfer", ]
cat(sprintf("1:3 NN ATT (log wage): %+.4f  SE = %.4f  p = %.4f  N = %d\n",
            co_lw3["Estimate"], co_lw3["Std. Error"], co_lw3["Pr(>|t|)"], nrow(md3)))

cat("\n--- ROBUSTNESS: Inverse Propensity Weighting (IPW, no matching) ---\n")
# IPW weights: 1/p for treated, 1/(1-p) for control
cc[, w_ipw := ifelse(trt_transfer == 1L, 1/pscore, 1/(1 - pscore))]
# trim extreme weights at 99th percentile to avoid leverage
trim_thr <- quantile(cc$w_ipw, 0.99, na.rm = TRUE)
cc[, w_ipw_trim := pmin(w_ipw, trim_thr)]

fit_ipw <- lm(log_hourly ~ trt_transfer + hourly_year_f +
                ability_afqt_pctile + ability_hs_gpa +
                sex_f + race_f + log_fam_inc + ses_max_parent_ed +
                psych_behav_prob_1997,
              data = cc, weights = w_ipw_trim)
co_ipw <- summary(fit_ipw)$coefficients["trt_transfer", ]
cat(sprintf("IPW ATE (log wage):   %+.4f  SE = %.4f  p = %.4f  N = %d\n",
            co_ipw["Estimate"], co_ipw["Std. Error"], co_ipw["Pr(>|t|)"], nrow(cc)))

# STEP 8.  Rosenbaum bounds -- hidden-bias sensitivity
cat("\n--- Rosenbaum bounds: hidden-bias sensitivity for log wage ATT ---\n")
# rbounds::psens needs paired data: treated outcome - control outcome
# Use Match() with M=1 to get paired structure
mt_match <- Matching::Match(Y = cc$log_hourly,
                            Tr = cc$trt_transfer,
                            X = cc$logit_p,
                            M = 1, replace = TRUE,
                            caliper = 0.2)
# psens expects vectors of treated outcomes and matched control outcomes
y_t <- cc$log_hourly[mt_match$index.treated]
y_c <- cc$log_hourly[mt_match$index.control]

rb <- rbounds::psens(x = y_t, y = y_c, Gamma = 2.0, GammaInc = 0.1)
print(rb)
cat("\nInterpret: 'Gamma' is the multiplicative bias on hidden treatment-\n")
cat("  assignment odds.  The first row where p > 0.05 is the critical\n")
cat("  Gamma at which our ATT loses significance.  Larger -> more robust.\n")

# STEP 9.  Compare PSM ATT vs OLS coefficients
cat("\n========== ATT vs OLS COMPARISON (log wage) ==========\n")
ols_full <- lm(log_hourly ~ trt_transfer + hourly_year_f +
                 ability_afqt_pctile + ability_hs_gpa +
                 sex_f + race_f + log_fam_inc + ses_max_parent_ed +
                 psych_behav_prob_1997,
               data = cc)
co_ols <- summary(ols_full)$coefficients["trt_transfer", ]
cat(sprintf("OLS  (no matching, same X): %+.4f  SE=%.4f  p=%.4f  N=%d\n",
            co_ols["Estimate"], co_ols["Std. Error"], co_ols["Pr(>|t|)"], nrow(cc)))
cat(sprintf("PSM  1:1 NN, caliper 0.2  : %+.4f  SE=%.4f  p=%.4f  N=%d\n",
            co_lw["Estimate"], co_lw["Std. Error"], co_lw["Pr(>|t|)"], nrow(md)))
cat(sprintf("PSM  1:3 NN, caliper 0.2  : %+.4f  SE=%.4f  p=%.4f  N=%d\n",
            co_lw3["Estimate"], co_lw3["Std. Error"], co_lw3["Pr(>|t|)"], nrow(md3)))
cat(sprintf("IPW                       : %+.4f  SE=%.4f  p=%.4f  N=%d\n",
            co_ipw["Estimate"], co_ipw["Std. Error"], co_ipw["Pr(>|t|)"], nrow(cc)))

# STEP 9b.  DOUBLY ROBUST AIPW (Augmented Inverse Probability Weighting)
# Combines the propensity-score model AND the outcome regression. The
# estimator is consistent if EITHER model is correctly specified; this is
# a substantial methodological hardening over IPW alone.
#
# AIPW ATE for a binary treatment T and outcome Y:
#   psi_i = mu_1(X_i) - mu_0(X_i)
#         + T_i * (Y_i - mu_1(X_i)) / p(X_i)
#         - (1 - T_i) * (Y_i - mu_0(X_i)) / (1 - p(X_i))
#   ATE_hat = mean(psi_i)
# Standard error from sample variance of psi_i.
#
# We trim weights at the 99th percentile to bound influence.
cat("\n--- DOUBLY ROBUST AIPW (ATE) ---\n")
trim_thr_dr <- quantile(cc$w_ipw, 0.99, na.rm = TRUE)
cc[, w_ipw_trim_dr := pmin(w_ipw, trim_thr_dr)]
cc[, p_dr := pscore]
cc[p_dr < 0.01, p_dr := 0.01]
cc[p_dr > 0.99, p_dr := 0.99]

# Outcome models for treated and control groups separately
out_rhs_dr <- "ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + log_fam_inc + ses_max_parent_ed + psych_behav_prob_1997 + hourly_year_f"
m_y1 <- lm(as.formula(paste("log_hourly ~", out_rhs_dr)),
           data = cc[trt_transfer == 1L])
m_y0 <- lm(as.formula(paste("log_hourly ~", out_rhs_dr)),
           data = cc[trt_transfer == 0L])
mu1 <- predict(m_y1, newdata = cc)
mu0 <- predict(m_y0, newdata = cc)

cc[, mu1 := mu1]
cc[, mu0 := mu0]
cc[, psi := mu1 - mu0 +
            trt_transfer * (log_hourly - mu1) / p_dr -
            (1 - trt_transfer) * (log_hourly - mu0) / (1 - p_dr)]
psi_clean <- cc$psi[is.finite(cc$psi)]
ate_dr  <- mean(psi_clean)
se_dr   <- sd(psi_clean) / sqrt(length(psi_clean))
t_dr    <- ate_dr / se_dr
p_dr_v  <- 2 * pnorm(-abs(t_dr))
cat(sprintf("AIPW ATE (log wage):        %+.4f  SE=%.4f  t=%.2f  p=%.4f  N=%d\n",
            ate_dr, se_dr, t_dr, p_dr_v, length(psi_clean)))
cat(sprintf("Approx $/yr at median FTE wage: %+.0f $/yr\n", ate_dr * fte_2024))
cat("AIPW is consistent if EITHER the propensity-score model OR the\n")
cat("outcome model is correctly specified ('doubly robust').\n")

# STEP 10.  save outputs
sink(OUT_T14)
cat("=================================================================\n")
cat(" STAGE 10: Propensity Score Matching\n")
cat(" Project: Bridging the Gap (NLSY97 BA holders)\n")
cat("=================================================================\n\n")
cat(sprintf("Sample (BA + complete cases) : N = %d\n", nrow(cc)))
cat(sprintf("Treated (transfer)            : N = %d\n", sum(cc$trt_transfer)))
cat(sprintf("Control (non-transfer)        : N = %d\n",
            nrow(cc) - sum(cc$trt_transfer)))
cat(sprintf("Logit pseudo-R^2              : %.3f\n",
            1 - ps_logit$deviance / ps_logit$null.deviance))
cat(sprintf("Common support overlap        : [%.3f, %.3f]\n",
            overlap_min, overlap_max))
cat(sprintf("Common-support retention      : %.1f%%\n",
            100 * sum(cc$in_support == 1L) / nrow(cc)))
cat("\n--- ATT estimates (log hourly wage in 2024 dollars) ---\n")
cat(sprintf("OLS  (no matching)        : %+.4f log (~ %+.0f $/yr)\n",
            co_ols["Estimate"], co_ols["Estimate"] * fte_2024))
cat(sprintf("PSM  1:1 NN (PRIMARY)     : %+.4f log (~ %+.0f $/yr)\n",
            co_lw["Estimate"], dollar_att))
cat(sprintf("PSM  1:3 NN               : %+.4f log (~ %+.0f $/yr)\n",
            co_lw3["Estimate"], co_lw3["Estimate"] * fte_2024))
cat(sprintf("IPW  (no matching)        : %+.4f log (~ %+.0f $/yr)\n",
            co_ipw["Estimate"], co_ipw["Estimate"] * fte_2024))
cat(sprintf("AIPW (doubly robust)      : %+.4f log (~ %+.0f $/yr)  p = %.4f\n",
            ate_dr, ate_dr * fte_2024, p_dr_v))
cat("\n--- ATT (weeks unemployed strict) ---\n")
cat(sprintf("PSM  1:1 NN               : %+.4f weeks  p = %.4f\n",
            co_un["Estimate"], co_un["Pr(>|t|)"]))
cat("\n--- Comparison to Miller (2026) RD LATE: -$7,000 / yr ---\n")
cat("If PSM ATT is close to OLS, selection-on-observables is doing the work.\n")
cat("If PSM ATT is much smaller, OLS overstated penalty (selection bias > 0).\n")
cat("If PSM ATT is much larger, OLS understated penalty (selection bias < 0).\n")
sink()

# balance CSV
bal_dt <- as.data.table(bt$Balance, keep.rownames = "variable")
fwrite(bal_dt, OUT_T15)

cat(sprintf("\n[10] Wrote %s\n", basename(OUT_T14)))
cat(sprintf("[10] Wrote %s\n", basename(OUT_T15)))
cat(sprintf("[10] Wrote %s + %s\n", basename(FIG_DENS), basename(FIG_LOVE)))
cat("[10] Done.\n")
