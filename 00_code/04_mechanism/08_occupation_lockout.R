# Stage 8: Does occupational sorting explain

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom"))

# ----- 0. paths -------------------------------------------------------------
ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T10  <- file.path(TAB_DIR, "table10_occ_sorting.txt")
OUT_T11  <- file.path(TAB_DIR, "table11_occ_decomp.csv")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# ----- 1. load + build CPI-deflated wage (helper) --------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)

# ----- 2. EXTRACT most recent occupation & industry (helper) ----------------
# Use the year_from_colname helper (anchors on "_YYYY" suffix) and the
# occ_to_group / ind_to_group helpers from _helpers.R.
occ_cols <- grep("^YEMP_OCCODE-2002\\.01_\\d{4}$", names(d_raw), value = TRUE)
ind_cols <- grep("^YEMP_INDCODE-2002\\.01_\\d{4}$", names(d_raw), value = TRUE)
occ_cols <- occ_cols[order(year_from_colname(occ_cols), decreasing = TRUE)]
ind_cols <- ind_cols[order(year_from_colname(ind_cols), decreasing = TRUE)]
message(sprintf("[08] OCC cols: %d   IND cols: %d", length(occ_cols), length(ind_cols)))

# zero out missing-sentinel rows (NLSY uses negatives that we already mapped to NA)
occ_m <- as.matrix(d_raw[, ..occ_cols]); occ_m[occ_m <= 0] <- NA
ind_m <- as.matrix(d_raw[, ..ind_cols]); ind_m[ind_m <= 0] <- NA

most_recent_occ <- apply(occ_m, 1L, function(x){v<-x[!is.na(x)]; if(length(v))v[1] else NA_integer_})
most_recent_ind <- apply(ind_m, 1L, function(x){v<-x[!is.na(x)]; if(length(v))v[1] else NA_integer_})

occ_grp     <- occ_to_group(most_recent_occ)        # helper
occ_grp_lbl <- OCC_GROUP_LABELS                     # helper

# also build a binary "high-paying occupation" flag = group in {1, 2, 5}
high_pay_occ <- as.integer(occ_grp %in% c(1L, 2L, 5L))
high_pay_occ[is.na(occ_grp)] <- NA

# ----- 4. attach to BA holders ---------------------------------------------
occ_dt <- data.table(
  id_pubid     = d_raw$PUBID_1997,
  occ_code     = most_recent_occ,
  ind_code     = most_recent_ind,
  occ_group    = occ_grp,
  high_pay_occ = high_pay_occ
)
d  <- merge(d_an, earn,   by = "id_pubid", all.x = TRUE)
d  <- merge(d,    occ_dt, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]
ba[, log_fam_inc   := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f        := factor(dem_race)]
ba[, region_f      := factor(ses_region_1997)]
ba[, sex_f         := factor(dem_female)]
ba[, hourly_year_f := factor(hourly_year)]

sink(OUT_T10, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 8: Occupational sorting and the transfer earnings penalty\n")
cat(" Census 2002 4-digit codes -> 10 major occupation groups\n")
cat("=================================================================\n\n")

cat(sprintf("BA holders with non-missing OCC group: %d of %d\n",
            sum(!is.na(ba$occ_group)), nrow(ba)))
cat(sprintf("BA holders with non-missing IND code : %d of %d\n",
            sum(!is.na(ba$ind_code)), nrow(ba)))

# ----- 5. SORTING TEST: occupation distribution by transfer status ---------
cat("\n--- (a) OCCUPATION DISTRIBUTION (column %), transfer vs non-transfer ---\n")
tab_occ <- table(group = ba$occ_group, transfer = ba$trt_transfer)
prop_occ <- round(100 * prop.table(tab_occ, margin = 2), 1)
print(data.table(
  group        = rownames(tab_occ),
  occupation   = occ_grp_lbl[rownames(tab_occ)],
  pct_nontrans = prop_occ[, "0"],
  pct_transfer = prop_occ[, "1"],
  diff_T_minus_NT = prop_occ[, "1"] - prop_occ[, "0"],
  n_nontrans   = tab_occ[, "0"],
  n_transfer   = tab_occ[, "1"]
))

cat("\n--- (b) HIGH-PAYING-OCCUPATION rate by transfer status ---\n")
print(ba[!is.na(high_pay_occ),
         .(N = .N,
           pct_high_pay_occ = round(100 * mean(high_pay_occ, na.rm = TRUE), 1)),
         by = .(trt_transfer)][order(trt_transfer)])
cat("Definition: HIGH-PAY OCC = Census group 1 (Mgmt) + 2 (STEM) + 5 (Health Pract)\n")

# ----- 6. PROBIT-style sorting regression -----------------------------------
cat("\n--- (c) LPM: Pr(high_pay_occ = 1) ~ transfer + ability + controls ---\n")
m_sort <- lm(high_pay_occ ~ trt_transfer + ability_afqt_pctile +
                 ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc +
                 ses_max_parent_ed,
             data = ba)
print(broom::tidy(m_sort) |>
      filter(grepl("trt_transfer|ability|max_parent", term)) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("Coef on trt_transfer < 0 = transfers LESS likely to land in high-pay occupations\n")
cat("                            after controlling for ability + parent ed.\n\n")

# ----- 7. MEDIATION: does adding occupation FE shrink the wage gap? --------
ba[, occ_group_f := factor(occ_group)]

specs <- list(
  M5_no_occ   = "log_hourly ~ trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997",
  M8_high_pay = "log_hourly ~ trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997 + high_pay_occ",
  M9_occ_FE   = "log_hourly ~ trt_transfer + hourly_year_f + ability_afqt_pctile + ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc + psych_behav_prob_1997 + occ_group_f"
)

cat("--- (d) DESCRIPTIVE: within-occupation transfer wage gap ---\n")
cat("    NOTE: this is descriptive, not causal mediation. Conditioning on\n")
cat("    occupation introduces bad-control / collider bias because\n")
cat("    occupation choice is post-treatment and shares unobserved drivers\n")
cat("    (motivation, network) with wages (Altonji-Blom-Meghir 2012).\n")
cat("    The shrinkage of beta(transfer) when occ-FE is added is consistent\n")
cat("    with sorting into different occupations, but cannot identify a\n")
cat("    causal mediation share.\n\n")
ms <- lapply(specs, function(f) lm(as.formula(f), data = ba))
beta_t <- sapply(ms, function(m) {
  s <- summary(m)$coefficients
  if ("trt_transfer" %in% rownames(s))
    s["trt_transfer", c("Estimate","Std. Error","Pr(>|t|)")]
  else c(NA, NA, NA)
})
n_used <- sapply(ms, function(m) length(m$residuals))
cat(sprintf("%-22s %12s %12s %12s %8s\n",
            "Spec","beta_log","SE","p","N"))
for (m in names(specs))
  cat(sprintf("%-22s %+12.4f %12.4f %12.4f %8d\n",
              m, beta_t["Estimate", m], beta_t["Std. Error", m],
              beta_t["Pr(>|t|)", m], n_used[m]))

c_total  <- beta_t["Estimate", "M5_no_occ"]
c_dir_hp <- beta_t["Estimate", "M8_high_pay"]
c_dir_fe <- beta_t["Estimate", "M9_occ_FE"]
delta_hp <- c_total - c_dir_hp
delta_fe <- c_total - c_dir_fe

cat(sprintf("\nbeta(transfer), no occupation control     : %+.4f log-points\n", c_total))
cat(sprintf("beta(transfer), + high_pay flag           : %+.4f  (delta = %+.4f)\n",
            c_dir_hp, delta_hp))
cat(sprintf("beta(transfer), + 10 occupation FE        : %+.4f  (delta = %+.4f)\n",
            c_dir_fe, delta_fe))
cat("These deltas are descriptive shifts, NOT mediation shares.\n\n")

# ----- 8. INTERPRETATION ----------------------------------------------------
cat("\n--- INTERPRETATION ---\n")
cat(" * Within-occupation comparison: among workers in the same occupation\n")
cat("   group, the transfer wage gap is smaller than the unconditional gap.\n")
cat("   This is consistent with occupational sorting BUT also with selection\n")
cat("   on unobservables (ABM 2012 bad-control critique).\n")
cat(" * Without an instrument for occupational choice, we cannot decompose\n")
cat("   the transfer penalty into 'sorting' and 'within-cell' channels.\n")
cat(" * The honest claim is descriptive: occupational distributions differ\n")
cat("   between transfers and non-transfers (see (a) above).\n\n")

# ----- 9. INTERACTION: occupational lockout x low-SES ----------------------
cat("--- (e) Are LOW-SES transfers especially locked out of high-pay occupations? ---\n")
med_inc <- median(ba$ses_fam_income_earliest, na.rm = TRUE)
ba[, dem_low_ses := as.integer(ses_fam_income_earliest < med_inc)]
m_int <- lm(high_pay_occ ~ trt_transfer * dem_low_ses + ability_afqt_pctile +
                ability_hs_gpa + sex_f + race_f + region_f + log_fam_inc +
                ses_max_parent_ed,
            data = ba)
print(broom::tidy(m_int) |>
      filter(grepl("trt_transfer|dem_low_ses", term)) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("\nIf trt_transfer:dem_low_ses < 0 -> low-SES transfers are EXTRA locked\n")
cat("out of high-paying occupations beyond the average transfer effect.\n")

sink()

# ----- 10. CSV summary ------------------------------------------------------
out_dt <- data.table(
  spec = names(specs),
  beta = unname(beta_t["Estimate", ]),
  se   = unname(beta_t["Std. Error", ]),
  p    = unname(beta_t["Pr(>|t|)", ]),
  N    = unname(n_used),
  delta_log_descriptive = c(NA, delta_hp, delta_fe)  # NOT a mediation share
)
fwrite(out_dt, OUT_T11)

cat(sprintf("\n[08] Wrote %s\n", basename(OUT_T10)))
cat(sprintf("[08] Wrote %s\n", basename(OUT_T11)))
cat("[08] Done.\n")
