# Stage 17: STEM major, first-gen interaction,

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom"))

OUT_T28 <- file.path(TAB_DIR, "table28_h4_stem.txt")
OUT_T29 <- file.path(TAB_DIR, "table29_jobquality.csv")

# ----- 1. data prep --------------------------------------------------------
d_an  <- as.data.table(readRDS(file.path(PROC_DIR, "analysis_ready.rds")))
d_raw <- as.data.table(readRDS(file.path(PROC_DIR, "raw_renamed.rds")))
earn  <- build_earnings_2024(d_raw)

# ----- 2. STEM major indicator from latest YSCH-21300-COD ------------------
maj_cols <- grep("^YSCH-21300-COD", names(d_raw), value = TRUE)
maj_cols <- maj_cols[order(year_from_colname(maj_cols), decreasing = TRUE)]
maj_m    <- as.matrix(d_raw[, ..maj_cols])
last_major <- apply(maj_m, 1L, function(x){
  v <- x[!is.na(x) & x != 999]
  if (length(v)) v[1] else NA_integer_
})

# NSF/NCES STEM CIP 2010 codes
STEM_CODES <- c(11, 14, 15, 26, 27, 40, 41, 28, 29)

stem_dt <- data.table(
  id_pubid = d_raw$PUBID_1997,
  last_major = last_major,
  is_stem = as.integer(last_major %in% STEM_CODES))
stem_dt[is.na(last_major), is_stem := NA_integer_]

# ----- 3. high-skill occupation indicator (Census 2002 OCC codes) ----------
# High-skill = group 1 (Management) + group 2 (STEM occ) + group 5 (Health Pract)
occ_cols <- grep("^YEMP_OCCODE-2002\\.01_\\d{4}$", names(d_raw), value = TRUE)
occ_cols <- occ_cols[order(year_from_colname(occ_cols), decreasing = TRUE)]
occ_m    <- as.matrix(d_raw[, ..occ_cols]); occ_m[occ_m <= 0] <- NA
occ_recent <- apply(occ_m, 1L, function(x){
  v <- x[!is.na(x)]; if (length(v)) v[1] else NA_integer_
})
occ_grp <- occ_to_group(occ_recent)
high_skill_occ <- as.integer(occ_grp %in% c(1L, 2L, 5L))

job_dt <- data.table(
  id_pubid = d_raw$PUBID_1997,
  occ_recent = occ_recent,
  occ_grp = occ_grp,
  high_skill_occ = high_skill_occ)

# ----- 4. merge into BA holders --------------------------------------------
d <- d_an |>
  merge(earn,    by = "id_pubid", all.x = TRUE) |>
  merge(stem_dt, by = "id_pubid", all.x = TRUE) |>
  merge(job_dt,  by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L]
ba[, log_fam_inc   := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f        := factor(dem_race)]
ba[, region_f      := factor(ses_region_age12)]
ba[, sex_f         := factor(dem_female)]
ba[, hourly_year_f := factor(hourly_year)]

sink(OUT_T28, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 17: H4 -- STEM major x Transfer x First-gen\n")
cat("=================================================================\n\n")

# ----- 5. SAMPLE COMPOSITION -----------------------------------------------
cat("--- (a) Sample composition (BA holders with major observed) ---\n")
ba_with_major <- ba[!is.na(is_stem)]
print(table(transfer = ba_with_major$trt_transfer,
            stem     = ba_with_major$is_stem,
            useNA    = "no"))
cat(sprintf("\nTotal BA holders with major observed: %d\n", nrow(ba_with_major)))
cat(sprintf("STEM-major rate among non-transfers : %.1f%%\n",
            100 * mean(ba_with_major[trt_transfer == 0L]$is_stem, na.rm = TRUE)))
cat(sprintf("STEM-major rate among transfers     : %.1f%%\n",
            100 * mean(ba_with_major[trt_transfer == 1L]$is_stem, na.rm = TRUE)))

# ----- 6. (A) STEM x Transfer interaction on log_hourly --------------------
cat("\n--- (A) Wage penalty by STEM-major status ---\n")
cat("    log w_i = a + b1*T + b2*STEM + d*(T*STEM) + X'g + e\n\n")

m_stem <- lm(log_hourly ~ trt_transfer * is_stem +
                          ability_afqt_pctile + ability_hs_gpa +
                          sex_f + race_f + region_f + log_fam_inc +
                          psych_behav_prob_1997 + ses_max_parent_ed +
                          hourly_year_f,
             data = ba_with_major)
co_stem <- summary(m_stem)$coefficients
print(round(co_stem[grep("trt_transfer|is_stem", rownames(co_stem)), ], 4))

fte_2024 <- median(exp(ba$log_hourly), na.rm = TRUE) * 2080
b_T  <- co_stem["trt_transfer", "Estimate"]
b_TS <- co_stem["trt_transfer:is_stem", "Estimate"]
cat(sprintf("\nNon-STEM transfer penalty : %+.4f log = %+.0f $/yr\n",
            b_T, b_T * fte_2024))
cat(sprintf("STEM transfer penalty     : %+.4f log = %+.0f $/yr\n",
            b_T + b_TS, (b_T + b_TS) * fte_2024))
cat(sprintf("STEM 'shield' effect (interaction): %+.4f log (p = %.4f)\n",
            b_TS, co_stem["trt_transfer:is_stem", "Pr(>|t|)"]))

# ----- 7. (B) First-gen x Transfer interaction -----------------------------
cat("\n--- (B) Wage penalty by first-generation status ---\n")
cat("    log w_i = a + b1*T + b2*FG + d*(T*FG) + X'g + e\n\n")

ba_with_fg <- ba[!is.na(ses_first_gen)]
# Note: ses_max_parent_ed is dropped here because ses_first_gen is its
# binarization (parent_ed < 16); including both is collinear.
m_fg <- lm(log_hourly ~ trt_transfer * ses_first_gen +
                        ability_afqt_pctile + ability_hs_gpa +
                        sex_f + race_f + region_f + log_fam_inc +
                        psych_behav_prob_1997 + hourly_year_f,
           data = ba_with_fg)
co_fg <- summary(m_fg)$coefficients
print(round(co_fg[grep("trt_transfer|first_gen", rownames(co_fg)), ], 4))

b_T_fg  <- co_fg["trt_transfer", "Estimate"]
b_TFG   <- co_fg["trt_transfer:ses_first_gen", "Estimate"]
cat(sprintf("\nContinuing-gen transfer penalty: %+.4f log = %+.0f $/yr\n",
            b_T_fg, b_T_fg * fte_2024))
cat(sprintf("First-gen transfer penalty     : %+.4f log = %+.0f $/yr\n",
            b_T_fg + b_TFG, (b_T_fg + b_TFG) * fte_2024))
cat(sprintf("First-gen 'amplification'      : %+.4f log (p = %.4f)\n",
            b_TFG, co_fg["trt_transfer:ses_first_gen", "Pr(>|t|)"]))

# ----- 8. (C) Triple interaction Transfer x STEM x First-gen (H4) ---------
cat("\n--- (C) H4 -- TRIPLE interaction Transfer x STEM x First-gen ---\n")
cat("    log w_i = a + b1*T + b2*S + b3*F + d1*TS + d2*TF + d3*SF + d4*TSF + X'g\n\n")

ba_triple <- ba[!is.na(is_stem) & !is.na(ses_first_gen)]
m_triple <- lm(log_hourly ~ trt_transfer * is_stem * ses_first_gen +
                            ability_afqt_pctile + ability_hs_gpa +
                            sex_f + race_f + region_f + log_fam_inc +
                            psych_behav_prob_1997 + hourly_year_f,
               data = ba_triple)
co_tr <- summary(m_triple)$coefficients
key   <- grep("trt_transfer|is_stem|first_gen", rownames(co_tr))
print(round(co_tr[key, ], 4))

# 4-cell decomposition (T x S x F = 8 cells, but we report key contrasts)
cat("\n--- (C2) 8-cell mean log wage (T x STEM x FirstGen) ---\n")
ba_triple[, cell := paste0("T=", trt_transfer,
                            "_STEM=", is_stem,
                            "_FG=", ses_first_gen)]
cell_means <- ba_triple[, .(N = .N,
                             mean_log_wage = round(mean(log_hourly, na.rm = TRUE), 3),
                             mean_wage     = round(mean(exp(log_hourly), na.rm = TRUE), 2)),
                         by = cell][order(cell)]
print(cell_means)

# ----- 9. (D) Job quality LPM: Transfer x First-gen on high-skill occ ----
cat("\n--- (D) Job quality LPM -- Pr(high-skill occupation) ---\n")
cat("    Pr(HiSkill) = a + b1*T + b2*FG + d*(T*FG) + X'g + e\n\n")

ba_jq <- ba[!is.na(high_skill_occ) & !is.na(ses_first_gen)]
m_jq <- lm(high_skill_occ ~ trt_transfer * ses_first_gen +
                            ability_afqt_pctile + ability_hs_gpa +
                            sex_f + race_f + region_f + log_fam_inc +
                            psych_behav_prob_1997,
           data = ba_jq)
co_jq <- summary(m_jq)$coefficients
print(round(co_jq[grep("trt_transfer|first_gen", rownames(co_jq)), ], 4))

cat("\nMarginal high-skill-occ probability by group (means):\n")
print(ba_jq[, .(N = .N,
                 pct_high_skill_occ = round(100 * mean(high_skill_occ, na.rm = TRUE), 1)),
            by = .(trt_transfer, ses_first_gen)][order(trt_transfer, ses_first_gen)])

# ----- 10. (E) Job quality x STEM (additional) ----------------------------
cat("\n--- (E) Pr(high-skill occ) ~ Transfer * STEM (H4 outcome side) ---\n")
ba_e <- ba[!is.na(high_skill_occ) & !is.na(is_stem)]
m_e <- lm(high_skill_occ ~ trt_transfer * is_stem +
                            ability_afqt_pctile + ability_hs_gpa +
                            sex_f + race_f + region_f + log_fam_inc +
                            psych_behav_prob_1997 + ses_max_parent_ed,
          data = ba_e)
print(round(summary(m_e)$coefficients[grep("trt_transfer|is_stem",
                                            rownames(summary(m_e)$coefficients)), ], 4))
sink()

# ----- 11. CSV summary ----------------------------------------------------
key_results <- data.table(
  test  = c("(A) STEM-shield interaction T*S",
            "(B) First-gen amplification T*F",
            "(C) Triple interaction T*S*F",
            "(D) High-skill occ T*F",
            "(E) High-skill occ T*S"),
  beta  = c(co_stem["trt_transfer:is_stem", "Estimate"],
            co_fg["trt_transfer:ses_first_gen", "Estimate"],
            tryCatch(co_tr["trt_transfer:is_stem:ses_first_gen", "Estimate"],
                     error = function(e) NA),
            co_jq["trt_transfer:ses_first_gen", "Estimate"],
            tryCatch(summary(m_e)$coefficients["trt_transfer:is_stem", "Estimate"],
                     error = function(e) NA)),
  p     = c(co_stem["trt_transfer:is_stem", "Pr(>|t|)"],
            co_fg["trt_transfer:ses_first_gen", "Pr(>|t|)"],
            tryCatch(co_tr["trt_transfer:is_stem:ses_first_gen", "Pr(>|t|)"],
                     error = function(e) NA),
            co_jq["trt_transfer:ses_first_gen", "Pr(>|t|)"],
            tryCatch(summary(m_e)$coefficients["trt_transfer:is_stem", "Pr(>|t|)"],
                     error = function(e) NA))
)
fwrite(key_results, OUT_T29)

cat(sprintf("\n[17] Wrote %s + %s\n", basename(OUT_T28), basename(OUT_T29)))
cat("[17] Done.\n")
