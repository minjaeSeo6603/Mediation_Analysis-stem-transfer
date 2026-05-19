# Stage 16: Robustness check on major-track

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T26  <- file.path(TAB_DIR, "table26_track_robustness.txt")
OUT_T27  <- file.path(TAB_DIR, "table27_track_compare.csv")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# ----- 1. data prep ---------------------------------------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)

# ----- 2. build TWO major classifications (earliest vs latest) -------------
maj_cols <- grep("^YSCH-21300-COD", names(d_raw), value = TRUE)
maj_yrs  <- year_from_colname(maj_cols)
ord_new  <- order(maj_yrs, decreasing = TRUE)   # newest first
ord_old  <- order(maj_yrs, decreasing = FALSE)  # oldest first

maj_m <- as.matrix(d_raw[, ..maj_cols])

# LATEST (Stage 13 default)
maj_m_new <- maj_m[, ord_new, drop = FALSE]
last_major <- apply(maj_m_new, 1L, function(x){
  v <- x[!is.na(x) & x != 999]; if (length(v)) v[1] else NA_integer_
})

# EARLIEST (new for Stage 16)
maj_m_old <- maj_m[, ord_old, drop = FALSE]
first_major <- apply(maj_m_old, 1L, function(x){
  v <- x[!is.na(x) & x != 999]; if (length(v)) v[1] else NA_integer_
})

# same classifier as Stage 13
classify_aa_track <- function(cip) {
  g <- rep(NA_integer_, length(cip))
  g[cip %in% c(24, 26, 27, 40, 42, 45, 16, 23, 38, 50, 54, 5, 30)] <- 1L
  g[cip %in% c(10, 15, 19, 41, 43, 46, 47, 48, 49, 12, 31, 37, 36, 1, 3, 4)] <- 2L
  g[cip %in% c(11, 13, 14, 51, 52, 28, 29, 34, 22, 33, 39, 44, 60, 9, 53)] <- 3L
  g
}
TRACK_LABEL <- c("1"="Transfer-track","2"="Workforce-track","3"="Mixed")

last_track  <- classify_aa_track(last_major)
first_track <- classify_aa_track(first_major)

d_track <- data.table(id_pubid    = d_raw$PUBID_1997,
                      first_major = first_major,
                      last_major  = last_major,
                      first_track = first_track,
                      last_track  = last_track)
d <- merge(d_an, earn,    by = "id_pubid", all.x = TRUE)
d <- merge(d,    d_track, by = "id_pubid", all.x = TRUE)

# ----- 3. analytic samples --------------------------------------------------
ever2 <- d[trt_ever_2yr == 1L]
ba    <- d[samp_has_ba  == 1L]

sink(OUT_T26, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 16: Track-classification timing robustness\n")
cat("=================================================================\n\n")

cat(sprintf("CC enrollees (ever_2yr=1)              : %d\n", nrow(ever2)))
cat(sprintf("  with first-major observed             : %d\n",
            sum(!is.na(ever2$first_track))))
cat(sprintf("  with last-major observed              : %d\n",
            sum(!is.na(ever2$last_track))))
cat(sprintf("  with BOTH observed (used in cross-tab): %d\n",
            sum(!is.na(ever2$first_track) & !is.na(ever2$last_track))))

# ----- 4. cross-tab: how often do earliest and latest classifications agree?
cat("\n========== TEST (1): EARLIEST vs LATEST classification agreement ==========\n")
ever2_both <- ever2[!is.na(first_track) & !is.na(last_track)]
ct <- table(first  = factor(ever2_both$first_track, levels = 1:3,
                             labels = c("Transfer","Workforce","Mixed")),
            last   = factor(ever2_both$last_track,  levels = 1:3,
                             labels = c("Transfer","Workforce","Mixed")))
print(ct)
agree <- sum(diag(ct)) / sum(ct)
cat(sprintf("\nAgreement rate (diagonal): %.1f%%\n", 100 * agree))
cat("Cohen's kappa:\n")
# manual Cohen's kappa
po <- agree
pe <- sum( (rowSums(ct)/sum(ct)) * (colSums(ct)/sum(ct)) )
kappa <- (po - pe) / (1 - pe)
cat(sprintf("  kappa = %.3f  (>0.6 = substantial, >0.8 = almost perfect)\n", kappa))

# ----- 5. RE-RUN TEST 1: BA completion rate by EARLIEST track --------------
cat("\n========== TEST (2): BA completion by EARLIEST track ==========\n")
ever2_first <- ever2[!is.na(first_track)]
tab1_first <- ever2_first[, .(N = .N,
                              n_ba = sum(samp_has_ba, na.rm = TRUE),
                              pct_ba = round(100 * mean(samp_has_ba, na.rm = TRUE), 1)),
                          by = .(first_track)][order(first_track)]
tab1_first[, label := TRACK_LABEL[as.character(first_track)]]
print(tab1_first[, .(first_track, label, N, n_ba, pct_ba)])

# regression with controls
ever2_first[, log_fam_inc      := log(pmax(ses_fam_income_earliest, 1))]
ever2_first[, race_f           := factor(dem_race)]
ever2_first[, region_age12_f   := factor(ses_region_age12)]
ever2_first[, sex_f            := factor(dem_female)]
ever2_first[, track_f          := factor(first_track)]

lpm_first <- lm(samp_has_ba ~ track_f + ability_afqt_pctile + ability_hs_gpa +
                  sex_f + race_f + region_age12_f + log_fam_inc +
                  ses_max_parent_ed,
                data = ever2_first)

cat("\n--- LPM: P(BA | ever_2yr) ~ EARLIEST_track + controls ---\n")
print(broom::tidy(lpm_first) |>
      filter(grepl("track_f|ability|max_parent", term)) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))

# ----- 6. compare to LATEST track results (Stage 13) ----------------------
cat("\n========== TEST (3): Side-by-side -- LATEST vs EARLIEST classification ==========\n")

ever2_last <- ever2[!is.na(last_track)]
ever2_last[, log_fam_inc      := log(pmax(ses_fam_income_earliest, 1))]
ever2_last[, race_f           := factor(dem_race)]
ever2_last[, region_age12_f   := factor(ses_region_age12)]
ever2_last[, sex_f            := factor(dem_female)]
ever2_last[, track_f          := factor(last_track)]
lpm_last <- lm(samp_has_ba ~ track_f + ability_afqt_pctile + ability_hs_gpa +
                  sex_f + race_f + region_age12_f + log_fam_inc +
                  ses_max_parent_ed,
               data = ever2_last)

# extract track_f2 (Workforce vs Transfer ref) coefficient from each
co_first <- summary(lpm_first)$coefficients["track_f2", ]
co_last  <- summary(lpm_last )$coefficients["track_f2", ]

cat(sprintf("\n  Belfield-Bahr coefficient (track_f2 = Workforce vs Transfer ref):\n"))
cat(sprintf("    EARLIEST major: %+.4f  SE = %.4f  p = %.4f  (N = %d)\n",
            co_first["Estimate"], co_first["Std. Error"], co_first["Pr(>|t|)"],
            length(lpm_first$residuals)))
cat(sprintf("    LATEST   major: %+.4f  SE = %.4f  p = %.4f  (N = %d)\n",
            co_last["Estimate"], co_last["Std. Error"], co_last["Pr(>|t|)"],
            length(lpm_last$residuals)))
cat("\n  Both should be NEGATIVE and SIGNIFICANT for a robust Belfield-Bahr\n")
cat("  finding (workforce-track has lower BA completion).\n")

# ----- 7. RE-RUN TEST 2: wage penalty by EARLIEST track ------------------
cat("\n========== TEST (4): Wage penalty by EARLIEST track ==========\n")
ba_first <- ba[!is.na(first_track)]
ba_first[, log_fam_inc      := log(pmax(ses_fam_income_earliest, 1))]
ba_first[, race_f           := factor(dem_race)]
ba_first[, region_age12_f   := factor(ses_region_age12)]
ba_first[, sex_f            := factor(dem_female)]
ba_first[, track_f          := factor(first_track)]

within_track_first <- function(track_val, label) {
  sub <- ba_first[first_track == track_val]
  if (nrow(sub) < 30 || sum(sub$trt_transfer, na.rm = TRUE) < 5)
    return(data.table(track=label, beta=NA, se=NA, p=NA, n=nrow(sub),
                      n_treat=sum(sub$trt_transfer == 1L, na.rm=TRUE)))
  fit <- lm(log_hourly ~ trt_transfer + ability_afqt_pctile + ability_hs_gpa +
                          sex_f + race_f + region_age12_f + log_fam_inc +
                          ses_max_parent_ed + psych_behav_prob_1997 +
                          psych_mental_health_2000,
            data = sub)
  co <- summary(fit)$coefficients
  if (!"trt_transfer" %in% rownames(co))
    return(data.table(track=label, beta=NA, se=NA, p=NA, n=nrow(sub),
                      n_treat=sum(sub$trt_transfer == 1L, na.rm=TRUE)))
  r <- co["trt_transfer", ]
  data.table(track=label, beta=r["Estimate"], se=r["Std. Error"],
             p=r["Pr(>|t|)"], n=length(fit$residuals),
             n_treat=sum(sub$trt_transfer == 1L, na.rm=TRUE))
}

results_first <- rbindlist(list(
  within_track_first(1L, "Transfer-track (EARLIEST)"),
  within_track_first(2L, "Workforce-track (EARLIEST)"),
  within_track_first(3L, "Mixed (EARLIEST)")
))
fte_2024 <- median(exp(ba$log_hourly), na.rm = TRUE) * 2080
results_first[, dollar_yr := round(beta * fte_2024, 0)]
print(results_first[, .(track, beta = round(beta, 4),
                        se = round(se, 4), p = round(p, 4),
                        n, n_treat, dollar_yr)])

cat("\n========== Verdict ==========\n")
verdict <- ifelse(co_first["Pr(>|t|)"] < 0.05 && co_last["Pr(>|t|)"] < 0.05 &&
                  co_first["Estimate"] < 0  && co_last["Estimate"] < 0,
                  "ROBUST: Both timings show significant negative Belfield-Bahr effect.",
                  ifelse(co_first["Estimate"] < 0 && co_last["Estimate"] < 0,
                         "DIRECTIONAL: same sign in both, only one significant.",
                         "FRAGILE: signs differ between timings -- treat with caution."))
cat(verdict, "\n")
sink()

# ----- 8. CSV --------------------------------------------------------------
out <- rbindlist(list(
  data.table(timing = "EARLIEST", track = "Workforce vs Transfer (LPM, BA completion)",
             beta = co_first["Estimate"], se = co_first["Std. Error"],
             p = co_first["Pr(>|t|)"], n = length(lpm_first$residuals)),
  data.table(timing = "LATEST",   track = "Workforce vs Transfer (LPM, BA completion)",
             beta = co_last ["Estimate"], se = co_last ["Std. Error"],
             p = co_last ["Pr(>|t|)"], n = length(lpm_last$residuals))
))
fwrite(out, OUT_T27)

cat(sprintf("\n[16] Wrote %s + %s\n", basename(OUT_T26), basename(OUT_T27)))
cat("[16] Done.\n")
