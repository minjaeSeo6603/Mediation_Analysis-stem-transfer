# Stage 13: AA-track heterogeneity

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","broom"))

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_T20  <- file.path(TAB_DIR, "table20_aa_track.txt")
OUT_T21  <- file.path(TAB_DIR, "table21_track_atts.csv")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# ----- 1. data prep ---------------------------------------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)

# ----- 2. classify each respondent's MAJOR into AA-track analog ----------
# We use the LATEST observed major (closest to BA / final intention).
# Could also use the EARLIEST major (pure CC intent), but most BA-completers
# wouldn't have early-CC majors recorded -> use latest.
maj_cols <- grep("^YSCH-21300-COD", names(d_raw), value = TRUE)
maj_cols <- maj_cols[order(year_from_colname(maj_cols), decreasing = TRUE)]
maj_m   <- as.matrix(d_raw[, ..maj_cols])
last_major <- apply(maj_m, 1L, function(x){
  v <- x[!is.na(x) & x != 999]; if (length(v)) v[1] else NA_integer_
})

# AA-track analog mapping (NCES CIP 2010 codes)
#   1 = Transfer-track (AA/AS analog): pure academic, transfer prep
#   2 = Workforce-track (AAS analog) : applied / vocational
#   3 = Mixed (could be either)      : CS / business / health / education
classify_aa_track <- function(cip) {
  g <- rep(NA_integer_, length(cip))
  # transfer-track (academic) -- AA/AS analog
  g[cip %in% c(24, 26, 27, 40, 42, 45, 16, 23, 38, 50, 54, 5, 30)] <- 1L
  # workforce-track (vocational/applied) -- AAS analog
  g[cip %in% c(10, 15, 19, 41, 43, 46, 47, 48, 49, 12, 31, 37, 36, 1, 3, 4)] <- 2L
  # mixed / could-be-either
  g[cip %in% c(11, 13, 14, 51, 52, 28, 29, 34, 22, 33, 39, 44, 60, 9, 53)] <- 3L
  g
}
TRACK_LABELS <- c("1"="Transfer-track (AA/AS analog)",
                  "2"="Workforce-track (AAS analog)",
                  "3"="Mixed (CS/Bus/Hlth/Edu/Eng)")

aa_track <- classify_aa_track(last_major)

# attach to analytic dataset
d_track <- data.table(
  id_pubid    = d_raw$PUBID_1997,
  last_major  = last_major,
  aa_track    = aa_track
)
d <- merge(d_an, earn,    by = "id_pubid", all.x = TRUE)
d <- merge(d,    d_track, by = "id_pubid", all.x = TRUE)

# ----- 3. analytic samples -------------------------------------------------
ever2  <- d[trt_ever_2yr == 1L]                # ever attended 2yr (CC enrollees)
ba     <- d[samp_has_ba  == 1L]                 # BA completers (Stage 4-12 sample)
ba_t   <- ba[trt_transfer == 1L]                # BA + transferred
ba_n   <- ba[trt_transfer == 0L]                # BA + first-time freshman
ever2_with_track <- ever2[!is.na(aa_track)]

sink(OUT_T20, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 13: AA-track heterogeneity (Belfield/Bahr-style proxy)\n")
cat("=================================================================\n")
cat(sprintf("Track classification source: latest YSCH-21300-COD major\n"))
cat(sprintf("Total CC enrollees (ever_2yr=1)             : %d\n", nrow(ever2)))
cat(sprintf("CC enrollees with non-missing major         : %d\n",
            nrow(ever2_with_track)))
cat(sprintf("BA completers in study sample               : %d\n", nrow(ba)))

# ----- 4. TEST 1: BA completion rate by track ------------------------------
cat("\n========== TEST 1: BA completion rate by AA-track ==========\n")
cat("Sample: respondents who EVER attended 2yr college (trt_ever_2yr=1)\n\n")

ba_by_track <- ever2_with_track[, .(N = .N,
                                    n_ba = sum(samp_has_ba, na.rm = TRUE),
                                    pct_ba = round(100 * mean(samp_has_ba,
                                                              na.rm = TRUE), 1)),
                                 by = .(aa_track)][order(aa_track)]
ba_by_track[, track_label := TRACK_LABELS[as.character(aa_track)]]
print(ba_by_track[, .(aa_track, track_label, N, n_ba, pct_ba)])

# regression: BA completion ~ track + controls
ever2_with_track[, log_fam_inc      := log(pmax(ses_fam_income_earliest, 1))]
ever2_with_track[, race_f           := factor(dem_race)]
ever2_with_track[, region_age12_f   := factor(ses_region_age12)]
ever2_with_track[, sex_f            := factor(dem_female)]
ever2_with_track[, track_f          := factor(aa_track)]   # 1 = ref (transfer-track)

lpm_ba <- lm(samp_has_ba ~ track_f + ability_afqt_pctile + ability_hs_gpa +
                            sex_f + race_f + region_age12_f + log_fam_inc +
                            ses_max_parent_ed,
             data = ever2_with_track)
cat("\n--- LPM: P(BA | ever_2yr) ~ track + ability + SES ---\n")
print(broom::tidy(lpm_ba) |>
      filter(grepl("track_f|ability|ses_max", term)) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("\nReference: track_f1 = Transfer-track\n")
cat(" track_f2 < 0  -> Workforce-track has LOWER BA completion (Belfield-Bahr)\n")
cat(" track_f3      -> Mixed-track contrast\n")

# ----- 5. TEST 2: Earnings penalty heterogeneity by track ---------------
cat("\n\n========== TEST 2: wage penalty for transfers, by AA-track ==========\n")
cat("Sample: BA holders.  Each track gets a separate transfer ATT (OLS).\n\n")

ba[, log_fam_inc      := log(pmax(ses_fam_income_earliest, 1))]
ba[, race_f           := factor(dem_race)]
ba[, region_age12_f   := factor(ses_region_age12)]
ba[, sex_f            := factor(dem_female)]
ba[, track_f          := factor(aa_track)]
ba[, hourly_year_f    := factor(hourly_year)]

# helper: run within-track regression
within_track <- function(track_val, label) {
  sub <- ba[aa_track == track_val]
  if (nrow(sub) < 50 || sum(sub$trt_transfer, na.rm=TRUE) < 10)
    return(data.table(track=label, beta=NA, se=NA, p=NA, n=nrow(sub)))
  fit <- lm(log_hourly ~ trt_transfer + hourly_year_f +
                          ability_afqt_pctile + ability_hs_gpa +
                          sex_f + race_f + region_age12_f + log_fam_inc +
                          ses_max_parent_ed + psych_behav_prob_1997,
            data = sub)
  co <- summary(fit)$coefficients
  if (!"trt_transfer" %in% rownames(co))
    return(data.table(track=label, beta=NA, se=NA, p=NA, n=nrow(sub)))
  r <- co["trt_transfer", ]
  data.table(track=label, beta=r["Estimate"], se=r["Std. Error"],
             p=r["Pr(>|t|)"], n=length(fit$residuals))
}

results <- rbindlist(list(
  within_track(1L, "Transfer-track (AA/AS)"),
  within_track(2L, "Workforce-track (AAS)"),
  within_track(3L, "Mixed (CS/Bus/Hlth/Edu)")
))

# convert to dollars
fte_2024 <- median(exp(ba$log_hourly), na.rm = TRUE) * 2080
results[, dollar_yr := round(beta * fte_2024, 0)]
print(results[, .(track, beta = round(beta,4), se = round(se,4),
                  p = round(p,4), n, dollar_yr)])

# formal interaction test
cat("\n--- Formal interaction test: trt_transfer x track_f ---\n")
fit_int <- lm(log_hourly ~ trt_transfer * track_f + hourly_year_f +
                            ability_afqt_pctile +
                            ability_hs_gpa + sex_f + race_f + region_age12_f +
                            log_fam_inc + ses_max_parent_ed +
                            psych_behav_prob_1997,
              data = ba)
print(broom::tidy(fit_int) |>
      filter(grepl("trt_transfer|track_f", term)) |>
      mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("\nInterpretation:\n")
cat(" * Reference is Transfer-track (track_f=1).\n")
cat(" * trt_transfer:track_f2 < 0 -> Workforce-track transfers face LARGER penalty\n")
cat("    (consistent with Belfield-Bahr: AAS less aligned with BA).\n")
cat(" * trt_transfer:track_f3     -> Mixed track contrast.\n")

# ----- 6. CSV export -------------------------------------------------------
fwrite(results, OUT_T21)

sink()

cat(sprintf("\n[13] Wrote %s + %s\n", basename(OUT_T20), basename(OUT_T21)))
cat("[13] Done.\n")
