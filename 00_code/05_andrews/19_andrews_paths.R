# Stage 19: Andrews-Li-Lovenheim (2014) replication

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table", "dplyr", "stringr", "broom",
                  "sandwich", "lmtest", "modelsummary"))

# ---------- 0. paths --------------------------------------------------------
ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
RAW      <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_DIR  <- TAB_DIR
OUT_T31  <- file.path(OUT_DIR, "table31_andrews_table5_wage.txt")
OUT_T31c <- file.path(OUT_DIR, "table31_andrews_table5_wage.csv")
OUT_T32  <- file.path(OUT_DIR, "table32_andrews_table4_ba.txt")
OUT_T33  <- file.path(OUT_DIR, "table33_andrews_heterogeneity.txt")
OUT_T33c <- file.path(OUT_DIR, "table33_andrews_heterogeneity.csv")
stopifnot(file.exists(ANALYTIC), file.exists(RAW))

# ---------- 1. load + earnings + major ------------------------------------
d_an  <- as.data.table(readRDS(ANALYTIC))
d_raw <- as.data.table(readRDS(RAW))
earn  <- build_earnings_2024(d_raw)

# major from NCES CIP-2010 (most recent observed major)
maj_cols <- grep("^YSCH-21300-COD", names(d_raw), value = TRUE)
maj_cols <- maj_cols[order(year_from_colname(maj_cols), decreasing = TRUE)]
maj_m    <- as.matrix(d_raw[, ..maj_cols])
last_major <- apply(maj_m, 1L, function(x) {
  v <- x[!is.na(x) & x != 999]; if (length(v)) v[1] else NA_integer_
})
major_grp <- cip_to_group(last_major)   # helper: 7 broad groups

major_dt <- data.table(id_pubid       = d_raw$PUBID_1997,
                       major_group    = major_grp)

d <- d_an |>
       merge(earn,     by = "id_pubid", all.x = TRUE) |>
       merge(major_dt, by = "id_pubid", all.x = TRUE)

# regression-ready transformations
d[, log_fam_inc      := log(pmax(ses_fam_income_earliest, 1))]
d[, race_f           := factor(dem_race)]
d[, region_age12_f   := factor(ses_region_age12)]
d[, msa_age12_f      := factor(geo_msa_age12)]
d[, sex_f            := factor(dem_female)]
d[, hourly_year_f    := factor(hourly_year)]
d[, major_grp_f      := factor(major_group, levels = 1:7,
                                labels = MAJOR_GROUP_LABELS)]

# ---------- 2. analytic samples --------------------------------------------
# Outcome 1 sample: BA holders with hourly wage observed (= Andrews Table 5
# "graduates" sample)
ba <- d[samp_has_ba == 1L & !is.na(log_hourly) & !is.na(trt_transfer)]

# Outcome 2 sample: ever attended 2yr (BA attainment as outcome)
# Mirrors ALL Table 4 Panel A "Full sample" — among 2yr enrollees, did the
# transfer pathway raise the BA rate vs persisting at 2yr / dropping out?
cc <- d[trt_ever_2yr == 1L & !is.na(trt_transfer)]

# ---------- 3. ALL-style 3-spec ladder ------------------------------------
# Robust SEs (HC1) per Andrews et al. footnote on Tables 4 and 5.
robust_se <- function(model) {
  vcv <- sandwich::vcovHC(model, type = "HC1")
  lmtest::coeftest(model, vcov = vcv)
}

# Spec definitions (RHS only; LHS varies by outcome)
spec1_rhs <- "trt_transfer + ability_afqt_pctile + ability_hs_gpa + region_age12_f + msa_age12_f"
spec2_rhs <- paste(spec1_rhs, "+ sex_f + race_f + log_fam_inc + ses_max_parent_ed + ses_first_gen")
spec3_rhs <- paste(spec2_rhs, "+ major_grp_f")
year_fe   <- " + hourly_year_f"

# wage outcome: add hourly-year FE (panel-time fix)
wage_specs <- list(
  spec1 = paste("log_hourly ~", spec1_rhs, year_fe),
  spec2 = paste("log_hourly ~", spec2_rhs, year_fe),
  spec3 = paste("log_hourly ~", spec3_rhs, year_fe)
)
# BA outcome: cross-sectional (no panel-time)
ba_specs <- list(
  spec1 = paste("samp_has_ba ~", spec1_rhs),
  spec2 = paste("samp_has_ba ~", spec2_rhs),
  spec3 = paste("samp_has_ba ~", spec3_rhs)
)

# ---------- 4. fit + extract ------------------------------------------------
fit_and_extract <- function(formulae, dat, label) {
  fits <- lapply(formulae, function(f) lm(as.formula(f), data = dat))
  out  <- lapply(seq_along(fits), function(i) {
    fit  <- fits[[i]]
    ct   <- robust_se(fit)
    if ("trt_transfer" %in% rownames(ct)) {
      r  <- ct["trt_transfer", ]
      data.table(spec  = names(formulae)[i],
                 outcome = label,
                 beta  = unname(r[1]),
                 se    = unname(r[2]),
                 t     = unname(r[3]),
                 p     = unname(r[4]),
                 N     = length(fit$residuals),
                 R2    = summary(fit)$r.squared)
    } else NULL
  })
  list(fits = fits, table = rbindlist(out))
}

wage_results <- fit_and_extract(wage_specs, ba, "log hourly wage")
ba_results   <- fit_and_extract(ba_specs,   cc, "BA completion")

# ---------- 5. dollar conversion (use Stage 4 / Stage 10 benchmark) -------
fte_2024 <- median(exp(ba$log_hourly), na.rm = TRUE) * 2080
wage_results$table[, dollar_yr := round(beta * fte_2024, 0)]

# ---------- 6. WRITE TABLE 31 (Andrews Table 5 replica) -------------------
sink(OUT_T31, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 19 -- TABLE 31 (replica of Andrews-Li-Lovenheim 2014 Table 5)\n")
cat(" Differences in earnings between direct attendees (4yr-native) and\n")
cat(" transfers (2yr-to-4yr), conditional on graduation (BA holders only)\n")
cat("=================================================================\n\n")

cat(sprintf("Sample (BA holders with wage observed): N range %d - %d\n\n",
            min(wage_results$table$N), max(wage_results$table$N)))

cat("                              Spec 1         Spec 2         Spec 3\n")
cat("                            (HS-proxy)    (+ Demog+HS)    (+ Major)\n")
cat("--------------------------------------------------------------------\n")
ws <- wage_results$table
star <- function(p) ifelse(p < 0.01, "***",
                    ifelse(p < 0.05, "** ",
                    ifelse(p < 0.10, "*  ", "   ")))
cat(sprintf("Transfer beta(log)       %+7.4f%s    %+7.4f%s    %+7.4f%s\n",
            ws$beta[1], star(ws$p[1]),
            ws$beta[2], star(ws$p[2]),
            ws$beta[3], star(ws$p[3])))
cat(sprintf("       (Robust SE)      (%6.4f)      (%6.4f)      (%6.4f)\n",
            ws$se[1], ws$se[2], ws$se[3]))
cat(sprintf("Approx $/yr at $%-5.0f   %+7.0f       %+7.0f       %+7.0f\n",
            fte_2024, ws$dollar_yr[1], ws$dollar_yr[2], ws$dollar_yr[3]))
cat(sprintf("Observations             %d           %d           %d\n",
            ws$N[1], ws$N[2], ws$N[3]))
cat(sprintf("R-squared                %.3f         %.3f         %.3f\n",
            ws$R2[1], ws$R2[2], ws$R2[3]))
cat("--------------------------------------------------------------------\n")
cat("HS proxy (AFQT, HS GPA, region@12, MSA@12)    YES  YES  YES\n")
cat("Demographic (sex, race, log fam inc, par ed)  no   YES  YES\n")
cat("College major (7 NCES CIP-2010 groups)        no   no   YES\n")
cat("hourly_year FE (panel-time)                   YES  YES  YES\n")
cat("Robust SEs (HC1)                              YES  YES  YES\n")
cat("--------------------------------------------------------------------\n")
cat("*** p<0.01, ** p<0.05, * p<0.10\n\n")

cat("--- ALL (2014) Table 5 reference values: CC -> UT row -----\n")
cat("  Spec 1 (HS-FE only):           -0.189 (s.e. 0.015)\n")
cat("  Spec 2 (+ Demog + HS):         -0.138 (s.e. 0.015)\n")
cat("  Spec 3 (+ Major + College GPA):-0.092 (s.e. 0.014)\n")
cat("  Andrews et al. note: adding college controls cuts |beta| ~50%.\n")
cat("  We replicate this descriptive pattern (ABM 2012 caveat: post-tx\n")
cat("  major control is endogenous; treat the M2->M3 shift as descriptive\n")
cat("  composition, not causal mediation).\n")
sink()
fwrite(wage_results$table, OUT_T31c)

# ---------- 7. WRITE TABLE 32 (Andrews Table 4 replica) -------------------
sink(OUT_T32, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 19 -- TABLE 32 (replica of Andrews-Li-Lovenheim 2014 Table 4)\n")
cat(" Differences in BA attainment, full sample (ever attended 2yr)\n")
cat(" Sample: respondents who started at a 2yr (CC enrollees)\n")
cat("=================================================================\n\n")

cat(sprintf("Sample (ever-2yr): N range %d - %d\n\n",
            min(ba_results$table$N), max(ba_results$table$N)))

bs <- ba_results$table
cat("                              Spec 1         Spec 2         Spec 3\n")
cat("                            (HS-proxy)    (+ Demog+HS)    (+ Major)\n")
cat("--------------------------------------------------------------------\n")
cat(sprintf("Transfer beta (LPM)      %+7.4f%s    %+7.4f%s    %+7.4f%s\n",
            bs$beta[1], star(bs$p[1]),
            bs$beta[2], star(bs$p[2]),
            bs$beta[3], star(bs$p[3])))
cat(sprintf("       (Robust SE)      (%6.4f)      (%6.4f)      (%6.4f)\n",
            bs$se[1], bs$se[2], bs$se[3]))
cat(sprintf("Approx pp change         %+5.1f          %+5.1f          %+5.1f\n",
            100*bs$beta[1], 100*bs$beta[2], 100*bs$beta[3]))
cat(sprintf("Observations             %d           %d           %d\n",
            bs$N[1], bs$N[2], bs$N[3]))
cat(sprintf("R-squared                %.3f         %.3f         %.3f\n",
            bs$R2[1], bs$R2[2], bs$R2[3]))
cat("--------------------------------------------------------------------\n")
cat("*** p<0.01, ** p<0.05, * p<0.10\n\n")

cat("--- ALL (2014) Table 4 panel A reference: 'CC -> Other 4-year' col -\n")
cat("  Spec 1 (HS FE):                +0.005 (s.e. 0.003)  ~ +0.5pp\n")
cat("  Spec 2 (Demog + HS):           +0.030 (s.e. 0.003)  ~ +3.0pp\n")
cat("  Andrews et al. find that transfer is associated with HIGHER BA\n")
cat("  attainment in the full sample (because 2yr-only persisters often\n")
cat("  drop out). This is mechanically larger in NLSY97 because anyone\n")
cat("  observed on the BA->4yr pathway is by definition a transfer.\n")
sink()

# ---------- 8. HETEROGENEITY (Andrews Section 3.5) -------------------------
# We use Spec 2 (+ Demog + HS, no major control) as the preferred spec
# per ALL's discussion: "we view college controls as informative but
# urge some caution due to the potential endogeneity of college majors."
sink(OUT_T33, split = TRUE)
cat("=================================================================\n")
cat(" STAGE 19 -- TABLE 33 (replica of Andrews-Li-Lovenheim 2014, Sec 3.5)\n")
cat(" Heterogeneity by race and gender on log hourly wage\n")
cat(" Preferred spec: Spec 2 (+ Demog + HS), no major control\n")
cat("=================================================================\n\n")

# Race labels (NLSY97 KEY_RACE_ETHNICITY: 1=Black, 2=Hispanic, 3=Mixed,
#                                          4=Non-Black/Non-Hispanic)
race_lbl <- c("1" = "Black", "2" = "Hispanic",
              "3" = "Mixed",  "4" = "White/Other")

run_hetero <- function(subset_dat, label, drop_terms = character(0)) {
  if (nrow(subset_dat) < 50 || sum(subset_dat$trt_transfer, na.rm=TRUE) < 10) {
    return(data.table(group = label, beta = NA, se = NA, p = NA, N = nrow(subset_dat),
                      dollar_yr = NA_integer_))
  }
  # build formula by removing variables that are collinear within subset
  rhs <- spec2_rhs
  for (tm in drop_terms) {
    rhs <- gsub(paste0(" \\+ ", tm), "", rhs)
    rhs <- gsub(paste0(tm, " \\+ "), "", rhs)
  }
  f <- paste("log_hourly ~", rhs, year_fe)
  fit <- tryCatch(lm(as.formula(f), data = subset_dat),
                  error = function(e) NULL)
  if (is.null(fit)) {
    return(data.table(group = label, beta = NA, se = NA, p = NA,
                      N = nrow(subset_dat), dollar_yr = NA_integer_))
  }
  ct <- robust_se(fit)
  if (!"trt_transfer" %in% rownames(ct)) {
    return(data.table(group = label, beta = NA, se = NA, p = NA,
                      N = nrow(subset_dat), dollar_yr = NA_integer_))
  }
  r <- ct["trt_transfer", ]
  data.table(group     = label,
             beta      = unname(r[1]),
             se        = unname(r[2]),
             p         = unname(r[4]),
             N         = length(fit$residuals),
             dollar_yr = round(unname(r[1]) * fte_2024, 0))
}

# By race -- drop race_f from RHS (subset has single race level)
het_race <- rbindlist(list(
  run_hetero(ba[dem_race == 4L], "White/Other", drop_terms = "race_f"),
  run_hetero(ba[dem_race == 1L], "Black",       drop_terms = "race_f"),
  run_hetero(ba[dem_race == 2L], "Hispanic",    drop_terms = "race_f"),
  run_hetero(ba[dem_race == 3L], "Mixed",       drop_terms = "race_f")
))

# By gender -- drop sex_f from RHS (subset has single gender level)
het_sex <- rbindlist(list(
  run_hetero(ba[dem_female == 0L], "Male",   drop_terms = "sex_f"),
  run_hetero(ba[dem_female == 1L], "Female", drop_terms = "sex_f")
))

# Pooled (full sample, Spec 2) for reference
pooled <- run_hetero(ba, "All BA holders (pooled)")

cat("--- (a) By race/ethnicity ---\n")
cat(sprintf("%-22s %10s %10s %10s %6s %12s\n",
            "Group", "beta(log)", "Robust SE", "p", "N", "$/yr"))
for (i in seq_len(nrow(het_race))) {
  cat(sprintf("%-22s %+10.4f %10.4f %10.4f %6d %+12.0f\n",
              het_race$group[i], het_race$beta[i], het_race$se[i],
              het_race$p[i], het_race$N[i], het_race$dollar_yr[i]))
}

cat("\n--- (b) By gender ---\n")
cat(sprintf("%-22s %10s %10s %10s %6s %12s\n",
            "Group", "beta(log)", "Robust SE", "p", "N", "$/yr"))
for (i in seq_len(nrow(het_sex))) {
  cat(sprintf("%-22s %+10.4f %10.4f %10.4f %6d %+12.0f\n",
              het_sex$group[i], het_sex$beta[i], het_sex$se[i],
              het_sex$p[i], het_sex$N[i], het_sex$dollar_yr[i]))
}

cat("\n--- Pooled reference ---\n")
cat(sprintf("%-22s %+10.4f %10.4f %10.4f %6d %+12.0f\n",
            pooled$group[1], pooled$beta[1], pooled$se[1],
            pooled$p[1], pooled$N[1], pooled$dollar_yr[1]))

cat("\n--- ALL (2014) Section 3.5 reference findings ----------------------\n")
cat("  ALL find that earnings differences are similar across genders,\n")
cat("  with men's penalty slightly larger in absolute value.\n")
cat("  For race: estimates statistically insignificant for Black students\n")
cat("  due to sample size; Hispanic transfers similar to white transfers.\n")
sink()

# CSV summary
fwrite(rbind(
  het_race[, .(strat = "race",   group, beta, se, p, N, dollar_yr)],
  het_sex [, .(strat = "gender", group, beta, se, p, N, dollar_yr)],
  data.table(strat = "pooled", group = pooled$group[1], beta = pooled$beta[1],
             se = pooled$se[1], p = pooled$p[1], N = pooled$N[1],
             dollar_yr = pooled$dollar_yr[1])
), OUT_T33c)

# ---------- 9. modelsummary side-by-side LaTeX/markdown table -------------
# This produces a publication-quality table (Andrews-style) saved as both
# markdown and LaTeX for easy inclusion in the dissertation.
ms_models <- list(
  "Spec 1 (HS-proxy)"    = wage_results$fits[[1]],
  "Spec 2 (+ Demog+HS)"  = wage_results$fits[[2]],
  "Spec 3 (+ Major)"     = wage_results$fits[[3]]
)
ms_se <- lapply(ms_models, function(m) sandwich::vcovHC(m, type = "HC1"))

# Reportable rows: Transfer coefficient + a few key controls
keep_terms <- c("trt_transfer"        = "Transfer (2yr->4yr)",
                "ability_afqt_pctile" = "AFQT percentile",
                "ability_hs_gpa"      = "HS GPA",
                "log_fam_inc"         = "Log family income",
                "ses_first_gen"       = "First-generation")
gof_keep <- c("nobs", "r.squared")

ms_md_path <- file.path(OUT_DIR, "table31_andrews_modelsummary.md")
ms_tex_path <- file.path(OUT_DIR, "table31_andrews_modelsummary.tex")

modelsummary::modelsummary(
  ms_models, vcov = ms_se,
  coef_map = keep_terms,
  gof_map  = c("nobs", "r.squared"),
  stars    = c('*' = 0.10, '**' = 0.05, '***' = 0.01),
  output   = ms_md_path,
  title    = "Wage regressions on transfer status (Andrews-Li-Lovenheim 2014 Table 5 replica). Robust SEs (HC1) in parentheses."
) |> suppressMessages()

modelsummary::modelsummary(
  ms_models, vcov = ms_se,
  coef_map = keep_terms,
  gof_map  = c("nobs", "r.squared"),
  stars    = c('*' = 0.10, '**' = 0.05, '***' = 0.01),
  output   = ms_tex_path,
  title    = "Wage regressions on transfer status (Andrews-Li-Lovenheim 2014 Table 5 replica). Robust SEs (HC1) in parentheses."
) |> suppressMessages()

cat(sprintf("\n[19] Wrote %s\n", basename(OUT_T31)))
cat(sprintf("[19] Wrote %s\n", basename(OUT_T31c)))
cat(sprintf("[19] Wrote %s\n", basename(OUT_T32)))
cat(sprintf("[19] Wrote %s\n", basename(OUT_T33)))
cat(sprintf("[19] Wrote %s\n", basename(OUT_T33c)))
cat(sprintf("[19] Wrote %s + %s (publication-quality)\n",
            basename(ms_md_path), basename(ms_tex_path)))
cat("[19] Done.\n")
