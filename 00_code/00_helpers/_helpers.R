# =============================================================================
#  _helpers.R  --  Shared functions for all analysis stages
#  Project: "Mediation Analysis: STEM Transfer Penalty and Mental Health"
# -----------------------------------------------------------------------------
#  Source this at the top of any analysis script:
#       source(here::here("00_code", "00_helpers", "_helpers.R"))
#
#  All functions below are pure --- they only read inputs and return values.
#  All paths resolve relative to the project root (located via `here`).
# =============================================================================

# ----- portable project paths via `here` -------------------------------------
# `here::here()` walks up the file tree to find the project root marker
# (the .here file at the project root). All scripts can therefore be run
# from any working directory without editing paths.
if (!requireNamespace("here", quietly = TRUE)) {
  install.packages("here", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(library(here))

PROJECT_ROOT <- here::here()
RAW_DIR      <- here::here("01_data", "raw")
PROC_DIR     <- here::here("01_data", "processed")
TAB_DIR      <- here::here("02_outputs", "tables")
FIG_DIR      <- here::here("02_outputs", "figures")
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR,  recursive = TRUE, showWarnings = FALSE)

ensure_packages <- function(pkgs) {
  miss <- setdiff(pkgs, rownames(installed.packages()))
  if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
  suppressPackageStartupMessages(invisible(lapply(pkgs, library, character.only = TRUE)))
}


# ----- year extractor (robust) ----------------------------------------------
# Many NLSY column names contain "21300" or "2002" inside, so a naive
# `str_extract(x, "\\d{4}")` grabs the wrong thing. We always anchor at
# the END of the column name where the survey year lives: "_YYYY".
year_from_colname <- function(col_names) {
  yr <- regmatches(col_names, regexpr("_(\\d{4})$", col_names))
  yr <- gsub("_", "", yr)
  yr[yr == ""] <- NA
  as.integer(yr)
}


# ----- CPI deflation to 2024 dollars ----------------------------------------
# Source: BLS CPI-U annual averages.  Update if BLS revises 2024.
CPI_INDEX <- c("2017"=245.120, "2019"=255.657, "2021"=270.970,
               "2023"=304.702, "2024"=313.689)
TARGET_CPI_YEAR <- "2024"

inflate_to_target_year <- function(nominal, year_of_measure) {
  if (length(nominal) == 0) return(numeric(0))
  factor <- CPI_INDEX[TARGET_CPI_YEAR] / CPI_INDEX[as.character(year_of_measure)]
  ifelse(is.na(nominal) | is.na(year_of_measure), NA_real_, nominal * factor)
}


# ----- build per-respondent hourly wage in 2024 dollars ---------------------
# `d_raw`     : the wide raw data.table (must have CV_HRLY_COMPENSATION.01_YYYY)
# `pubid_col` : name of the PUBID column ("PUBID_1997")
# Returns a data.table keyed on `id_pubid` with:
#   hourly_year          (2017/2019/2021/2023, newest first)
#   hourly_dollars_nom   (nominal dollars)
#   hourly_dollars_2024  (CPI-deflated to 2024)
#   log_hourly           (log of 2024 dollars)
build_earnings_2024 <- function(d_raw, pubid_col = "PUBID_1997") {
  hrly_cols <- grep("^CV_HRLY_COMPENSATION\\.01_(20(17|19|21|23))$",
                    names(d_raw), value = TRUE)
  hrly_cols <- hrly_cols[order(year_from_colname(hrly_cols), decreasing = TRUE)]
  yrs       <- year_from_colname(hrly_cols)

  m <- as.matrix(d_raw[, ..hrly_cols])
  m[m <= 0] <- NA   # CV_HRLY_COMPENSATION = cents/hour; non-positive = bad

  # for each row: most-recent non-missing value AND the year it came from
  most_recent <- apply(m, 1L, function(x){
    v <- x[!is.na(x)]; if (length(v)) v[1] else NA_real_
  })
  yr_idx <- apply(m, 1L, function(x){
    i <- which(!is.na(x))[1]; if (length(i)) i else NA_integer_
  })
  hourly_year <- yrs[yr_idx]

  earn <- data.table::data.table(
    id_pubid           = d_raw[[pubid_col]],
    hourly_year        = hourly_year,
    hourly_dollars_nom = most_recent / 100      # cents -> dollars
  )
  earn[, hourly_dollars_2024 := inflate_to_target_year(hourly_dollars_nom, hourly_year)]
  earn[, log_hourly          := log(hourly_dollars_2024)]
  earn
}


# ----- occupation 2002 Census -> 10 broad groups ----------------------------
occ_to_group <- function(x) {
  g <- rep(NA_integer_, length(x))
  g[x >=   10 & x <=  950] <- 1L   # Management/Business/Financial
  g[x >= 1000 & x <= 1960] <- 2L   # STEM (math, comp sci, engineering)
  g[x >= 2200 & x <= 2550] <- 3L   # Education / Library
  g[x >= 2000 & x <= 2150] <- 4L   # Legal / Counseling (we lump these)
  g[x >= 2600 & x <= 2960] <- 4L   # Arts / Media
  g[x >= 3000 & x <= 3260] <- 5L   # Health Practitioners (high pay)
  g[x >= 3300 & x <= 3950] <- 6L   # Health Support / Protective
  g[x >= 4000 & x <= 4650] <- 7L   # Service (food / cleaning / personal)
  g[x >= 4700 & x <= 5930] <- 8L   # Sales / Office / Admin
  g[x >= 6000 & x <= 9750] <- 9L   # Blue collar / construction / transport
  g[x >= 9800]              <- 10L # Military / ACS special
  g
}
OCC_GROUP_LABELS <- c("1"="Management/Business",
                      "2"="STEM",
                      "3"="Education/Library",
                      "4"="Legal/Arts/Counsel",
                      "5"="Health Practitioners",
                      "6"="Health Support/Protective",
                      "7"="Service (food/cleaning)",
                      "8"="Sales/Office/Admin",
                      "9"="Blue collar/transport",
                      "10"="Military/Other")


# ----- industry 2002 Census -> 10 BLS-standard groups ----------------------
ind_to_group <- function(x) {
  g <- rep(NA_integer_, length(x))
  g[x >=  170 & x <=  290] <- 1L   # Agriculture / Forestry
  g[x >=  370 & x <=  490] <- 2L   # Mining
  g[x >=  570 & x <=  690] <- 3L   # Utilities
  g[x ==  770]              <- 4L  # Construction
  g[x >= 1070 & x <= 3990] <- 5L   # Manufacturing
  g[x >= 4070 & x <= 4590] <- 6L   # Wholesale trade
  g[x >= 4670 & x <= 5790] <- 7L   # Retail trade
  g[x >= 6070 & x <= 6390] <- 8L   # Transport / Warehouse
  g[x >= 6470 & x <= 6780] <- 9L   # Information / FIRE / Pro services
  g[x >= 6870 & x <= 9890] <- 10L  # Education / Health / Public admin
  g
}


# ----- NCES CIP 2010 major code -> 7 broad groups ---------------------------
cip_to_group <- function(x) {
  g <- rep(NA_integer_, length(x))
  g[x %in% c(11, 14, 15, 26, 27, 28, 29, 40, 41)] <- 1L   # STEM
  g[x == 52]                                       <- 2L   # Business
  g[x %in% c(51, 60, 34)]                          <- 3L   # Health
  g[x == 13]                                       <- 4L   # Education
  g[x %in% c(42, 44, 45)]                          <- 5L   # Social Sciences
  g[x %in% c(16, 23, 24, 38, 39, 50, 54)]          <- 6L   # Humanities/Arts
  g[is.na(g) & !is.na(x)]                          <- 7L   # Vocational/Other
  g
}
MAJOR_GROUP_LABELS <- c("1"="STEM","2"="Business","3"="Health","4"="Education",
                        "5"="Soc Sciences","6"="Humanities/Arts","7"="Other/Vocat")


# ----- pretty printer for stepped OLS results -------------------------------
# `models`  : named list of lm() fits (M1, M2, ...)
# `coef`    : the coefficient name to track (default "trt_transfer")
print_stepped_coef <- function(models, coef = "trt_transfer") {
  for (nm in names(models)) {
    s  <- summary(models[[nm]]); co <- s$coefficients
    if (coef %in% rownames(co)) {
      r <- co[coef, ]
      cat(sprintf("  %-15s beta = %+8.4f  SE=%.4f  t=%5.2f  p=%.4f  N=%d  R2=%.3f\n",
          nm, r["Estimate"], r["Std. Error"], r["t value"],
          r["Pr(>|t|)"], length(models[[nm]]$residuals), s$r.squared))
    }
  }
}


# ----- get most recent non-missing value across columns -------------------
# Useful for "most recent occupation", "most recent major", etc.
# `cols` are assumed to be ordered NEWEST FIRST.
most_recent_nonmissing <- function(d_raw, cols) {
  m <- as.matrix(d_raw[, ..cols])
  apply(m, 1L, function(x){
    v <- x[!is.na(x)]; if (length(v)) v[1] else NA_real_
  })
}


# ----- MHI-5 (Mental Health Inventory-5) scoring  ---------------------------
# Source: minjaeseo-3 extract. NLSY97 fields YSAQ-282{C,D,E,F,G} measured in
# 2004/2006/2008. Each item is 1-4, "All of the time" -> "None of the time".
#
# Items C (nervous), E (down/blue), G (depressed) are NEGATIVE-framed:
#   raw value 1 = symptomatic ALL the time (worst MH).
#   raw value 4 = symptomatic NONE of the time (best MH).
#
# Items D (calm/peaceful), F (happy) are POSITIVE-framed:
#   raw value 1 = positive emotion ALL the time (best MH).
#   raw value 4 = positive emotion NONE of the time (worst MH).
#   --> we REVERSE these to align direction.
#
# After reversing D and F, sum the 5 items to get MHI-5 score in [5, 20]:
#   higher = BETTER mental health.
#
# `extract_csv` : path to minjaeseo-3.csv
# Returns data.table keyed on id_pubid with mhi5_2004, mhi5_2006, mhi5_2008.
build_mhi5_scores <- function(extract_csv) {
  ensure_packages(c("data.table"))
  raw <- data.table::fread(extract_csv)
  # NLSY missing-value sentinels:  -1 to -5 -> NA
  for (col in setdiff(names(raw), "R0000100"))
    raw[get(col) < 0, (col) := NA_integer_]
  # 2004 items
  raw[, mhi5_2004 := S4681900 + (5L - S4682000) + S4682100 +
                     (5L - S4682200) + S4682300]
  # 2006 items
  raw[, mhi5_2006 := S8332300 + (5L - S8332400) + S8332500 +
                     (5L - S8332600) + S8332700]
  # 2008 items
  raw[, mhi5_2008 := T2782600 + (5L - T2782700) + T2782800 +
                     (5L - T2782900) + T2783000]
  out <- raw[, .(id_pubid = R0000100, mhi5_2004, mhi5_2006, mhi5_2008)]
  out
}
