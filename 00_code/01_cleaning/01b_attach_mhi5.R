# Stage 1b: attach post-treatment MHI-5 scores (2004/2006/2008) from
# minjaeseo-3 extract onto analysis_ready.rds. Higher MHI-5 = better MH.

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages("data.table")

ANALYTIC <- file.path(PROC_DIR, "analysis_ready.rds")
EXTRACT  <- file.path(RAW_DIR, "minjaeseo-3", "minjaeseo-3.csv")
stopifnot(file.exists(ANALYTIC), file.exists(EXTRACT))

mhi <- build_mhi5_scores(EXTRACT)
setnames(mhi, c("mhi5_2004","mhi5_2006","mhi5_2008"),
              c("psych_mhi5_2004","psych_mhi5_2006","psych_mhi5_2008"))

d <- as.data.table(readRDS(ANALYTIC))
for (v in c("psych_mhi5_2004","psych_mhi5_2006","psych_mhi5_2008"))
  if (v %in% names(d)) d[, (v) := NULL]
d <- merge(d, mhi, by = "id_pubid", all.x = TRUE)

cat(sprintf("[01b] N = %d, %d cols after MHI-5 merge\n", nrow(d), ncol(d)))
print(d[samp_has_ba == 1L, .(
  N04 = sum(!is.na(psych_mhi5_2004)), mean04 = round(mean(psych_mhi5_2004, na.rm=TRUE),2),
  N06 = sum(!is.na(psych_mhi5_2006)), mean06 = round(mean(psych_mhi5_2006, na.rm=TRUE),2),
  N08 = sum(!is.na(psych_mhi5_2008)), mean08 = round(mean(psych_mhi5_2008, na.rm=TRUE),2)
), by = trt_transfer][order(trt_transfer)])

saveRDS(d, ANALYTIC)
cat("[01b] done.\n")
