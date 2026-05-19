# Stage 1: load minjaeseo-1 and minjaeseo-2 extracts, merge on PUBID.
# Output: 01_data/processed/raw_renamed.rds

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table", "stringr"))

load_extract <- function(extract_dir, slug) {
  csv_file  <- file.path(extract_dir, paste0(slug, ".csv"))
  rnum_file <- file.path(extract_dir, paste0(slug, ".NLSY97"))
  qname_r   <- file.path(extract_dir, paste0(slug, ".R"))
  stopifnot(file.exists(csv_file), file.exists(rnum_file), file.exists(qname_r))

  rnums <- readLines(rnum_file); rnums <- rnums[nzchar(trimws(rnums))]

  rl      <- readLines(qname_r)
  q_start <- grep("^qnames\\s*=\\s*function", rl)[1]
  q_end   <- q_start + grep("^\\s*return\\(data\\)", rl[q_start:length(rl)])[1] - 1
  qchunk  <- rl[(q_start + 1):(q_end - 1)]
  qnames  <- gsub('"', '', regmatches(qchunk, regexpr('"[^"]+"', qchunk)))
  qnames  <- qnames[nzchar(qnames)]
  stopifnot(length(qnames) == length(rnums))

  dt <- fread(csv_file, header = TRUE, na.strings = character(0), showProgress = FALSE)
  stopifnot(identical(names(dt), rnums))

  # NLSY missing-value sentinels: -1..-5 -> NA
  for (j in seq_along(dt)) {
    v <- dt[[j]]
    if (is.numeric(v)) set(dt, i = which(v %in% c(-1,-2,-3,-4,-5)), j = j, value = NA)
  }
  setnames(dt, old = names(dt), new = qnames)
  message(sprintf("[01] %s: %d x %d", slug, nrow(dt), ncol(dt)))
  dt
}

ex1 <- load_extract(file.path(RAW_DIR, "minjaeseo-1"), "minjae_research_01")
ex2 <- load_extract(file.path(RAW_DIR, "minjaeseo-2"), "minjaeseo-2")

stopifnot("PUBID_1997" %in% names(ex1), "PUBID_1997" %in% names(ex2))
new_in_ex2 <- setdiff(names(ex2), names(ex1))
merged <- merge(ex1, ex2[, c("PUBID_1997", new_in_ex2), with = FALSE],
                by = "PUBID_1997", all.x = TRUE)
stopifnot(nrow(merged) == nrow(ex1))

cat(sprintf("[01] merged: %d x %d (ex1=%d + new=%d)\n",
            nrow(merged), ncol(merged), ncol(ex1), length(new_in_ex2)))

OUT_RDS <- file.path(PROC_DIR, "raw_renamed.rds")
saveRDS(merged, OUT_RDS, compress = "xz")
cat(sprintf("[01] saved %s (%.1f MB)\n", basename(OUT_RDS), file.info(OUT_RDS)$size / 1e6))
