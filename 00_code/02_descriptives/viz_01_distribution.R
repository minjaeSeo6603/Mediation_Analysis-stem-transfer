# Distribution plots: transfer vs non-transfer

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","ggplot2","scales","patchwork"))

OUT_DIR <- FIG_DIR
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ----- 1. load + earnings ---------------------------------------------------
d_an  <- as.data.table(readRDS(file.path(PROC_DIR, "analysis_ready.rds")))
d_raw <- as.data.table(readRDS(file.path(PROC_DIR, "raw_renamed.rds")))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L & !is.na(trt_transfer)]
ba[, transfer_lbl := factor(trt_transfer,
                            levels = c(0, 1),
                            labels = c("First-time freshman", "2yr to 4yr transfer"))]

# ----- 2. theme + palette --------------------------------------------------
COL_TRT  <- c("First-time freshman" = "#1F4E79",   # Oxford blue
              "2yr to 4yr transfer" = "#C8553D")    # rust
theme_set(theme_minimal(base_size = 14) +
          theme(legend.position    = "bottom",
                legend.title       = element_text(face = "bold", size = 12),
                legend.text        = element_text(size = 11),
                legend.key.size    = unit(0.8, "cm"),
                plot.title         = element_text(face = "bold", size = 16),
                plot.subtitle      = element_text(size = 12, color = "grey35"),
                plot.caption       = element_text(size = 10, color = "grey50"),
                axis.title         = element_text(face = "bold", size = 13),
                axis.text          = element_text(size = 11),
                panel.grid.minor   = element_blank()))

# helper to make group-median labels for legend
median_label <- function(dt, var, group_var) {
  meds <- dt[!is.na(get(var)),
             .(med = round(median(get(var)), 2)), by = get(group_var)]
  setnames(meds, "get", group_var)
  meds
}

# ----- 3. wage distribution --------------------------------------------------
ba[, wage_2024 := exp(log_hourly)]
wage_meds <- ba[!is.na(wage_2024) & wage_2024 < 200,
                .(med = round(median(wage_2024), 2)), by = transfer_lbl]
n_by_grp  <- ba[!is.na(wage_2024) & wage_2024 < 200, .N, by = transfer_lbl]

# build legend labels with N + median
leg_labels_wage <- mapply(function(g) {
  n <- n_by_grp[transfer_lbl == g, N]
  m <- wage_meds[transfer_lbl == g, med]
  sprintf("%s\n(N = %s, median = $%.2f/hr)", g, format(n, big.mark = ","), m)
}, names(COL_TRT))
names(leg_labels_wage) <- names(COL_TRT)

p1 <- ggplot(ba[!is.na(wage_2024) & wage_2024 < 200],
             aes(x = wage_2024, fill = transfer_lbl, color = transfer_lbl)) +
  geom_density(alpha = 0.30, linewidth = 0.7) +
  geom_vline(data = wage_meds, aes(xintercept = med, color = transfer_lbl),
             linetype = "dashed", linewidth = 0.7, show.legend = FALSE) +
  scale_x_continuous(labels = scales::label_dollar()) +
  scale_fill_manual(values = COL_TRT,  labels = leg_labels_wage) +
  scale_color_manual(values = COL_TRT, labels = leg_labels_wage) +
  labs(title    = "Hourly wage distribution by transfer status",
       subtitle = "NLSY97 BA holders. Dashed vertical lines mark group medians.",
       x        = "Hourly wage in 2024 dollars (CPI-deflated)",
       y        = "Density",
       fill     = "Group", color = "Group",
       caption  = "Truncated at $200/hr for readability. Sample: BA holders with non-missing wage.")
ggsave(file.path(OUT_DIR, "fig_dist_wage.pdf"), p1,
       width = 8, height = 5, device = cairo_pdf)

# ----- 4. AFQT distribution --------------------------------------------------
afqt_meds <- ba[!is.na(ability_afqt_pctile),
                .(med = round(median(ability_afqt_pctile), 1)), by = transfer_lbl]
afqt_n    <- ba[!is.na(ability_afqt_pctile), .N, by = transfer_lbl]
leg_afqt  <- mapply(function(g) {
  n <- afqt_n[transfer_lbl == g, N]; m <- afqt_meds[transfer_lbl == g, med]
  sprintf("%s\n(N = %s, median = %s)", g, format(n, big.mark = ","), m)
}, names(COL_TRT))
names(leg_afqt) <- names(COL_TRT)

p2 <- ggplot(ba[!is.na(ability_afqt_pctile)],
             aes(x = ability_afqt_pctile, fill = transfer_lbl, color = transfer_lbl)) +
  geom_density(alpha = 0.30, linewidth = 0.7) +
  geom_vline(data = afqt_meds, aes(xintercept = med, color = transfer_lbl),
             linetype = "dashed", linewidth = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = COL_TRT,  labels = leg_afqt) +
  scale_color_manual(values = COL_TRT, labels = leg_afqt) +
  labs(title    = "Cognitive ability (AFQT) distribution by transfer status",
       subtitle = "NLSY97 ASVAB Math + Verbal score, percentile 0 to 100",
       x        = "AFQT percentile (0 = lowest ability, 100 = highest)",
       y        = "Density",
       fill     = "Group", color = "Group",
       caption  = "Vertical dashed lines mark group medians. Higher score = stronger pre-college academic preparation.")
ggsave(file.path(OUT_DIR, "fig_dist_afqt.pdf"), p2,
       width = 8, height = 5, device = cairo_pdf)

# ----- 5. family-income distribution ---------------------------------------
ba[, fam_inc_thousands := ses_fam_income_earliest / 1000]
inc_sub  <- ba[!is.na(fam_inc_thousands) & fam_inc_thousands > 0 & fam_inc_thousands < 300]
inc_meds <- inc_sub[, .(med = round(median(fam_inc_thousands), 1)), by = transfer_lbl]
inc_n    <- inc_sub[, .N, by = transfer_lbl]
leg_inc  <- mapply(function(g) {
  n <- inc_n[transfer_lbl == g, N]; m <- inc_meds[transfer_lbl == g, med]
  sprintf("%s\n(N = %s, median = $%.1fK)", g, format(n, big.mark = ","), m)
}, names(COL_TRT))
names(leg_inc) <- names(COL_TRT)

p3 <- ggplot(inc_sub,
             aes(x = fam_inc_thousands, fill = transfer_lbl, color = transfer_lbl)) +
  geom_density(alpha = 0.30, linewidth = 0.7) +
  geom_vline(data = inc_meds, aes(xintercept = med, color = transfer_lbl),
             linetype = "dashed", linewidth = 0.7, show.legend = FALSE) +
  scale_x_continuous(labels = function(x) paste0("$", x, "K")) +
  scale_fill_manual(values = COL_TRT,  labels = leg_inc) +
  scale_color_manual(values = COL_TRT, labels = leg_inc) +
  labs(title    = "Family income at 1997 baseline",
       subtitle = "Earliest non-missing CV_INCOME_FAMILY, in thousands of nominal dollars",
       x        = "Family income (thousands $, year of measurement)",
       y        = "Density",
       fill     = "Group", color = "Group",
       caption  = "Truncated at $300K for readability. Vertical dashed lines mark group medians.")
ggsave(file.path(OUT_DIR, "fig_dist_famincome.pdf"), p3,
       width = 8, height = 5, device = cairo_pdf)

# ----- 6. weeks-unemployed distribution -------------------------------------
un_sub  <- ba[!is.na(out_wks_unemp_strict)]
un_meds <- un_sub[, .(med = round(median(out_wks_unemp_strict), 0)), by = transfer_lbl]
un_n    <- un_sub[, .N, by = transfer_lbl]
leg_un  <- mapply(function(g) {
  n <- un_n[transfer_lbl == g, N]; m <- un_meds[transfer_lbl == g, med]
  sprintf("%s\n(N = %s, median = %s wks)", g, format(n, big.mark = ","), m)
}, names(COL_TRT))
names(leg_un) <- names(COL_TRT)

p4 <- ggplot(un_sub,
             aes(x = out_wks_unemp_strict, fill = transfer_lbl, color = transfer_lbl)) +
  geom_density(alpha = 0.30, linewidth = 0.7) +
  geom_vline(data = un_meds, aes(xintercept = med, color = transfer_lbl),
             linetype = "dashed", linewidth = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = COL_TRT,  labels = leg_un) +
  scale_color_manual(values = COL_TRT, labels = leg_un) +
  coord_cartesian(xlim = c(0, 200)) +
  labs(title    = "Lifetime weeks unemployed by transfer status",
       subtitle = "EMP_STATUS code 4 (actively unemployed) summed across the 1,597-week NLSY97 panel",
       x        = "Cumulative weeks unemployed (truncated at 200)",
       y        = "Density",
       fill     = "Group", color = "Group",
       caption  = "Strict definition: BLS U-3 logic, only 'actively searching' weeks counted. Dashed lines = group medians.")
ggsave(file.path(OUT_DIR, "fig_dist_unempweeks.pdf"), p4,
       width = 8, height = 5, device = cairo_pdf)

# ----- 7. combined 2x2 ------------------------------------------------------
combined <- (p1 + p2) / (p3 + p4) +
  plot_annotation(title    = "Distribution comparisons: transfer vs non-transfer",
                  subtitle = "BA holders in NLSY97 (cohort born 1980-1984)",
                  theme    = theme(plot.title = element_text(face = "bold", size = 14)))
ggsave(file.path(OUT_DIR, "fig_dist_combined.pdf"), combined,
       width = 13, height = 8, device = cairo_pdf)

cat(sprintf("[viz-1] Wrote 5 PDFs to %s\n", OUT_DIR))
list.files(OUT_DIR, pattern = "^fig_dist", full.names = FALSE) |> print()
