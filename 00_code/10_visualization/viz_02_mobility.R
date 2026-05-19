# Intergenerational mobility plots

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","ggplot2","scales","patchwork"))

OUT_DIR <- FIG_DIR

d_an  <- as.data.table(readRDS(file.path(PROC_DIR, "analysis_ready.rds")))
d_raw <- as.data.table(readRDS(file.path(PROC_DIR, "raw_renamed.rds")))
earn  <- build_earnings_2024(d_raw)
d  <- merge(d_an, earn, by = "id_pubid", all.x = TRUE)
ba <- d[samp_has_ba == 1L & !is.na(trt_transfer) & !is.na(log_hourly) &
        !is.na(ses_fam_income_earliest) & ses_fam_income_earliest > 0]

ba[, transfer_lbl := factor(trt_transfer, levels = c(0, 1),
                            labels = c("First-time freshman", "2yr to 4yr transfer"))]

COL_TRT <- c("First-time freshman" = "#1F4E79",
             "2yr to 4yr transfer" = "#C8553D")

theme_set(theme_minimal(base_size = 14) +
          theme(legend.position    = "bottom",
                legend.title       = element_text(face = "bold", size = 12),
                legend.text        = element_text(size = 11),
                legend.key.size    = unit(0.8, "cm"),
                plot.title         = element_text(face = "bold", size = 16),
                plot.subtitle      = element_text(size = 12, color = "grey35"),
                plot.caption       = element_text(size = 10, color = "grey50"),
                axis.title         = element_text(face = "bold", size = 13),
                axis.text          = element_text(size = 11)))

# 1.  RANK-RANK MOBILITY SCATTER  (Chetty-style)
# Step (a): assign each respondent a percentile rank in (i) parent income
# at 1997 baseline and (ii) own hourly wage in 2024 dollars.
ba[, parent_rank := frank(ses_fam_income_earliest, ties.method = "average") /
                     .N * 100]
ba[, child_rank  := frank(log_hourly,             ties.method = "average") /
                     .N * 100]

# Step (b): within each transfer group, bin parents into 20 ventiles, plot
# mean child rank per bin.
ba[, parent_bin := cut(parent_rank, breaks = seq(0, 100, by = 5),
                       include.lowest = TRUE, labels = FALSE)]
binned <- ba[, .(parent_mid = mean(parent_rank),
                 child_mean = mean(child_rank),
                 N          = .N),
              by = .(transfer_lbl, parent_bin)][order(transfer_lbl, parent_bin)]

slopes <- ba[, .(slope     = coef(lm(child_rank ~ parent_rank))[2],
                 intercept = coef(lm(child_rank ~ parent_rank))[1],
                 N         = .N),
              by = transfer_lbl]
leg_rr <- mapply(function(g) {
  s <- slopes[transfer_lbl == g, slope]
  n <- slopes[transfer_lbl == g, N]
  sprintf("%s\n(N = %s, rank-rank slope = %.3f)",
          g, format(n, big.mark = ","), s)
}, names(COL_TRT))
names(leg_rr) <- names(COL_TRT)

p_rr <- ggplot(binned, aes(x = parent_mid, y = child_mean, color = transfer_lbl)) +
  geom_point(aes(size = N), alpha = 0.85) +
  geom_smooth(data = ba, aes(x = parent_rank, y = child_rank,
                              color = transfer_lbl, fill = transfer_lbl),
              method = "lm", se = TRUE, alpha = 0.15, linewidth = 0.8,
              inherit.aes = FALSE) +
  scale_color_manual(values = COL_TRT, labels = leg_rr, name = "Group") +
  scale_fill_manual(values  = COL_TRT, labels = leg_rr, name = "Group") +
  scale_size_continuous(range = c(2, 7), guide = "none") +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(title    = "Intergenerational mobility: parent income rank vs child wage rank",
       subtitle = "Chetty-style binned scatter. Steeper slope = stronger parent-child wage dependence (lower mobility).",
       x        = "Parent income percentile at 1997 baseline (0 = poorest, 100 = richest)",
       y        = "Child hourly wage percentile in 2024 dollars",
       caption  = "Each dot is one ventile (5%) of parents. Dot size = number of respondents in that bin. Lines: linear fit with 95% CI.")
ggsave(file.path(OUT_DIR, "fig_mobility_rankrank.pdf"), p_rr,
       width = 10, height = 6.5, device = cairo_pdf)

# 2.  PENALTY DECOMPOSITION  (Stage 4 result, ladder chart)
# We display the |beta(transfer)| at each step of the spec ladder, in
# dollars-per-year at the median FTE wage. The shape tells the story:
# big drop at ability + Achenbach (pre-treatment selection); small drop at
# MHI-5 2004 (post-treatment mediator); residual remaining at M7.
#
# Numbers come from Stage 4 (`table3_miller_comparison.txt`) with
# hourly_year FE + Achenbach/MHI split decomposition.
fte_wage  <- 88181
ladder_dt <- data.table(
  step  = factor(c("M1\nRaw","M2\n+Ability","M3\n+Demog","M4\n+SES",
                    "M5a\n+Achenbach","M5b\n+MHI 2004",
                    "M6\n+ParentEd","M7\n+Geog"),
                 levels = c("M1\nRaw","M2\n+Ability","M3\n+Demog","M4\n+SES",
                             "M5a\n+Achenbach","M5b\n+MHI 2004",
                             "M6\n+ParentEd","M7\n+Geog")),
  beta  = c(0.1320, 0.0672, 0.0800, 0.0859,
            0.0496, 0.0446, 0.0440, 0.0616),
  type  = c("baseline","pre","pre","pre",
            "confounder","mediator","pre","pre"))
ladder_dt[, dollars := round(beta * fte_wage, 0)]
ladder_dt[, label   := paste0("-", scales::label_dollar()(dollars))]

COL_DEC2 <- c("baseline"   = "#3D3D3D",
              "pre"        = "#69A9C7",
              "confounder" = "#1F4E79",
              "mediator"   = "#A6611A",
              "residual"   = "#C8553D")

p_dec <- ggplot(ladder_dt, aes(x = step, y = dollars, fill = type)) +
  geom_col(width = 0.7, alpha = 0.9) +
  geom_text(aes(label = label), vjust = -0.4, size = 3.4, color = "grey15") +
  scale_y_continuous(labels = function(x) paste0("-", scales::label_dollar()(x)),
                     limits = c(0, 13500),
                     breaks = seq(0, 12000, 3000)) +
  scale_fill_manual(values = COL_DEC2, name = NULL,
                    labels = c("baseline"   = "Raw (M1)",
                               "pre"        = "Pre-treatment selection",
                               "confounder" = "Achenbach 1997 (Heckman)",
                               "mediator"   = "MHI-5 2004 (mechanism)",
                               "residual"   = "Residual")) +
  labs(title    = "Decomposing the transfer earnings penalty",
       subtitle = paste("Stepped OLS with hourly_year FE.",
                        "$/yr at $88K median FTE wage.",
                        "Taller bar = larger remaining transfer wage gap."),
       x = NULL, y = "Penalty magnitude ($/yr)",
       caption = paste("Ability absorbs 49.1% of raw penalty.",
                       "Achenbach 1997 (pre-treatment confounder, Heckman channel)",
                       "absorbs an additional 27.5%.",
                       "MHI-5 2004 (post-treatment candidate mediator)",
                       "absorbs another 3.8%.",
                       "Residual = 46.6% (unexplained).")) +
  theme(axis.text.x      = element_text(size = 8.5, lineheight = 0.9),
        legend.position  = "bottom",
        plot.caption     = element_text(size = 9, color = "grey40",
                                        lineheight = 1.15))
ggsave(file.path(OUT_DIR, "fig_mobility_decomp.pdf"), p_dec,
       width = 11, height = 6.5, device = cairo_pdf)

# 3.  SUBGROUP MOBILITY HEATMAP  (Mountjoy-style, 2x2 by AFQT and SES)
ba[, afqt_high  := factor(as.integer(ability_afqt_pctile >=
                                     median(ability_afqt_pctile, na.rm = TRUE)),
                          levels = c(0, 1),
                          labels = c("Low AFQT (below median)",
                                     "High AFQT (above median)"))]
ba[, ses_high   := factor(as.integer(ses_fam_income_earliest >=
                                     median(ses_fam_income_earliest, na.rm = TRUE)),
                          levels = c(0, 1),
                          labels = c("Low family income",
                                     "High family income"))]

quad <- ba[, .(mean_wage = round(mean(exp(log_hourly), na.rm = TRUE), 1),
               n         = .N,
               trt_share = round(mean(trt_transfer, na.rm = TRUE) * 100, 1)),
            by = .(afqt_high, ses_high)]

p_sub <- ggplot(quad, aes(x = ses_high, y = afqt_high, fill = mean_wage)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("$%.1f / hr\n(N = %d)\nTransfer = %.0f%%",
                                mean_wage, n, trt_share)),
            color = "white", size = 3.5, fontface = "bold") +
  scale_fill_gradient(low = "#C8553D", high = "#1F4E79",
                      name = "Mean hourly\nwage 2024 $") +
  labs(title    = "Wages by ability and family-income quadrant",
       subtitle = "BA holders. The high-AFQT, high-income cell is the upward-mobility ceiling.",
       x = NULL, y = NULL) +
  theme(axis.text = element_text(size = 10),
        legend.position = "right")
ggsave(file.path(OUT_DIR, "fig_mobility_subgroup.pdf"), p_sub,
       width = 8, height = 5, device = cairo_pdf)

# 4.  MENTAL HEALTH MEDIATION BY TIMING  (Stage 5 robustness panel)
# Shows the Baron-Kenny mediation share via mental health, computed at
# four different post-treatment measurement timings. Pattern: mediation
# share GROWS as MH is measured further post-treatment, consistent with
# accumulating mental-health -> wage feedback. Numbers from Stage 5.
mh_panel <- data.table(
  measure = factor(c("MH 2000\n(orig, age 16-20)\nborderline pre-tx",
                      "MHI-5 2004\n(age 20-24)\nMAIN",
                      "MHI-5 2006\n(age 22-26)",
                      "MHI-5 2008\n(age 24-28)\nrobustness"),
                    levels = c("MH 2000\n(orig, age 16-20)\nborderline pre-tx",
                               "MHI-5 2004\n(age 20-24)\nMAIN",
                               "MHI-5 2006\n(age 22-26)",
                               "MHI-5 2008\n(age 24-28)\nrobustness")),
  share   = c(-6.6, 10.1, 4.6, 30.8),
  color   = c("#9CA3AF","#1F4E79","#69A9C7","#C8553D"))

p_mh <- ggplot(mh_panel, aes(x = measure, y = share, fill = color)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("%+.1f%%", share)),
            vjust = ifelse(mh_panel$share > 0, -0.4, 1.3),
            size = 4.0, color = "grey15", fontface = "bold") +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.4) +
  scale_fill_identity() +
  scale_y_continuous(limits = c(-12, 38), breaks = seq(-10, 35, 5),
                     labels = function(x) paste0(x, "%")) +
  labs(title    = "Mental-health mediation grows with post-treatment timing",
       subtitle = paste("Baron-Kenny share of transfer earnings penalty",
                        "mediated by mental health, by measurement year"),
       x = NULL, y = "Mediation share (% of penalty)",
       caption = paste("Total c estimated under Achenbach 1997 control.",
                       "Direct c' adds the indicated MH measure.",
                       "Path-level coefficients individually NS at p<0.05;",
                       "share is OLS-correlational, not causal.")) +
  theme(axis.text.x = element_text(size = 9, lineheight = 0.95),
        plot.caption = element_text(size = 9, color = "grey40",
                                    lineheight = 1.15))
ggsave(file.path(OUT_DIR, "fig_mh_mediation_timing.pdf"), p_mh,
       width = 10, height = 6, device = cairo_pdf)

cat(sprintf("[viz-2] Wrote mobility + MH-timing PDFs to %s\n", OUT_DIR))
list.files(OUT_DIR, pattern = "^fig_mobility|^fig_mh", full.names = FALSE) |> print()
