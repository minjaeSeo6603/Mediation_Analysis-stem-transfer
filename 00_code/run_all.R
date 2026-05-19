# Master replication script. Runs every analysis in dependency order
# and writes all paper-cited tables and figures to 02_outputs/.
#
# Usage:   Rscript 00_code/run_all.R
# Or interactively:  source(here::here("00_code", "run_all.R"))

source(here::here("00_code", "00_helpers", "_helpers.R"))

steps <- list(
  cleaning = c(
    "01_cleaning/01_load_raw.R",
    "01_cleaning/02_build_analysis.R",
    "01_cleaning/01b_attach_mhi5.R"
  ),
  descriptives = c(
    "02_descriptives/03_descriptives.R",
    "02_descriptives/viz_01_distribution.R"
  ),
  main_penalty = c(
    "03_main_penalty/04_miller_comparison.R",
    "03_main_penalty/20_low_income_headline.R"
  ),
  mechanism = c(
    "04_mechanism/05_mental_health_mechanism.R",
    "04_mechanism/08_occupation_lockout.R",
    "04_mechanism/22_latent_skill_factors.R"
  ),
  andrews = c(
    "05_andrews/19_andrews_paths.R"
  ),
  psm = c(
    "06_psm/10_psm_analysis.R",
    "06_psm/15_bootstrap_psm.R"
  ),
  heterogeneity = c(
    "07_heterogeneity/13_aa_track_heterogeneity.R",
    "07_heterogeneity/16_track_robustness.R",
    "07_heterogeneity/17_h4_stem_firstgen.R"
  ),
  robustness = c(
    "08_robustness/18_major_endogeneity_check.R",
    "08_robustness/21_common_sample_ladder.R",
    "08_robustness/22a_missingness_analysis.R"
  ),
  mediation = c(
    "09_mediation/22_acme_mediation.R"
  ),
  visualization = c(
    "10_visualization/viz_02_mobility.R"
  )
)

t0 <- Sys.time()
for (group in names(steps)) {
  cat(sprintf("\n========== %s ==========\n", toupper(group)))
  for (s in steps[[group]]) {
    cat(sprintf(">>> %s\n", s))
    t1 <- Sys.time()
    source(here::here("00_code", s), echo = FALSE, max.deparse.length = Inf)
    cat(sprintf("    done in %.1fs\n", as.numeric(Sys.time() - t1, units = "secs")))
  }
}
cat(sprintf("\nAll steps completed in %.1f min.\n",
            as.numeric(Sys.time() - t0, units = "mins")))
cat("Tables : 02_outputs/tables/\n")
cat("Figures: 02_outputs/figures/\n")
