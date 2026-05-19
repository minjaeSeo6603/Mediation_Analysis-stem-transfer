# Stage 2: build analytic dataset from raw_renamed.rds.
# Defines treatment (transfer = 2yr -> 4yr), outcomes, demographics, SES,
# geography, ability, psych, sample flags. Output: analysis_ready.{rds,csv}.

source(here::here("00_code", "00_helpers", "_helpers.R"))
ensure_packages(c("data.table","dplyr","stringr","tidyr"))

IN_RDS  <- file.path(PROC_DIR, "raw_renamed.rds")
OUT_RDS <- file.path(PROC_DIR, "analysis_ready.rds")
OUT_CSV <- file.path(PROC_DIR, "analysis_ready.csv")
stopifnot(file.exists(IN_RDS))

dt <- readRDS(IN_RDS); setDT(dt)
cols_matching <- function(pat) grep(pat, names(dt), value = TRUE, perl = TRUE)

# Treatment: enrollment in 2yr (code 9) followed by 4yr (code 10)
enroll_cols <- cols_matching("^CV_ENROLLSTAT_\\d{4}$")
enroll_yrs  <- as.integer(str_extract(enroll_cols, "\\d{4}"))
enroll_cols <- enroll_cols[order(enroll_yrs)]
enroll_mat  <- as.matrix(dt[, ..enroll_cols])

dt[, id_pubid     := PUBID_1997]
dt[, trt_ever_2yr := as.integer(apply(enroll_mat == 9,  1L, any, na.rm = TRUE))]
dt[, trt_ever_4yr := as.integer(apply(enroll_mat == 10, 1L, any, na.rm = TRUE))]
prior_2yr   <- cbind(0L, t(apply(enroll_mat == 9, 1L,
                       function(x) cummax(replace(as.integer(x), is.na(x), 0L))))[, -ncol(enroll_mat), drop = FALSE])
got_4yr_now <- enroll_mat == 10 & !is.na(enroll_mat)
dt[, trt_transfer := as.integer(apply(prior_2yr == 1 & got_4yr_now, 1L, any, na.rm = TRUE))]

# Outcomes: weekly EMP_STATUS array
emp_cols <- cols_matching("^EMP_STATUS_\\d{4}\\.\\d{2}_XRND$")
emp_mat  <- as.matrix(dt[, ..emp_cols])
dt[, out_wks_since_age20  := CVC_WKSWK_ADULT2_ALL_XRND]
dt[, out_wks_employed     := rowSums((emp_mat == 3 | emp_mat == 6 | emp_mat >= 7) & !is.na(emp_mat))]
dt[, out_wks_unemp_strict := rowSums(emp_mat == 4 & !is.na(emp_mat))]
dt[, out_wks_unemp_broad  := rowSums(emp_mat %in% c(2,4) & !is.na(emp_mat))]
dt[, out_wks_nonemployed  := rowSums(emp_mat %in% c(1,2,4,5) & !is.na(emp_mat))]
dt[, out_wks_olf          := rowSums(emp_mat %in% c(1,5) & !is.na(emp_mat))]
dt[, out_wks_observed     := rowSums(!is.na(emp_mat) & emp_mat != 0)]
dt[, out_employment_rate  := fifelse(out_wks_observed > 0, out_wks_employed / out_wks_observed, NA_real_)]
dt[, out_unemployment_rate:= fifelse(out_wks_observed > 0, out_wks_unemp_strict / out_wks_observed, NA_real_)]

# Demographics
dt[, dem_female     := as.integer(KEY_SEX_1997 == 2)]
dt[, dem_race       := KEY_RACE_ETHNICITY_1997]
dt[, dem_birth_year := KEY_BDATE_Y_1997]
dt[, dem_age_1997   := CV_AGE_INT_DATE_1997]

# SES + parent education + first-gen
dt[, ses_region_1997  := CV_CENSUS_REGION_1997]
dt[, ses_region_age12 := CV_CENSUS_REGION_AGE_12_1997]
dt[, ses_sample_type  := CV_SAMPLE_TYPE_1997]

inc_cols <- cols_matching("^CV_INCOME_FAMILY_\\d{4}$")
inc_cols <- inc_cols[order(as.integer(str_extract(inc_cols, "\\d{4}")))]
if (length(inc_cols)) {
  inc_mat <- as.matrix(dt[, ..inc_cols])
  dt[, ses_fam_income_earliest := apply(inc_mat, 1L, function(x) {
       v <- x[!is.na(x)]; if (length(v)) v[1] else NA_real_ })]
}
dt[is.na(ses_fam_income_earliest), ses_fam_income_earliest := CV_HH_NET_WORTH_P_1997]
dt[, ses_hh_net_worth_1997 := CV_HH_NET_WORTH_P_1997]

clean_ed <- function(x) ifelse(is.na(x) | x > 20 | x < 0, NA_real_, x)
dt[, ses_father_ed_bio := clean_ed(CV_HGC_BIO_DAD_1997)]
dt[, ses_mother_ed_bio := clean_ed(CV_HGC_BIO_MOM_1997)]
dt[, ses_father_ed_res := clean_ed(CV_HGC_RES_DAD_1997)]
dt[, ses_mother_ed_res := clean_ed(CV_HGC_RES_MOM_1997)]
dt[, ses_father_ed     := pmin(coalesce(ses_father_ed_bio, ses_father_ed_res), 22, na.rm = TRUE)]
dt[, ses_mother_ed     := pmin(coalesce(ses_mother_ed_bio, ses_mother_ed_res), 22, na.rm = TRUE)]
dt[, ses_max_parent_ed := pmax(ses_father_ed, ses_mother_ed, na.rm = TRUE)]
dt[, ses_first_gen     := as.integer(ses_max_parent_ed < 13)]   # neither parent has any college

# Geography: collapse MSA to 0/1/2 and rural to 1=rural, 0=urban
clean_msa <- function(x) { o <- rep(NA_integer_, length(x)); o[x==1]<-0L; o[x==2]<-1L; o[x==3]<-2L; o }
clean_rural <- function(x){ o <- rep(NA_integer_, length(x)); o[x==0]<-1L; o[x==1]<-0L; o }
dt[, geo_msa_1997    := clean_msa(CV_MSA_1997)]
dt[, geo_msa_age12   := clean_msa(CV_MSA_AGE_12_1997)]
dt[, geo_rural_1997  := clean_rural(`CV_URBAN-RURAL_1997`)]
dt[, geo_rural_age12 := clean_rural(`CV_URBAN-RURAL_AGE_12_1997`)]

# Ability + psych
dt[, ability_afqt_pctile      := ASVAB_MATH_VERBAL_SCORE_PCT_XRND / 1000]
dt[, ability_hs_gpa           := TRANS_CRD_GPA_OVERALL_HSTR / 100]
dt[, psych_behav_prob_1997    := fifelse(KEY_SEX_1997 == 2L, FP_YYFBEHS_1997, FP_YYMBEHS_1997)]
dt[, psych_mental_health_2000 := FP_YMNTHLTH_2000]
dt[, psych_optimism_1997      := `YSAQ-356_1997`]

# Sample flags
dt[, samp_highest_degree := CVC_HIGHEST_DEGREE_EVER_XRND]
dt[, samp_has_ba         := as.integer(samp_highest_degree >= 4)]
dt[, samp_has_aa_only    := as.integer(samp_highest_degree == 3)]
dt[, samp_in_main        := as.integer(samp_has_ba == 1L & !is.na(trt_transfer) &
                                       !is.na(out_employment_rate) & !is.na(ability_afqt_pctile))]

keep <- c("id_pubid","trt_transfer","trt_ever_2yr","trt_ever_4yr",
          "out_wks_since_age20","out_wks_employed","out_wks_unemp_strict","out_wks_unemp_broad",
          "out_wks_nonemployed","out_wks_olf","out_wks_observed",
          "out_employment_rate","out_unemployment_rate",
          "dem_female","dem_race","dem_birth_year","dem_age_1997",
          "ses_region_1997","ses_region_age12","ses_sample_type",
          "ses_fam_income_earliest","ses_hh_net_worth_1997",
          "ses_father_ed","ses_mother_ed","ses_max_parent_ed","ses_first_gen",
          "geo_msa_1997","geo_msa_age12","geo_rural_1997","geo_rural_age12",
          "ability_afqt_pctile","ability_hs_gpa",
          "psych_behav_prob_1997","psych_mental_health_2000","psych_optimism_1997",
          "samp_highest_degree","samp_has_ba","samp_has_aa_only","samp_in_main")
analysis <- dt[, ..keep]

cat(sprintf("[02] N=%d, BA=%d, transfer=%d, in_main=%d\n",
            nrow(analysis), sum(analysis$samp_has_ba, na.rm=TRUE),
            sum(analysis$trt_transfer, na.rm=TRUE), sum(analysis$samp_in_main, na.rm=TRUE)))

saveRDS(analysis, OUT_RDS, compress = "xz")
fwrite(analysis,  OUT_CSV)
cat(sprintf("[02] saved %s, %s\n", basename(OUT_RDS), basename(OUT_CSV)))
