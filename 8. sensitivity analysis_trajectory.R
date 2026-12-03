# ============================================================
# 8. SENSITIVITY TO DISTRICT TRANSMISSION HISTORY  + SUPP. TABLE 4
#
# Refits the 7a models on two sets of districts:
#   1) All districts (= the main results)
#   2) Excluding districts classified "Low, stable"
# "Low, previously high" is one district (Manjacaze) and is never
# excluded. Stage 3b then runs the formal test: on all districts, the
# metric x trajectory-group interaction (LRT, 1 df), which is what
# Supplementary Table 5 reports. Stage 3 alone cannot show a real
# difference, because the subset is nested in the full data.
#
# Trajectory is ONE label per district, read from the `trajectory`
# column written by script 2 (past = mean annual incidence 2017-2019,
# recent = mean of the 2 years before sampling; cut-off 250). It is not
# recomputed here, so this script, 7b and the tables cannot disagree.
#
# Exposures, covariates and model forms follow 7a v10.22: seven
# incidence metrics + RDT prevalence, year a covariate throughout,
# subpatent restricted to 2022-2023.
#
# STANDALONE: every helper is copied from 7a (sections marked "COPIED
# FROM MAIN"). If 7a's models change, copy them here too; Stage 4
# compares the "All districts" results with 7a's saved CSVs and warns
# on drift.
#
# The district bootstrap was removed: it asked whether a point estimate
# moved after an exclusion, which is partly a sample-size artefact, and
# at 200 replicates p = 0.010 is two replicates. The interaction test
# asks the question the paper makes. Do not reinstate it without
# revisiting Supplementary Methods S5.
#
# Outputs: sensitivity_district_trajectory/ -- Supplementary Table 4
# (ANC log-parasitaemia, with the gravidity interaction p per metric),
# Trajectory_interaction_tests.csv (Table 5), and a gravidity-stratified
# CSV for reference.
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

INCIDENCE_FILE  <- "df_incidencia_distrito_2017-2025.xlsx"   # district incidence (as in the pipeline)
FIRST_YEAR      <- 2017
# Trajectory groups are NOT computed here: they come from script 2
# (one label per district, cut-off 250 on the 2017-2019 mean and on
# the mean of the 2 years before first sampling).
anc_file        <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file        <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"
OUT_DIR         <- "sensitivity_district_trajectory"
TABLE_DIR       <- "supplementary_tables"

TABLE4_TITLE <- paste(
  "Supplementary Table 4. Sensitivity of the transmission intensity\u2013parasitaemia association",
  "to district transmission history, stratified by gravidity.")

for (pkg in c("flextable", "officer", "broom.mixed", "readxl", "stringi")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
  library(broom.mixed)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(flextable)
  library(officer)
})
dir.create(OUT_DIR, showWarnings = FALSE)
dir.create(TABLE_DIR, showWarnings = FALSE)
out_path <- function(x) file.path(OUT_DIR, x)

# ============================================================
# MODEL SPECIFICATION -- COPIED FROM MAIN v10.20
# (exposures, covariates, random-effects and glmer settings)
# ============================================================

inc_vars <- c(
  "annual_incidence_per_1000",
  "trimester_incidence_per_1000",
  "monthly_incidence_per_1000",
  "trimester_incidence_per_1000_1month",
  "monthly_incidence_per_1000_1month",
  "trimester_incidence_per_1000_2months",
  "monthly_incidence_per_1000_2months"
)

# prevalence_tdr IS tested (as in 7a v10.22). This is the single
# switch -- all_pred_vars drives the subsets, the trajectory test and
# Supplementary Table 4. Set all_pred_vars <- inc_vars to drop it.
prev_vars <- c("prevalence_tdr")
all_pred_vars <- c(inc_vars, prev_vars)

inc_pretty <- c(
  annual_incidence_per_1000               = "Annual incidence",
  trimester_incidence_per_1000            = "Trimester incidence",
  monthly_incidence_per_1000              = "Monthly incidence (m)",
  trimester_incidence_per_1000_1month     = "Trimester incidence (m-1=t)",
  monthly_incidence_per_1000_1month       = "Monthly incidence (m-1)",
  trimester_incidence_per_1000_2months    = "Trimester incidence (m-2=t)",
  monthly_incidence_per_1000_2months      = "Monthly incidence (m-2)",
  prevalence_tdr                          = "RDT prevalence (%)")

MIN_N_COMM <- 5

EFFECT_INCREMENT <- c(
  annual_incidence_per_1000               = 10,
  trimester_incidence_per_1000            = 10,
  monthly_incidence_per_1000              = 1,
  trimester_incidence_per_1000_1month     = 10,
  monthly_incidence_per_1000_1month       = 1,
  trimester_incidence_per_1000_2months    = 10,
  monthly_incidence_per_1000_2months      = 1,
  # UNUSED, kept so effect_increment_for() still resolves:
  prevalence_tdr                          = 10   # +10 percentage points (prevalence_tdr is in %)
)

effect_increment_for <- function(vars) {
  out <- unname(EFFECT_INCREMENT[as.character(vars)])
  out[is.na(out)] <- 1
  out
}

EFFECT_INCREMENT_TEXT <- "per 10 cases/1,000 (annual, trimester), per 1 case/1,000 (monthly) or per 10 percentage points (RDT prevalence)"

OR_INCREMENT     <- EFFECT_INCREMENT

or_increment_for <- effect_increment_for

anc_covars_base <- c("Season","hiv_result",
                     "age","preg_week","year")

hfs_covars_base <- c("Season","age","year")

RE_STRUCTURE <- "nested"

RE_DISTRICT_CANDIDATES <- c("dist_join", "district", "district.factor")

comm_cols_anc <- c("comm_score_protection","comm_score_pregnancy","comm_score_cumulative")

anc_covars_comm <- c(anc_covars_base, comm_cols_anc)

hfs_indiv_immunity_cols <- c("score_cumulative", "score_protection")

hfs_covars_with_immunity <- c(hfs_covars_base, hfs_indiv_immunity_cols)

GLMER_STABILITY_CHECK    <- TRUE

SUBPATENT_GLMER_OPTIMIZERS <- c("bobyqa", "Nelder_Mead", "nloptwrap")

GLMER_COEF_TOL_SE <- 0.05

GLMER_LL_TOL      <- 0.05


# ============================================================
# MODEL FUNCTIONS -- COPIED FROM MAIN v10.20 (verbatim)
# ============================================================

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

empty_result <- function(outcome_var, inc_var, model_group,
                         facet_name, n_value = NA_integer_) {
  tibble(
    outcome=outcome_var, incidence_variable=inc_var,
    model_group=model_group, facet_group=facet_name,
    n=n_value, estimate=NA_real_, std.error=NA_real_,
    statistic=NA_real_, p.value=NA_real_,
    conf.low=NA_real_, conf.high=NA_real_, AIC=NA_real_
  )
}

required_result_cols <- c(
  "outcome","incidence_variable","model_group","facet_group",
  "n","estimate","std.error","statistic",
  "p.value","conf.low","conf.high","AIC"
)

ensure_result_cols <- function(results) {
  if (is.null(results) || nrow(results) == 0) {
    out <- as.data.frame(matrix(ncol=length(required_result_cols), nrow=0))
    colnames(out) <- required_result_cols
    return(out %>% mutate(
      outcome=character(), incidence_variable=character(),
      model_group=character(), facet_group=character(),
      n=integer(), estimate=numeric(), std.error=numeric(),
      statistic=numeric(), p.value=numeric(),
      conf.low=numeric(), conf.high=numeric(), AIC=numeric()
    ))
  }
  for (mc in setdiff(required_result_cols, names(results))) results[[mc]] <- NA
  results %>% select(all_of(required_result_cols), everything())
}

recode_pregnancy_status <- function(pregnancy_status) {
  ps <- str_trim(as.character(pregnancy_status))
  ps <- case_when(
    ps %in% c("multigravida","Multigravida","multi",
              "Multigravidae","multigravidae") ~ "multigravidae",
    ps %in% c("primigravida","Primigravida","primi",
              "Primigravidae","primigravidae") ~ "primigravidae",
    TRUE ~ NA_character_
  )
  factor(ps, levels = c("primigravidae","multigravidae"))
}

clean_common <- function(df, pred_vars_vec) {
  df <- df %>%
    mutate(across(everything(), ~ {
      x <- as.character(.x)
      x[x %in% c("no data","No data","NO DATA","")] <- NA_character_
      x
    }))
  if ("us_join" %in% names(df)) df$us_join <- as.character(df$us_join)
  if ("preg_week" %in% names(df)) {
    df <- df %>% mutate(
      preg_week = as.character(preg_week),
      preg_week = ifelse(preg_week %in% c("999","no data","No data","NO DATA",""),
                         NA, preg_week))
  }
  numeric_candidates <- c(
    "parasitemia","age","preg_week","many_preg",
    "score_cumulative","score_recent","score_protection","score_pregnancy",
    # ADDED (v10.12): prevalence_tdr is now used as an HFS covariate
    # (see hfs_covars_base). Without it in this list, the blanket
    # everything-to-character step above would leave it as a
    # character column, and lm()/lmer() would then silently treat it
    # as a CATEGORICAL factor (one dummy per distinct value) instead
    # of a continuous covariate -- a serious, silent modeling error
    # this line exists specifically to prevent.
    "prevalence_tdr",
    pred_vars_vec
  )
  df <- df %>%
    mutate(across(all_of(intersect(numeric_candidates, names(df))), safe_num))
  # ADDED (as main v10.20 + prevalence_tdr): proportion (0-1) -> percent.
  if ("prevalence_tdr" %in% names(df) &&
      isTRUE(max(df$prevalence_tdr, na.rm = TRUE) <= 1)) {
    df$prevalence_tdr <- df$prevalence_tdr * 100
  }
  
  # REMOVED (v10.3): hiv_result / net_impreg_insec Sim/Nao curation.
  # Both are now normalised upstream in filter_and_derive_variables.R,
  # so this script just factors them as-is below.
  
  factor_candidates <- c("year","Season","hiv_result","net_impreg_insec",
                         "district","district.factor")
  df <- df %>%
    mutate(across(all_of(intersect(factor_candidates, names(df))), factor))
  # ADDED (Nov 2026): hiv_result arrives as "Negativo"/"Positivo"/NA
  # from 3. data_cleaning_district.R (section 3b2). Fix the levels so
  # HIV-negative is always the reference, whatever sorts first.
  if ("hiv_result" %in% names(df))
    df$hiv_result <- factor(
      # CHANGED (11 Nov 2026): women without a usable HIV result (not
      # tested, blank, indeterminate) are kept as "Desconhecido" instead
      # of being dropped. Negativo stays the reference level.
      ifelse(as.character(df$hiv_result) %in% c("Negativo", "Positivo"),
             as.character(df$hiv_result), "Desconhecido"),
      levels = c("Negativo", "Positivo", "Desconhecido"))
  if (!"district" %in% names(df) && "district.factor" %in% names(df))
    df$district <- df$district.factor
  
  # CHANGED (v10.11): no longer passes many_preg into
  # recode_pregnancy_status() -- see the ## NOTE above the function
  # definition for why. pregnancy_status is trusted as-is from
  # upstream, only string-standardised here.
  if ("pregnancy_status" %in% names(df)) {
    df <- df %>%
      mutate(pregnancy_status = recode_pregnancy_status(pregnancy_status))
  }
  if ("parasitemia" %in% names(df)) {
    df <- df %>%
      mutate(log_parasitemia = ifelse(!is.na(parasitemia) & parasitemia > 0,
                                      log(parasitemia), NA_real_))
  }
  df
}

strip_year_if_needed <- function(covars, pred_var) {
  # Drops pred_var from its own covariate list: a variable that is both
  # a standing covariate and a tested exposure would otherwise appear
  # twice in the formula and error. The name is kept because many call
  # sites use it.
  # RDT prevalence used to have year dropped here as well, on a
  # collinearity argument. Year explains ~9% of the variance in
  # prevalence across district-years, so there is no collinearity, and
  # dropping year only for prevalence made it the one metric estimated
  # from between-year as well as between-district variation. Year is
  # now a covariate for every metric.
  covars <- setdiff(covars, pred_var)
  # RDT prevalence is now adjusted for year like every other transmission metric:
  # annual incidence is a district x year quantity too, so the old exception for
  # prevalence_tdr was inconsistent. Only the predictor itself is dropped.
  covars
}

use_us_re <- function(df) {
  "us_join" %in% names(df) &&
    sum(!is.na(df$us_join)) > 0 &&
    n_distinct(df$us_join[!is.na(df$us_join)]) >= 2
}

re_term_for <- function(outcome_var = NULL, dataset = NULL) {
  if (identical(RE_STRUCTURE, "nested") && !is.na(RE_DISTRICT_COL))
    paste0("(1 | ", RE_DISTRICT_COL, "/us_join)")
  else "(1 | us_join)"
}

re_group_vars <- function(re_term) all.vars(as.formula(paste("~", re_term)))

re_label <- function(model) {
  if (is.null(model)) return(NA_character_)
  if (inherits(model, "glm")) return("none (glm fallback)")
  if (!inherits(model, "merMod")) return("none (lm fallback)")
  bars <- lme4::findbars(formula(model))
  lab  <- paste0("(", vapply(bars, function(b) paste(deparse(b), collapse = ""), ""), ")",
                 collapse = " + ")
  # lme4 expands (1 | d/us_join) to (1 | us_join:d) + (1 | d); show it nested
  if (grepl("us_join:", lab, fixed = TRUE))
    lab <- paste0("(1 | ", sub(".*us_join:([^) ]+).*", "\\1", lab), "/us_join)")
  lab
}

fit_mixed_lm <- function(formula_fixed, df, re_term = "(1 | us_join)") {
  if (!use_us_re(df))
    return(tryCatch(lm(formula_fixed, data=df), error=function(e) NULL))
  fit_re <- function(re) {
    grp <- setdiff(re_group_vars(re), "us_join")
    if (length(grp) > 0 && any(vapply(grp, function(g) !g %in% names(df) ||
                                      n_distinct(df[[g]], na.rm = TRUE) < 2, logical(1))))
      return(NULL)
    rhs <- paste(paste(deparse(formula_fixed[[3]]), collapse=" "), "+", re)
    f   <- as.formula(paste(paste(deparse(formula_fixed[[2]]), collapse=" "), "~", rhs))
    tryCatch(
      suppressMessages(suppressWarnings(lmerTest::lmer(f, data=df, REML=FALSE,
                                                       control=lmerControl(optimizer="bobyqa")))),
      error=function(e) NULL)
  }
  m <- fit_re(re_term)
  if (is.null(m) && re_term != "(1 | us_join)") m <- fit_re("(1 | us_join)")
  if (is.null(m)) tryCatch(lm(formula_fixed, data=df), error=function(e) NULL)
  else m
}

tidy_fixed <- function(model, term_name) {
  if (is.null(model)) return(NULL)
  is_mixed <- inherits(model, "merMod")
  if (is_mixed) {
    coef_tbl <- as.data.frame(summary(model)$coefficients)
    coef_tbl$term <- rownames(coef_tbl)
    row <- coef_tbl[coef_tbl$term == term_name, , drop=FALSE]
    if (nrow(row) == 0) return(NULL)
    est  <- row[["Estimate"]]
    se   <- row[["Std. Error"]]
    stat <- if ("t value"  %in% names(row)) row[["t value"]]  else row[["z value"]]
    pv   <- if ("Pr(>|t|)" %in% names(row)) row[["Pr(>|t|)"]] else row[["Pr(>|z|)"]]
    ci   <- tryCatch(confint(model, parm=term_name, method="Wald"),
                     error=function(e) matrix(c(NA_real_,NA_real_), nrow=1))
    tibble(estimate=est, std.error=se, statistic=stat, p.value=pv,
           conf.low=ci[1], conf.high=ci[2])
  } else {
    out <- broom::tidy(model, conf.int=TRUE) %>%
      filter(term==term_name) %>%
      select(estimate, std.error, statistic, p.value, conf.low, conf.high)
    if (nrow(out)==0) return(NULL)
    out[1,]
  }
}

build_community_scores <- function(anc_neg, min_n = MIN_N_COMM) {
  score_cols <- intersect(c("score_cumulative","score_protection","score_pregnancy"),
                          names(anc_neg))
  anc_neg %>%
    group_by(us_join, year) %>%
    filter(n() >= min_n) %>%
    summarise(
      across(all_of(score_cols),
             ~ median(.x, na.rm=TRUE),
             .names="comm_{.col}"),
      n_community = n(),
      .groups="drop"
    ) %>%
    mutate(year = as.character(year))
}

add_community_scores <- function(df, comm_scores) {
  df %>%
    mutate(year = as.character(year)) %>%
    left_join(comm_scores, by=c("us_join","year"))
}

test_interaction <- function(data, outcome_var, pred_var,
                             candidate_covars, facet_name) {
  needed <- c(outcome_var, pred_var, "pregnancy_status")
  blank  <- tibble(outcome=outcome_var, incidence_variable=pred_var,
                   facet_group=facet_name, n=NA_integer_,
                   interaction_F=NA_real_, interaction_df1=NA_integer_,
                   interaction_df2=NA_integer_,
                   interaction_LRT=NA_real_, interaction_df=NA_integer_,
                   interaction_p=NA_real_, interaction_sig=NA,
                   test_method=NA_character_)
  if (!all(needed %in% names(data))) return(blank)
  covars <- intersect(strip_year_if_needed(candidate_covars, pred_var), names(data))
  # CHANGED (v10.17): mixed-model LRT with the outcome's own
  # random-effects structure (see re_term_for()); rows with a missing
  # grouping variable are dropped so both models use the same rows.
  re   <- re_term_for(outcome_var, "ANC")
  grp  <- re_group_vars(re)
  df <- data %>%
    select(any_of(unique(c(outcome_var,pred_var,"pregnancy_status",covars,grp)))) %>%
    filter(!is.na(.data[[outcome_var]]), is.finite(.data[[outcome_var]]),
           !is.na(.data[[pred_var]]),    is.finite(.data[[pred_var]]),
           !is.na(pregnancy_status))
  if (length(covars)>0) df <- df %>% filter(if_all(all_of(covars),~!is.na(.x)))
  df <- df %>% filter(if_all(any_of(grp), ~ !is.na(.x)))
  if (nrow(df)<20||n_distinct(df$pregnancy_status)<2)
    return(blank %>% mutate(n=nrow(df)))
  f_add <- as.formula(paste(outcome_var,"~",
                            paste(unique(c(pred_var,"pregnancy_status",covars)),collapse=" + ")))
  f_int <- as.formula(paste(outcome_var,"~",
                            paste(unique(c(paste0(pred_var," * pregnancy_status"),covars)),collapse=" + ")))
  m_add <- fit_mixed_lm(f_add, df, re)
  m_int <- fit_mixed_lm(f_int, df, re)
  if (is.null(m_add)||is.null(m_int)) return(blank %>% mutate(n=nrow(df)))
  if (inherits(m_add, "merMod") && inherits(m_int, "merMod") &&
      identical(re_label(m_add), re_label(m_int))) {
    ll_add <- logLik(m_add); ll_int <- logLik(m_int)       # both ML (REML = FALSE)
    lrt  <- max(0, 2 * (as.numeric(ll_int) - as.numeric(ll_add)))
    ddf  <- as.integer(attr(ll_int, "df") - attr(ll_add, "df"))
    p_val <- pchisq(lrt, df = ddf, lower.tail = FALSE)
    return(tibble(outcome=outcome_var, incidence_variable=pred_var,
                  facet_group=facet_name, n=nrow(df),
                  interaction_F=NA_real_, interaction_df1=NA_integer_, interaction_df2=NA_integer_,
                  interaction_LRT=lrt, interaction_df=ddf,
                  interaction_p=p_val, interaction_sig=!is.na(p_val)&p_val<0.05,
                  test_method=paste0("lmer LRT, ", re_label(m_int))))
  }
  # fallback (mixed model failed): F-test between ordinary linear models
  l_add <- lm(f_add, data=df); l_int <- lm(f_int, data=df)
  a <- tryCatch(anova(l_add,l_int,test="F"),error=function(e) NULL)
  if (is.null(a)) return(blank %>% mutate(n=nrow(df)))
  p_val <- as.numeric(a[2,"Pr(>F)"])
  tibble(outcome=outcome_var, incidence_variable=pred_var,
         facet_group=facet_name, n=nrow(df),
         interaction_F=as.numeric(a[2,"F"]),
         interaction_df1=as.integer(a[2,"Df"]),
         interaction_df2=as.integer(a[2,"Res.Df"]),
         interaction_LRT=NA_real_, interaction_df=NA_integer_,
         interaction_p=p_val,
         interaction_sig=!is.na(p_val)&p_val<0.05,
         test_method="lm F-test (mixed model failed)")
}

run_interaction_tests_single <- function(anc_data, outcomes, pred_vars_vec,
                                         covars_facet1, facet1_name) {
  pred_present <- intersect(pred_vars_vec, names(anc_data))
  expand_grid(outcome=outcomes, pred_var=pred_present) %>%
    pmap_dfr(function(outcome, pred_var) {
      test_interaction(anc_data, outcome, pred_var,
                       strip_year_if_needed(covars_facet1, pred_var), facet1_name)
    })
}

resolve_emtrends_cols <- function(trend_summary) {
  list(
    stat_col = { s <- intersect(c("t.ratio","z.ratio","statistic"),names(trend_summary))[1]
    if(is.na(s)) names(trend_summary)[6] else s },
    pval_col = { s <- intersect(c("p.value"),names(trend_summary))[1]
    if(is.na(s)) names(trend_summary)[7] else s },
    lcl_col  = { s <- intersect(c("lower.CL","asymp.LCL","lower.HPD"),names(trend_summary))[1]
    if(is.na(s)) names(trend_summary)[8] else s },
    ucl_col  = { s <- intersect(c("upper.CL","asymp.UCL","upper.HPD"),names(trend_summary))[1]
    if(is.na(s)) names(trend_summary)[9] else s },
    se_col   = { s <- intersect(c("SE","std.error"),names(trend_summary))[1]
    if(is.na(s)) names(trend_summary)[3] else s }
  )
}

prep_linear_model <- function(data, outcome_var, pred_var, candidate_covars,
                              dataset, stratified = FALSE) {
  anc    <- identical(dataset, "ANC")
  covars <- intersect(strip_year_if_needed(candidate_covars, pred_var), names(data))
  re     <- re_term_for(outcome_var, dataset)
  grp    <- re_group_vars(re)
  df <- data %>%
    select(any_of(unique(c(outcome_var, pred_var, if (anc) "pregnancy_status", covars, grp)))) %>%
    filter(!is.na(.data[[outcome_var]]), is.finite(.data[[outcome_var]]),
           !is.na(.data[[pred_var]]),    is.finite(.data[[pred_var]]))
  if (anc) df <- df %>% filter(!is.na(pregnancy_status))
  if (length(covars) > 0) df <- df %>% filter(if_all(all_of(covars), ~ !is.na(.x)))
  df <- df %>% filter(if_all(any_of(grp), ~ !is.na(.x)))
  rhs <- if (!anc) unique(c(pred_var, covars))
  else if (stratified) unique(c(paste0(pred_var, " * pregnancy_status"), covars))
  else unique(c(pred_var, "pregnancy_status", covars))
  list(df = df, covars = covars, re = re,
       formula = as.formula(paste(outcome_var, "~", paste(rhs, collapse = " + "))))
}

fit_anc_interaction_model <- function(data, outcome_var, pred_var,
                                      candidate_covars, facet_name) {
  needed <- c(outcome_var, pred_var, "pregnancy_status")
  blank2 <- bind_rows(empty_result(outcome_var,pred_var,"ANC primigravidae",facet_name),
                      empty_result(outcome_var,pred_var,"ANC multigravidae",facet_name))
  if (!all(needed %in% names(data))) return(blank2)
  pm <- prep_linear_model(data, outcome_var, pred_var, candidate_covars,   # v10.19
                          "ANC", stratified = TRUE)
  df <- pm$df
  if (nrow(df)<20||n_distinct(df$pregnancy_status)<2)
    return(blank2 %>% mutate(n=nrow(df)))
  # FIXED (v10.16): computed here, not inside transmute() below, where
  # `df` resolved to emmeans' degrees-of-freedom column (n was NA).
  n_rows <- nrow(df)
  model <- fit_mixed_lm(pm$formula, df, pm$re)
  if (is.null(model)) return(blank2 %>% mutate(n=nrow(df)))
  trend_summary <- tryCatch(
    summary(emmeans::emtrends(model,specs="pregnancy_status",var=pred_var),
            infer=c(TRUE,TRUE)) %>% as_tibble(),
    error=function(e) NULL)
  trend_col <- paste0(pred_var,".trend")
  if (is.null(trend_summary)||!trend_col %in% names(trend_summary))
    return(blank2 %>% mutate(n=nrow(df)))
  cols <- resolve_emtrends_cols(trend_summary)
  trend_summary %>%
    transmute(
      outcome=outcome_var, incidence_variable=pred_var,
      model_group=case_when(pregnancy_status=="primigravidae"~"ANC primigravidae",
                            pregnancy_status=="multigravidae"~"ANC multigravidae",
                            TRUE~paste0("ANC ",as.character(pregnancy_status))),
      facet_group=facet_name, n=n_rows,
      estimate=.data[[trend_col]], std.error=.data[[cols$se_col]],
      statistic=.data[[cols$stat_col]], p.value=.data[[cols$pval_col]],
      conf.low=.data[[cols$lcl_col]], conf.high=.data[[cols$ucl_col]],
      AIC=AIC(model), random_effects=re_label(model)
    ) %>% ensure_result_cols()
}

fit_anc_additive_model <- function(data, outcome_var, pred_var,
                                   candidate_covars, facet_name) {
  needed <- c(outcome_var, pred_var, "pregnancy_status")
  if (!all(needed %in% names(data)))
    return(empty_result(outcome_var,pred_var,"ANC (pooled)",facet_name))
  pm <- prep_linear_model(data, outcome_var, pred_var, candidate_covars,   # v10.19
                          "ANC", stratified = FALSE)
  df <- pm$df
  if (nrow(df)<20) return(empty_result(outcome_var,pred_var,"ANC (pooled)",facet_name,nrow(df)))
  model <- fit_mixed_lm(pm$formula, df, pm$re)
  if (is.null(model)) return(empty_result(outcome_var,pred_var,"ANC (pooled)",facet_name,nrow(df)))
  row <- tidy_fixed(model, pred_var)
  if (is.null(row)) return(empty_result(outcome_var,pred_var,"ANC (pooled)",facet_name,nrow(df)))
  ensure_result_cols(bind_cols(
    tibble(outcome=outcome_var, incidence_variable=pred_var,
           model_group="ANC (pooled)", facet_group=facet_name, n=nrow(df)),
    row, tibble(AIC=AIC(model), random_effects=re_label(model))
  ))
}

fit_anc_adaptive <- function(data, outcome_var, pred_var,
                             candidate_covars, facet_name, interaction_sig) {
  if (isTRUE(interaction_sig))
    fit_anc_interaction_model(data, outcome_var, pred_var, candidate_covars, facet_name)
  else
    fit_anc_additive_model(data, outcome_var, pred_var, candidate_covars, facet_name)
}

fit_hfs_model <- function(data, outcome_var, pred_var,
                          candidate_covars, facet_name) {
  needed <- c(outcome_var, pred_var)
  if (!all(needed %in% names(data)))
    return(empty_result(outcome_var,pred_var,"HFS",facet_name))
  pm <- prep_linear_model(data, outcome_var, pred_var, candidate_covars,   # v10.19
                          "HFS")
  df <- pm$df
  if (nrow(df)<20) return(empty_result(outcome_var,pred_var,"HFS",facet_name,nrow(df)))
  model <- fit_mixed_lm(pm$formula, df, pm$re)
  if (is.null(model)) return(empty_result(outcome_var,pred_var,"HFS",facet_name,nrow(df)))
  row <- tidy_fixed(model, pred_var)
  if (is.null(row)) return(empty_result(outcome_var,pred_var,"HFS",facet_name,nrow(df)))
  ensure_result_cols(bind_cols(
    tibble(outcome=outcome_var, incidence_variable=pred_var,
           model_group="HFS", facet_group=facet_name, n=nrow(df)),
    row, tibble(AIC=AIC(model), random_effects=re_label(model))
  ))
}

standardise_for_glmer <- function(df, pred_var, covars) {
  cand <- unique(c(pred_var, covars))
  sd_pv <- 1
  for (v in cand) {
    if (!is.numeric(df[[v]])) next
    s_v <- sd(df[[v]])
    if (is.finite(s_v) && s_v > 0) {
      df[[v]] <- (df[[v]] - mean(df[[v]])) / s_v
      if (v == pred_var) sd_pv <- s_v
    }
  }
  list(df = df, sd_pv = sd_pv)
}

fit_subpatent_glmer <- function(f_fixed, df, pred_var, covars,
                                facet_name, model_kind,
                                re_term = re_term_for()) {       # v10.18
  outcome_var <- all.vars(f_fixed)[1]
  key <- paste(paste(deparse(f_fixed), collapse = ""), re_term, nrow(df),
               sum(df[[outcome_var]]), signif(sum(df[[pred_var]]), 12), sep = "|")
  if (exists(key, envir = .subpatent_glmer_cache, inherits = FALSE))
    return(get(key, envir = .subpatent_glmer_cache))
  
  st <- standardise_for_glmer(df, pred_var, covars)
  df_fit <- st$df
  f_re <- as.formula(paste(paste(deparse(f_fixed[[2]]), collapse = " "), "~",
                           paste(deparse(f_fixed[[3]]), collapse = " "), "+", re_term))
  
  fit_one <- function(opt) {
    warns <- character(0)
    m <- withCallingHandlers(
      tryCatch(
        lme4::glmer(f_re, data = df_fit, family = binomial(),
                    control = glmerControl(optimizer = opt,
                                           optCtrl = if (opt == "nloptwrap") list(maxeval = 2e5)
                                           else list(maxfun = 2e5))),
        error = function(e) { warns <<- c(warns, paste0("ERROR: ", conditionMessage(e))); NULL }),
      warning = function(w) { warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning") },
      # singular fits are reported as messages; recorded via isSingular()
      message = function(m) invokeRestart("muffleMessage"))
    conv <- if (!is.null(m)) m@optinfo$conv$lme4$messages else NULL
    # v10.18: a singular fit (a variance estimated at exactly zero, e.g.
    # district variance for this outcome) is a valid boundary estimate,
    # not a convergence failure. It is recorded separately (singular =
    # isSingular()) and NOT counted as a convergence warning.
    all_w <- unique(c(warns, conv))
    all_w <- all_w[!grepl("singular", all_w, ignore.case = TRUE) |
                     grepl("Hessian", all_w, fixed = TRUE)]
    list(model = m, optimizer = opt, warnings = all_w)
  }
  
  opts <- if (GLMER_STABILITY_CHECK) SUBPATENT_GLMER_OPTIMIZERS else "bobyqa"
  fits <- lapply(opts, fit_one)
  if (!GLMER_STABILITY_CHECK && is.null(fits[[1]]$model))
    fits <- c(fits, list(fit_one("Nelder_Mead")))
  ok <- Filter(function(x) !is.null(x$model), fits)
  
  gg <- function(x) gsub("\\s+", " ", paste(x, collapse = " | "))
  diag_base <- tibble(outcome = outcome_var, incidence_variable = pred_var,
                      facet_group = facet_name, model_kind = model_kind,
                      random_effects = re_term,
                      n = nrow(df), n_clusters = n_distinct(df$us_join))
  
  if (length(ok) == 0) {
    # VISIBLE fallback: glm on the same (standardised) data
    m <- tryCatch(glm(f_fixed, data = df_fit, family = binomial()), error = function(e) NULL)
    out <- list(model = m, df_fit = df_fit, sd_pv = st$sd_pv,
                V = if (!is.null(m)) as.matrix(vcov(m)) else NULL,
                model_type = if (!is.null(m)) "glm (glmer failed)" else "failed")
    .subpatent_glmer_diag$rows[[length(.subpatent_glmer_diag$rows) + 1]] <-
      diag_base %>% mutate(model_type = out$model_type, optimizer = NA_character_,
                           n_optimizers_ok = 0L, convergence_status = "glmer failed",
                           warnings = gg(unlist(lapply(fits, `[[`, "warnings"))))
    assign(key, out, envir = .subpatent_glmer_cache)
    return(out)
  }
  
  lls  <- vapply(ok, function(x) as.numeric(logLik(x$model)), numeric(1))
  best <- ok[[which.max(lls)]]
  m    <- best$model
  
  vwarn <- character(0)
  V <- withCallingHandlers(as.matrix(vcov(m)),
                           warning = function(w) { vwarn <<- c(vwarn, conditionMessage(w))
                           invokeRestart("muffleWarning") })
  
  # stability: incidence main effect + incidence x pregnancy interaction
  pv_terms <- names(lme4::fixef(m))[grepl(pred_var, names(lme4::fixef(m)), fixed = TRUE)]
  coef_spread_se <- NA_real_; ll_spread <- NA_real_
  if (length(ok) > 1) {
    se_best <- sqrt(diag(V))[pv_terms]
    coef_mat <- sapply(ok, function(x) lme4::fixef(x$model)[pv_terms])
    coef_mat <- matrix(coef_mat, nrow = length(pv_terms))
    coef_spread_se <- max(apply(coef_mat, 1, function(r) diff(range(r))) / se_best)
    ll_spread <- diff(range(lls))
  }
  has_warn <- length(best$warnings) > 0
  status <- if (!has_warn) "clean"
  else if (length(ok) < 2) "warnings; stability not checked"
  else if (coef_spread_se <= GLMER_COEF_TOL_SE && ll_spread <= GLMER_LL_TOL)
    "warnings; stable across optimizers"
  else "UNSTABLE across optimizers"
  
  vcdf <- as.data.frame(lme4::VarCorr(m))
  vc   <- sum(vcdf$vcov[grepl("us_join", vcdf$grp) & is.na(vcdf$var2)])   # facility
  vd   <- sum(vcdf$vcov[!grepl("us_join", vcdf$grp) & is.na(vcdf$var2)])  # district (0 if absent)
  .subpatent_glmer_diag$rows[[length(.subpatent_glmer_diag$rows) + 1]] <-
    diag_base %>% mutate(
      model_type = "glmer", optimizer = best$optimizer,
      n_optimizers_ok = length(ok), convergence_status = status,
      coef_spread_in_SE = coef_spread_se, loglik_spread = ll_spread,
      singular = lme4::isSingular(m),
      facility_var = vc, district_var = vd,
      icc_latent = (vc + vd) / (vc + vd + pi^2 / 3),
      median_OR = exp(sqrt(2 * vc) * qnorm(0.75)),
      AIC = AIC(m),
      warnings = gg(best$warnings),
      vcov_note = gg(vwarn))
  
  out <- list(model = m, df_fit = df_fit, sd_pv = st$sd_pv, V = V, model_type = "glmer")
  assign(key, out, envir = .subpatent_glmer_cache)
  out
}

prep_subpatent_df <- function(data, outcome_var, pred_var, covars) {
  grp <- unique(c("us_join", re_group_vars(re_term_for())))       # v10.18
  df <- data %>%
    select(any_of(unique(c(outcome_var,pred_var,"pregnancy_status",covars,grp)))) %>%
    filter(!is.na(.data[[outcome_var]]),
           !is.na(.data[[pred_var]]), is.finite(.data[[pred_var]]),
           !is.na(pregnancy_status))
  if (length(covars)>0) df <- df %>% filter(if_all(all_of(covars),~!is.na(.x)))
  df <- df %>% filter(if_all(any_of(grp), ~ !is.na(.x)))
  as.data.frame(df)
}

test_interaction_logistic <- function(data, outcome_var, pred_var,
                                      candidate_covars, facet_name) {
  needed <- c(outcome_var, pred_var, "pregnancy_status")
  blank  <- tibble(outcome=outcome_var, incidence_variable=pred_var,
                   facet_group=facet_name, n=NA_integer_,
                   interaction_LRT=NA_real_, interaction_df=NA_integer_,
                   interaction_p=NA_real_, interaction_sig=NA,
                   test_method=NA_character_)
  if (!all(needed %in% names(data))) return(blank)
  covars <- intersect(strip_year_if_needed(candidate_covars, pred_var), names(data))
  df <- prep_subpatent_df(data, outcome_var, pred_var, covars)
  if (nrow(df)<20||n_distinct(df[[outcome_var]])<2||n_distinct(df$pregnancy_status)<2)
    return(blank %>% mutate(n=nrow(df)))
  f_add <- as.formula(paste(outcome_var,"~",
                            paste(unique(c(pred_var,"pregnancy_status",covars)),collapse=" + ")))
  f_int <- as.formula(paste(outcome_var,"~",
                            paste(unique(c(paste0(pred_var," * pregnancy_status"),covars)),collapse=" + ")))
  # CHANGED (v10.16): glmer LRT (both models with (1 | us_join)).
  g_add <- fit_subpatent_glmer(f_add, df, pred_var, covars, facet_name, "additive")
  g_int <- fit_subpatent_glmer(f_int, df, pred_var, covars, facet_name, "interaction")
  if (is.null(g_add$model)||is.null(g_int$model)) return(blank %>% mutate(n=nrow(df)))
  if (g_add$model_type != g_int$model_type) {
    # never mix a glmer and a glm likelihood in one test
    m_add <- glm(f_add, data=df, family=binomial()); m_int <- glm(f_int, data=df, family=binomial())
    method <- "glm LRT (glmer failed for one model)"
  } else {
    m_add <- g_add$model; m_int <- g_int$model
    method <- if (g_add$model_type == "glmer") paste0("glmer LRT, ", re_label(g_int$model))
    else "glm LRT (glmer failed)"
  }
  ll_add <- logLik(m_add); ll_int <- logLik(m_int)
  lrt_stat <- max(0, 2 * (as.numeric(ll_int) - as.numeric(ll_add)))
  lrt_df   <- as.integer(attr(ll_int, "df") - attr(ll_add, "df"))
  p_val    <- pchisq(lrt_stat, df = lrt_df, lower.tail = FALSE)
  tibble(outcome=outcome_var, incidence_variable=pred_var,
         facet_group=facet_name, n=nrow(df),
         interaction_LRT=lrt_stat,
         interaction_df=lrt_df,
         interaction_p=p_val,
         interaction_sig=!is.na(p_val)&p_val<0.05,
         test_method=method)
}

fit_logistic_interaction_model <- function(data, outcome_var, pred_var,
                                           candidate_covars, facet_name) {
  needed <- c(outcome_var, pred_var, "pregnancy_status")
  blank2 <- bind_rows(empty_result(outcome_var,pred_var,"ANC primigravidae",facet_name),
                      empty_result(outcome_var,pred_var,"ANC multigravidae",facet_name))
  if (!all(needed %in% names(data))) return(blank2)
  covars <- intersect(strip_year_if_needed(candidate_covars, pred_var), names(data))
  df <- prep_subpatent_df(data, outcome_var, pred_var, covars)
  if (nrow(df)<20||n_distinct(df[[outcome_var]])<2||n_distinct(df$pregnancy_status)<2)
    return(blank2 %>% mutate(n=nrow(df)))
  n_rows <- nrow(df)   # FIXED (v10.16): see header item 7
  rhs   <- unique(c(paste0(pred_var," * pregnancy_status"), covars))
  f     <- as.formula(paste(outcome_var,"~",paste(rhs,collapse=" + ")))
  # CHANGED (v10.16): glmer with (1 | us_join), standardised predictors
  fit <- fit_subpatent_glmer(f, df, pred_var, covars, facet_name, "interaction")
  if (is.null(fit$model)) return(blank2 %>% mutate(n=n_rows))
  trend_summary <- tryCatch(
    summary(emmeans::emtrends(fit$model, specs="pregnancy_status", var=pred_var,
                              data=fit$df_fit, vcov.=fit$V),
            infer=c(TRUE,TRUE)) %>% as_tibble(),
    error=function(e) NULL)
  trend_col <- paste0(pred_var,".trend")
  if (is.null(trend_summary)||!trend_col %in% names(trend_summary))
    return(blank2 %>% mutate(n=n_rows))
  cols <- resolve_emtrends_cols(trend_summary)
  sdp  <- fit$sd_pv
  trend_summary %>%
    transmute(
      outcome=outcome_var, incidence_variable=pred_var,
      model_group=case_when(pregnancy_status=="primigravidae"~"ANC primigravidae",
                            pregnancy_status=="multigravidae"~"ANC multigravidae",
                            TRUE~paste0("ANC ",as.character(pregnancy_status))),
      facet_group=facet_name, n=n_rows,
      # back to per-1-unit incidence (see standardise_for_glmer)
      estimate=.data[[trend_col]]/sdp, std.error=.data[[cols$se_col]]/sdp,
      statistic=.data[[cols$stat_col]], p.value=.data[[cols$pval_col]],
      conf.low=.data[[cols$lcl_col]]/sdp, conf.high=.data[[cols$ucl_col]]/sdp,
      AIC=AIC(fit$model), model_type=fit$model_type, random_effects=re_label(fit$model)
    ) %>% ensure_result_cols()
}

fit_logistic_additive_model <- function(data, outcome_var, pred_var,
                                        candidate_covars, facet_name) {
  needed <- c(outcome_var, pred_var, "pregnancy_status")
  if (!all(needed %in% names(data)))
    return(empty_result(outcome_var,pred_var,"ANC (pooled)",facet_name))
  covars <- intersect(strip_year_if_needed(candidate_covars, pred_var), names(data))
  df <- prep_subpatent_df(data, outcome_var, pred_var, covars)
  if (nrow(df)<20||n_distinct(df[[outcome_var]])<2)
    return(empty_result(outcome_var,pred_var,"ANC (pooled)",facet_name,nrow(df)))
  rhs   <- unique(c(pred_var,"pregnancy_status",covars))
  f     <- as.formula(paste(outcome_var,"~",paste(rhs,collapse=" + ")))
  # CHANGED (v10.16): glmer with (1 | us_join), standardised predictors
  fit <- fit_subpatent_glmer(f, df, pred_var, covars, facet_name, "additive")
  if (is.null(fit$model) || is.null(fit$V) || !pred_var %in% rownames(fit$V))
    return(empty_result(outcome_var,pred_var,"ANC (pooled)",facet_name,nrow(df)))
  b   <- coef(summary(fit$model))[pred_var, "Estimate"]
  se  <- sqrt(fit$V[pred_var, pred_var])
  z   <- b / se
  sdp <- fit$sd_pv
  ensure_result_cols(tibble(
    outcome=outcome_var, incidence_variable=pred_var,
    model_group="ANC (pooled)", facet_group=facet_name, n=nrow(df),
    estimate=b/sdp, std.error=se/sdp, statistic=z, p.value=2*pnorm(-abs(z)),
    conf.low=(b - qnorm(0.975)*se)/sdp, conf.high=(b + qnorm(0.975)*se)/sdp,
    AIC=AIC(fit$model), model_type=fit$model_type, random_effects=re_label(fit$model)
  ))
}

fit_logistic_adaptive <- function(data, outcome_var, pred_var,
                                  candidate_covars, facet_name, interaction_sig) {
  if (isTRUE(interaction_sig))
    fit_logistic_interaction_model(data, outcome_var, pred_var, candidate_covars, facet_name)
  else
    fit_logistic_additive_model(data, outcome_var, pred_var, candidate_covars, facet_name)
}

run_interaction_tests_logistic_single <- function(anc_data, outcome_var, pred_vars_vec,
                                                  covars_facet, facet_name) {
  pred_present <- intersect(pred_vars_vec, names(anc_data))
  map_dfr(pred_present, function(pv) {
    test_interaction_logistic(anc_data, outcome_var, pv,
                              strip_year_if_needed(covars_facet, pv), facet_name)
  })
}


# ============================================================
# DATA PREPARATION -- COPIED FROM MAIN v10.20 (verbatim)
# ============================================================

for (f in c(anc_file, hfs_file))
  if (!file.exists(f)) stop("Input file not found in the working directory: ", f, call. = FALSE)

ANC_raw <- read_csv(anc_file, show_col_types=FALSE)

HFS_raw <- read_csv(hfs_file, show_col_types=FALSE)

ANC_clean_all <- clean_common(ANC_raw, all_pred_vars) %>%
  filter(!is.na(parasitemia)) %>%
  filter(if_all(all_of(grep("incidence_per_1000", names(.), value=TRUE)),
                ~ is.na(.x) | .x > 0))

HFS_clean <- clean_common(HFS_raw, all_pred_vars) %>%
  filter(!is.na(parasitemia), parasitemia > 0) %>%
  filter(if_all(all_of(grep("incidence_per_1000", names(.), value=TRUE)),
                ~ is.na(.x) | .x > 0))

# CHANGED (Nov 2026): ANC models are restricted to women with a known
# HIV result (hiv_result = Negativo/Positivo). The earlier extra
# condition hiv_test == "Sim" was dropped, so women with a recorded
# result are kept even if hiv_test says they were not tested at this
# visit (e.g. known positives who were not retested). Community scores
# are still built from ALL uninfected women (ANC_neg_for_community).
ANC_pos <- ANC_clean_all %>%
  filter(parasitemia > 0, !is.na(pregnancy_status)) %>%
  mutate(subpatent_infection = as.integer(subpatent_infection))

ANC_neg_for_community <- ANC_clean_all %>%
  filter(parasitemia == 0, !is.na(pregnancy_status))
ANC_neg <- ANC_neg_for_community  # CHANGED (11 Nov 2026): HIV filter removed

comm_scores <- build_community_scores(ANC_neg_for_community)

ANC_pos_comm <- add_community_scores(ANC_pos, comm_scores)


# District column used for the nested random intercept (main v10.20)
RE_DISTRICT_COL <- RE_DISTRICT_CANDIDATES[RE_DISTRICT_CANDIDATES %in% names(ANC_clean_all) &
                                            RE_DISTRICT_CANDIDATES %in% names(HFS_clean)][1]

if (is.na(RE_DISTRICT_COL))
  stop("No district column found (tried: ", paste(RE_DISTRICT_CANDIDATES, collapse = ", "),
       "). The main-analysis models need it.", call. = FALSE)

# glmer fit cache and diagnostics (main v10.20)
.subpatent_glmer_cache <- new.env()

.subpatent_glmer_diag  <- new.env()

.subpatent_glmer_diag$rows <- list()


cat("\nModel specification (main v10.20):\n")
cat("  ANC covariates (immunity-adjusted):", paste(anc_covars_comm, collapse = ", "),
    "+ pregnancy_status\n")
cat("  HFS covariates (immunity-adjusted):", paste(hfs_covars_with_immunity, collapse = ", "), "\n")
cat("  Random effects:", re_term_for(), "\n")
cat("  ANC infected:", nrow(ANC_pos), "| HFS:", nrow(HFS_clean), "\n")

# ============================================================
# STAGE 1 — TRAJECTORY CLASSIFICATION + SUBSETS
# ============================================================

if (!file.exists(INCIDENCE_FILE))
  stop("'", INCIDENCE_FILE, "' not found in the working directory.", call. = FALSE)
for (nm in c("ANC_pos", "ANC_pos_comm", "HFS_clean"))
  if (!"dist_join" %in% names(get(nm))) stop("'dist_join' column not found in ", nm, ".")

# ------------------------------------------------------------
# District keys and annual incidence -- COPIED FROM
# district_incidence_pipeline.R (Steps 2-3), so dist_join matches the
# analysis files exactly.
# ------------------------------------------------------------
norm_district <- function(x) {
  x %>% as.character() %>% str_squish() %>% str_to_lower() %>%
    stringi::stri_trans_general("Latin-ASCII")
}
district_name_corrections <- c(
  "mandlakazi"  = "Manjacaze",
  "lalaua"      = "Lalalua",
  "nlhamankulu" = "Nhlamakulu",
  "kamaxakene"  = "Kamaxakeni",
  "pemba"       = "Cidade de Pemba")
angonia_pattern <- "^ang.nia$"
apply_district_corrections <- function(x) {
  key_raw   <- x %>% as.character() %>% str_squish() %>% str_to_lower()
  key_ascii <- norm_district(x)
  is_angonia <- grepl(angonia_pattern, key_raw, perl = TRUE, useBytes = TRUE) |
    grepl(angonia_pattern, key_ascii, perl = TRUE)
  corrected <- unname(district_name_corrections[key_ascii])
  dplyr::case_when(is_angonia ~ "Angonia", !is.na(corrected) ~ corrected, TRUE ~ x)
}
pt_months <- c("janeiro","fevereiro","marco","abril","maio","junho",
               "julho","agosto","setembro","outubro","novembro","dezembro")

inc_dist_clean <- readxl::read_excel(INCIDENCE_FILE) %>%
  mutate(
    district.factor = apply_district_corrections(str_squish(as.character(Distrito))),
    Ano       = suppressWarnings(as.integer(Ano)),
    Mes_char  = str_squish(as.character(Mes)),
    month_num = suppressWarnings(as.integer(Mes_char)),
    Mes_clean = Mes_char %>% str_to_lower() %>% stringi::stri_trans_general("Latin-ASCII") %>% str_squish(),
    Mes_clean = case_when(Mes_clean == "mar" ~ "marco", TRUE ~ Mes_clean),
    month_num = if_else(is.na(month_num), match(Mes_clean, pt_months), month_num),
    month     = as.integer(month_num),
    Population = suppressWarnings(as.numeric(Population)),
    Adjusted_Monthly_Cases = suppressWarnings(as.numeric(Adjusted_Monthly_Cases)),
    Adjusted_Monthly_Incidence_per_1000 =
      suppressWarnings(as.numeric(Adjusted_Monthly_Incidence_per_1000))) %>%
  filter(!is.na(Ano), !is.na(month))

annual_incidence <- inc_dist_clean %>%
  group_by(district.factor, Ano) %>%
  summarise(total_adj_cases = sum(Adjusted_Monthly_Cases, na.rm = TRUE),
            pop = suppressWarnings(max(Population, na.rm = TRUE)),
            n_months = n_distinct(month), .groups = "drop") %>%
  # rounded to 6 decimals so values at a threshold (e.g. exactly 250) are not
  # misclassified by floating-point error
  mutate(annual_incidence = round(if_else(pop > 0, total_adj_cases / pop * 1000, NA_real_), 6),
         dist_join = norm_district(district.factor)) %>%
  filter(!is.na(annual_incidence)) %>%
  select(dist_join, year = Ano, annual_incidence, n_months)

# ------------------------------------------------------------
# CHANGED (Nov 2026): trajectory is ONE LABEL PER DISTRICT, taken from
# the `trajectory` column that 2. incidence calculations_district.R
# writes (and 3. data cleaning carries into the analysis-ready files):
#   past   = mean annual incidence 2017-2019
#   recent = mean annual incidence in the 2 years before sampling began
#   Low, stable          : recent <  250 and past <  250
#   Low, previously high : recent <  250 and past >= 250
#   Medium/High          : recent >= 250
# It is no longer recomputed here, so this script, 7b and the tables
# cannot disagree. Each subset now removes whole districts.
# ------------------------------------------------------------
TRAJ_LEVELS <- c("Low, stable", "Low, previously high", "Medium/High")

sample_years <- bind_rows(
  ANC_pos_comm %>% transmute(dist_join = as.character(dist_join), year = as.integer(as.character(year))),
  HFS_clean    %>% transmute(dist_join = as.character(dist_join), year = as.integer(as.character(year)))) %>%
  distinct() %>% filter(!is.na(dist_join), !is.na(year))

add_trajectory <- function(df) {
  if (!"trajectory" %in% names(df))
    stop("No 'trajectory' column in the analysis files -- rerun scripts 2 and 3.", call. = FALSE)
  df %>% mutate(trajectory = str_squish(as.character(trajectory)),
                trajectory = ifelse(trajectory %in% TRAJ_LEVELS, trajectory, NA_character_))
}
ANC_pos      <- add_trajectory(ANC_pos)
ANC_pos_comm <- add_trajectory(ANC_pos_comm)

# Subpatent models exclude 2024, as in 7a: 2024 ANC samples were
# selected on RDT positivity (for NGS). Parasitaemia keeps all years.
SUBPATENT_EXCLUDE_YEARS <- c("2024")
ANC_sub_comm <- ANC_pos_comm %>% filter(!as.character(year) %in% SUBPATENT_EXCLUDE_YEARS) %>%
  mutate(year = droplevels(factor(year)))
cat("Subpatent models: excluding year(s)", paste(SUBPATENT_EXCLUDE_YEARS, collapse = ", "),
    "->", nrow(ANC_sub_comm), "of", nrow(ANC_pos_comm), "infected ANC women kept\n")
HFS_clean    <- add_trajectory(HFS_clean)

# Old files would still carry the earlier labels (or one label per
# district-year, before Nov 2026): stop rather than silently treat them as unclassified.
old_labels <- setdiff(unique(c(as.character(ANC_raw$trajectory), as.character(HFS_raw$trajectory))),
                      c(TRAJ_LEVELS, NA))
if (length(old_labels) > 0)
  stop("Unexpected trajectory label(s) in the analysis files: ", paste(old_labels, collapse = ", "),
       ". Rerun scripts 2 and 3 so the files carry the district-level classification.", call. = FALSE)

trajectory_lookup <- bind_rows(
  ANC_pos_comm %>% transmute(dist_join = as.character(dist_join), year = as.integer(as.character(year)), trajectory),
  HFS_clean    %>% transmute(dist_join = as.character(dist_join), year = as.integer(as.character(year)), trajectory)) %>%
  filter(!is.na(dist_join), !is.na(year)) %>%
  distinct()
multi_label <- trajectory_lookup %>% group_by(dist_join) %>%
  summarise(n_labels = n_distinct(trajectory), .groups = "drop") %>% filter(n_labels > 1)
if (nrow(multi_label) > 0)
  stop(nrow(multi_label), " district(s) carry more than one trajectory label (",
       paste(multi_label$dist_join, collapse = ", "), "). Rerun scripts 2 and 3.", call. = FALSE)
write_csv(trajectory_lookup %>% distinct(dist_join, trajectory) %>% arrange(trajectory, dist_join),
          out_path("District_trajectory.csv"))
n_unmatched <- n_distinct(trajectory_lookup$dist_join[is.na(trajectory_lookup$trajectory)])
if (n_unmatched > 0)
  cat("NOTE:", n_unmatched, "district(s) are unclassified (missing incidence for one of the two",
      "periods) and are kept in every subset.\n")

cat("\nDistricts by trajectory:\n")
print(count(distinct(trajectory_lookup, dist_join, trajectory), trajectory))
cat("\nANC infected women by trajectory:\n")
print(count(ANC_pos_comm, trajectory))
cat("HFS participants by trajectory:\n")
print(count(HFS_clean, trajectory))

# CHANGED (Nov 2026): "Excluding low, previously high" removed -- it is
# a single district (Manjacaze).
SUBSETS <- c("All districts"         = NA,
             "Excluding low, stable" = "Low, stable")
apply_subset <- function(df, excl) {
  if (is.na(excl)) df else df %>% filter(is.na(trajectory) | trajectory != excl)
}

# ============================================================
# STAGE 2 — GRAVIDITY DECISIONS: main-analysis tests on the FULL data
# ============================================================

cat("\nRe-running the main script's gravidity interaction tests (full data)...\n")
int_par <- suppressMessages(run_interaction_tests_single(
  ANC_pos, "log_parasitemia", all_pred_vars, anc_covars_base, "With immunity adjustment"))
int_sub <- run_interaction_tests_logistic_single(
  ANC_sub_comm, "subpatent_infection", all_pred_vars, anc_covars_comm, "With immunity adjustment")
int_all <- bind_rows(int_par, int_sub)
is_strat <- function(oc, iv) {
  r <- int_all %>% filter(outcome == oc, incidence_variable == iv,
                          facet_group == "With immunity adjustment")
  if (nrow(r) == 0) FALSE else isTRUE(r$interaction_sig[1])
}
write_csv(int_all, out_path("Gravidity_interaction_tests_full_data.csv"))

# ============================================================
# STAGE 3 — FIT EVERYTHING (main-script functions)
# ============================================================

FACET <- "With immunity adjustment"
dcol  <- if (!is.na(RE_DISTRICT_COL)) RE_DISTRICT_COL else "dist_join"

# Sample actually used by the model: n and number of districts
sample_size <- function(data, outcome, iv, covars, dataset, stratified = FALSE) {
  df <- if (outcome == "subpatent_infection")
    prep_subpatent_df(data, outcome, iv, intersect(strip_year_if_needed(covars, iv), names(data)))
  else prep_linear_model(data, outcome, iv, covars, dataset, stratified)$df
  nd <- function(d) if (dcol %in% names(d)) n_distinct(d[[dcol]]) else NA_integer_
  out <- tibble(model_group = NA_character_, n_population = nrow(df), n_districts = nd(df))
  # group-specific counts, used for primigravidae / multigravidae rows
  if ("pregnancy_status" %in% names(df)) {
    for (g in c("primigravidae", "multigravidae")) {
      dg <- df[df$pregnancy_status == g, , drop = FALSE]
      out <- bind_rows(out, tibble(model_group = paste("ANC", g),
                                   n_population = nrow(dg), n_districts = nd(dg)))
    }
  }
  out
}

# attach the (single-row) sample size to every result row of a model
# n_population / n_districts: for primigravidae and multigravidae rows,
# the women of that group in the model; otherwise the whole model sample
add_ss <- function(res, ss) {
  tot <- ss %>% filter(is.na(model_group))
  grp <- ss %>% filter(!is.na(model_group))
  res %>%
    left_join(grp, by = "model_group") %>%
    mutate(n_population = coalesce(n_population, tot$n_population),
           n_districts  = coalesce(n_districts,  tot$n_districts))
}

## NOTE: SUBSETS WITH A SINGLE DISTRICT
## A district random intercept cannot be estimated from one district.
## When an exclusion leaves fewer than two districts in a dataset, that
## dataset's models in that subset use the facility intercept
## (1 | us_join) instead -- with one district, this IS the nested model
## (there is no between-district variation left). It is set explicitly
## (not left to a silent fallback) and recorded in re_expected.
with_structure <- function(n_districts, expr) {
  old <- RE_STRUCTURE
  if (!is.na(n_districts) && n_districts < 2) RE_STRUCTURE <<- "facility"
  on.exit(RE_STRUCTURE <<- old)
  expr
}
n_dist_in <- function(df) n_distinct(df[[RE_DISTRICT_COL]], na.rm = TRUE)

run_subset <- function(label, excl) {
  cat("\n---", label, "---\n")
  anc  <- apply_subset(ANC_pos_comm, excl)
  anc_sub <- apply_subset(ANC_sub_comm, excl)   # subpatent: 2024 excluded
  nd_anc_sub <- n_dist_in(anc_sub)
  re_anc_sub <- if (nd_anc_sub < 2) "(1 | us_join)" else re_term_for()
  hfs  <- apply_subset(HFS_clean, excl)
  nd_anc <- n_dist_in(anc); nd_hfs <- n_dist_in(hfs)
  re_anc <- if (nd_anc < 2) "(1 | us_join)" else re_term_for()
  re_hfs <- if (nd_hfs < 2) "(1 | us_join)" else re_term_for()
  cat("  districts: ANC", nd_anc, "| HFS", nd_hfs, "\n")
  if (nd_anc < 2 || nd_hfs < 2)
    cat("  NOTE: single district in", paste(c(if (nd_anc < 2) "ANC", if (nd_hfs < 2) "HFS"), collapse = " and "),
        "-- facility intercept (1 | us_join) used for that dataset in this subset.\n")
  rows <- list()
  for (iv in all_pred_vars) {
    cat("  ", iv, "\n")
    sp <- is_strat("log_parasitemia", iv)
    # ADAPTIVE set (main results tables)
    rows[[length(rows) + 1]] <- with_structure(nd_anc, suppressMessages(
      fit_anc_adaptive(anc, "log_parasitemia", iv, anc_covars_comm, FACET, sp)) %>%
        add_ss(sample_size(anc, "log_parasitemia", iv, anc_covars_comm, "ANC", sp))) %>%
      mutate(result_set = "adaptive", re_expected = re_anc)
    rows[[length(rows) + 1]] <- with_structure(nd_hfs, suppressMessages(
      fit_hfs_model(hfs, "log_parasitemia", iv, hfs_covars_with_immunity, FACET)) %>%
        add_ss(sample_size(hfs, "log_parasitemia", iv, hfs_covars_with_immunity, "HFS"))) %>%
      mutate(result_set = "adaptive", re_expected = re_hfs)
    rows[[length(rows) + 1]] <- with_structure(nd_anc_sub, fit_logistic_adaptive(
      anc_sub, "subpatent_infection", iv, anc_covars_comm, FACET, is_strat("subpatent_infection", iv)) %>%
        add_ss(sample_size(anc_sub, "subpatent_infection", iv, anc_covars_comm, "ANC"))) %>%
      mutate(result_set = "adaptive", re_expected = re_anc_sub)
    # GRAVIDITY-STRATIFIED set (Supplementary Table 4)
    rows[[length(rows) + 1]] <- with_structure(nd_anc, suppressMessages(
      fit_anc_interaction_model(anc, "log_parasitemia", iv, anc_covars_comm, FACET)) %>%
        add_ss(sample_size(anc, "log_parasitemia", iv, anc_covars_comm, "ANC", TRUE))) %>%
      mutate(result_set = "gravidity_stratified", re_expected = re_anc)
  }
  bind_rows(rows) %>% mutate(subset = label)
}

results_long <- imap_dfr(SUBSETS, ~ run_subset(.y, .x)) %>%
  mutate(subset = factor(subset, levels = names(SUBSETS)),
         incidence_label = unname(inc_pretty[incidence_variable]),
         # reporting increment, as in main v10.20 (EFFECT_INCREMENT)
         effect_increment = effect_increment_for(incidence_variable),
         effect = case_when(outcome == "log_parasitemia" ~ (exp(estimate * effect_increment) - 1) * 100,
                            outcome == "subpatent_infection" ~ exp(estimate * effect_increment)),
         effect_low  = case_when(outcome == "log_parasitemia" ~ (exp(conf.low * effect_increment) - 1) * 100,
                                 outcome == "subpatent_infection" ~ exp(conf.low * effect_increment)),
         effect_high = case_when(outcome == "log_parasitemia" ~ (exp(conf.high * effect_increment) - 1) * 100,
                                 outcome == "subpatent_infection" ~ exp(conf.high * effect_increment)),
         effect_scale = paste(ifelse(outcome == "log_parasitemia", "% change in parasite density",
                                     "odds ratio"), EFFECT_INCREMENT_TEXT)) %>%
  arrange(result_set, outcome, factor(incidence_variable, levels = all_pred_vars),
          model_group, subset)
write_csv(results_long, out_path("Trajectory_sensitivity_long.csv"))
single_district_note <- results_long %>%
  filter(result_set == "adaptive", outcome == "log_parasitemia", re_expected == "(1 | us_join)") %>%
  distinct(subset) %>% pull(subset) %>% as.character()

# ------------------------------------------------------------
# STOP if any model is not the main-analysis mixed model.
# ## NOTE: the main script's fitting functions fall back to a simpler
## model when the mixed model fails (glmer -> glm; nested lmer ->
## facility-only -> lm). In the main pipeline that never happened, but
## it did in an earlier run of this script, silently producing
## plain-logistic subpatent estimates. A sensitivity table built on a
## different model is misleading, so the script now stops and shows
## the recorded error instead.
# ------------------------------------------------------------
expected_re <- re_term_for()
chk <- results_long
# columns the v10.19 fitting functions always return; missing = older code
for (v in c("random_effects", "model_type")) if (!v %in% names(chk)) chk[[v]] <- NA_character_
if (!"re_expected" %in% names(chk)) chk$re_expected <- expected_re
bad <- chk %>%
  filter(!is.na(estimate)) %>%
  mutate(fitted_as = coalesce(random_effects, model_type)) %>%
  filter(is.na(fitted_as) | fitted_as != re_expected |
           (outcome == "subpatent_infection" & (is.na(model_type) | model_type != "glmer")))
if (nrow(bad) > 0) {
  cat("\n*** Some models were NOT fitted with the intended random-effects structure:\n")
  print(bad %>% select(outcome, subset, incidence_variable, model_group, n_population,
                       n_districts, re_expected, fitted_as, model_type) %>% as.data.frame(),
        row.names = FALSE)
  
  if (exists(".subpatent_glmer_diag") && length(.subpatent_glmer_diag$rows) > 0) {
    d <- bind_rows(.subpatent_glmer_diag$rows)
    write_csv(d, out_path("Subpatent_glmer_diagnostics_trajectory.csv"))
    cat("\nRecorded glmer errors (subpatent models that failed):\n")
    print(d %>% filter(model_type != "glmer") %>%
            select(incidence_variable, model_kind, n, n_clusters, random_effects, warnings) %>%
            as.data.frame(), row.names = FALSE)
  }
  stop("Model fallback detected -- results would not match the main analysis. ",
       "The recorded errors are printed above and saved in ",
       out_path("Subpatent_glmer_diagnostics_trajectory.csv"), ".", call. = FALSE)
}

# Side-by-side comparison: each exclusion vs all districts
results_wide <- results_long %>%
  select(result_set, outcome, incidence_variable, incidence_label, model_group, subset,
         n_population, n_districts, estimate, p.value) %>%
  mutate(subset = dplyr::recode(as.character(subset), "All districts" = "all",
                                "Excluding low, stable" = "excl_low_stable")) %>%
  pivot_wider(names_from = subset, values_from = c(n_population, n_districts, estimate, p.value)) %>%
  mutate(pct_change_excl_low_stable    = 100 * (estimate_excl_low_stable - estimate_all) / abs(estimate_all),
         same_direction = sign(estimate_all) == sign(estimate_excl_low_stable),
         significance_flip_excl_low_stable    = (p.value_all < 0.05) != (p.value_excl_low_stable < 0.05))
write_csv(results_wide, out_path("Trajectory_sensitivity_wide.csv"))

if (exists(".subpatent_glmer_diag") && length(.subpatent_glmer_diag$rows) > 0)
  write_csv(bind_rows(.subpatent_glmer_diag$rows), out_path("Subpatent_glmer_diagnostics_trajectory.csv"))

cat("\n--- Significance changes after excluding a trajectory group ---\n")
print(results_wide %>%
        filter(significance_flip_excl_low_stable) %>%
        select(result_set, outcome, incidence_label, model_group, p.value_all,
               p.value_excl_low_stable), n = Inf, width = Inf)

# ============================================================
# STAGE 3b — IS THE CHANGE AFTER EXCLUDING A TRAJECTORY GROUP REAL?
#
# One formal test, for log-parasitaemia (ANC and HFS, every metric in
# all_pred_vars): on ALL districts, the Stage 3 model plus an indicator
# for the trajectory group (.traj_g = 1 in that group, unclassified
# districts 0) and its interaction with the metric; LRT (1 df) of
# metric x .traj_g, same random effects as the main models. ANC keeps
# the form of the adaptive result, so one test covers both gravidity
# groups. interaction_estimate = slope in that group minus slope in all
# other districts (log scale, per 1 unit).
# ============================================================

TRAJ_GROUPS   <- c("Low, stable")   # "Low, previously high" dropped (one district)

traj_specs <- expand_grid(incidence_variable = all_pred_vars, trajectory_group = TRAJ_GROUPS,
                          dataset = c("ANC", "HFS"))

traj_data_for <- function(dataset) if (dataset == "ANC") ANC_pos_comm else HFS_clean
traj_covars_for <- function(dataset) if (dataset == "ANC") anc_covars_comm else hfs_covars_with_immunity
traj_strat_for <- function(dataset, iv) dataset == "ANC" && is_strat("log_parasitemia", iv)

# REMOVED: slopes_from_model() and fit_slopes(). Both existed only for
# the district bootstrap (fit_slopes() was already unused by anything
# else), so they went with STAGE 7.

# A) effect modification on all districts
traj_interaction_test <- function(iv, g, dataset) {
  stratified <- traj_strat_for(dataset, iv)
  blank <- tibble(incidence_variable = iv, trajectory_group = g, dataset = dataset,
                  stratified = stratified, n = NA_integer_, n_in_group = NA_integer_,
                  interaction_estimate = NA_real_, interaction_se = NA_real_,
                  interaction_LRT = NA_real_, interaction_p = NA_real_,
                  test_method = NA_character_)
  d <- traj_data_for(dataset) %>%
    mutate(.traj_g = as.integer(!is.na(trajectory) & trajectory == g))
  pm <- prep_linear_model(d, "log_parasitemia", iv, c(traj_covars_for(dataset), ".traj_g"),
                          dataset, stratified = stratified)
  df <- pm$df
  n_g <- sum(df$.traj_g == 1)
  if (nrow(df) < 20 || n_g == 0 || n_g == nrow(df))
    return(blank %>% mutate(n = nrow(df), n_in_group = n_g, test_method = "not estimable"))
  f1 <- update(pm$formula, as.formula(paste(". ~ . +", iv, ": .traj_g")))
  m0 <- fit_mixed_lm(pm$formula, df, pm$re)
  m1 <- fit_mixed_lm(f1, df, pm$re)
  if (!inherits(m0, "merMod") || !inherits(m1, "merMod") || !identical(re_label(m0), re_label(m1)))
    return(blank %>% mutate(n = nrow(df), n_in_group = n_g, test_method = "mixed model failed"))
  lrt <- max(0, 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0))))
  int_row <- tidy_fixed(m1, grep(paste0("(^", iv, ":\\.traj_g$)|(^\\.traj_g:", iv, "$)"),
                                 names(lme4::fixef(m1)), value = TRUE)[1])
  blank %>% mutate(n = nrow(df), n_in_group = n_g,
                   interaction_estimate = int_row$estimate, interaction_se = int_row$std.error,
                   interaction_LRT = lrt, interaction_p = pchisq(lrt, df = 1, lower.tail = FALSE),
                   test_method = paste0("lmer LRT, ", re_label(m1)))
}

cat("\n--- Stage 3b A: metric x trajectory-group interaction (all districts) ---\n")
traj_int <- pmap_dfr(traj_specs, function(incidence_variable, trajectory_group, dataset)
  suppressMessages(traj_interaction_test(incidence_variable, trajectory_group, dataset))) %>%
  mutate(incidence_label = unname(inc_pretty[incidence_variable]),
         effect_increment = effect_increment_for(incidence_variable),
         # ratio of fold-changes in parasite density (group vs rest) per reporting increment
         ratio_of_effects = exp(interaction_estimate * effect_increment),
         interaction_sig = !is.na(interaction_p) & interaction_p < 0.05)
write_csv(traj_int, out_path("Trajectory_interaction_tests.csv"))
print(traj_int %>% select(dataset, trajectory_group, incidence_label, n, n_in_group,
                          ratio_of_effects, interaction_p) %>% as.data.frame(), row.names = FALSE)

# ============================================================
# STAGE 4 — CHECK: "All districts" must reproduce the main results
# ============================================================

check_against <- function(file, set, keep_groups = NULL) {
  if (!file.exists(file)) { cat("Check skipped (not found):", file, "\n"); return(NULL) }
  main <- read_csv(file, show_col_types = FALSE) %>%
    filter(facet_group == FACET) %>%
    select(outcome, incidence_variable, model_group, main_est = estimate, main_se = std.error)
  if (!is.null(keep_groups)) main <- main %>% filter(model_group %in% keep_groups)
  here <- results_long %>% filter(result_set == set, subset == "All districts") %>%
    select(outcome, incidence_variable, model_group, estimate, std.error)
  inner_join(main, here, by = c("outcome", "incidence_variable", "model_group")) %>%
    mutate(file = file, match = abs(estimate - main_est) < 1e-6 & abs(std.error - main_se) < 1e-6)
}
validation <- bind_rows(
  check_against("results_parasitemia_fdr.csv", "adaptive"),
  check_against("results_subpatent_fdr.csv", "adaptive"),
  check_against("results_parasitemia_always_stratified_fdr.csv", "gravidity_stratified",
                c("ANC primigravidae", "ANC multigravidae")))
if (nrow(validation) > 0) {
  write_csv(validation, out_path("Check_all_districts_vs_main.csv"))
  cat("\n--- 'All districts' vs main-script results ---\n")
  print(count(validation, file, match))
  if (!all(validation$match))
    warning("'All districts' does not reproduce the main results for some rows. Either the ",
            "main-script CSVs are from an older run (rerun the main script v10.19), or the main ",
            "script's models have changed since this script was written (copy the changed ",
            "functions into the COPIED FROM MAIN sections).", call. = FALSE)
}

# ============================================================
# STAGE 5 — SUPPLEMENTARY TABLE 4 (Word + PNG)
# ============================================================

FONT <- "Arial"; FONT_SIZE <- 8; DASH <- "\u2014"
f3 <- function(x) ifelse(is.na(x), DASH, sub("\\.$", "", formatC(x, digits = 3, format = "fg", flag = "#")))
fp <- function(p) ifelse(is.na(p), DASH, ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
fn <- function(n) ifelse(is.na(n), DASH, format(n, big.mark = ","))
INC_LEVELS <- c("annual_incidence_per_1000", "trimester_incidence_per_1000",
                "trimester_incidence_per_1000_1month", "trimester_incidence_per_1000_2months",
                "monthly_incidence_per_1000", "monthly_incidence_per_1000_1month",
                "monthly_incidence_per_1000_2months", "prevalence_tdr")
INC_LABELS <- c(annual_incidence_per_1000 = "Annual",
                trimester_incidence_per_1000 = "Trimester, current",
                trimester_incidence_per_1000_1month = "Trimester, 1-month lag",
                trimester_incidence_per_1000_2months = "Trimester, 2-month lag",
                monthly_incidence_per_1000 = "Monthly, current",
                monthly_incidence_per_1000_1month = "Monthly, 1-month lag",
                monthly_incidence_per_1000_2months = "Monthly, 2-month lag",
                prevalence_tdr = "RDT prevalence (%)")

# CHANGED: Table 4 follows the main analysis -- ANC parasite density is
# split by gravidity ONLY for metrics with a significant gravidity x
# incidence interaction (likelihood-ratio test on all districts, the
# decision held fixed across subsets); otherwise one pooled estimate.
# The interaction p value is shown for every metric.
GROUP_LABELS4 <- c("ANC (pooled)" = "Pooled", "ANC primigravidae" = "Primigravidae",
                   "ANC multigravidae" = "Multigravidae", "HFS" = "\u2014")
int_p4 <- int_par %>%
  filter(outcome == "log_parasitemia", facet_group == "With immunity adjustment") %>%
  distinct(incidence_variable, .keep_all = TRUE) %>%
  select(incidence_variable, interaction_p)

t4b <- results_long %>%
  filter(result_set == "adaptive", outcome == "log_parasitemia",
         model_group %in% names(GROUP_LABELS4)) %>%
  left_join(int_p4, by = "incidence_variable") %>%
  mutate(population = ifelse(model_group == "HFS", "HFS", "ANC"),
         interaction_p = ifelse(population == "HFS", NA_real_, interaction_p),
         trajectory_group = SUBSETS[as.character(subset)]) %>%
  arrange(match(incidence_variable, INC_LEVELS), match(model_group, names(GROUP_LABELS4)), subset) %>%
  group_by(incidence_variable) %>%
  mutate(first_of_metric = row_number() == 1) %>%
  group_by(incidence_variable, population) %>%
  mutate(first_of_pop = row_number() == 1) %>%
  group_by(incidence_variable, model_group) %>%
  mutate(first_of_group = row_number() == 1) %>%
  ungroup()

disp4 <- t4b %>% transmute(
  metric = ifelse(first_of_metric, unname(INC_LABELS[incidence_variable]), ""),
  population = ifelse(first_of_pop, population, ""),
  p_int  = ifelse(first_of_pop, fp(interaction_p), ""),
  group  = ifelse(first_of_group, unname(GROUP_LABELS4[model_group]), ""),
  subset = as.character(subset),
  n_pop  = fn(n_population),
  n_dist = fn(n_districts),
  eff    = paste0(f3(effect), " (", f3(effect_low), " to ", f3(effect_high), ")"),
  p      = fp(p.value))

ft4 <- flextable(disp4) %>%
  set_header_labels(metric = "Transmission metric", population = "Population", p_int = "P interaction",
                    group = "Gravidity group", subset = "Districts included",
                    n_pop = "n population", n_dist = "n districts",
                    eff = "% change in parasite density (95% CI)", p = "P") %>%
  font(fontname = FONT, part = "all") %>% fontsize(size = FONT_SIZE, part = "all") %>%
  bold(part = "header") %>% align(align = "center", part = "header") %>%
  align(j = c(1, 2, 4, 5), align = "left", part = "all") %>%
  align(j = c(3, 6:9), align = "center", part = "body") %>%
  valign(valign = "top", part = "body") %>%
  padding(padding.top = 1.2, padding.bottom = 1.2, part = "all") %>%
  border_remove() %>%
  hline_top(border = fp_border(width = 1), part = "header") %>%
  hline_bottom(border = fp_border(width = 0.75), part = "header") %>%
  hline_bottom(border = fp_border(width = 1), part = "body")
sig_rows <- which(t4b$p.value < 0.05)
if (length(sig_rows)) ft4 <- ft4 %>% bold(i = sig_rows, j = "p", part = "body")
int_rows <- which(t4b$first_of_pop & !is.na(t4b$interaction_p) & t4b$interaction_p < 0.05)
if (length(int_rows)) ft4 <- ft4 %>% bold(i = int_rows, j = "p_int", part = "body")
metric_breaks <- which(t4b$first_of_metric)[-1] - 1
if (length(metric_breaks))
  ft4 <- ft4 %>% hline(i = metric_breaks, border = fp_border(color = "grey70", width = 0.5), part = "body")
group_breaks <- setdiff(which(t4b$first_of_group & !t4b$first_of_metric) - 1, metric_breaks)
if (length(group_breaks))
  ft4 <- ft4 %>% hline(i = group_breaks, j = 2:9, border = fp_border(color = "grey88", width = 0.4), part = "body")

ft4 <- ft4 %>%
  add_footer_lines(values = c(
    paste("Estimates from linear mixed models of log-parasitaemia with random intercepts for health facility",
          "nested within district, in infected ANC and HFS participants, adjusted for age, season and year;",
          "ANC models were additionally adjusted for HIV status, gestational age and the",
          "community-level composite antibody score, and HFS models for the individual cumulative-exposure",
          "and protection composite scores. Each model was refitted using all districts and after excluding",
          "districts with a \"low, stable\" transmission trajectory. Models of RDT prevalence are not",
          "adjusted for year, because prevalence varies by district and year."),
    paste("P interaction (ANC only): likelihood-ratio test of the gravidity \u00D7 incidence interaction in all districts.",
          "Where it was significant (p < 0.05, in bold), estimates are shown separately for primigravidae and",
          "multigravidae; otherwise a single estimate pooled across gravidity and adjusted for gravidity is shown.",
          "The same model form was used in both subsets."),
    paste("Effect: percentage change in parasite density per 10 cases/1,000 increase in annual and",
          "trimester incidence, per 1 case/1,000 increase in monthly incidence and per 10 percentage",
          "points increase in RDT prevalence.",
          "Transmission trajectory, one per district, from mean annual incidence in 2017\u20132019 (past) and in",
          "the two years before sampling began (recent): low, stable, both means below 250 cases/1,000;",
          "low, previously high, recent mean below 250 and past mean 250 or higher; medium/high, recent",
          "mean 250 or higher.",
          "n population and n districts: participants (of that gravidity group, where stratified) and districts",
          "retained in each subset. P values in bold: p < 0.05 (unadjusted; no FDR correction).",
          "CI, confidence interval."),
    if (length(single_district_note))
      paste0("Subsets containing a single district (", paste(single_district_note, collapse = "; "),
             ") were fitted with a facility-level random intercept only, as a district-level",
             " intercept cannot be estimated from one district.")
  )) %>%
  font(fontname = FONT, part = "footer") %>% fontsize(size = FONT_SIZE - 1, part = "footer") %>%
  autofit()

stem <- file.path(TABLE_DIR, "Supplementary_Table_4_trajectory_sensitivity")
portrait <- prop_section(page_size = page_size(orient = "portrait"),
                         page_margins = page_mar(left = 0.7, right = 0.7, top = 0.7, bottom = 0.7))
save_as_docx(ft4 %>% set_caption(caption = as_paragraph(as_chunk(TABLE4_TITLE,
                                                                 props = fp_text(font.family = FONT, font.size = FONT_SIZE + 1, bold = TRUE)))),
             path = paste0(stem, ".docx"), pr_section = portrait)
save_as_image(ft4 %>%
                add_header_lines(values = TABLE4_TITLE) %>%
                bold(i = 1, part = "header") %>% align(i = 1, align = "left", part = "header") %>%
                fontsize(i = 1, size = FONT_SIZE + 1, part = "header") %>%
                border(i = 1, border.top = fp_border(width = 0), part = "header") %>%
                hline(i = 1, border = fp_border(width = 1), part = "header"),
              path = paste0(stem, ".png"), res = 300)
cat("\nSaved:", paste0(stem, ".docx"), "and .png\n")
cat("Other outputs in:", normalizePath(OUT_DIR), "\n")


# ============================================================
# STAGE 6 — SUPPLEMENTARY TABLE: DISTRICT INCIDENCE BY TRAJECTORY
#
# ## NOTE: WHAT THIS TABLE SHOWS
## Rows: incidence per period, in three sections -- annual incidence
## for every year from FIRST_YEAR to the last sample year; 3-month
## (trimester) windows and single months for every month of the years
## in which samples were collected. The lagged metrics use these same
## windows/months shifted by one or two months, so each period is shown
## once. Values are computed exactly as in district_incidence_pipeline.R:
##   annual    = sum of adjusted monthly cases / population x 1,000
##   trimester = cases in the month and the two preceding months /
##               population of the window's last year x 1,000
##   monthly   = adjusted monthly incidence per 1,000 (mean if a
##               district-month appears more than once in the file)
## Columns: districts with at least one participant, grouped under
## their trajectory (one label per district), with the number of
## participants (ANC / HFS) per district.
# ============================================================

DISTRICT_TABLE_TITLE <- paste(
  "Supplementary Table [X]. Malaria incidence by district and period, with districts grouped by",
  "transmission trajectory.")
TRAJ_ORDER <- c("Low, stable", "Low, previously high", "Medium/High", "Unclassified")
MONTHS_EN  <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec")

district_names <- inc_dist_clean %>%
  mutate(dist_join = norm_district(district.factor)) %>%
  distinct(dist_join, .keep_all = TRUE) %>%
  transmute(dist_join, district_name = str_to_title(as.character(district.factor)))

# participants per district (all analysed ANC and HFS participants)
n_anc <- ANC_clean_all %>% filter(!is.na(dist_join)) %>% count(dist_join, name = "n_anc")
n_hfs <- HFS_clean %>% filter(!is.na(dist_join)) %>% count(dist_join, name = "n_hfs")
sample_years_all <- sort(unique(sample_years$year))

district_cols <- full_join(n_anc, n_hfs, by = "dist_join") %>%
  mutate(across(c(n_anc, n_hfs), ~ coalesce(.x, 0L))) %>%
  left_join(trajectory_lookup %>% group_by(dist_join) %>% slice_max(year, n = 1, with_ties = FALSE) %>%
              ungroup() %>% select(dist_join, trajectory_latest = trajectory), by = "dist_join") %>%
  left_join(district_names, by = "dist_join") %>%
  mutate(trajectory_latest = coalesce(trajectory_latest, "Unclassified"),
         district_name = coalesce(district_name, str_to_title(dist_join))) %>%
  arrange(match(trajectory_latest, TRAJ_ORDER), district_name)

# incidence series (pipeline formulas)
monthly_base <- inc_dist_clean %>%
  mutate(dist_join = norm_district(district.factor)) %>%
  group_by(dist_join, year = Ano, month) %>%
  summarise(cases = sum(Adjusted_Monthly_Cases, na.rm = TRUE),
            monthly_inc = mean(Adjusted_Monthly_Incidence_per_1000, na.rm = TRUE), .groups = "drop") %>%
  left_join(inc_dist_clean %>% mutate(dist_join = norm_district(district.factor)) %>%
              group_by(dist_join, year = Ano) %>%
              summarise(pop = suppressWarnings(max(Population, na.rm = TRUE)), .groups = "drop"),
            by = c("dist_join", "year")) %>%
  arrange(dist_join, year, month) %>%
  group_by(dist_join) %>%
  mutate(tri_cases = cases + dplyr::lag(cases, 1) + dplyr::lag(cases, 2),
         trimester_inc = if_else(pop > 0 & !is.na(tri_cases), tri_cases / pop * 1000, NA_real_),
         start_month = ((month - 3) %% 12) + 1,
         start_year  = ifelse(month >= 3, year, year - 1L)) %>%
  ungroup()

annual_rows <- annual_incidence %>%
  filter(year >= FIRST_YEAR, year <= max(sample_years_all)) %>%
  transmute(dist_join, section = "annual", order = year, period = as.character(year),
            value = annual_incidence)
trimester_rows <- monthly_base %>%
  filter(year %in% sample_years_all) %>%
  transmute(dist_join, section = "trimester", order = year * 100 + month,
            period = ifelse(start_year == year,
                            paste0(MONTHS_EN[start_month], "\u2013", MONTHS_EN[month], " ", year),
                            paste0(MONTHS_EN[start_month], " ", start_year, "\u2013",
                                   MONTHS_EN[month], " ", year)),
            value = trimester_inc)
monthly_rows <- monthly_base %>%
  filter(year %in% sample_years_all) %>%
  transmute(dist_join, section = "monthly", order = year * 100 + month,
            period = paste(MONTHS_EN[month], year), value = monthly_inc)

inc_long <- bind_rows(annual_rows, trimester_rows, monthly_rows) %>%
  filter(dist_join %in% district_cols$dist_join)
write_csv(inc_long, out_path("District_incidence_by_period.csv"))

SECTION_TITLES <- c(
  annual    = paste0("Annual incidence (cases per 1,000 per year), ", FIRST_YEAR, "\u2013", max(sample_years_all)),
  trimester = paste0("Trimester incidence (cases per 1,000 over each 3-month window); the 1- and 2-month-lagged ",
                     "trimester metrics are the windows ending one and two months before the sample month"),
  monthly   = paste0("Monthly incidence (cases per 1,000 per month); the 1- and 2-month-lagged monthly ",
                     "metrics are the values one and two months before the sample month"))

wide <- inc_long %>%
  select(section, order, period, dist_join, value) %>%
  pivot_wider(names_from = dist_join, values_from = value) %>%
  arrange(match(section, names(SECTION_TITLES)), order)
dcols <- district_cols$dist_join
for (d in setdiff(dcols, names(wide))) wide[[d]] <- NA_real_

f1d <- function(x) ifelse(is.na(x), DASH, formatC(x, format = "f", digits = 1))
blocks <- list()
for (sec in names(SECTION_TITLES)) {
  w <- wide %>% filter(section == sec)
  if (nrow(w) == 0) next
  hdr <- as.data.frame(matrix("", nrow = 1, ncol = length(dcols) + 1,
                              dimnames = list(NULL, c("period", dcols))))
  hdr$period <- SECTION_TITLES[[sec]]
  body <- data.frame(period = w$period, lapply(w[dcols], f1d), check.names = FALSE)
  blocks[[length(blocks) + 1]] <- bind_rows(hdr %>% mutate(.sec = TRUE), body %>% mutate(.sec = FALSE))
}
dt <- bind_rows(blocks)
sec_rows_d <- which(dt$.sec); dt$.sec <- NULL

traj_sizes <- district_cols %>% count(trajectory_latest) %>%
  arrange(match(trajectory_latest, TRAJ_ORDER))
traj_labels <- paste0(traj_sizes$trajectory_latest, " (", traj_sizes$n, " district",
                      ifelse(traj_sizes$n == 1, "", "s"), ")")
n_labels <- paste0(district_cols$n_anc, " / ", district_cols$n_hfs)

ftd <- flextable(dt, col_keys = c("period", dcols)) %>%
  set_header_labels(values = setNames(as.list(c("Period", district_cols$district_name)),
                                      c("period", dcols))) %>%
  add_header_row(values = c("", traj_labels), colwidths = c(1, traj_sizes$n), top = TRUE) %>%
  add_header_row(values = c("n (ANC / HFS)", n_labels), top = FALSE) %>%
  font(fontname = FONT, part = "all") %>% fontsize(size = FONT_SIZE - 1, part = "all") %>%
  bold(i = 1:2, part = "header") %>% italic(i = 3, part = "header") %>%
  align(align = "center", part = "all") %>% align(j = 1, align = "left", part = "all") %>%
  padding(padding.top = 0.8, padding.bottom = 0.8, part = "all") %>%
  border_remove() %>%
  hline_top(border = fp_border(width = 1), part = "header") %>%
  hline(i = 1, j = 2:(length(dcols) + 1), border = fp_border(width = 0.5), part = "header") %>%
  hline_bottom(border = fp_border(width = 0.75), part = "header") %>%
  hline_bottom(border = fp_border(width = 1), part = "body")
# vertical separators between trajectory groups
grp_ends <- cumsum(traj_sizes$n) + 1
for (g in grp_ends[-length(grp_ends)])
  ftd <- ftd %>% vline(j = g, border = fp_border(color = "grey60", width = 0.5), part = "all")
for (r in sec_rows_d) ftd <- ftd %>% merge_at(i = r, j = 1:(length(dcols) + 1), part = "body")
ftd <- ftd %>%
  bold(i = sec_rows_d, part = "body") %>% align(i = sec_rows_d, align = "left", part = "body") %>%
  bg(i = sec_rows_d, bg = "#F2F2F2", part = "body") %>%
  add_footer_lines(values = c(
    paste("Malaria incidence (adjusted cases per 1,000 population) by district and period. Annual incidence is",
          "shown for every year from", FIRST_YEAR, "to the last sample year; trimester and monthly incidence for",
          "every month of the years in which samples were collected. Each trimester value is the incidence over",
          "the 3-month window ending in the month shown. \u2014, no incidence data."),
    paste("Districts are grouped by transmission trajectory, one per district, from mean annual incidence in",
          "2017\u20132019 (past) and in the two years before sampling began (recent): low, stable, both means",
          "below 250 cases/1,000; low, previously high, recent mean below 250 and past mean 250 or higher;",
          "medium/high, recent mean 250 or higher. n (ANC / HFS): number of participants analysed per district.")
  )) %>%
  font(fontname = FONT, part = "footer") %>% fontsize(size = FONT_SIZE - 1, part = "footer") %>%
  autofit()

stem_d <- file.path(TABLE_DIR, "Supplementary_Table_district_incidence_by_trajectory")
landscape_d <- prop_section(page_size = page_size(orient = "landscape"),
                            page_margins = page_mar(left = 0.4, right = 0.4, top = 0.5, bottom = 0.5))
save_as_docx(ftd %>% set_caption(caption = as_paragraph(as_chunk(DISTRICT_TABLE_TITLE,
                                                                 props = fp_text(font.family = FONT, font.size = FONT_SIZE + 1, bold = TRUE)))),
             path = paste0(stem_d, ".docx"), pr_section = landscape_d)
save_as_image(ftd %>%
                add_header_lines(values = DISTRICT_TABLE_TITLE) %>%
                bold(i = 1, part = "header") %>% align(i = 1, align = "left", part = "header") %>%
                fontsize(i = 1, size = FONT_SIZE + 1, part = "header") %>%
                border(i = 1, border.top = fp_border(width = 0), part = "header") %>%
                hline(i = 1, border = fp_border(width = 1), part = "header"),
              path = paste0(stem_d, ".png"), res = 300)
cat("Saved:", paste0(stem_d, ".docx"), "and .png\n")

