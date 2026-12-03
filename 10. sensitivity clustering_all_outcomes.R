# ============================================================
# 7c. Sensitivity analyses: facility clustering, all outcomes
#
# Standalone (does not source 7a). For every outcome, population,
# covariate facet and incidence metric:
#   A) random-effects structure: none / facility / district / nested,
#      boundary LRTs and AIC/BIC (Supplementary Methods S3);
#   B) robustness: lm/glm, cluster-robust SEs by facility, and the
#      main mixed model; C) agreement with the 7a results;
#   E) facility-only vs nested random intercepts.
# HIV: hiv_result (Negativo = reference); ANC models keep women without an HIV
#   result as "Desconhecido" (11 Nov 2026); community scores use all uninfected ANC women.
#
# The full notes are in annotated/sensitivity_clustering_7c_annotated.R
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

# Input files (as in the main script)
anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"

# ============================================================
# MODEL SPECIFICATION — written out explicitly
# ============================================================

# --- Exposures -------------------------------------------------------
INCIDENCE_METRICS <- c(
  "annual_incidence_per_1000",
  "trimester_incidence_per_1000",
  "monthly_incidence_per_1000",
  "trimester_incidence_per_1000_1month",
  "monthly_incidence_per_1000_1month",
  "trimester_incidence_per_1000_2months",
  "monthly_incidence_per_1000_2months",
  # ADDED (Nov 2026): RDT prevalence is tested as an exposure in 7a, so the
  # clustering sensitivity must cover it too, or the two are not comparable.
  "prevalence_tdr"
)
INCIDENCE_LABELS <- c(
  annual_incidence_per_1000            = "Annual incidence",
  trimester_incidence_per_1000         = "Trimester incidence",
  monthly_incidence_per_1000           = "Monthly incidence (m)",
  trimester_incidence_per_1000_1month  = "Trimester incidence (m-1=t)",
  monthly_incidence_per_1000_1month    = "Monthly incidence (m-1)",
  trimester_incidence_per_1000_2months = "Trimester incidence (m-2=t)",
  monthly_incidence_per_1000_2months   = "Monthly incidence (m-2)",
  prevalence_tdr                       = "RDT prevalence (%)"
)

# --- Outcomes --------------------------------------------------------
ANTIBODY_OUTCOMES <- c("score_cumulative", "score_recent",
                       "score_protection", "score_pregnancy")

# --- Covariates: ANC -------------------------------------------------
ANC_COVARS_BASE <- c(
  "Season",            # season of sampling
  "hiv_result",          # HIV status
  "age",               # maternal age
  "preg_week",         # gestational age (weeks)
  "year"               # year of sampling
)
# Community immunity: median composite antibody score among
# parasitaemia-negative ANC women in the same facility x year
# (cells with >= 5 women), built by the main script's data preparation.
ANC_COMMUNITY_SCORES <- c("comm_score_protection", "comm_score_pregnancy",
                          "comm_score_cumulative")
ANC_COVARS_IMMUNITY <- c(ANC_COVARS_BASE, ANC_COMMUNITY_SCORES)

# --- Covariates: HFS -------------------------------------------------
HFS_COVARS_BASE <- c(
  "Season",            # season of sampling
  "age",               # age
  "year"               # year of sampling
)                      # (prevalence_tdr removed in main v10.20)
# Individual immunity: the person's own cumulative-exposure and
# protection scores (recent-exposure score excluded: reverse causation)
HFS_INDIVIDUAL_SCORES <- c("score_cumulative", "score_protection")
HFS_COVARS_IMMUNITY <- c(HFS_COVARS_BASE, HFS_INDIVIDUAL_SCORES)


# District column used for the district / nested structures in Part A.
# NULL = use the first of these found in BOTH datasets.
DISTRICT_COL <- NULL
DISTRICT_CANDIDATES <- c("dist_join", "district", "district.factor")

for (pkg in c("sandwich", "openxlsx")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
  library(broom.mixed)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(sandwich)
  library(openxlsx)
})

out_dir  <- "sensitivity_clustering_all_outcomes"
dir.create(out_dir, showWarnings = FALSE)
out_path <- function(x) file.path(out_dir, x)

# ============================================================
# STAGE 0 — MAIN-SCRIPT CODE, COPIED FROM MAIN v10.20 (verbatim)
# ============================================================

inc_vars <- c(
  "annual_incidence_per_1000",
  "trimester_incidence_per_1000",
  "monthly_incidence_per_1000",
  "trimester_incidence_per_1000_1month",
  "monthly_incidence_per_1000_1month",
  "trimester_incidence_per_1000_2months",
  "monthly_incidence_per_1000_2months",
  "prevalence_tdr"
)

all_pred_vars <- inc_vars

inc_pretty <- c(
  annual_incidence_per_1000               = "Annual incidence",
  trimester_incidence_per_1000            = "Trimester incidence",
  monthly_incidence_per_1000              = "Monthly incidence (m)",
  trimester_incidence_per_1000_1month     = "Trimester incidence (m-1=t)",
  monthly_incidence_per_1000_1month       = "Monthly incidence (m-1)",
  trimester_incidence_per_1000_2months    = "Trimester incidence (m-2=t)",
  monthly_incidence_per_1000_2months      = "Monthly incidence (m-2)",
  prevalence_tdr                          = "ANC TDR prevalence")

MIN_N_COMM <- 5

EFFECT_INCREMENT <- c(
  annual_incidence_per_1000               = 10,
  trimester_incidence_per_1000            = 10,
  monthly_incidence_per_1000              = 1,
  trimester_incidence_per_1000_1month     = 10,
  monthly_incidence_per_1000_1month       = 1,
  trimester_incidence_per_1000_2months    = 10,
  monthly_incidence_per_1000_2months      = 1,
  prevalence_tdr                          = 10   # +10 percentage points (prevalence_tdr is in %)
)

effect_increment_for <- function(vars) {
  out <- unname(EFFECT_INCREMENT[as.character(vars)])
  out[is.na(out)] <- 1
  out
}

EFFECT_INCREMENT_TEXT <- "per 10 cases/1,000 (annual, trimester), per 1 case/1,000 (monthly), per 10 percentage points (RDT prevalence)"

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
    "prevalence_tdr",
    pred_vars_vec
  )
  df <- df %>%
    mutate(across(all_of(intersect(numeric_candidates, names(df))), safe_num))
  # ADDED (Nov 2026), copied from 7a: proportion (0-1, from merge_luminex.R)
  # -> percent, so effects read per percentage point. Guarded so a file
  # already in percent is not multiplied twice.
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
  # ADDED (Nov 2026): HIV-negative is always the reference level (as in 7a)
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
  covars <- setdiff(covars, pred_var)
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

# CHANGED (Nov 2026): known HIV result only, as in 7a; community scores
# from ALL uninfected women.
ANC_pos <- ANC_clean_all %>%
  filter(parasitemia > 0, !is.na(pregnancy_status)) %>%
  mutate(subpatent_infection = as.integer(subpatent_infection))

ANC_neg_for_community <- ANC_clean_all %>%
  filter(parasitemia == 0, !is.na(pregnancy_status))
ANC_neg <- ANC_neg_for_community  # CHANGED (11 Nov 2026): HIV filter removed

comm_scores <- build_community_scores(ANC_neg_for_community)

ANC_pos_comm <- add_community_scores(ANC_pos, comm_scores)

# Subpatent models exclude 2024, as in 7a: 2024 ANC samples were
# selected on RDT positivity (for NGS). Other outcomes keep all years.
SUBPATENT_EXCLUDE_YEARS <- c("2024")
ANC_sub      <- ANC_pos      %>% filter(!as.character(year) %in% SUBPATENT_EXCLUDE_YEARS) %>%
  mutate(year = droplevels(factor(year)))
ANC_sub_comm <- ANC_pos_comm %>% filter(!as.character(year) %in% SUBPATENT_EXCLUDE_YEARS) %>%
  mutate(year = droplevels(factor(year)))
cat("Subpatent models: excluding year(s)", paste(SUBPATENT_EXCLUDE_YEARS, collapse = ", "),
    "->", nrow(ANC_sub), "of", nrow(ANC_pos), "infected ANC women kept\n")


RE_DISTRICT_COL <- RE_DISTRICT_CANDIDATES[RE_DISTRICT_CANDIDATES %in% names(ANC_clean_all) &
                                            RE_DISTRICT_CANDIDATES %in% names(HFS_clean)][1]

if (is.na(RE_DISTRICT_COL))
  stop("No district column found (tried: ", paste(RE_DISTRICT_CANDIDATES, collapse = ", "), ").",
       call. = FALSE)

.subpatent_glmer_cache <- new.env()

.subpatent_glmer_diag  <- new.env()

.subpatent_glmer_diag$rows <- list()


# ============================================================
# END OF COPIED MAIN-SCRIPT CODE
# ============================================================

# Check the explicit specification above against the copied main-script lists
check_same <- function(mine, main_name) {
  if (!exists(main_name, envir = globalenv())) return(invisible(NULL))
  theirs <- get(main_name, envir = globalenv())
  if (!setequal(mine, theirs))
    warning("Covariate list differs from the main script's ", main_name, ":\n  here: ",
            paste(mine, collapse = ", "), "\n  main: ", paste(theirs, collapse = ", "),
            "\n  M3 will not reproduce the main results (see Stage C).", call. = FALSE)
}
check_same(ANC_COVARS_BASE,     "anc_covars_base")
check_same(ANC_COVARS_IMMUNITY, "anc_covars_comm")
check_same(HFS_COVARS_BASE,     "hfs_covars_base")
check_same(HFS_COVARS_IMMUNITY, "hfs_covars_with_immunity")
check_same(INCIDENCE_METRICS,   "all_pred_vars")
check_same(ANTIBODY_OUTCOMES,   "ab_outcomes")

needed_cols <- list(
  ANC_pos_comm = c(ANC_COVARS_IMMUNITY, INCIDENCE_METRICS, "us_join", "pregnancy_status"),
  ANC_neg      = c(ANC_COVARS_BASE, ANTIBODY_OUTCOMES, INCIDENCE_METRICS, "us_join", "pregnancy_status"),
  HFS_clean    = c(HFS_COVARS_IMMUNITY, ANTIBODY_OUTCOMES, INCIDENCE_METRICS, "us_join"))
for (nm in names(needed_cols)) {
  miss <- setdiff(needed_cols[[nm]], names(get(nm)))
  if (length(miss)) warning(nm, " is missing: ", paste(miss, collapse = ", "), call. = FALSE)
}

if (is.null(DISTRICT_COL) && exists("RE_DISTRICT_COL") && !is.na(RE_DISTRICT_COL))
  DISTRICT_COL <- RE_DISTRICT_COL          # same column as the main script uses
if (is.null(DISTRICT_COL)) {
  DISTRICT_COL <- DISTRICT_CANDIDATES[DISTRICT_CANDIDATES %in% names(ANC_pos_comm) &
                                        DISTRICT_CANDIDATES %in% names(HFS_clean)][1]
}
HAS_DISTRICT <- !is.na(DISTRICT_COL) && length(DISTRICT_COL) == 1
if (HAS_DISTRICT) {
  cat("District column for Part A:", DISTRICT_COL, "\n")
} else {
  warning("No district column found (tried: ", paste(DISTRICT_CANDIDATES, collapse = ", "),
          "). Part A will compare only 'none' vs 'facility'. Set DISTRICT_COL to fix.")
}

# ============================================================
# STAGE 1 — INTERACTION TESTS, EXACTLY AS IN THE MAIN SCRIPT
# ============================================================

cat("\nRe-running the main script's interaction tests...\n")
int_tests_parasitemia <- suppressMessages(run_interaction_tests_single(
  ANC_pos, "log_parasitemia", INCIDENCE_METRICS, ANC_COVARS_BASE, "With immunity adjustment"))
int_tests_antibodies <- suppressMessages(run_interaction_tests_single(
  ANC_neg, ANTIBODY_OUTCOMES, INCIDENCE_METRICS, ANC_COVARS_BASE, "ANC uninfected | HFS all"))
int_tests_subpatent <- run_interaction_tests_logistic_single(
  ANC_sub_comm, "subpatent_infection", INCIDENCE_METRICS, ANC_COVARS_IMMUNITY, "With immunity adjustment")
int_tests_subpatent_no <- run_interaction_tests_logistic_single(
  ANC_sub, "subpatent_infection", INCIDENCE_METRICS, ANC_COVARS_BASE, "Without immunity adjustment")

# As in the main script v10.17: the unadjusted log_parasitemia facet
# uses the same interaction test, relabelled so the lookup finds it.
int_tests_parasitemia_no <- int_tests_parasitemia %>%
  mutate(facet_group = "Without immunity adjustment")

# Same lookup as the main script: exact match on outcome, metric AND facet.
lookup_sig <- function(int_df, outcome, pv, facet) {
  int_df %>%
    filter(outcome == !!outcome, incidence_variable == pv, facet_group == facet) %>%
    pull(interaction_sig) %>%
    { if (length(.) == 0) FALSE else isTRUE(.[1]) }
}
lookup_p <- function(int_df, outcome, pv) {
  r <- int_df %>% filter(outcome == !!outcome, incidence_variable == pv)
  if (nrow(r) == 0) NA_real_ else r$interaction_p[1]
}

# ============================================================
# STAGE 2 — ANALYSIS CELLS (one per outcome x dataset x facet)
# ============================================================

specs <- c(
  list(
    list(outcome = "log_parasitemia", type = "linear", dataset = "ANC",
         facet = "With immunity adjustment", data = "ANC_pos_comm",
         covars = ANC_COVARS_IMMUNITY, int = "int_tests_parasitemia"),
    list(outcome = "log_parasitemia", type = "linear", dataset = "ANC",
         facet = "Without immunity adjustment", data = "ANC_pos",
         covars = ANC_COVARS_BASE, int = "int_tests_parasitemia_no"),
    list(outcome = "log_parasitemia", type = "linear", dataset = "HFS",
         facet = "With immunity adjustment", data = "HFS_clean",
         covars = HFS_COVARS_IMMUNITY, int = NA),
    list(outcome = "log_parasitemia", type = "linear", dataset = "HFS",
         facet = "Without immunity adjustment", data = "HFS_clean",
         covars = HFS_COVARS_BASE, int = NA)
  ),
  unlist(lapply(ANTIBODY_OUTCOMES, function(ab) list(
    list(outcome = ab, type = "linear", dataset = "ANC",
         facet = "ANC uninfected | HFS all", data = "ANC_neg",
         covars = ANC_COVARS_BASE, int = "int_tests_antibodies"),
    list(outcome = ab, type = "linear", dataset = "HFS",
         facet = "ANC uninfected | HFS all", data = "HFS_clean",
         covars = HFS_COVARS_BASE, int = NA)
  )), recursive = FALSE),
  list(
    list(outcome = "subpatent_infection", type = "logistic", dataset = "ANC",
         facet = "With immunity adjustment", data = "ANC_sub_comm",
         covars = ANC_COVARS_IMMUNITY, int = "int_tests_subpatent"),
    list(outcome = "subpatent_infection", type = "logistic", dataset = "ANC",
         facet = "Without immunity adjustment", data = "ANC_sub",
         covars = ANC_COVARS_BASE, int = "int_tests_subpatent_no")
  )
)

# Covariate table for the supplement: one row per model type
covariate_table <- map_dfr(specs, function(sp) tibble(
  outcome = sp$outcome, dataset = sp$dataset, facet_group = sp$facet,
  model = ifelse(sp$type == "logistic", "logistic", "linear"),
  covariates = paste(c(sp$covars, if (sp$dataset == "ANC") "pregnancy_status (gravidity)"),
                     collapse = ", "),
  random_effects = re_term_for(sp$outcome, sp$dataset)))
write_csv(covariate_table, out_path("0_covariates_by_model.csv"))

# ============================================================
# HELPERS
# ============================================================

gg <- function(x) if (length(x) == 0) "" else gsub("\\s+", " ", paste(unique(x), collapse = " | "))

# Run an expression, capturing warnings instead of printing them.
capture <- function(expr) {
  warns <- character(0)
  val <- withCallingHandlers(
    tryCatch(expr, error = function(e) { warns <<- c(warns, paste0("ERROR: ", conditionMessage(e))); NULL }),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
    # lme4 reports singular fits as messages; singularity is recorded separately
    message = function(m) invokeRestart("muffleMessage"))
  list(value = val, warnings = warns)
}

add_re <- function(f, re) {
  as.formula(paste(paste(deparse(f, width.cutoff = 500L), collapse = " "), "+", re))
}

# Linear combination of coefficients with a given vcov and df
lincomb <- function(b, V, L, dfree) {
  nm  <- intersect(names(L), intersect(names(b), rownames(V)))
  if (length(nm) != length(L)) return(NULL)
  est <- sum(L[nm] * b[nm])
  se  <- sqrt(as.numeric(t(L[nm]) %*% V[nm, nm, drop = FALSE] %*% L[nm]))
  st  <- est / se
  q   <- if (is.finite(dfree)) qt(0.975, dfree) else qnorm(0.975)
  tibble(estimate = est, std.error = se, statistic = st,
         p.value = if (is.finite(dfree)) 2 * pt(-abs(st), dfree) else 2 * pnorm(-abs(st)),
         conf.low = est - q * se, conf.high = est + q * se)
}

int_term_name <- function(b, pv) {
  nm <- names(b)
  hit <- nm[grepl(":", nm, fixed = TRUE) & grepl(pv, nm, fixed = TRUE) &
              grepl("pregnancy_status", nm, fixed = TRUE)]
  if (length(hit) == 0) NA_character_ else hit[1]
}

# Slopes for the reported groups: HFS, ANC (pooled), or primi + multi
group_slopes <- function(b, V, pv, dataset, stratified, dfree, ci_label) {
  if (dataset == "HFS" || !stratified) {
    L <- setNames(1, pv)
    r <- lincomb(b, V, L, dfree)
    if (is.null(r)) return(NULL)
    return(r %>% mutate(model_group = if (dataset == "HFS") "HFS" else "ANC (pooled)",
                        ci_method = ci_label))
  }
  it <- int_term_name(b, pv)
  if (is.na(it)) return(NULL)
  bind_rows(
    lincomb(b, V, setNames(1, pv), dfree) %>% mutate(model_group = "ANC primigravidae"),
    lincomb(b, V, setNames(c(1, 1), c(pv, it)), dfree) %>% mutate(model_group = "ANC multigravidae")
  ) %>% mutate(ci_method = ci_label)
}

loglik_info <- function(m) {
  if (is.null(m)) return(c(ll = NA_real_, k = NA_real_, AIC = NA_real_, BIC = NA_real_))
  ll <- logLik(m)
  c(ll = as.numeric(ll), k = attr(ll, "df"), AIC = AIC(m), BIC = BIC(m))
}

vc_of <- function(m, groups) {
  if (is.null(m) || !inherits(m, "merMod")) return(NA_real_)
  vc <- as.data.frame(lme4::VarCorr(m))
  v  <- vc$vcov[vc$grp %in% groups & is.na(vc$var2)]
  if (length(v) == 0) NA_real_ else sum(v)
}

boundary_lrt_p <- function(stat) ifelse(is.na(stat), NA_real_,
                                        0.5 * pchisq(pmax(stat, 0), df = 1, lower.tail = FALSE))

# ============================================================
# CORE — one incidence metric within one cell
# ============================================================

run_one <- function(sp, pv) {
  data     <- get(sp$data)
  outcome  <- sp$outcome
  logistic <- sp$type == "logistic"
  if (!all(c(outcome, pv) %in% names(data))) return(NULL)
  
  covars <- intersect(strip_year_if_needed(sp$covars, pv), names(data))
  keep_cols <- unique(c(outcome, pv, if (sp$dataset == "ANC") "pregnancy_status",
                        covars, "us_join", if (HAS_DISTRICT) DISTRICT_COL,
                        re_group_vars(re_term_for(outcome, sp$dataset))))
  
  # Row selection identical to the main script's fit functions
  df <- data %>% select(any_of(keep_cols)) %>%
    filter(!is.na(.data[[outcome]]), is.finite(.data[[outcome]]),
           !is.na(.data[[pv]]), is.finite(.data[[pv]]))
  if (sp$dataset == "ANC") df <- df %>% filter(!is.na(pregnancy_status))
  if (logistic)            df <- df %>% filter(!is.na(us_join))       # as prep_subpatent_df()
  if (length(covars) > 0)  df <- df %>% filter(if_all(all_of(covars), ~ !is.na(.x)))
  df <- as.data.frame(df)
  if (nrow(df) < 20) return(NULL)
  if (logistic && n_distinct(df[[outcome]]) < 2) return(NULL)
  
  # --- pooled vs stratified: exactly the main script's decision -------
  stratified <- if (sp$dataset == "HFS") FALSE
  else lookup_sig(get(sp$int), outcome, pv, sp$facet)
  if (stratified && n_distinct(df$pregnancy_status) < 2) stratified <- FALSE
  
  rhs <- if (sp$dataset == "HFS") unique(c(pv, covars))
  else if (stratified) unique(c(paste0(pv, " * pregnancy_status"), covars))
  else unique(c(pv, "pregnancy_status", covars))
  f <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))
  
  main_re  <- re_term_for(outcome, sp$dataset)       # final structure (main script)
  main_grp <- re_group_vars(main_re)
  df_cl <- df %>% filter(if_all(any_of(unique(c("us_join", main_grp))), ~ !is.na(.x)))
  G     <- n_distinct(df_cl$us_join)
  cat(sprintf("  %-20s %-3s %-28s %-38s n=%-5d fac=%d\n",
              outcome, sp$dataset, sp$facet, pv, nrow(df_cl), G))
  
  base <- tibble(outcome = outcome, dataset = sp$dataset, facet_group = sp$facet,
                 incidence_variable = pv, model_structure = if (stratified) "stratified" else "pooled")
  
  # ============ PART B ===============================================
  # M1 / M2: non-mixed model on the facility-complete rows
  m_fe <- if (logistic) tryCatch(glm(f, data = df_cl, family = binomial()), error = function(e) NULL)
  else tryCatch(lm(f, data = df_cl), error = function(e) NULL)
  res_B <- list()
  if (!is.null(m_fe)) {
    b     <- coef(m_fe); b <- b[!is.na(b)]
    V_mod <- as.matrix(vcov(m_fe))
    V_rob <- tryCatch(sandwich::vcovCL(m_fe, cluster = df_cl$us_join, type = "HC1", cadjust = TRUE),
                      error = function(e) NULL)
    df_mod <- if (logistic) Inf else df.residual(m_fe)
    res_B$M1 <- group_slopes(b, V_mod, pv, sp$dataset, stratified, df_mod,
                             if (logistic) "Wald z, model-based" else "t, model-based")
    if (!is.null(V_rob))
      res_B$M2 <- group_slopes(b, V_rob, pv, sp$dataset, stratified, G - 1,
                               "t (G-1 df), cluster-robust HC1")
  }
  
  # M3: the main script's own fitting function (identical by construction)
  m3 <- capture(
    if (sp$dataset == "HFS") fit_hfs_model(data, outcome, pv, sp$covars, sp$facet)
    else if (logistic) fit_logistic_adaptive(data, outcome, pv, sp$covars, sp$facet, stratified)
    else fit_anc_adaptive(data, outcome, pv, sp$covars, sp$facet, stratified))
  if (!is.null(m3$value) && nrow(m3$value) > 0) {
    m3_used <- if ("random_effects" %in% names(m3$value)) {
      if (logistic) paste(ifelse(m3$value$model_type == "glmer", "glmer", ""), m3$value$random_effects)
      else m3$value$random_effects
    } else NA_character_
    res_B$M3 <- m3$value %>%
      select(model_group, estimate, std.error, statistic, p.value, conf.low, conf.high) %>%
      mutate(ci_method = "main analysis (mixed model)", m3_model = m3_used)
  }
  
  # ============ PART E: same main model, facility-only intercept =====
  partE <- NULL
  if (!is.null(res_B$M3)) {
    old_re <- get("RE_STRUCTURE", envir = globalenv())
    assign("RE_STRUCTURE", "facility", envir = globalenv())
    m3f <- tryCatch(capture(
      if (sp$dataset == "HFS") fit_hfs_model(data, outcome, pv, sp$covars, sp$facet)
      else if (logistic) fit_logistic_adaptive(data, outcome, pv, sp$covars, sp$facet, stratified)
      else fit_anc_adaptive(data, outcome, pv, sp$covars, sp$facet, stratified)),
      finally = assign("RE_STRUCTURE", old_re, envir = globalenv()))
    if (!is.null(m3f$value) && nrow(m3f$value) > 0) {
      fac <- m3f$value %>%
        transmute(model_group, n_facility = n, est_facility = estimate,
                  se_facility = std.error, p_facility = p.value,
                  low_facility = conf.low, high_facility = conf.high,
                  model_facility = if ("random_effects" %in% names(m3f$value)) random_effects else NA_character_)
      nes <- m3$value %>%
        transmute(model_group, n_nested = n, est_nested = estimate,
                  se_nested = std.error, p_nested = p.value,
                  low_nested = conf.low, high_nested = conf.high,
                  model_nested = if ("random_effects" %in% names(m3$value)) random_effects else NA_character_)
      partE <- full_join(fac, nes, by = "model_group")
      partE <- bind_cols(base[rep(1, nrow(partE)), ], partE)
    }
  }
  
  results <- bind_rows(res_B, .id = "method")
  if (nrow(results) > 0)
    results <- bind_cols(base[rep(1, nrow(results)), ], results) %>%
    mutate(n = nrow(df_cl), n_facilities = G)
  
  # ============ PART A ===============================================
  df_a <- if (HAS_DISTRICT) df_cl %>% filter(!is.na(.data[[DISTRICT_COL]])) else df_cl
  if (HAS_DISTRICT) df_a$.district <- factor(df_a[[DISTRICT_COL]])
  n_dist <- if (HAS_DISTRICT) n_distinct(df_a$.district) else NA_integer_
  
  if (logistic) {
    df_fit <- standardise_for_glmer(df_a, pv, covars)$df   # same scaling as the main script
    fit_re <- function(re) {
      r <- capture(lme4::glmer(add_re(f, re), data = df_fit, family = binomial(),
                               control = glmerControl(optimizer = "bobyqa",
                                                      optCtrl = list(maxfun = 2e5))))
      if (is.null(r$value) || length(r$value@optinfo$conv$lme4$messages) > 0) {
        r2 <- capture(lme4::glmer(add_re(f, re), data = df_fit, family = binomial(),
                                  control = glmerControl(optimizer = "Nelder_Mead",
                                                         optCtrl = list(maxfun = 2e5))))
        if (!is.null(r2$value) &&
            (is.null(r$value) || logLik(r2$value) >= logLik(r$value))) r <- r2
      }
      r
    }
    a_none <- capture(glm(f, data = df_fit, family = binomial()))
  } else {
    fit_re <- function(re) capture(lme4::lmer(add_re(f, re), data = df_a, REML = FALSE,
                                              control = lmerControl(optimizer = "bobyqa")))
    a_none <- capture(lm(f, data = df_a))
  }
  a_fac  <- fit_re("(1 | us_join)")
  a_dist <- if (HAS_DISTRICT && n_dist >= 2) fit_re("(1 | .district)") else list(value = NULL, warnings = "not fitted")
  a_nest <- if (HAS_DISTRICT && n_dist >= 2) fit_re("(1 | .district/us_join)") else list(value = NULL, warnings = "not fitted")
  
  I0 <- loglik_info(a_none$value); IF <- loglik_info(a_fac$value)
  ID <- loglik_info(a_dist$value); IN <- loglik_info(a_nest$value)
  stat_fac  <- if (!is.na(IF["ll"]) && !is.na(I0["ll"])) 2 * (IF["ll"] - I0["ll"]) else NA_real_
  stat_nest <- if (!is.na(IN["ll"]) && !is.na(IF["ll"])) 2 * (IN["ll"] - IF["ll"]) else NA_real_
  
  v_fac  <- vc_of(a_fac$value, "us_join")
  resid  <- if (logistic) pi^2 / 3 else if (!is.null(a_fac$value)) sigma(a_fac$value)^2 else NA_real_
  aics   <- c(none = I0[["AIC"]], facility = IF[["AIC"]], district = ID[["AIC"]], nested = IN[["AIC"]])
  bics   <- c(none = I0[["BIC"]], facility = IF[["BIC"]], district = ID[["BIC"]], nested = IN[["BIC"]])
  best_of <- function(x) if (all(is.na(x))) NA_character_ else names(which.min(x))
  
  partA <- base %>% mutate(
    main_structure = main_re,
    n = nrow(df_a), n_facilities = n_distinct(df_a$us_join), n_districts = n_dist,
    AIC_none = aics[["none"]], AIC_facility = aics[["facility"]],
    AIC_district = aics[["district"]], AIC_nested = aics[["nested"]],
    BIC_none = bics[["none"]], BIC_facility = bics[["facility"]],
    BIC_district = bics[["district"]], BIC_nested = bics[["nested"]],
    dAIC_none_minus_facility   = aics[["none"]] - aics[["facility"]],
    dAIC_district_minus_facility = aics[["district"]] - aics[["facility"]],
    dAIC_nested_minus_facility = aics[["nested"]] - aics[["facility"]],
    LRT_facility_vs_none = unname(stat_fac),
    p_facility_vs_none   = boundary_lrt_p(unname(stat_fac)),
    LRT_nested_vs_facility = unname(stat_nest),
    p_nested_vs_facility   = boundary_lrt_p(unname(stat_nest)),
    facility_variance = v_fac,
    district_variance_in_nested = vc_of(a_nest$value, ".district"),
    ICC_facility = v_fac / (v_fac + resid),
    best_by_AIC = best_of(aics), best_by_BIC = best_of(bics),
    singular_facility = if (!is.null(a_fac$value)) lme4::isSingular(a_fac$value) else NA,
    singular_nested   = if (!is.null(a_nest$value)) lme4::isSingular(a_nest$value) else NA,
    warnings_facility = gg(a_fac$warnings),
    warnings_district = gg(a_dist$warnings),
    warnings_nested   = gg(a_nest$warnings)
  )
  
  # ============ B4: would the interaction decision change? ===========
  inter <- NULL
  if (sp$dataset == "ANC" && n_distinct(df_cl$pregnancy_status) >= 2) {
    rhs_add <- unique(c(pv, "pregnancy_status", covars))
    rhs_int <- unique(c(paste0(pv, " * pregnancy_status"), covars))
    f_add <- as.formula(paste(outcome, "~", paste(rhs_add, collapse = " + ")))
    f_int <- as.formula(paste(outcome, "~", paste(rhs_int, collapse = " + ")))
    p_main <- lookup_p(get(sp$int), outcome, pv)
    # robust Wald test of the interaction coefficient (non-mixed model)
    m_int <- if (logistic) tryCatch(glm(f_int, data = df_cl, family = binomial()), error = function(e) NULL)
    else tryCatch(lm(f_int, data = df_cl), error = function(e) NULL)
    p_rob <- NA_real_
    if (!is.null(m_int)) {
      bi <- coef(m_int); bi <- bi[!is.na(bi)]
      Vi <- tryCatch(sandwich::vcovCL(m_int, cluster = df_cl$us_join, type = "HC1", cadjust = TRUE),
                     error = function(e) NULL)
      it <- int_term_name(bi, pv)
      if (!is.null(Vi) && !is.na(it)) p_rob <- lincomb(bi, Vi, setNames(1, it), G - 1)$p.value
    }
    # main test = the mixed-model LRT used by the main script (label from
    # its own test_method column, so a fallback is visible); the
    # alternative = the same comparison WITHOUT random effects.
    int_row <- get(sp$int) %>% filter(outcome == !!outcome, incidence_variable == pv)
    main_label <- if ("test_method" %in% names(int_row) && nrow(int_row) > 0)
      int_row$test_method[1] else NA_character_
    if (logistic) {
      m_add <- tryCatch(glm(f_add, data = df_cl, family = binomial()), error = function(e) NULL)
      p_other <- if (!is.null(m_add) && !is.null(m_int))
        tryCatch(anova(m_add, m_int, test = "LRT")[2, "Pr(>Chi)"], error = function(e) NA_real_) else NA_real_
      other_label <- "glm LRT (no random effect)"
    } else {
      m_add <- tryCatch(lm(f_add, data = df_cl), error = function(e) NULL)
      p_other <- if (!is.null(m_add) && !is.null(m_int))
        tryCatch(anova(m_add, m_int, test = "F")[2, "Pr(>F)"], error = function(e) NA_real_) else NA_real_
      other_label <- "lm F-test (no random effect)"
    }
    inter <- base %>% mutate(
      main_test = main_label, p_main_test = p_main,
      decision_used_in_main = if (stratified) "stratified" else "pooled",
      decision_note = if (!is.na(p_main) && (p_main < 0.05) != stratified)
        "decision differs from the test p-value -- check the main script" else "",
      alternative_test = other_label, p_alternative_test = p_other,
      p_robust_wald = p_rob,
      changes_with_alternative = !is.na(p_other) & (p_other < 0.05) != stratified,
      changes_with_robust      = !is.na(p_rob)   & (p_rob   < 0.05) != stratified
    )
  }
  
  list(results = results, partA = partA, inter = inter, partE = partE)
}

# ============================================================
# STAGE 3 — RUN EVERYTHING
# ============================================================

cat("\nFitting all models (this takes a while: every metric x outcome x\n",
    "dataset x facet, four random-effects structures plus M1/M2/M3)...\n", sep = "")
all_runs <- list()
for (sp in specs) {
  pvs <- intersect(INCIDENCE_METRICS, names(get(sp$data)))
  for (pv in pvs) all_runs[[length(all_runs) + 1]] <- run_one(sp, pv)
}
all_runs <- Filter(Negate(is.null), all_runs)

METHOD_LABELS <- c(M1 = "M1: no random effect, model-based SE",
                   M2 = "M2: no random effect, cluster-robust SE",
                   M3 = "M3: main-analysis mixed model")

# Reporting scale as in the main script v10.20: per +10 cases/1,000
# (annual, trimester) or +1 case/1,000 (monthly), every outcome.
inc_for <- function(var) if (exists("effect_increment_for")) effect_increment_for(var) else or_increment_for(var)
display_scale <- function(outcome, est, var) {
  k <- inc_for(var)
  case_when(
    outcome == "log_parasitemia"     ~ (exp(est * k) - 1) * 100,
    outcome == "subpatent_infection" ~ exp(est * k),
    TRUE                             ~ est * k)
}
display_label <- function(outcome) {
  per <- "per 10 cases/1,000 (annual, trimester) or 1 case/1,000 (monthly)"
  case_when(
    outcome == "log_parasitemia"     ~ paste("% change in parasitaemia", per),
    outcome == "subpatent_infection" ~ paste("Odds ratio", per),
    TRUE                             ~ paste("Change in score (beta)", per))
}

B_long <- bind_rows(map(all_runs, "results")) %>%
  group_by(outcome, model_group, facet_group, method) %>%
  mutate(p.value.fdr = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  mutate(method_label    = unname(METHOD_LABELS[method]),
         incidence_label = unname(INCIDENCE_LABELS[incidence_variable]),
         significant     = !is.na(p.value) & p.value < 0.05,
         significant_fdr = !is.na(p.value.fdr) & p.value.fdr < 0.05,
         effect_display  = display_scale(outcome, estimate, incidence_variable),
         low_display     = display_scale(outcome, conf.low, incidence_variable),
         high_display    = display_scale(outcome, conf.high, incidence_variable),
         display_scale   = display_label(outcome)) %>%
  arrange(outcome, dataset, facet_group, factor(incidence_variable, levels = INCIDENCE_METRICS),
          model_group, method)

# Was M3 really the mixed model everywhere?
m3_check <- B_long %>% filter(method == "M3") %>% count(outcome, dataset, m3_model)
cat("\n--- Model actually fitted as M3 (main analysis) ---\n"); print(m3_check, n = Inf)
if (any(is.na(m3_check$m3_model) | grepl("fallback|failed", m3_check$m3_model)))
  warning("Some M3 models are NOT mixed models (fallback). See m3_model in B1 and ",
          "D_subpatent_glmer_diagnostics.csv.", call. = FALSE)
if (exists(".subpatent_glmer_diag") && length(.subpatent_glmer_diag$rows) > 0) {
  d_sub <- bind_rows(.subpatent_glmer_diag$rows)
  write_csv(d_sub, out_path("D_subpatent_glmer_diagnostics.csv"))
  cat("\n--- Subpatent glmer fits in this run ---\n")
  print(count(d_sub, model_type, convergence_status))
}

A_long <- bind_rows(map(all_runs, "partA")) %>%
  arrange(outcome, dataset, facet_group, factor(incidence_variable, levels = INCIDENCE_METRICS))
B4_inter <- bind_rows(map(all_runs, "inter"))

# ---------------- Part A summary ------------------------------------
A_summary <- A_long %>%
  group_by(outcome, dataset, facet_group) %>%
  summarise(
    main_structure = first(main_structure),
    n_models = n(),
    facility_beats_none_LRT_p05 = sum(p_facility_vs_none < 0.05, na.rm = TRUE),
    median_dAIC_none_minus_facility = median(dAIC_none_minus_facility, na.rm = TRUE),
    min_dAIC_none_minus_facility    = suppressWarnings(min(dAIC_none_minus_facility, na.rm = TRUE)),
    median_ICC_facility = median(ICC_facility, na.rm = TRUE),
    nested_beats_facility_LRT_p05 = sum(p_nested_vs_facility < 0.05, na.rm = TRUE),
    median_dAIC_nested_minus_facility   = median(dAIC_nested_minus_facility, na.rm = TRUE),
    median_dAIC_district_minus_facility = median(dAIC_district_minus_facility, na.rm = TRUE),
    best_AIC_facility = sum(best_by_AIC == "facility", na.rm = TRUE),
    best_AIC_nested   = sum(best_by_AIC == "nested",   na.rm = TRUE),
    best_AIC_district = sum(best_by_AIC == "district", na.rm = TRUE),
    best_AIC_none     = sum(best_by_AIC == "none",     na.rm = TRUE),
    best_BIC_facility = sum(best_by_BIC == "facility", na.rm = TRUE),
    n_facility_fits_with_warnings = sum(warnings_facility != "", na.rm = TRUE),
    n_nested_singular = sum(singular_nested %in% TRUE),
    .groups = "drop")

# ---------------- Part B wide + summary -----------------------------
B_wide <- B_long %>%
  select(outcome, dataset, facet_group, incidence_variable, incidence_label, model_group,
         model_structure, method, estimate, std.error, p.value, p.value.fdr,
         effect_display, low_display, high_display) %>%
  pivot_wider(id_cols = c(outcome, dataset, facet_group, incidence_variable, incidence_label,
                          model_group, model_structure),
              names_from = method,
              values_from = c(estimate, std.error, p.value, p.value.fdr,
                              effect_display, low_display, high_display),
              names_glue = "{method}_{.value}")
for (m in c("M1", "M2", "M3")) for (v in c("estimate", "std.error", "p.value", "p.value.fdr"))
  if (!paste0(m, "_", v) %in% names(B_wide)) B_wide[[paste0(m, "_", v)]] <- NA_real_
yn <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.05, "Y", "N"))
B_wide <- B_wide %>%
  mutate(
    SE_ratio_M2_vs_M1 = M2_std.error / M1_std.error,
    SE_ratio_M3_vs_M1 = M3_std.error / M1_std.error,
    same_direction    = sign(M1_estimate) == sign(M3_estimate),
    sig_pattern       = paste(yn(M1_p.value), yn(M2_p.value), yn(M3_p.value), sep = "/"),
    sig_pattern_fdr   = paste(yn(M1_p.value.fdr), yn(M2_p.value.fdr), yn(M3_p.value.fdr), sep = "/"),
    conclusion_changes     = !sig_pattern     %in% c("Y/Y/Y", "N/N/N"),
    conclusion_changes_fdr = !sig_pattern_fdr %in% c("Y/Y/Y", "N/N/N"),
    main_holds_under_M2    = (M2_p.value < 0.05) == (M3_p.value < 0.05)
  )

B_summary <- B_wide %>%
  group_by(outcome, model_group, facet_group) %>%
  summarise(
    n_estimates = n(),
    sig_M1 = sum(M1_p.value < 0.05, na.rm = TRUE),
    sig_M2 = sum(M2_p.value < 0.05, na.rm = TRUE),
    sig_M3_main = sum(M3_p.value < 0.05, na.rm = TRUE),
    sigFDR_M1 = sum(M1_p.value.fdr < 0.05, na.rm = TRUE),
    sigFDR_M2 = sum(M2_p.value.fdr < 0.05, na.rm = TRUE),
    sigFDR_M3_main = sum(M3_p.value.fdr < 0.05, na.rm = TRUE),
    median_SE_ratio_M2_vs_M1 = median(SE_ratio_M2_vs_M1, na.rm = TRUE),
    median_SE_ratio_M3_vs_M1 = median(SE_ratio_M3_vs_M1, na.rm = TRUE),
    n_same_direction_M1_M3 = sum(same_direction, na.rm = TRUE),
    n_main_result_agrees_with_M2 = sum(main_holds_under_M2, na.rm = TRUE),
    n_conclusion_changes = sum(conclusion_changes, na.rm = TRUE),
    .groups = "drop") %>%
  arrange(outcome, facet_group, model_group)

# ---------------- Part E: facility-only vs nested (main model) -------
E_long <- bind_rows(map(all_runs, "partE"))
if (nrow(E_long) > 0) {
  E_long <- E_long %>%
    mutate(incidence_label = unname(INCIDENCE_LABELS[incidence_variable]),
           SE_ratio_nested_vs_facility = se_nested / se_facility,
           est_change_in_SE = (est_nested - est_facility) / se_facility,
           pct_change_estimate = 100 * (est_nested - est_facility) / abs(est_facility),
           sig_facility = p_facility < 0.05, sig_nested = p_nested < 0.05,
           same_direction = sign(est_facility) == sign(est_nested),
           significance_changes = sig_facility != sig_nested) %>%
    arrange(outcome, dataset, facet_group,
            factor(incidence_variable, levels = INCIDENCE_METRICS), model_group)
  E_summary <- E_long %>%
    group_by(outcome, dataset, facet_group, model_group) %>%
    summarise(n_estimates = n(),
              median_SE_ratio_nested_vs_facility = median(SE_ratio_nested_vs_facility, na.rm = TRUE),
              max_abs_est_change_in_SE = max(abs(est_change_in_SE), na.rm = TRUE),
              n_same_direction = sum(same_direction, na.rm = TRUE),
              n_sig_facility = sum(sig_facility, na.rm = TRUE),
              n_sig_nested   = sum(sig_nested, na.rm = TRUE),
              n_significance_changes = sum(significance_changes, na.rm = TRUE),
              .groups = "drop")
  write_csv(E_long,    out_path("E1_facility_vs_nested_by_estimate.csv"))
  write_csv(E_summary, out_path("E2_facility_vs_nested_summary.csv"))
  cat("\n============================================================\n")
  cat("PART E — main model: facility-only vs facility-within-district\n")
  cat("============================================================\n")
  print(E_summary %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = Inf, width = Inf)
} else E_summary <- NULL

write_csv(A_long,    out_path("A1_random_effects_structure_by_model.csv"))
write_csv(A_summary, out_path("A2_random_effects_structure_summary.csv"))
write_csv(B_long,    out_path("B1_clustering_results_long.csv"))
write_csv(B_wide,    out_path("B2_clustering_compare_wide.csv"))
write_csv(B_summary, out_path("B3_clustering_summary.csv"))
write_csv(B4_inter,  out_path("B4_interaction_decision_by_method.csv"))

# ============================================================
# STAGE C — VALIDATION: M3 must equal the main script's results
# ============================================================

main_files <- c(
  log_parasitemia     = "results_parasitemia_fdr.csv",
  subpatent_infection = "results_subpatent_fdr.csv",
  setNames(paste0("results_", str_replace_all(ANTIBODY_OUTCOMES, "[^A-Za-z0-9]+", "_"), "_fdr.csv"),
           ANTIBODY_OUTCOMES))
validation <- imap_dfr(main_files, function(file, oc) {
  if (!file.exists(file)) { cat("Validation skipped (not found):", file, "\n"); return(NULL) }
  main <- read_csv(file, show_col_types = FALSE) %>%
    filter(outcome == oc, incidence_variable %in% all_pred_vars) %>%
    select(outcome, incidence_variable, model_group, facet_group,
           main_estimate = estimate, main_se = std.error, main_p = p.value)
  m3 <- B_long %>% filter(outcome == oc, method == "M3") %>%
    select(outcome, incidence_variable, model_group, facet_group, estimate, std.error, p.value)
  full_join(main, m3, by = c("outcome", "incidence_variable", "model_group", "facet_group")) %>%
    mutate(file = file, d_est = estimate - main_estimate, d_se = std.error - main_se,
           d_p = p.value - main_p,
           status = case_when(is.na(estimate) ~ "only in main",
                              is.na(main_estimate) ~ "only here",
                              abs(d_est) < 1e-6 & abs(d_se) < 1e-6 ~ "match",
                              TRUE ~ "MISMATCH"))
})
if (nrow(validation) > 0) {
  write_csv(validation, out_path("C_validation_vs_main.csv"))
  cat("\n--- Validation of M3 against the main script ---\n")
  print(table(validation$outcome, validation$status))
  if (any(validation$status == "MISMATCH"))
    warning("M3 does not match the main script for some rows -- rerun the main script ",
            "on the current data, then this script. See C_validation_vs_main.csv.")
}

# ============================================================
# STAGE D — CONSOLE SUMMARY
# ============================================================

cat("\n============================================================\n")
cat("PART A — random-effects structure (per outcome x dataset x facet)\n")
cat("============================================================\n")
print(A_summary %>% select(outcome, dataset, facet_group, n_models,
                           facility_beats_none_LRT_p05, median_dAIC_none_minus_facility,
                           median_ICC_facility, nested_beats_facility_LRT_p05,
                           best_AIC_facility, best_AIC_nested, best_AIC_district, best_AIC_none) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf, width = Inf)

cat("\n============================================================\n")
cat("PART B — do conclusions depend on the clustering approach?\n")
cat("============================================================\n")
print(B_summary %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = Inf, width = Inf)

cat("\nInteraction decisions that would change: with alternative test =",
    sum(B4_inter$changes_with_alternative, na.rm = TRUE),
    "| with robust Wald =", sum(B4_inter$changes_with_robust, na.rm = TRUE),
    "of", nrow(B4_inter), "\n")

# ============================================================
# STAGE E — EXCEL WORKBOOK
# ============================================================

readme <- tibble(
  sheet = c("0_covariates", "A2_structure_summary", "A1_structure_by_model", "B3_clustering_summary",
            "B2_compare_wide", "B1_results_long", "B4_interaction_decision",
            "C_validation", "E2_facility_vs_nested", "E1_facility_vs_nested_detail",
            "", "Columns: dAIC_none_minus_facility",
            "Columns: p_facility_vs_none", "Columns: p_nested_vs_facility",
            "Columns: ICC_facility", "Columns: SE_ratio_M2_vs_M1",
            "Columns: sig_pattern", "Columns: main_holds_under_M2"),
  what = c(
    "Covariates and random-effects structure of each model (structure = main script's re_term_for()).",
    "PART A overview: for each outcome x dataset x facet, how often each random-effects structure is supported.",
    "PART A detail: AIC/BIC of none / facility / district / nested for every model, and both LRTs.",
    "PART B overview: significance counts and SE ratios under M1 (no RE, model SE), M2 (no RE, cluster-robust SE), M3 (main).",
    "PART B detail: every estimate side by side across M1/M2/M3.",
    "PART B, long format, all columns.",
    "Would the pooled/stratified decision have differed under another interaction test? (ANC only)",
    "M3 vs the main script's saved results: every row should say 'match'. Also check m3_model in B1_results_long: it must name a mixed model, never a fallback.",
    "PART E overview: the main model refitted with a facility-only intercept vs the main nested (facility within district) model. SE ratio ~1 and no significance changes = adding district makes no difference for that outcome.",
    "PART E detail: every estimate under both structures. est_change_in_SE = how far the estimate moves, in facility-model SEs.",
    "",
    "AIC(no random effect) minus AIC(facility). Positive = facility intercept fits better; > 10 is strong support.",
    "Boundary-corrected LRT for a facility random intercept. p < 0.05 = facility clustering is real.",
    "Boundary-corrected LRT: does adding district on top of facility help? p >= 0.05 = no, keep facility only.",
    "Share of the variation (beyond covariates) that lies between facilities. Logistic: latent-scale ICC.",
    "How much wider the SE is once clustering is accounted for. ~1 = clustering barely matters; 2 = SE doubles.",
    "Y/N for p < 0.05 under M1/M2/M3. Y/Y/Y or N/N/N = conclusion does not depend on the method.",
    "TRUE = the main result's significance call (M3) is the same under cluster-robust SEs (M2)."
  ))

wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom", wrapText = TRUE)
flag <- createStyle(fgFill = "#FCE4D6")
add_sheet <- function(name, df, flag_col = NULL) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = hdr)
  freezePane(wb, name, firstRow = TRUE)
  setColWidths(wb, name, cols = seq_len(ncol(df)), widths = "auto")
  if (!is.null(flag_col) && flag_col %in% names(df)) {
    rows <- which(df[[flag_col]] %in% TRUE) + 1
    if (length(rows)) addStyle(wb, name, flag, rows = rows, cols = seq_len(ncol(df)),
                               gridExpand = TRUE, stack = TRUE)
  }
}
add_sheet("README", readme)
add_sheet("0_covariates", covariate_table)
add_sheet("A2_structure_summary", A_summary)
add_sheet("A1_structure_by_model", A_long %>% mutate(flag = best_by_AIC != "facility"), "flag")
add_sheet("B3_clustering_summary", B_summary)
add_sheet("B2_compare_wide", B_wide, "conclusion_changes")
add_sheet("B1_results_long", B_long)
add_sheet("B4_interaction_decision", B4_inter %>%
            mutate(any_change = changes_with_alternative | changes_with_robust), "any_change")
add_sheet("E2_facility_vs_nested", E_summary)
add_sheet("E1_facility_vs_nested_detail", if (nrow(E_long) > 0) E_long else NULL, "significance_changes")
if (nrow(validation) > 0) add_sheet("C_validation", validation %>%
                                      mutate(problem = status == "MISMATCH"), "problem")
saveWorkbook(wb, out_path("Sensitivity_clustering_all_outcomes.xlsx"), overwrite = TRUE)

# ============================================================
# STAGE F — FOREST PLOTS (one per outcome)
# ============================================================

method_colours <- c(M1 = "#4D4D4D", M2 = "#E08214", M3 = "#2166AC")
for (oc in unique(B_long$outcome)) {
  pd <- B_long %>%
    filter(outcome == oc, !is.na(effect_display), !is.na(low_display), !is.na(high_display)) %>%
    mutate(incidence_label = factor(incidence_label, levels = rev(unname(INCIDENCE_LABELS[INCIDENCE_METRICS]))),
           model_group = factor(model_group, levels = c("HFS", "ANC (pooled)",
                                                        "ANC primigravidae", "ANC multigravidae")),
           method = factor(method, levels = c("M1", "M2", "M3")),
           sig = ifelse(p.value < 0.05, "p < 0.05", "p >= 0.05"))
  if (nrow(pd) == 0) next
  null_x <- if (oc == "subpatent_infection") 1 else 0
  pos <- position_dodge(width = 0.65)
  p <- ggplot(pd, aes(x = effect_display, y = incidence_label, colour = method)) +
    geom_vline(xintercept = null_x, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = low_display, xmax = high_display), height = 0.25,
                   position = pos, linewidth = 0.55) +
    geom_point(aes(shape = sig), size = 2.2, position = pos) +
    scale_colour_manual(values = method_colours, labels = METHOD_LABELS, name = NULL) +
    scale_shape_manual(values = c("p < 0.05" = 16, "p >= 0.05" = 1), name = NULL) +
    facet_grid(model_group ~ facet_group, scales = "free_y", space = "free_y") +
    labs(title = paste0(oc, ": sensitivity to facility clustering"),
         subtitle = paste0(display_label(oc), ", 95% CI"), x = NULL, y = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", legend.box = "vertical",
          strip.text = element_text(face = "bold"), strip.text.y = element_text(angle = 0),
          axis.text.y = element_text(face = "bold"), plot.title = element_text(face = "bold"))
  if (oc == "subpatent_infection") p <- p + scale_x_log10()
  n_rows <- nrow(distinct(pd, model_group, incidence_label))
  ggsave(out_path(paste0("F_forest_", oc, ".png")), p,
         width = 14, height = max(6, 0.5 * n_rows + 3), dpi = 300, limitsize = FALSE)
}

writeLines(capture.output(sessionInfo()), out_path("sessionInfo.txt"))
# Run record read by 7d (so tables are never built from an older run)
write_csv(tibble(script = "7c standalone", model_code = "main v10.20",
                 hfs_covariates = paste(HFS_COVARS_BASE, collapse = ", "),
                 random_effects = re_term_for(),
                 finished = format(Sys.time(), "%Y-%m-%d %H:%M")),
          out_path("run_info.csv"))
