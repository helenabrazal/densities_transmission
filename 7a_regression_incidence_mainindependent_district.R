# ============================================================
# 7a. ANC + HFS regression pipeline (main analysis), v10.23
#
# CHANGED (20 Nov 2026): bed-net use (net_impreg_insec) removed from all
#   covariate sets; Figure 05 now shows parasite density before (left)
#   and after (right) antibody adjustment instead of density + subpatent.
#
# Exposures: seven district incidence metrics + RDT prevalence.
# Outcomes: log-parasitaemia, subpatent infection, four antibody scores.
# Models: mixed models with random intercepts for facility nested in
#   district, (1 | dist_join/us_join); BH FDR within each outcome.
# HIV: hiv_result (Negativo = reference); ANC models keep women without an HIV
#   result as "Desconhecido" (11 Nov 2026); community scores use all uninfected ANC women.
# Year is a covariate in every model, RDT prevalence included.
# Subpatent models use 2022-2023 only (2024 ANC samples were selected
#   on RDT positivity, so RDT-negative infections were not sampled);
#   parasitaemia and antibody models use all years.
# Inputs: *_clean_analysis_ready.csv (from scripts 2-4).
# Outputs: results_*.csv, forest/marginal plots, AIC and VIF tables.
# ADDED (26 Nov 2026): Stage 8c, 07_observed_parasite_density_by_group.png
#   (observed density, HFS vs ANC primi vs ANC multi, log10 axis, GM + median).
#
# Full change history: annotated/7a_..._annotated.R
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
  library(broom.mixed)
  library(lme4)
  library(lmerTest)
  library(purrr)
  library(forcats)
  library(RColorBrewer)
  library(viridis)
  library(stringr)
  library(emmeans)
  library(car)
  library(patchwork)
  library(grid)   # NEW: textGrob()/unit() used for in-panel plot titles
})

if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
suppressPackageStartupMessages({
  library(openxlsx)
})

if (!requireNamespace("ragg", quietly = TRUE)) install.packages("ragg")
suppressPackageStartupMessages({
  library(ragg)
})

# PvSTATEM (cargado antes en la sesión, en el pipeline de QC de Luminex)
# tiene su propia función plot_layout() que tapa a la de patchwork.
# Forzamos que plot_layout apunte siempre a la de patchwork.
plot_layout <- patchwork::plot_layout

# ============================================================
# PREDICTOR VARIABLE LISTS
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

# prevalence_tdr is included as its own exposure metric alongside
# incidence metrics. It is converted to percent in clean_common(), and
# its year covariate is removed by strip_year_if_needed() when tested.
prev_vars <- c("prevalence_tdr")
all_pred_vars <- c(inc_vars, prev_vars)

marginal_excluded_inc_vars <- c(
  "trimester_incidence_per_1000_1month",
  "monthly_incidence_per_1000_1month",
  "trimester_incidence_per_1000_2months",
  "monthly_incidence_per_1000_2months"
)

# No weighted vars in this version

inc_pretty <- c(
  annual_incidence_per_1000               = "Annual incidence",
  trimester_incidence_per_1000            = "Trimester incidence",
  monthly_incidence_per_1000              = "Monthly incidence (m)",
  trimester_incidence_per_1000_1month     = "Trimester incidence (m-1=t)",
  monthly_incidence_per_1000_1month       = "Monthly incidence (m-1)",
  trimester_incidence_per_1000_2months    = "Trimester incidence (m-2=t)",
  monthly_incidence_per_1000_2months      = "Monthly incidence (m-2)",
  prevalence_tdr                          = "RDT prevalence (%)")
# predefined_semester_incidence_per_1000 remains unused/removed (v10.2).

MIN_N_COMM <- 5   # min uninfected ANC women for community score cell

EFFECT_INCREMENT <- c(
  annual_incidence_per_1000               = 10,
  trimester_incidence_per_1000            = 10,
  monthly_incidence_per_1000              = 1,
  trimester_incidence_per_1000_1month     = 10,
  monthly_incidence_per_1000_1month       = 1,
  trimester_incidence_per_1000_2months    = 10,
  monthly_incidence_per_1000_2months      = 1,
  prevalence_tdr                          = 1    # CHANGED (20 Nov 2026): +1 percentage point (was +10)
)
effect_increment_for <- function(vars) {
  out <- unname(EFFECT_INCREMENT[as.character(vars)])
  out[is.na(out)] <- 1
  out
}
EFFECT_INCREMENT_TEXT <- "per 10 cases/1,000 (annual, trimester), per 1 case/1,000 (monthly), per 1 percentage point (RDT prevalence)"

# ---- Marginal-plot subtitles (2 Dec 2026, Helena) ----------------------
# FALSE (the default): the marginal prediction figures keep their title and
# their in-panel labels, but drop the explanatory subtitle, because that text
# belongs in the figure caption. The text is written, with that run's
# wording, to 7a_marginal_caption_text_<date>.txt so it can be pasted into
# the caption. Set it to TRUE to put the subtitles back on the figures.
MARGINAL_SUBTITLES <- FALSE
# aliases kept so older code/helper scripts keep working
OR_INCREMENT     <- EFFECT_INCREMENT
or_increment_for <- effect_increment_for

# ============================================================
# FILES
# ============================================================

anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"

# ============================================================
# HELPERS
# ============================================================

FOREST_P_TEXT_SIZE   <- 4.2   # CHANGED (12 Nov 2026, figures): smaller, unboxed P labels (was 5.0)
MARGINAL_P_TEXT_SIZE <- 6.0

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

format_p <- function(p) {
  case_when(
    is.na(p)  ~ "p=NA",
    p < 0.001 ~ "p<0.001",
    TRUE      ~ paste0("p=", sprintf("%.3f", p))
  )
}


# ----------------------------------------------------------
# apply_fdr()
# ----------------------------------------------------------
apply_fdr <- function(results) {
  results %>%
    group_by(outcome, model_group, facet_group) %>%
    mutate(
      p.value.fdr     = p.adjust(p.value, method = "BH"),
      significant_fdr = !is.na(p.value.fdr) & p.value.fdr < 0.05
    ) %>%
    ungroup()
}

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

# ------------------------------------------------------------
# recode_pregnancy_status()
# ------------------------------------------------------------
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
  # ADDED (v10.20 + prevalence_tdr): proportion (0-1, from
  # merge_luminex.R) -> percent, so effects read per percentage point.
  # Guarded so a file already in percent is not multiplied twice.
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
  # RDT prevalence is now adjusted for year like every other transmission metric:
  # annual incidence is a district x year quantity too, so the old exception for
  # prevalence_tdr was inconsistent. Only the predictor itself is dropped.
  covars
}

# ============================================================
# MIXED-MODEL HELPERS  (1|us_join random intercept)
# ============================================================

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
# grouping variables named in a random-effects term
re_group_vars <- function(re_term) all.vars(as.formula(paste("~", re_term)))
# label of the structure actually fitted (shows fallbacks)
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

## CHANGED (v10.17): re_term argument (default = facility intercept).
## Fallback order if a structure fails to fit: requested structure ->
## (1 | us_join) -> lm(). Which one was used is reported by re_label().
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

fit_mixed_glm <- function(formula_fixed, df, family=binomial()) {
  if (!use_us_re(df))
    return(tryCatch(glm(formula_fixed, data=df, family=family), error=function(e) NULL))
  rhs <- paste(paste(deparse(formula_fixed[[3]]), collapse=" "), "+ (1 | us_join)")
  f   <- as.formula(paste(paste(deparse(formula_fixed[[2]]), collapse=" "), "~", rhs))
  m <- tryCatch(
    suppressWarnings(lme4::glmer(f, data=df, family=family,
                                 control=glmerControl(optimizer="bobyqa"))),
    error=function(e) NULL)
  if (is.null(m)) tryCatch(glm(formula_fixed, data=df, family=family), error=function(e) NULL)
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

# ============================================================
# COMMUNITY IMMUNITY SCORES (ANC only)
# ============================================================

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

# ============================================================
# READ + CLEAN
# ============================================================

ANC_raw <- read_csv(anc_file, show_col_types=FALSE)
HFS_raw <- read_csv(hfs_file, show_col_types=FALSE)

# ============================================================
# FULL UPFRONT COLUMN VALIDATION
# ============================================================

required_anc_cols <- unique(c(
  "us_join", "year", "parasitemia", "pregnancy_status",
  "hiv_result", "age", "preg_week", "Season",
  "score_cumulative", "score_recent", "score_protection", "score_pregnancy",
  "subpatent_infection",
  all_pred_vars
))
# NOTE (v10.20 + prevalence_tdr): "prevalence_tdr" is now required in
# BOTH files, through all_pred_vars (it is a tested exposure again).

required_hfs_cols <- unique(c(
  "us_join", "year", "parasitemia", "age", "Season",
  # REMOVED (v10.20): "prevalence_tdr" is no longer an HFS covariate,
  # so it is no longer required here.
  "score_cumulative", "score_protection",
  all_pred_vars
))

missing_anc_cols <- setdiff(required_anc_cols, names(ANC_raw))
missing_hfs_cols <- setdiff(required_hfs_cols, names(HFS_raw))

cat("\n============================================================\n")
cat("COLUMN VALIDATION\n")
cat("============================================================\n")

if (length(missing_anc_cols) > 0) {
  cat("ANC — MISSING columns (", length(missing_anc_cols), "):\n", sep = "")
  cat(paste0("  - ", missing_anc_cols, collapse = "\n"), "\n")
} else {
  cat("ANC — all required columns present.\n")
}

if (length(missing_hfs_cols) > 0) {
  cat("HFS — MISSING columns (", length(missing_hfs_cols), "):\n", sep = "")
  cat(paste0("  - ", missing_hfs_cols, collapse = "\n"), "\n")
} else {
  cat("HFS — all required columns present.\n")
}

cat("============================================================\n\n")

if (length(missing_anc_cols) > 0 || length(missing_hfs_cols) > 0) {
  stop(
    "Missing required columns — see COLUMN VALIDATION block above.\n",
    "Common causes: build_antigen_scores.R (scores) or filter_and_derive_variables.R ",
    "(prevalence_tdr/subpatent_infection/us_join) not yet re-run on the current ",
    "raw database, or a column renamed upstream that this script doesn't ",
    "know about yet."
  )
}

cat("Required columns confirmed present.\n")

ANC_clean_all <- clean_common(ANC_raw, all_pred_vars) %>%
  filter(!is.na(parasitemia)) %>%
  filter(if_all(all_of(grep("incidence_per_1000", names(.), value=TRUE)),
                ~ is.na(.x) | .x > 0))

HFS_clean <- clean_common(HFS_raw, all_pred_vars) %>%
  filter(!is.na(parasitemia), parasitemia > 0) %>%
  filter(if_all(all_of(grep("incidence_per_1000", names(.), value=TRUE)),
                ~ is.na(.x) | .x > 0))

ANC_pos <- ANC_clean_all %>%
  filter(parasitemia > 0, !is.na(pregnancy_status)) %>%
  mutate(subpatent_infection = as.integer(subpatent_infection))

ANC_neg <- ANC_clean_all %>%
  filter(parasitemia == 0, !is.na(pregnancy_status))

cat("\n--- Analytic dataset sizes ---\n")
cat("ANC_pos:", nrow(ANC_pos), "\n")
cat("ANC_neg:", nrow(ANC_neg), "\n")
cat("HFS_clean:", nrow(HFS_clean), "\n")
cat("Subpatent (1):", sum(ANC_pos$subpatent_infection==1, na.rm=TRUE), "\n")
cat("Patent    (0):", sum(ANC_pos$subpatent_infection==0, na.rm=TRUE), "\n")
cat("ANC us_join levels:", n_distinct(ANC_clean_all$us_join, na.rm=TRUE), "\n")
cat("HFS us_join levels:", n_distinct(HFS_clean$us_join, na.rm=TRUE), "\n")


# ============================================================
# BUILD COMMUNITY SCORES (ANC only, once, from ANC_neg)
# ============================================================

ANC_neg_for_community <- ANC_clean_all %>%
  filter(parasitemia == 0, !is.na(pregnancy_status))
comm_scores <- build_community_scores(ANC_neg_for_community)
cat("\nCommunity score cells (>=", MIN_N_COMM, "uninfected women):",
    nrow(comm_scores), "\n")

ANC_pos_comm <- add_community_scores(ANC_pos, comm_scores)
ANC_neg_comm <- add_community_scores(ANC_neg, comm_scores)

cat("ANC_pos with community scores:",
    sum(!is.na(ANC_pos_comm$comm_score_protection)), "/", nrow(ANC_pos_comm), "\n")

# ============================================================
# COVARIATES
# ============================================================

anc_covars_base <- c("Season","hiv_result",
                     "age","preg_week","year")
hfs_covars_base <- c("Season","age","year")

# ============================================================
# RANDOM-EFFECTS STRUCTURE  (v10.17; CHANGED v10.18)
# ============================================================
RE_STRUCTURE <- "nested"
RE_DISTRICT_CANDIDATES <- c("dist_join", "district", "district.factor")
RE_DISTRICT_COL <- RE_DISTRICT_CANDIDATES[RE_DISTRICT_CANDIDATES %in% names(ANC_clean_all) &
                                            RE_DISTRICT_CANDIDATES %in% names(HFS_clean)][1]
if (is.na(RE_DISTRICT_COL)) {
  warning("No district column found (tried: ", paste(RE_DISTRICT_CANDIDATES, collapse = ", "),
          "). All models will use (1 | us_join) only.")
} else {
  cat("District column for nested random effects:", RE_DISTRICT_COL, "\n")
}

# Community score names (only present after add_community_scores(), ANC only)
comm_cols_anc <- c("comm_score_protection","comm_score_pregnancy","comm_score_cumulative")

anc_covars_comm <- c(anc_covars_base, comm_cols_anc)

# ------------------------------------------------------------
# CHANGED (the only change vs v10): HFS individual-immunity adjustment
# ------------------------------------------------------------
# ------------------------------------------------------------
# ------------------------------------------------------------
hfs_indiv_immunity_cols <- c("score_cumulative", "score_protection")

hfs_covars_with_immunity <- c(hfs_covars_base, hfs_indiv_immunity_cols)

# For antibody score outcomes (unchanged from v10)
anc_ab_scores_parasitemia <- c("score_protection","score_pregnancy","score_cumulative")
hfs_ab_scores_parasitemia <- c("score_cumulative","score_protection")
ab_outcomes         <- c("score_cumulative","score_recent","score_protection","score_pregnancy")

anc_covars_with_ab <- c(anc_covars_base, anc_ab_scores_parasitemia)
hfs_covars_with_ab <- c(hfs_covars_base, hfs_ab_scores_parasitemia)
all_outcomes <- c("log_parasitemia", ab_outcomes)

# ============================================================
# STAGE 1 — VIF  (uses lm — unchanged from v10)
# ============================================================

run_score_incidence_vif <- function(data, outcome_var, score_vars,
                                    pred_vars_vec, base_covars,
                                    dataset_label, output_prefix) {
  score_vars  <- intersect(score_vars,  names(data))
  base_covars <- intersect(base_covars, names(data))
  if (!outcome_var %in% names(data) || length(score_vars)==0) {
    message("Skipping VIF (missing vars): ", dataset_label); return(invisible(NULL))
  }
  pred_present <- intersect(pred_vars_vec, names(data))
  vif_all <- map_dfr(pred_present, function(iv) {
    covars_iv      <- intersect(strip_year_if_needed(base_covars, iv), names(data))
    all_predictors <- unique(c(iv, score_vars, covars_iv))
    df <- data %>% select(any_of(c(outcome_var, all_predictors))) %>% drop_na()
    if (nrow(df) < 20) return(NULL)
    f     <- as.formula(paste(outcome_var, "~", paste(all_predictors, collapse=" + ")))
    model <- tryCatch(lm(f, data=df), error=function(e) NULL)
    if (is.null(model)) return(NULL)
    vif_raw <- tryCatch(car::vif(model), error=function(e) NULL)
    if (is.null(vif_raw)) return(NULL)
    if (is.matrix(vif_raw)) {
      vif_df <- as.data.frame(vif_raw) %>% rownames_to_column("term") %>%
        mutate(VIF=GVIF^(1/(2*Df))) %>% select(term, VIF)
    } else {
      vif_df <- tibble(term=names(vif_raw), VIF=as.numeric(vif_raw))
    }
    vif_df %>% mutate(outcome=outcome_var, incidence_variable=iv,
                      incidence_label=dplyr::recode(iv,!!!inc_pretty),
                      dataset=dataset_label, n=nrow(df))
  })
  if (is.null(vif_all)||nrow(vif_all)==0) {
    message("No VIF results: ", dataset_label); return(invisible(NULL))
  }
  out <- vif_all %>% select(dataset,outcome,incidence_label,term,VIF,n) %>%
    arrange(incidence_label, term)
  write_csv(out, paste0(output_prefix,"_score_incidence_VIF.csv"))
  cat("\n--- VIF:", dataset_label, "(*** = VIF > 5) ---\n")
  out %>% filter(term %in% c(score_vars, pred_present)) %>%
    mutate(VIF=round(VIF,3), flag=ifelse(!is.na(VIF)&VIF>5,"***","")) %>%
    as.data.frame() %>% print(row.names=FALSE)
  invisible(vif_all)
}

# ============================================================
# STAGE 2 — AIC  (uses lm — unchanged from v10)
# ============================================================

build_aic_table <- function(anc_pos_data, anc_neg_data, hfs_data,
                            outcomes, inc_vars_vec,
                            anc_covars_base, anc_covars_with_ab,
                            hfs_covars_base, hfs_covars_with_ab,
                            ab_outcomes) {
  fit_aic_one <- function(data, outcome_v, iv, covars, use_ps, model_label) {
    if (!outcome_v %in% names(data) || !iv %in% names(data)) return(NULL)
    covars_present <- intersect(strip_year_if_needed(covars, iv), names(data))
    ps_present     <- use_ps && "pregnancy_status" %in% names(data)
    df <- data %>%
      select(any_of(c(outcome_v, iv, covars_present,
                      if(ps_present) "pregnancy_status"))) %>%
      filter(!is.na(.data[[outcome_v]]), is.finite(.data[[outcome_v]]),
             !is.na(.data[[iv]]),        is.finite(.data[[iv]]))
    if (ps_present) df <- df %>% filter(!is.na(pregnancy_status))
    if (length(covars_present)>0)
      df <- df %>% filter(if_all(all_of(covars_present), ~!is.na(.x)))
    if (nrow(df)<20) return(NULL)
    rhs   <- unique(c(iv, if(ps_present) "pregnancy_status", covars_present))
    f     <- as.formula(paste(outcome_v,"~",paste(rhs,collapse=" + ")))
    model <- tryCatch(lm(f,data=df), error=function(e) NULL)
    if (is.null(model)) return(NULL)
    dataset_label <- case_when(str_starts(model_label,"ANC")~"ANC",
                               str_starts(model_label,"HFS")~"HFS", TRUE~"unknown")
    tibble(dataset=dataset_label, outcome=outcome_v, incidence_variable=iv,
           incidence_label=dplyr::recode(iv,!!!inc_pretty),
           model_label=model_label, n=nrow(df), AIC=AIC(model), BIC=BIC(model),
           covariates_used=paste(covars_present,collapse=", "),
           pregnancy_status_adjusted=ps_present)
  }
  aic_rows <- map_dfr(outcomes, function(ov) {
    is_ab       <- ov %in% ab_outcomes
    anc_data_ov <- if(is_ab) anc_neg_data else anc_pos_data
    anc_f1 <- anc_covars_base
    anc_f2 <- if(is_ab) anc_covars_base else anc_covars_with_ab
    hfs_f1 <- hfs_covars_base
    hfs_f2 <- if(is_ab) hfs_covars_base else hfs_covars_with_ab
    map_dfr(inc_vars_vec, function(iv) {
      bind_rows(
        fit_aic_one(anc_data_ov, ov, iv, anc_f1, TRUE,  "ANC - without scores"),
        fit_aic_one(anc_data_ov, ov, iv, anc_f2, TRUE,  "ANC - with scores"),
        fit_aic_one(hfs_data,    ov, iv, hfs_f1, FALSE, "HFS - without scores"),
        fit_aic_one(hfs_data,    ov, iv, hfs_f2, FALSE, "HFS - with scores")
      )
    })
  })
  aic_table <- aic_rows %>%
    group_by(outcome, model_label) %>%
    mutate(delta_AIC=AIC-min(AIC,na.rm=TRUE), best=delta_AIC==0) %>%
    ungroup() %>% arrange(outcome, model_label, delta_AIC)
  write_csv(aic_table, "AIC_incidence_comparison_table.csv")
  cat("\n--- AIC: metrics within delta-AIC <= 2 ---\n")
  aic_table %>% filter(delta_AIC<=2) %>%
    select(outcome,model_label,incidence_label,n,AIC,delta_AIC) %>%
    mutate(across(where(is.numeric),~round(.x,3))) %>%
    as.data.frame() %>% print(row.names=FALSE)
  invisible(aic_table)
}

# ============================================================
# STAGE 3 — INTERACTION TESTS  (CHANGED v10.17: mixed-model LRT)
# ============================================================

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

# ============================================================
# STAGE 4 — ADAPTIVE LINEAR MODEL FITTING (lmer 1|us_join)
# ============================================================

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

run_adaptive_models_single <- function(anc_data, hfs_data, outcome_var,
                                       pred_vars_vec,
                                       anc_covars_facet1, hfs_covars_facet1,
                                       facet1_name, interaction_tests_df,
                                       force_stratify = FALSE) {
  pred_present <- intersect(pred_vars_vec, union(names(anc_data), names(hfs_data)))
  map_dfr(pred_present, function(pv) {
    lookup <- function(fn) {
      interaction_tests_df %>%
        filter(outcome==outcome_var, incidence_variable==pv, facet_group==fn) %>%
        pull(interaction_sig) %>%
        { if(length(.)==0) FALSE else isTRUE(.[1]) }
    }
    anc_res <- if (force_stratify) {
      fit_anc_interaction_model(anc_data, outcome_var, pv, anc_covars_facet1, facet1_name)
    } else {
      fit_anc_adaptive(anc_data, outcome_var, pv, anc_covars_facet1,
                       facet1_name, lookup(facet1_name))
    }
    bind_rows(
      anc_res,
      fit_hfs_model(hfs_data, outcome_var, pv, hfs_covars_facet1, facet1_name)
    )
  }) %>% ensure_result_cols()
}

# ============================================================
# STAGE 6 — LOGISTIC (subpatent_infection, ANC only)
# ============================================================

GLMER_STABILITY_CHECK    <- TRUE
SUBPATENT_GLMER_OPTIMIZERS <- c("bobyqa", "Nelder_Mead", "nloptwrap")
# A model is flagged UNSTABLE if, across optimizers that returned a
# fit, the incidence coefficient(s) differ by more than this many SEs,
# or the log-likelihood differs by more than GLMER_LL_TOL.
GLMER_COEF_TOL_SE <- 0.05
GLMER_LL_TOL      <- 0.05

# Fits are cached (the interaction test, the adaptive fit and the
# always-stratified fit often need the identical model), and one
# diagnostics row is recorded per unique fit.
.subpatent_glmer_cache <- new.env()
.subpatent_glmer_diag  <- new.env()
.subpatent_glmer_diag$rows <- list()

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

# Shared row selection for every subpatent model (identical in the
# interaction test, pooled and interaction fits, so cached fits match).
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

run_interaction_tests_logistic <- function(anc_data, outcome_var, pred_vars_vec,
                                           covars_facet1, covars_facet2,
                                           facet1_name, facet2_name) {
  pred_present <- intersect(pred_vars_vec, names(anc_data))
  map_dfr(pred_present, function(pv) {
    bind_rows(
      test_interaction_logistic(anc_data,outcome_var,pv,
                                strip_year_if_needed(covars_facet1,pv),facet1_name),
      test_interaction_logistic(anc_data,outcome_var,pv,
                                strip_year_if_needed(covars_facet2,pv),facet2_name)
    )
  })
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

run_logistic_models <- function(anc_data, outcome_var, pred_vars_vec,
                                anc_covars_facet1, anc_covars_facet2,
                                facet1_name, facet2_name, interaction_tests_df) {
  pred_present <- intersect(pred_vars_vec, names(anc_data))
  map_dfr(pred_present, function(pv) {
    lookup <- function(fn) {
      interaction_tests_df %>%
        filter(outcome==outcome_var, incidence_variable==pv, facet_group==fn) %>%
        pull(interaction_sig) %>%
        { if(length(.)==0) FALSE else isTRUE(.[1]) }
    }
    bind_rows(
      fit_logistic_adaptive(anc_data,outcome_var,pv,anc_covars_facet1,
                            facet1_name,lookup(facet1_name)),
      fit_logistic_adaptive(anc_data,outcome_var,pv,anc_covars_facet2,
                            facet2_name,lookup(facet2_name))
    )
  }) %>% ensure_result_cols()
}

# ============================================================
# FOREST PLOT HELPERS  (identical to v10)
# ============================================================

all_model_levels <- c("ANC primigravidae","ANC multigravidae","ANC (pooled)","HFS")

.viridis_4 <- viridis::viridis(4, option = "A", begin = 0.15, end = 0.85)
model_colours <- c(
  "HFS"               = .viridis_4[1],
  "ANC primigravidae" = .viridis_4[2],
  "ANC (pooled)"      = .viridis_4[3],
  "ANC multigravidae" = .viridis_4[4]
)

# CHANGED (12 Nov 2026, figures): wider vertical spacing between groups
# within a metric, so P labels no longer overlap.
offset_map <- c("ANC primigravidae"=0.34,"ANC multigravidae"=0.00,
                "ANC (pooled)"=0.17,"HFS"=-0.34)

draw_forest_panel <- function(plot_data, outcome_var, x_mode, null_line,
                              interaction_tests_df,
                              weighted_labels_set,
                              all_pretty_ordered, x_axis_labels,
                              section_type, show_legend=TRUE,
                              axis_text_size=12, strip_text_size=12,
                              legend_text_size=11, x_range=NULL) {
  if (is.null(plot_data)||nrow(plot_data)==0) return(invisible(NULL))
  ROW_SPACING <- 1.6; GAP_SIZE <- 2.0  # CHANGED (12 Nov 2026, figures): was 1.4
  classify_section <- function(lbl) case_when(
    lbl %in% weighted_labels_set~"weighted", TRUE~"standard")
  inc_levels <- levels(plot_data$incidence_label)
  label_df   <- tibble(label=inc_levels, section=classify_section(inc_levels))
  y_pos_list <- numeric(nrow(label_df)); y_pos_list[1] <- 1
  if (nrow(label_df)>1) for (i in seq(2,nrow(label_df))) {
    step <- if(label_df$section[i]!=label_df$section[i-1]) ROW_SPACING+GAP_SIZE else ROW_SPACING
    y_pos_list[i] <- y_pos_list[i-1]+step
  }
  y_base_map <- setNames(y_pos_list, label_df$label)
  all_y_breaks <- y_pos_list; all_y_labels <- label_df$label
  plot_data <- plot_data %>%
    mutate(y_base=y_base_map[as.character(incidence_label)],
           y_offset=offset_map[as.character(model_group)],
           y_pos=y_base+y_offset)
  x_min <- min(plot_data$x_low,na.rm=TRUE); x_max <- max(plot_data$x_high,na.rm=TRUE)
  # ADDED (20 Nov 2026): optional shared x range, so side-by-side panels
  # (before vs after antibody adjustment) use the same axis.
  if (!is.null(x_range)) { x_min <- min(x_min, x_range[1]); x_max <- max(x_max, x_range[2]) }
  pad <- 0.10*(x_max-x_min)
  if(!is.finite(pad)||pad==0) pad <- if(x_mode=="OR") 0.1 else 5
  label_offset <- 0.04*(x_max-x_min)
  if(!is.finite(label_offset)||label_offset==0) label_offset <- if(x_mode=="OR") 0.05 else 2
  # CHANGED (12 Nov 2026, figures): all P labels sit in one aligned column
  # to the right of the widest CI, instead of next to each CI, so they
  # never cross a CI line and are easy to scan.
  plot_data <- plot_data %>% mutate(label_x = x_max + label_offset)
  # CHANGED (20 Nov 2026): wider label column, it now also holds the estimate.
  x_limits <- c(x_min-pad, x_max + 15*label_offset)
  weighted_y   <- y_base_map[intersect(weighted_labels_set,names(y_base_map))]
  shade_w_ymin <- if(length(weighted_y)>0) min(weighted_y)-0.5 else NULL
  shade_w_ymax <- if(length(weighted_y)>0) max(weighted_y)+0.5 else NULL
  x_lab <- unique(plot_data$x_lab)
  p <- ggplot(plot_data, aes(x=x_est, y=y_pos, color=model_group))
  if (section_type=="incidence"&&!is.null(shade_w_ymin)) {
    # weighted shading removed (no weighted vars in this version)
  }
  # FDR annotation: append † to label if survives FDR correction
  has_fdr <- "significant_fdr" %in% names(plot_data)
  plot_data <- plot_data %>%
    mutate(
      sig_fdr     = if (has_fdr) significant_fdr else FALSE,
      p_label_fdr = if_else(sig_fdr, paste0(p_label, " \u2020"), p_label),
      # ADDED (20 Nov 2026): beta (no CI) printed before the P, per
      # reporting increment. Density and antibody plots: model beta;
      # subpatent plot: odds ratio.
      .beta_inc   = if ("estimate" %in% names(plot_data) && ".inc" %in% names(plot_data))
        estimate * .inc else x_est,
      est_label   = if (x_mode == "OR")
        paste0("OR=", formatC(x_est, format = "f", digits = 2)) else
          paste0("\u03B2=", ifelse(.beta_inc < 0, "\u2212", ""),
                 formatC(abs(.beta_inc), format = "f", digits = 3)),
      p_label_fdr = paste0(est_label, "; ", p_label_fdr),
      plot_cat    = case_when(
        !significant          ~ "non_sig",
        significant & sig_fdr ~ "fdr_sig",
        TRUE                  ~ "nom_sig"
      )
    )
  
  # CHANGED (12 Nov 2026, figures): P labels unboxed and coloured like
  # their group; bold when p < 0.05, grey when not; dagger = FDR < 0.05.
  # Faint horizontal bands separate the metrics.
  band_df <- tibble(y = all_y_breaks[seq(1, length(all_y_breaks), by = 2)])
  p <- p +
    geom_rect(data = band_df, inherit.aes = FALSE,
              aes(ymin = y - ROW_SPACING/2, ymax = y + ROW_SPACING/2),
              xmin = -Inf, xmax = Inf, fill = "grey50", alpha = 0.07, colour = NA) +
    geom_vline(xintercept=null_line,linetype="dashed",color="gray40")+
    # CHANGED (12 Nov 2026): show.legend=TRUE so every panel draws the same
    # legend keys; otherwise patchwork cannot merge them and the combined
    # legend appears twice.
    geom_errorbar(aes(xmin=x_low,xmax=x_high),width=0,linewidth=0.9,orientation="y",
                  show.legend=TRUE)+
    geom_point(aes(shape=I(pt_shape)),size=3,show.legend=TRUE)+
    geom_text(data=plot_data%>%filter(plot_cat=="non_sig"),
              aes(x=label_x,label=p_label_fdr),
              hjust=0,size=FOREST_P_TEXT_SIZE,color="grey55",show.legend=FALSE)+
    geom_text(data=plot_data%>%filter(plot_cat%in%c("nom_sig","fdr_sig")),
              aes(x=label_x,label=p_label_fdr),
              hjust=0,size=FOREST_P_TEXT_SIZE,fontface="bold",show.legend=FALSE)+
    facet_wrap(~facet_group,nrow=1,scales="fixed")+
    scale_color_manual(values=model_colours,breaks=all_model_levels,drop=TRUE)+
    scale_y_continuous(breaks=all_y_breaks,labels=all_y_labels,
                       expand=expansion(mult=c(0.06,0.10)))+
    # CHANGED (12 Nov 2026): no axis ticks under the P-label column
    scale_x_continuous(limits=x_limits,labels=x_axis_labels,
                       breaks=function(l) { b <- pretty(c(x_min, x_max), n = 4)
                       b[b >= x_min - pad & b <= x_max] })+
    labs(x=x_lab,y=NULL,color=NULL)+   # CHANGED (12 Nov 2026): no "Predictor" title
    theme_minimal(base_size=13)+
    theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
          axis.text.y=element_text(size=axis_text_size,face="bold"),
          axis.text.x=element_text(size=axis_text_size*0.83),
          axis.title=element_text(size=axis_text_size),
          legend.position=if(show_legend)"top" else "none",
          legend.text=element_text(size=legend_text_size),
          legend.title=element_text(size=legend_text_size),
          # CHANGED (12 Nov 2026): strip hidden when the panel has one facet
          strip.text=if (n_distinct(plot_data$facet_group) > 1)
            element_text(face="bold",size=strip_text_size) else element_blank(),
          # NEW: visible box around each panel, so panels stay clearly
          # separated when several are combined into one multi-panel
          # (A/B/C/D) figure.
          panel.border=element_rect(colour="grey35",fill=NA,linewidth=0.7),
          plot.margin=margin(6,10,6,6))
  invisible(p)
}

make_forest_plot <- function(results, outcome_var, plot_title, plot_subtitle,
                             x_mode, output_prefix, interaction_tests_df=NULL,
                             title_size=13, subtitle_size=10,
                             axis_text_size=12, strip_text_size=12,
                             legend_text_size=11, save_files=TRUE,
                             panel_box=FALSE, show_caption=TRUE,
                             x_range=NULL) {   # ADDED (20 Nov 2026)
  results <- ensure_result_cols(results)
  if (nrow(results)==0) { message("No results for: ",outcome_var); return(invisible(NULL)) }
  weighted_vars_plot  <- character(0)
  all_pretty_ordered  <- unname(inc_pretty)
  weighted_labels_set <- character(0)
  # CHANGED (v10.20): every scale uses the reporting increment
  # (EFFECT_INCREMENT): per 10 cases/1,000 (annual, trimester), per 1
  # (monthly).
  if (x_mode=="percent") {
    forest_data <- results %>% mutate(
      .inc=effect_increment_for(incidence_variable),
      x_est=(exp(estimate*.inc)-1)*100, x_low=(exp(conf.low*.inc)-1)*100,
      x_high=(exp(conf.high*.inc)-1)*100,
      x_lab="% change in parasite density (95% CI)")   # CHANGED (12 Nov 2026): increment moved to caption
    null_line <- 0
  } else if (x_mode=="OR") {
    forest_data <- results %>% mutate(
      .inc=effect_increment_for(incidence_variable),
      x_est=exp(estimate*.inc), x_low=exp(conf.low*.inc), x_high=exp(conf.high*.inc),
      x_lab="Odds ratio of subpatent infection (95% CI)")
    null_line <- 1
  } else {
    forest_data <- results %>% mutate(
      .inc=effect_increment_for(incidence_variable),
      x_est=estimate*.inc, x_low=conf.low*.inc, x_high=conf.high*.inc,
      x_lab="Change in antibody score (95% CI)")
    null_line <- 0
  }
  forest_data <- forest_data %>%
    mutate(incidence_label=factor(dplyr::recode(incidence_variable,!!!inc_pretty),
                                  levels=all_pretty_ordered),
           model_group=factor(model_group,levels=all_model_levels),
           p_label=format_p(p.value),
           significant=!is.na(p.value)&p.value<0.05,
           var_type=case_when(incidence_variable%in%weighted_vars_plot~"weighted",TRUE~"standard"),
           pt_shape=16L)
  x_axis_labels <- switch(x_mode,
                          "percent"=function(x) paste0(round(x,1),"%"),
                          "OR"=function(x) round(x,2), function(x) round(x,3))
  inc_data <- forest_data %>%
    filter(var_type%in%c("standard","weighted"),!is.na(x_est),!is.na(x_low),!is.na(x_high)) %>%
    mutate(incidence_label=factor(as.character(incidence_label),
                                  levels=rev(all_pretty_ordered[all_pretty_ordered%in%unname(inc_pretty[all_pred_vars])])))
  # Save the numbers behind each forest plot, so they can be checked
  # against results_*_fdr.csv / Supplementary Tables 1-2.
  if (save_files)
    write_csv(inc_data %>%
                mutate(across(c(model_group, incidence_label), as.character)) %>%
                select(any_of(c("facet_group", "model_group", "incidence_variable", "incidence_label", "n")),
                       effect = x_est, effect_low = x_low, effect_high = x_high,
                       any_of(c("p.value", "p.value.fdr"))),
              paste0(output_prefix, "_data.csv"))
  p_inc <- draw_forest_panel(inc_data,outcome_var,x_mode,null_line,interaction_tests_df,
                             weighted_labels_set,all_pretty_ordered,x_axis_labels,"incidence",TRUE,
                             axis_text_size=axis_text_size,strip_text_size=strip_text_size,
                             legend_text_size=legend_text_size, x_range=x_range)
  if (is.null(p_inc)) { message("No incidence data to plot for: ",outcome_var); return(invisible(NULL)) }
  n_inc_rows  <- nrow(inc_data%>%distinct(incidence_label))
  # CHANGED (12 Nov 2026, figures): the effect increment is a wrapped
  # caption under the plot (combined figures use one shared caption).
  p_inc <- p_inc +
    labs(title = plot_title, subtitle = plot_subtitle,
         caption = if (show_caption) stringr::str_wrap(
           paste0("Effects ", EFFECT_INCREMENT_TEXT, ". Bold P: p < 0.05; ",
                  "\u2020: significant after Benjamini-Hochberg correction."), 110) else NULL) +
    theme(plot.title    = element_text(face="bold", size=title_size, hjust=0,
                                       margin=margin(b=4)),
          plot.subtitle = element_text(size=subtitle_size, colour="grey30", hjust=0,
                                       margin=margin(b=8)),
          plot.caption  = element_text(size=subtitle_size*0.9, colour="grey30", hjust=0),
          plot.caption.position = "plot")
  
  if (panel_box) {
    p_inc <- p_inc + theme(
      plot.background = element_rect(colour = "grey20", fill = NA, linewidth = 1.3),
      plot.margin = margin(14, 16, 12, 12)
    )
  }
  
  final_plot <- p_inc
  n_facets_present <- n_distinct(inc_data$facet_group)
  plot_width <- if (n_facets_present <= 1) 12 else 20
  # ADDED: save_files=FALSE skips writing PNGs (used by Stage 5b to
  # build a bigger-text version of each plot purely for the combined
  # figures, without overwriting the individually-saved files below).
  if (save_files) {
    ggsave(paste0(output_prefix,".png"),final_plot,width=plot_width,
           height=max(6,n_inc_rows*0.85+3),dpi=300,limitsize=FALSE)
    cat("Forest plot saved:",paste0(output_prefix,".png"),"\n")
  }
  invisible(final_plot)
}

# ============================================================
# RUN PIPELINE
# ============================================================

cat("\n============================================================\n")
cat("STAGE 1: VIF\n")
cat("============================================================\n")

vif_anc_pos <- run_score_incidence_vif(ANC_pos,"log_parasitemia",
                                       anc_ab_scores_parasitemia,all_pred_vars,anc_covars_base,"ANC (parasitemia>0)","ANC")
vif_hfs <- run_score_incidence_vif(HFS_clean,"log_parasitemia",
                                   hfs_ab_scores_parasitemia,all_pred_vars,hfs_covars_base,"HFS","HFS")
vif_anc_neg <- run_score_incidence_vif(ANC_neg,"score_cumulative",
                                       c("score_protection","score_pregnancy"),all_pred_vars,anc_covars_base,"ANC (parasitemia=0)","ANC_neg")

# --- Diagnostic: confirm required columns are actually present ---
cat("\n--- VIF input diagnostic ---\n")
cat("log_parasitemia in ANC_pos:", "log_parasitemia" %in% names(ANC_pos), "\n")
cat("log_parasitemia in HFS_clean:", "log_parasitemia" %in% names(HFS_clean), "\n")
cat("score_cumulative in ANC_neg:", "score_cumulative" %in% names(ANC_neg), "\n")
cat("Antibody scores present in ANC_pos:",
    paste(intersect(anc_ab_scores_parasitemia, names(ANC_pos)), collapse=", "),
    "(expected:", paste(anc_ab_scores_parasitemia, collapse=", "), ")\n")
cat("Antibody scores present in HFS_clean:",
    paste(intersect(hfs_ab_scores_parasitemia, names(HFS_clean)), collapse=", "),
    "(expected:", paste(hfs_ab_scores_parasitemia, collapse=", "), ")\n")
cat("Antibody scores present in ANC_neg:",
    paste(intersect(c("score_protection","score_pregnancy"), names(ANC_neg)), collapse=", "),
    "(expected: score_protection, score_pregnancy)\n")
cat("vif_anc_pos NULL?", is.null(vif_anc_pos), "| vif_hfs NULL?", is.null(vif_hfs),
    "| vif_anc_neg NULL?", is.null(vif_anc_neg), "\n")

vif_all <- bind_rows(vif_anc_pos,vif_hfs,vif_anc_neg)

if (nrow(vif_all) == 0) {
  stop(
    "VIF step produced no results — score_protection/score_pregnancy/score_cumulative ",
    "(or log_parasitemia) are missing from ANC_pos/HFS_clean/ANC_neg. ",
    "Check the diagnostic printout above, then confirm build_antigen_scores.R actually ran ",
    "on the current ANC_Luminex_district_incidence_clean_analysis_ready.csv / ",
    "HFS_Lumi_district_incidence_clean_analysis_ready.csv before this script was run."
  )
}

vif_all <- vif_all %>%
  mutate(VIF=round(VIF,3)) %>%
  select(dataset,outcome,incidence_label,term,VIF,n) %>%
  arrange(dataset,outcome,incidence_label,term)
write_csv(vif_all,"VIF_all_flagged.csv")
cat("\nConsolidated VIF saved: VIF_all_flagged.csv\n")

cat("\n============================================================\n")
cat("STAGE 2: AIC comparison\n")
cat("============================================================\n")

aic_table <- build_aic_table(
  anc_pos_data=ANC_pos, anc_neg_data=ANC_neg, hfs_data=HFS_clean,
  outcomes=all_outcomes, inc_vars_vec=all_pred_vars,
  anc_covars_base=anc_covars_base, anc_covars_with_ab=anc_covars_with_ab,
  hfs_covars_base=hfs_covars_base, hfs_covars_with_ab=hfs_covars_with_ab,
  ab_outcomes=ab_outcomes)

inc_in_hfs <- intersect(all_pred_vars,names(HFS_clean))
hfs_aic <- map_dfr(inc_in_hfs,function(iv) {
  covars_iv <- intersect(strip_year_if_needed(hfs_covars_base,iv),names(HFS_clean))
  df <- HFS_clean %>%
    select(any_of(c("log_parasitemia",iv,covars_iv))) %>%
    filter(!is.na(log_parasitemia),is.finite(log_parasitemia),
           !is.na(.data[[iv]]),is.finite(.data[[iv]]),
           if_all(all_of(intersect(covars_iv,names(.))),~!is.na(.x)))
  if (nrow(df)<20) return(NULL)
  f <- as.formula(paste("log_parasitemia ~",paste(unique(c(iv,covars_iv)),collapse=" + ")))
  model <- tryCatch(lm(f,data=df),error=function(e) NULL)
  if (is.null(model)) return(NULL)
  tibble(dataset="HFS",outcome="log_parasitemia",incidence_variable=iv,
         incidence_label=dplyr::recode(iv,!!!inc_pretty),model_label="HFS standalone",
         n=nrow(df),AIC=AIC(model),BIC=BIC(model),
         covariates_used=paste(covars_iv,collapse=", "),pregnancy_status_adjusted=FALSE)
}) %>% mutate(delta_AIC=AIC-min(AIC,na.rm=TRUE),best=delta_AIC==0) %>% arrange(delta_AIC)
write_csv(hfs_aic,"HFS_AIC_incidence_comparison.csv")

aic_all <- bind_rows(aic_table,hfs_aic) %>% arrange(outcome,dataset,model_label,delta_AIC)
write_csv(aic_all,"AIC_all_consolidated.csv")

# ---- Mean AIC by incidence type (across all outcomes/datasets/model versions) ----
summary_deltas_by_incidence <- aic_all %>%
  filter(!is.na(AIC)) %>%
  group_by(incidence_label) %>%
  summarise(
    n_models   = n(),
    mean_AIC   = mean(AIC, na.rm = TRUE),
    sd_AIC     = sd(AIC, na.rm = TRUE),
    mean_delta = mean(delta_AIC, na.rm = TRUE),
    sd_delta   = sd(delta_AIC, na.rm = TRUE),
    n_best     = sum(best, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_delta) %>%
  mutate(across(c(mean_AIC, sd_AIC, mean_delta, sd_delta), ~ round(.x, 2)))

cat("\n--- Mean AIC by incidence type (across all outcomes/datasets/model versions) ---\n")
cat("n_best = number of outcome x model_label combinations where this metric had the lowest AIC\n\n")
print(as.data.frame(summary_deltas_by_incidence))
write_csv(summary_deltas_by_incidence, "AIC_mean_by_incidence_type.csv")
cat("\nSaved: AIC_mean_by_incidence_type.csv\n")

cat("\n============================================================\n")
cat("STAGE 3: Interaction tests\n")
cat("============================================================\n")

int_tests_parasitemia <- run_interaction_tests_single(
  ANC_pos,"log_parasitemia",all_pred_vars,anc_covars_base,"With immunity adjustment")

# Interaction test for ALL antibody score outcomes — stratify by gravidity
# when incidence x pregnancy_status is significant for any outcome
int_tests_antibodies <- run_interaction_tests_single(
  ANC_neg, ab_outcomes, all_pred_vars,
  anc_covars_base, "ANC uninfected | HFS all")

interaction_tests_all <- bind_rows(int_tests_parasitemia,
                                   int_tests_antibodies)
write_csv(interaction_tests_all,"ANC_interaction_significance_tests.csv")

cat("\n--- Interaction summary ---\n")
interaction_tests_all %>%
  mutate(predictor_label=dplyr::recode(incidence_variable,!!!inc_pretty),
         p_fmt=format_p(interaction_p),interaction_LRT=round(interaction_LRT,3)) %>%
  select(outcome,facet_group,predictor_label,n,interaction_LRT,p_fmt,interaction_sig,test_method) %>%
  as.data.frame() %>% print(row.names=FALSE)

cat("\n============================================================\n")
cat("STAGE 4: Adaptive linear model fitting\n")
cat("============================================================\n")

res_parasitemia <- run_adaptive_models_single(
  ANC_pos_comm, HFS_clean, "log_parasitemia", all_pred_vars,
  anc_covars_comm, hfs_covars_with_immunity,
  "With immunity adjustment", int_tests_parasitemia)

# Antibody outcomes: single facet, unchanged from v10
ab_results <- map(ab_outcomes, function(ab) {
  run_adaptive_models_single(
    ANC_neg, HFS_clean, ab, all_pred_vars,
    anc_covars_base, hfs_covars_base,
    "ANC uninfected | HFS all", int_tests_antibodies)
})
names(ab_results) <- ab_outcomes

# ============================================================
# STAGE 4b (NEW, v10.15) — "WITHOUT IMMUNITY ADJUSTMENT" COMPARISON
# ============================================================

# FIXED (v10.17): relabelled copy so the lookup (which matches on
# facet_group) finds the test; before, this facet was always pooled.
int_tests_parasitemia_no <- int_tests_parasitemia %>%
  mutate(facet_group = "Without immunity adjustment")

res_parasitemia_no <- run_adaptive_models_single(
  ANC_pos, HFS_clean, "log_parasitemia", all_pred_vars,
  anc_covars_base, hfs_covars_base,
  "Without immunity adjustment", int_tests_parasitemia_no)


cat("\n============================================================\n")
cat("STAGE 4c: ALWAYS-STRATIFIED primi/multi comparison (exploratory)\n")
cat("============================================================\n")


res_parasitemia_always_stratified <- run_adaptive_models_single(
  ANC_pos_comm, HFS_clean, "log_parasitemia", all_pred_vars,
  anc_covars_comm, hfs_covars_with_immunity,
  "With immunity adjustment", int_tests_parasitemia, force_stratify = TRUE)

ab_results_always_stratified <- map(ab_outcomes, function(ab) {
  run_adaptive_models_single(
    ANC_neg, HFS_clean, ab, all_pred_vars,
    anc_covars_base, hfs_covars_base,
    "ANC uninfected | HFS all", int_tests_antibodies, force_stratify = TRUE)
})
names(ab_results_always_stratified) <- ab_outcomes

cat("\n============================================================\n")
cat("STAGE 6: Subpatent infection — logistic (ANC only)\n")
cat("============================================================\n")

# Subpatent models exclude the years in SUBPATENT_EXCLUDE_YEARS: 2024
# ANC samples were selected on RDT positivity (for NGS), so RDT-negative
# (potentially subpatent) infections were not sampled that year.
# Parasitaemia and antibody models keep all years.
SUBPATENT_EXCLUDE_YEARS <- c("2024")
ANC_sub      <- ANC_pos      %>% filter(!as.character(year) %in% SUBPATENT_EXCLUDE_YEARS) %>%
  mutate(year = droplevels(factor(year)))
ANC_sub_comm <- ANC_pos_comm %>% filter(!as.character(year) %in% SUBPATENT_EXCLUDE_YEARS) %>%
  mutate(year = droplevels(factor(year)))
cat("Subpatent models: excluding year(s)", paste(SUBPATENT_EXCLUDE_YEARS, collapse = ", "),
    "->", nrow(ANC_sub), "of", nrow(ANC_pos), "infected ANC women kept\n")
print(table(year = ANC_sub$year, subpatent = ANC_sub$subpatent_infection, useNA = "ifany"))

n_sub <- sum(ANC_sub$subpatent_infection==1,na.rm=TRUE)
n_pat <- sum(ANC_sub$subpatent_infection==0,na.rm=TRUE)
cat("Subpatent (1):",n_sub," | Patent (0):",n_pat,"\n")
if (n_sub<10||n_pat<10) warning("Very few cases — logistic models may be unreliable.")

cat("\nCorrelation of community scores (ANC_sub_comm):\n")
print(round(cor(ANC_sub_comm[, intersect(comm_cols_anc, names(ANC_sub_comm))],
                use = "pairwise.complete.obs"), 2))
cat("\nFitting glmer (1 | us_join) models",
    if (GLMER_STABILITY_CHECK) paste0("with ", length(SUBPATENT_GLMER_OPTIMIZERS),
                                      " optimizers each (stability check) -- this takes a few minutes.\n")
    else "(bobyqa only; stability check OFF).\n")

run_interaction_tests_logistic_single <- function(anc_data, outcome_var, pred_vars_vec,
                                                  covars_facet, facet_name) {
  pred_present <- intersect(pred_vars_vec, names(anc_data))
  map_dfr(pred_present, function(pv) {
    test_interaction_logistic(anc_data, outcome_var, pv,
                              strip_year_if_needed(covars_facet, pv), facet_name)
  })
}

run_logistic_models_single <- function(anc_data, outcome_var, pred_vars_vec,
                                       covars_facet, facet_name, interaction_tests_df,
                                       force_stratify = FALSE) {
  pred_present <- intersect(pred_vars_vec, names(anc_data))
  map_dfr(pred_present, function(pv) {
    if (force_stratify) {
      fit_logistic_interaction_model(anc_data, outcome_var, pv, covars_facet, facet_name)
    } else {
      lookup <- interaction_tests_df %>%
        filter(outcome==outcome_var, incidence_variable==pv, facet_group==facet_name) %>%
        pull(interaction_sig) %>%
        { if (length(.)==0) FALSE else isTRUE(.[1]) }
      fit_logistic_adaptive(anc_data, outcome_var, pv, covars_facet, facet_name, lookup)
    }
  }) %>% ensure_result_cols()
}

# UPDATED (v10.13): "inc_vars" -> "all_pred_vars" so prevalence_tdr is
# tested for subpatent_infection too, consistent with parasitemia and
# the antibody scores.
int_tests_subpatent <- run_interaction_tests_logistic_single(
  ANC_sub_comm,"subpatent_infection",all_pred_vars,
  anc_covars_comm,"With immunity adjustment")
write_csv(int_tests_subpatent,"ANC_subpatent_interaction_tests.csv")

res_subpatent <- run_logistic_models_single(
  ANC_sub_comm,"subpatent_infection",all_pred_vars,
  anc_covars_comm,"With immunity adjustment",
  int_tests_subpatent)
write_csv(res_subpatent,"ANC_subpatent_logistic_results.csv")

# ADDED (v10.13): always-stratified subpatent equivalent -- same
# rationale/caveats as res_parasitemia_always_stratified above.
res_subpatent_always_stratified <- run_logistic_models_single(
  ANC_sub_comm,"subpatent_infection",all_pred_vars,
  anc_covars_comm,"With immunity adjustment",
  int_tests_subpatent, force_stratify = TRUE)

# ============================================================
# STAGE 6c (NEW, v10.15) — "WITHOUT IMMUNITY ADJUSTMENT" COMPARISON
# ============================================================

int_tests_subpatent_no <- run_interaction_tests_logistic_single(
  ANC_sub, "subpatent_infection", all_pred_vars,
  anc_covars_base, "Without immunity adjustment")
write_csv(int_tests_subpatent_no, "ANC_subpatent_interaction_tests_unadjusted.csv")

res_subpatent_no <- run_logistic_models_single(
  ANC_sub, "subpatent_infection", all_pred_vars,
  anc_covars_base, "Without immunity adjustment",
  int_tests_subpatent_no)

# ADDED (v10.16): one row per unique glmer fit -- optimizer kept,
# stability verdict, warnings, facility variance / ICC / median OR.
subpatent_glmer_diagnostics <- bind_rows(.subpatent_glmer_diag$rows) %>%
  arrange(facet_group, factor(incidence_variable, levels = all_pred_vars), model_kind)
write_csv(subpatent_glmer_diagnostics, "ANC_subpatent_glmer_diagnostics.csv")
cat("\n--- Subpatent glmer convergence summary ---\n")
print(table(subpatent_glmer_diagnostics$convergence_status, useNA = "ifany"))
if (any(subpatent_glmer_diagnostics$convergence_status == "UNSTABLE across optimizers", na.rm = TRUE))
  warning("Some subpatent glmer models are UNSTABLE across optimizers -- see ",
          "ANC_subpatent_glmer_diagnostics.csv before reporting those rows.")
if (any(subpatent_glmer_diagnostics$model_type != "glmer", na.rm = TRUE))
  warning("Some subpatent models fell back to glm() -- see model_type column.")

cat("\n============================================================\n")
cat("STAGE 6b: FDR correction (Benjamini-Hochberg)\n")
cat("All models complete — applying correction across full result sets\n")
cat("============================================================\n")

res_parasitemia <- apply_fdr(bind_rows(res_parasitemia, res_parasitemia_no))
res_subpatent   <- apply_fdr(bind_rows(res_subpatent, res_subpatent_no))
ab_results      <- map(ab_results, apply_fdr)

# ADDED (v10.13): FDR-correct the always-stratified sets too, same
# convention (BH within outcome x model_group x facet_group).
res_parasitemia_always_stratified <- apply_fdr(res_parasitemia_always_stratified)
res_subpatent_always_stratified   <- apply_fdr(res_subpatent_always_stratified)

# ADDED (v10.16): reporting ORs per increment (see OR_INCREMENT).
add_or_columns <- function(results) {
  results %>% mutate(
    or_increment = or_increment_for(incidence_variable),
    OR      = exp(estimate  * or_increment),
    OR_low  = exp(conf.low  * or_increment),
    OR_high = exp(conf.high * or_increment))
}
res_subpatent                   <- add_or_columns(res_subpatent)
res_subpatent_always_stratified <- add_or_columns(res_subpatent_always_stratified)
ab_results_always_stratified      <- map(ab_results_always_stratified, apply_fdr)

# ADDED (v10.20): effect on the reporting scale, every outcome:
# % change (parasitemia), beta (antibody scores) or OR (subpatent),
# per EFFECT_INCREMENT (10 cases/1,000 annual/trimester, 1 monthly).
add_effect_columns <- function(results) {
  results %>% mutate(
    effect_increment = effect_increment_for(incidence_variable),
    effect_scale = case_when(
      outcome == "log_parasitemia"     ~ "% change in parasitemia",
      outcome == "subpatent_infection" ~ "odds ratio",
      TRUE                             ~ "change in score (beta)"),
    effect      = case_when(outcome == "log_parasitemia" ~ (exp(estimate  * effect_increment) - 1) * 100,
                            outcome == "subpatent_infection" ~ exp(estimate * effect_increment),
                            TRUE ~ estimate * effect_increment),
    effect_low  = case_when(outcome == "log_parasitemia" ~ (exp(conf.low  * effect_increment) - 1) * 100,
                            outcome == "subpatent_infection" ~ exp(conf.low * effect_increment),
                            TRUE ~ conf.low * effect_increment),
    effect_high = case_when(outcome == "log_parasitemia" ~ (exp(conf.high * effect_increment) - 1) * 100,
                            outcome == "subpatent_infection" ~ exp(conf.high * effect_increment),
                            TRUE ~ conf.high * effect_increment))
}
res_parasitemia                   <- add_effect_columns(res_parasitemia)
res_subpatent                     <- add_effect_columns(res_subpatent)
ab_results                        <- map(ab_results, add_effect_columns)
res_parasitemia_always_stratified <- add_effect_columns(res_parasitemia_always_stratified)
res_subpatent_always_stratified   <- add_effect_columns(res_subpatent_always_stratified)
ab_results_always_stratified      <- map(ab_results_always_stratified, add_effect_columns)

# Save FDR-corrected results
write_csv(res_parasitemia, "results_parasitemia_fdr.csv")
write_csv(res_subpatent,   "results_subpatent_fdr.csv")
walk(names(ab_results), function(ab) {
  write_csv(ab_results[[ab]],
            paste0("results_", str_replace_all(ab,"[^A-Za-z0-9]+","_"), "_fdr.csv"))
})

# ADDED (v10.13): save the always-stratified sets to CLEARLY separate,
# distinctly-named files -- never overlapping the main results' names,
# so there's no risk of confusing the two.
write_csv(res_parasitemia_always_stratified, "results_parasitemia_always_stratified_fdr.csv")
write_csv(res_subpatent_always_stratified,   "results_subpatent_always_stratified_fdr.csv")
walk(names(ab_results_always_stratified), function(ab) {
  write_csv(ab_results_always_stratified[[ab]],
            paste0("results_", str_replace_all(ab,"[^A-Za-z0-9]+","_"), "_always_stratified_fdr.csv"))
})

# ============================================================
# STAGE 6d (NEW, v10.15) — ADJUSTED vs UNADJUSTED EXCEL WORKBOOK
# ============================================================

cat("\n============================================================\n")
cat("STAGE 6d: Building adjusted-vs-unadjusted Excel workbook\n")
cat("============================================================\n")

build_adjustment_comparison <- function(results_df) {
  valid_results <- results_df %>% filter(!is.na(estimate))
  if (nrow(valid_results) == 0) {
    return(tibble(incidence_variable=character(), incidence_label=character(),
                  model_group=character(), estimate_adjusted=numeric(),
                  p_value_adjusted=numeric(), n_adjusted=integer(),
                  estimate_unadjusted=numeric(), p_value_unadjusted=numeric(),
                  n_unadjusted=integer(), pct_change_vs_unadjusted=numeric(),
                  significance_flip=logical()))
  }
  wide <- valid_results %>%
    select(incidence_variable, model_group, facet_group, estimate, std.error, p.value, n) %>%
    pivot_wider(
      id_cols = c(incidence_variable, model_group),
      names_from = facet_group,
      values_from = c(estimate, std.error, p.value, n),
      names_glue = "{.value}__{facet_group}"
    )
  
  adj_est   <- wide[["estimate__With immunity adjustment"]]
  unadj_est <- wide[["estimate__Without immunity adjustment"]]
  
  wide %>%
    transmute(
      incidence_variable,
      incidence_label = dplyr::recode(incidence_variable, !!!inc_pretty),
      model_group,
      estimate_adjusted    = adj_est,
      p_value_adjusted     = wide[["p.value__With immunity adjustment"]],
      n_adjusted           = wide[["n__With immunity adjustment"]],
      estimate_unadjusted  = unadj_est,
      p_value_unadjusted   = wide[["p.value__Without immunity adjustment"]],
      n_unadjusted         = wide[["n__Without immunity adjustment"]],
      pct_change_vs_unadjusted = (adj_est - unadj_est) / abs(unadj_est) * 100,
      significance_flip = (p_value_adjusted < 0.05) != (p_value_unadjusted < 0.05)
    ) %>%
    arrange(incidence_variable, model_group)
}

parasitemia_compare <- build_adjustment_comparison(res_parasitemia)
subpatent_compare   <- build_adjustment_comparison(res_subpatent)

wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "log_parasitemia_full")
openxlsx::writeData(wb, "log_parasitemia_full", res_parasitemia)
openxlsx::addWorksheet(wb, "log_parasitemia_compare")
openxlsx::writeData(wb, "log_parasitemia_compare", parasitemia_compare)
openxlsx::addWorksheet(wb, "subpatent_full")
openxlsx::writeData(wb, "subpatent_full", res_subpatent)
openxlsx::addWorksheet(wb, "subpatent_compare")
openxlsx::writeData(wb, "subpatent_compare", subpatent_compare)
openxlsx::saveWorkbook(wb, "Immunity_adjustment_comparison.xlsx", overwrite = TRUE)

cat("Saved: Immunity_adjustment_comparison.xlsx (4 sheets: log_parasitemia_full/compare, subpatent_full/compare)\n")
cat("Rows with a significance flip between adjusted and unadjusted (parasitemia):",
    sum(parasitemia_compare$significance_flip, na.rm = TRUE), "of", nrow(parasitemia_compare), "\n")
cat("Rows with a significance flip between adjusted and unadjusted (subpatent):",
    sum(subpatent_compare$significance_flip, na.rm = TRUE), "of", nrow(subpatent_compare), "\n")

fdr_summary <- bind_rows(res_parasitemia, res_subpatent, bind_rows(ab_results)) %>%
  filter(!is.na(p.value)) %>%
  group_by(outcome, model_group, facet_group) %>%
  summarise(
    n_tested  = n(),
    n_nom_sig = sum(!is.na(p.value) & p.value < 0.05, na.rm=TRUE),
    n_fdr_sig = sum(significant_fdr, na.rm=TRUE),
    .groups   = "drop"
  ) %>%
  arrange(outcome, facet_group, model_group)

cat("\n--- FDR summary (BH within outcome x model_group x facet_group) ---\n")
cat("\u2020 = survives FDR < 0.05\n\n")
fdr_summary %>% as.data.frame() %>% print(row.names=FALSE)
write_csv(fdr_summary, "FDR_summary.csv")

cat("\n--- Subpatent results (OR per increment; mixed-effects logistic, (1 | us_join)) ---\n")
res_subpatent %>%
  mutate(predictor_label=dplyr::recode(incidence_variable,!!!inc_pretty),
         per=paste0("per ", or_increment, "/1,000"),
         OR=round(OR,3),OR_low=round(OR_low,3),
         OR_high=round(OR_high,3),p_fmt=format_p(p.value)) %>%
  select(facet_group,model_group,predictor_label,per,n,OR,OR_low,OR_high,p_fmt,model_type) %>%
  as.data.frame() %>% print(row.names=FALSE)

cat("\n============================================================\n")
cat("STAGE 5: Forest plots\n")
cat("============================================================\n")

# ------------------------------------------------------------
# UPDATED: subtitles trimmed down to just the two lines requested --
# ------------------------------------------------------------

fdr_legend_line <- "Bold P: p < 0.05. \u2020: significant after Benjamini-Hochberg correction."  # CHANGED (12 Nov 2026, figures): shorter

res_parasitemia_plot <- res_parasitemia %>% filter(facet_group == "With immunity adjustment")
res_subpatent_plot   <- res_subpatent   %>% filter(facet_group == "With immunity adjustment")

p_parasitemia <- make_forest_plot(
  res_parasitemia_plot,"log_parasitemia",
  "Association between transmission metrics and parasitemia",
  paste0("With immunity adjustment ",
         "(ANC: community score from parasitemia-negative ANC attendees; ",
         "HFS: individual antibody score, since HFS has no parasitemia-negative population).\n",
         fdr_legend_line),
  "percent","01_forest_log_parasitemia",int_tests_parasitemia)

# ------------------------------------------------------------
# UPDATED: antibody score titles no longer show the raw column name
# ------------------------------------------------------------
ab_pretty_title <- c(
  score_cumulative = "cumulative antibodies",
  score_recent      = "antibodies associated with recent exposure",
  score_protection  = "antibodies associated with protection",
  score_pregnancy   = "antibodies associated with placental exposure"
)

# ADDED (v10.17): random-effects note for antibody-score plots
ab_re_line <- if (grepl("/", re_term_for()))
  "Random intercepts: facility nested within district." else
    "Random intercept: facility."

ab_plots <- list()
for (ab in ab_outcomes) {
  safe_name <- str_replace_all(ab,"[^A-Za-z0-9]+","_")
  ab_plots[[ab]] <- make_forest_plot(
    ab_results[[ab]],ab,
    paste0("Association between transmission metrics and ", ab_pretty_title[[ab]]),
    paste0("ANC uninfected | HFS all. ", ab_re_line, "\n", fdr_legend_line),
    "beta",paste0("02_forest_",safe_name),
    int_tests_antibodies %>% filter(outcome==ab))
}

cat("\n============================================================\n")
cat("STAGE 7: Forest plot — subpatent infection\n")
cat("============================================================\n")

p_subpatent <- make_forest_plot(
  res_subpatent_plot,"subpatent_infection",
  "Association between transmission metrics and subpatent infection",
  paste0("With immunity adjustment (community score, ANC only). ",
         "Mixed-effects logistic regression; ", ab_re_line, "\n",
         fdr_legend_line),
  "OR","03_forest_subpatent_infection",int_tests_subpatent)

# ============================================================
# STAGE 5c — ALWAYS-STRATIFIED FOREST PLOTS (exploratory)
# ============================================================

cat("\n============================================================\n")
cat("STAGE 5c: Always-stratified forest plots (exploratory, NOT gated by interaction test)\n")
cat("============================================================\n")

always_strat_caveat <- paste0(
  "EXPLORATORY: primigravidae/multigravidae ALWAYS shown separately here, ",
  "regardless of the interaction test result (see ANC_interaction_significance_tests.csv / ",
  "ANC_subpatent_interaction_tests.csv for the formal test). Do not read a gap between the ",
  "two lines as a tested finding on its own."
)

p_parasitemia_always_stratified <- make_forest_plot(
  res_parasitemia_always_stratified,"log_parasitemia",
  "Association between transmission metrics and parasitemia — ALWAYS split by gravidity",
  paste0(always_strat_caveat, "\n", fdr_legend_line),
  "percent","01b_forest_log_parasitemia_always_stratified",int_tests_parasitemia)

ab_plots_always_stratified <- list()
for (ab in ab_outcomes) {
  safe_name <- str_replace_all(ab,"[^A-Za-z0-9]+","_")
  ab_plots_always_stratified[[ab]] <- make_forest_plot(
    ab_results_always_stratified[[ab]],ab,
    paste0("Association between transmission metrics and ", ab_pretty_title[[ab]], " — ALWAYS split by gravidity"),
    paste0(always_strat_caveat, "\n", fdr_legend_line),
    "beta",paste0("02b_forest_",safe_name,"_always_stratified"),
    int_tests_antibodies %>% filter(outcome==ab))
}

p_subpatent_always_stratified <- make_forest_plot(
  res_subpatent_always_stratified,"subpatent_infection",
  "Association between transmission metrics and subpatent infection — ALWAYS split by gravidity",
  paste0(always_strat_caveat, "\n", fdr_legend_line),
  "OR","03b_forest_subpatent_infection_always_stratified",int_tests_subpatent)

# ============================================================
# STAGE 5d — MAGNITUDE COMPARISON TABLE (exploratory)
# ============================================================

cat("\n============================================================\n")
cat("STAGE 5d: Primi vs multi magnitude-comparison table (exploratory)\n")
cat("============================================================\n")

build_magnitude_comparison <- function(results_always_stratified, interaction_tests_df, outcome_name) {
  stratified_results <- results_always_stratified %>%
    filter(model_group %in% c("ANC primigravidae","ANC multigravidae"))
  if (nrow(stratified_results) == 0) {
    return(tibble(outcome=character(), incidence_variable=character(),
                  incidence_label=character(), estimate_primigravidae=numeric(),
                  p_value_primigravidae=numeric(), estimate_multigravidae=numeric(),
                  p_value_multigravidae=numeric(),
                  raw_difference_multi_minus_primi=numeric(),
                  interaction_p_formal_test=numeric(),
                  interaction_significant_formal_test=logical()))
  }
  wide <- stratified_results %>%
    select(incidence_variable, model_group, estimate, p.value) %>%
    pivot_wider(id_cols = incidence_variable, names_from = model_group,
                values_from = c(estimate, p.value), names_glue = "{.value}__{model_group}")
  
  est_primi <- wide[["estimate__ANC primigravidae"]]
  est_multi <- wide[["estimate__ANC multigravidae"]]
  
  int_p <- interaction_tests_df %>%
    filter(outcome == outcome_name) %>%
    distinct(incidence_variable, interaction_p, interaction_sig)
  
  wide %>%
    transmute(
      outcome = outcome_name,
      incidence_variable,
      incidence_label = dplyr::recode(incidence_variable, !!!inc_pretty),
      estimate_primigravidae = est_primi,
      p_value_primigravidae  = wide[["p.value__ANC primigravidae"]],
      estimate_multigravidae = est_multi,
      p_value_multigravidae  = wide[["p.value__ANC multigravidae"]],
      raw_difference_multi_minus_primi = est_multi - est_primi
    ) %>%
    left_join(int_p, by = "incidence_variable") %>%
    rename(interaction_p_formal_test = interaction_p,
           interaction_significant_formal_test = interaction_sig)
}

magnitude_comparison_all <- bind_rows(
  build_magnitude_comparison(res_parasitemia_always_stratified, int_tests_parasitemia, "log_parasitemia"),
  map_dfr(ab_outcomes, function(ab) build_magnitude_comparison(ab_results_always_stratified[[ab]], int_tests_antibodies, ab)),
  build_magnitude_comparison(res_subpatent_always_stratified, int_tests_subpatent, "subpatent_infection")
) %>% arrange(outcome, incidence_variable)

write_csv(magnitude_comparison_all, "Primi_vs_multi_magnitude_comparison.csv")
cat("Saved: Primi_vs_multi_magnitude_comparison.csv\n")
cat("interaction_significant_formal_test == TRUE means the gap shown here is also backed by the\n")
cat("formal interaction test (i.e. it matches what the headline, non-forced results already report\n")
cat("separately). FALSE/NA means the gap is descriptive only -- it may just be noise.\n\n")

magnitude_comparison_all %>%
  mutate(across(where(is.numeric), ~ round(.x, 5))) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

# ============================================================
# STAGE 5b — COMBINED FIGURES
# ============================================================

cat("\n============================================================\n")
cat("STAGE 5b: Combined multi-panel figures\n")
cat("============================================================\n")

COMBINED_TITLE_SIZE    <- 23
COMBINED_SUBTITLE_SIZE <- 17
COMBINED_AXIS_TEXT     <- 20
COMBINED_STRIP_TEXT    <- 20
COMBINED_LEGEND_TEXT   <- 19
COMBINED_DPI           <- 1000
# CHANGED (v10.20 + prevalence_tdr): combined figures no longer draw the
# outer square around each subplot (panel_box = FALSE in every call below).

# ADDED (12 Nov 2026, figures): short panel titles, one shared legend and
# one shared caption for the combined figures.
ab_short_title <- c(score_cumulative = "Cumulative exposure",
                    score_recent     = "Recent exposure",
                    score_protection = "Protection",
                    score_pregnancy  = "Placental exposure")
combined_effect_note <- paste0(
  "Effects per 10 cases/1,000 for annual and trimester incidence, per 1 case/1,000 for ",
  "monthly incidence and per 1 percentage point for RDT prevalence; m-1 and m-2, lagged by ",
  "one and two months. Bold P: p < 0.05; \u2020: significant after Benjamini-Hochberg correction.")
# CHANGED (12 Nov 2026): one line (paragraph) per idea, for readability.
wrap_paras <- function(paras, width) paste(stringr::str_wrap(paras, width), collapse = "\n")
combined_note_ab <- wrap_paras(c(
  "ANC: uninfected women; HFS: all participants.",
  "Linear mixed models with random intercepts for facility nested within district.",
  combined_effect_note), 170)
# CHANGED (20 Nov 2026): the parasitemia figure now shows density before
# (left) and after (right) antibody adjustment; short sentences only.
combined_note_par <- wrap_paras(c(
  "Infected participants. Linear mixed models with random intercepts for facility nested within district.",
  "Right panel: also adjusted for antibody levels (ANC: community score; HFS: individual scores).",
  "Effects per 10 cases/1,000 for annual and trimester incidence, per 1 case/1,000 for monthly incidence, and per 1 percentage point for RDT prevalence.",
  "m-1 and m-2: lagged by one and two months. Bold P: p < 0.05. \u2020: significant after Benjamini-Hochberg correction."), 175)
finish_combined <- function(p, note, groups_present) {
  p + patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(caption = note) &
    scale_color_manual(values = model_colours, limits = groups_present,
                       breaks = groups_present) &
    theme(legend.position = "bottom",
          legend.text = element_text(size = COMBINED_LEGEND_TEXT),
          plot.caption = element_text(size = COMBINED_SUBTITLE_SIZE, colour = "grey30",
                                      hjust = 0))
}
groups_in <- function(plots) {
  g <- unique(unlist(lapply(plots, function(q) as.character(q$data$model_group))))
  intersect(all_model_levels, g)
}

add_panel_tags <- function(plot_list, wrap_width = 42, tag_size = 20) {
  tags <- LETTERS[seq_along(plot_list)]
  Map(function(p, tag) {
    existing_title <- p$labels$title
    wrapped_title  <- stringr::str_wrap(existing_title, width = wrap_width)
    p +
      labs(title = wrapped_title, tag = tag) +
      theme(
        plot.tag          = element_text(face = "bold", size = tag_size, colour = "grey15"),
        plot.tag.position = "topleft",
        # ADDED (v10.20 + prevalence_tdr): no outer square around any
        # subplot in the combined figures, whatever panel_box was.
        plot.background   = element_blank()
      )
  }, plot_list, tags)
}

# CHANGED (12 Nov 2026, figures): combined panels carry a short title only;
# the methods detail goes once into the shared caption (combined_note_*).
# CHANGED (20 Nov 2026): Figure 05 is now parasite density before (left)
# and after (right) antibody adjustment, replacing density + subpatent.
# Both panels share one x axis so the two can be compared directly.
res_parasitemia_noadj_plot <- res_parasitemia %>%
  filter(facet_group == "Without immunity adjustment")
par_x_range <- res_parasitemia %>%
  filter(facet_group %in% c("Without immunity adjustment", "With immunity adjustment"),
         incidence_variable %in% all_pred_vars) %>%
  mutate(.inc = effect_increment_for(incidence_variable),
         lo = (exp(conf.low * .inc) - 1) * 100,
         hi = (exp(conf.high * .inc) - 1) * 100) %>%
  { range(c(.$lo, .$hi), finite = TRUE) }
if (any(!is.finite(par_x_range))) par_x_range <- NULL

p_parasitemia_noadj_big <- make_forest_plot(
  res_parasitemia_noadj_plot,"log_parasitemia",
  "Before antibody adjustment", NULL,
  "percent","01_forest_log_parasitemia_noadj",int_tests_parasitemia_no,
  title_size=COMBINED_TITLE_SIZE, subtitle_size=COMBINED_SUBTITLE_SIZE,
  axis_text_size=COMBINED_AXIS_TEXT, strip_text_size=COMBINED_STRIP_TEXT,
  legend_text_size=COMBINED_LEGEND_TEXT, save_files=FALSE, panel_box=FALSE,
  show_caption=FALSE, x_range=par_x_range)

p_parasitemia_big <- make_forest_plot(
  res_parasitemia_plot,"log_parasitemia",
  "After antibody adjustment", NULL,
  "percent","01_forest_log_parasitemia",int_tests_parasitemia,
  title_size=COMBINED_TITLE_SIZE, subtitle_size=COMBINED_SUBTITLE_SIZE,
  axis_text_size=COMBINED_AXIS_TEXT, strip_text_size=COMBINED_STRIP_TEXT,
  legend_text_size=COMBINED_LEGEND_TEXT, save_files=FALSE, panel_box=FALSE,
  show_caption=FALSE, x_range=par_x_range)

ab_plots_big <- list()
cat("\n--- Antibody-score plot build diagnostics (Stage 5b) ---\n")
for (ab in ab_outcomes) {
  safe_name <- str_replace_all(ab,"[^A-Za-z0-9]+","_")
  n_rows_ab <- if (is.null(ab_results[[ab]])) 0L else nrow(ab_results[[ab]] %>% filter(!is.na(estimate)))
  ab_plots_big[[ab]] <- make_forest_plot(
    ab_results[[ab]],ab,
    ab_short_title[[ab]], NULL,
    "beta",paste0("02_forest_",safe_name),
    int_tests_antibodies %>% filter(outcome==ab),
    title_size=COMBINED_TITLE_SIZE, subtitle_size=COMBINED_SUBTITLE_SIZE,
    axis_text_size=COMBINED_AXIS_TEXT, strip_text_size=COMBINED_STRIP_TEXT,
    legend_text_size=COMBINED_LEGEND_TEXT, save_files=FALSE, panel_box=FALSE,
    show_caption=FALSE)
  cat("  ", ab, ": ", n_rows_ab, " non-missing estimate row(s) in ab_results -> plot ",
      if (is.null(ab_plots_big[[ab]])) "NOT built (NULL)" else "built OK", "\n", sep = "")
}

ab_plots_big_present <- ab_plots_big[ab_outcomes][!vapply(ab_plots_big[ab_outcomes], is.null, logical(1))]

if (length(ab_plots_big_present) >= 1) {
  antibody_combined_result <- tryCatch({
    ab_plots_big_tagged <- add_panel_tags(ab_plots_big_present, wrap_width = 42)
    antibody_combined <- finish_combined(
      patchwork::wrap_plots(ab_plots_big_tagged, ncol = 2),
      combined_note_ab, groups_in(ab_plots_big_present))   # CHANGED (12 Nov 2026)
    n_ab_rows <- ceiling(length(ab_plots_big_present) / 2)
    ggsave("04_forest_antibody_scores_combined.png", antibody_combined,
           width = 26, height = max(9.5, 9.5 * n_ab_rows), dpi = COMBINED_DPI,
           limitsize = FALSE, device = ragg::agg_png)
    TRUE
  }, error = function(e) {
    message("ERROR building/saving the combined antibody figure: ", conditionMessage(e))
    FALSE
  })
  if (isTRUE(antibody_combined_result)) {
    cat("Combined antibody score figure saved: 04_forest_antibody_scores_combined.png (",
        length(ab_plots_big_present), "of", length(ab_outcomes), "outcomes)\n")
    missing_ab <- setdiff(ab_outcomes, names(ab_plots_big_present))
    if (length(missing_ab) > 0)
      cat("  NOTE: missing from this figure (no fitted results for): ",
          paste(missing_ab, collapse = ", "), "\n")
  }
} else {
  message("Skipping combined antibody figure -- no antibody-score plots were built at all ",
          "(see the per-outcome diagnostic lines printed just above).")
}

# CHANGED (20 Nov 2026): side by side, before (A, left) and after (B,
# right) antibody adjustment. Both panels have the same rows in the same
# order, so the right panel drops its y labels to save width.
if (!is.null(p_parasitemia_noadj_big) && !is.null(p_parasitemia_big)) {
  parasitemia_adj_result <- tryCatch({
    combined_tagged <- add_panel_tags(list(p_parasitemia_noadj_big, p_parasitemia_big), wrap_width = 42)
    combined_tagged[[2]] <- combined_tagged[[2]] + theme(axis.text.y = element_blank())
    parasitemia_adj_combined <- finish_combined(
      combined_tagged[[1]] | combined_tagged[[2]], combined_note_par,
      groups_in(list(p_parasitemia_noadj_big, p_parasitemia_big)))
    ggsave("05_forest_parasitemia_before_after_antibody_adjustment.png", parasitemia_adj_combined,
           width = 28, height = 13, dpi = COMBINED_DPI, limitsize = FALSE,
           device = ragg::agg_png)
    TRUE
  }, error = function(e) {
    message("ERROR building/saving the combined parasitemia before/after figure: ", conditionMessage(e))
    FALSE
  })
  if (isTRUE(parasitemia_adj_result))
    cat("Combined parasitemia figure saved: 05_forest_parasitemia_before_after_antibody_adjustment.png\n")
} else {
  message("Skipping combined parasitemia before/after figure -- one or both plots missing.")
}

# ============================================================
# STAGE 8 — MARGINAL PREDICTION PLOTS
# ============================================================

cat("\n============================================================\n")
cat("STAGE 8: Marginal prediction plots (predicted parasitemia)\n")
cat("============================================================\n")

resolve_emmeans_cols <- function(emm_df) {
  list(
    est_col = intersect(c("emmean","response"), names(emm_df))[1],
    lcl_col = intersect(c("lower.CL","asymp.LCL","lower.HPD"), names(emm_df))[1],
    ucl_col = intersect(c("upper.CL","asymp.UCL","upper.HPD"), names(emm_df))[1]
  )
}

marginal_predictions_anc <- function(data, pred_var, covars, stratified, n_grid = 40) {
  needed <- c("log_parasitemia", pred_var, "pregnancy_status")
  if (!all(needed %in% names(data))) return(NULL)
  pm <- prep_linear_model(data, "log_parasitemia", pred_var, covars, "ANC",
                          stratified = isTRUE(stratified))
  df <- pm$df
  if (nrow(df) < 20 || n_distinct(df$pregnancy_status) < 2) return(NULL)
  model <- fit_mixed_lm(pm$formula, df, pm$re)
  if (is.null(model)) return(NULL)
  
  # slope(s) of this model, on the same scale as the forest-plot estimate
  slopes <- if (isTRUE(stratified)) {
    tr <- tryCatch(summary(emmeans::emtrends(model, specs = "pregnancy_status", var = pred_var)) %>%
                     as_tibble(), error = function(e) NULL)
    if (is.null(tr)) NULL else
      tibble(pregnancy_status = as.character(tr$pregnancy_status),
             model_slope = tr[[paste0(pred_var, ".trend")]],
             model_slope_group = ifelse(tr$pregnancy_status == "primigravidae",
                                        "ANC primigravidae", "ANC multigravidae"))
  } else {
    b <- if (inherits(model, "merMod")) lme4::fixef(model) else coef(model)
    tibble(pregnancy_status = c("primigravidae", "multigravidae"),
           model_slope = unname(b[pred_var]), model_slope_group = "ANC (pooled)")
  }
  
  grid_x  <- seq(min(df[[pred_var]], na.rm = TRUE), max(df[[pred_var]], na.rm = TRUE), length.out = n_grid)
  at_list <- setNames(list(grid_x), pred_var)
  
  emm <- tryCatch(
    emmeans::emmeans(model, specs = c("pregnancy_status", pred_var), at = at_list),
    error = function(e) {
      cat("  NOTE: emmeans() failed for ANC / ", pred_var, " (", conditionMessage(e), ")\n", sep = "")
      NULL
    }
  )
  if (is.null(emm)) return(NULL)
  emm_df <- tryCatch(as.data.frame(emm), error = function(e) NULL)
  if (is.null(emm_df) || nrow(emm_df) == 0) return(NULL)
  cols <- resolve_emmeans_cols(emm_df)
  if (any(is.na(unlist(cols)))) return(NULL)
  
  out <- emm_df %>%
    transmute(
      pregnancy_status = as.character(pregnancy_status),
      x_value = .data[[pred_var]],
      fit_log = .data[[cols$est_col]],
      lwr_log = .data[[cols$lcl_col]],
      upr_log = .data[[cols$ucl_col]],
      fit_parasitemia = exp(fit_log),
      lwr = exp(lwr_log),
      upr = exp(upr_log),
      model_group = dplyr::case_when(
        pregnancy_status == "primigravidae" ~ "ANC primigravidae",
        pregnancy_status == "multigravidae" ~ "ANC multigravidae",
        TRUE ~ as.character(pregnancy_status)
      ),
      incidence_variable = pred_var,
      model_structure = if (isTRUE(stratified)) "stratified" else "pooled"
    )
  if (!is.null(slopes)) out <- out %>% left_join(slopes, by = "pregnancy_status")
  out %>% select(-pregnancy_status)
}

marginal_predictions_hfs <- function(data, pred_var, covars, n_grid = 40) {
  needed <- c("log_parasitemia", pred_var)
  if (!all(needed %in% names(data))) return(NULL)
  # CHANGED (v10.19): same builder as fit_hfs_model() (forest plot)
  pm <- prep_linear_model(data, "log_parasitemia", pred_var, covars, "HFS")
  df <- pm$df
  if (nrow(df) < 20) return(NULL)
  model <- fit_mixed_lm(pm$formula, df, pm$re)
  if (is.null(model)) return(NULL)
  b <- if (inherits(model, "merMod")) lme4::fixef(model) else coef(model)
  hfs_slope <- unname(b[pred_var])
  
  grid_x  <- seq(min(df[[pred_var]], na.rm = TRUE), max(df[[pred_var]], na.rm = TRUE), length.out = n_grid)
  at_list <- setNames(list(grid_x), pred_var)
  
  emm <- tryCatch(
    emmeans::emmeans(model, specs = pred_var, at = at_list),
    error = function(e) {
      cat("  NOTE: emmeans() failed for HFS / ", pred_var, " (", conditionMessage(e), ")\n", sep = "")
      NULL
    }
  )
  if (is.null(emm)) return(NULL)
  emm_df <- tryCatch(as.data.frame(emm), error = function(e) NULL)
  if (is.null(emm_df) || nrow(emm_df) == 0) return(NULL)
  cols <- resolve_emmeans_cols(emm_df)
  if (any(is.na(unlist(cols)))) return(NULL)
  
  emm_df %>%
    transmute(
      x_value = .data[[pred_var]],
      fit_log = .data[[cols$est_col]],
      lwr_log = .data[[cols$lcl_col]],
      upr_log = .data[[cols$ucl_col]],
      fit_parasitemia = exp(fit_log),
      lwr = exp(lwr_log),
      upr = exp(upr_log),
      model_group = "HFS",
      incidence_variable = pred_var,
      model_structure = "pooled",
      model_slope = hfs_slope,
      model_slope_group = "HFS"
    )
}

marginal_is_stratified <- function(iv) {
  int_tests_parasitemia %>%
    filter(outcome == "log_parasitemia", incidence_variable == iv,
           facet_group == "With immunity adjustment") %>%
    pull(interaction_sig) %>%
    { if (length(.) == 0) FALSE else isTRUE(.[1]) }
}
# all_pred_vars includes RDT prevalence alongside the seven incidence
# metrics, so it receives a marginal prediction panel as well.
marginal_anc_all <- map_dfr(all_pred_vars, function(iv)
  marginal_predictions_anc(ANC_pos_comm, iv, anc_covars_comm,
                           stratified = marginal_is_stratified(iv)))
marginal_hfs_all <- map_dfr(all_pred_vars,
                            function(iv) marginal_predictions_hfs(HFS_clean, iv, hfs_covars_with_immunity))

# ADDED (v10.19): CHECK that every marginal curve comes from the same
# model as the forest plot -- its slope must equal the forest-plot
# estimate for that metric and group ("With immunity adjustment").
marginal_model_check <- bind_rows(marginal_anc_all, marginal_hfs_all) %>%
  distinct(incidence_variable, model_structure, model_slope_group, model_slope) %>%
  left_join(res_parasitemia %>%
              filter(facet_group == "With immunity adjustment") %>%
              select(incidence_variable, model_slope_group = model_group,
                     forest_estimate = estimate),
            by = c("incidence_variable", "model_slope_group")) %>%
  mutate(abs_difference = abs(model_slope - forest_estimate),
         same_model = !is.na(abs_difference) & abs_difference < 1e-8)
write_csv(marginal_model_check, "Marginal_vs_forest_model_check.csv")
cat("\n--- Marginal plots vs forest plot: same model? ---\n")
print(marginal_model_check %>% count(model_slope_group, model_structure, same_model))
if (!all(marginal_model_check$same_model))
  warning("Some marginal-plot curves do NOT match the forest-plot model -- see ",
          "Marginal_vs_forest_model_check.csv")

cat("\n--- Marginal prediction coverage (rows per group) ---\n")
cat("ANC:\n")
if (nrow(marginal_anc_all) > 0) {
  print(marginal_anc_all %>% count(model_group, incidence_variable) %>%
          tidyr::pivot_wider(names_from = incidence_variable, values_from = n, values_fill = 0))
} else {
  cat("  (no rows produced at all)\n")
}
cat("HFS:\n")
if (nrow(marginal_hfs_all) > 0) {
  print(marginal_hfs_all %>% count(model_group, incidence_variable) %>%
          tidyr::pivot_wider(names_from = incidence_variable, values_from = n, values_fill = 0))
} else {
  cat("  (no rows produced at all)\n")
}

res_lookup <- res_parasitemia %>%
  filter(facet_group == "With immunity adjustment") %>%
  select(incidence_variable, model_group, estimate, p.value)

format_stat_label <- function(estimate, p.value, pooled = FALSE, increment = 1) {
  if (is.na(estimate) || is.na(p.value)) return(NA_character_)
  pct <- (exp(estimate * increment) - 1) * 100   # v10.20: per reporting increment
  sprintf("%s%.1f%% (%s)%s",
          ifelse(pct >= 0, "+", ""), pct, format_p(p.value),
          ifelse(pooled, " [pooled]", ""))
}

build_stat_labels <- function(marginal_df) {
  if (nrow(marginal_df) == 0) return(marginal_df)
  marginal_df %>%
    distinct(incidence_variable, incidence_label, model_group) %>%
    rowwise() %>%
    mutate(
      match_row = list(res_lookup %>%
                         filter(incidence_variable == .env$incidence_variable,
                                model_group == as.character(.env$model_group))),
      pooled_row = list(res_lookup %>%
                          filter(incidence_variable == .env$incidence_variable,
                                 model_group == "ANC (pooled)")),
      use_pooled = nrow(match_row) == 0 && as.character(model_group) %in%
        c("ANC primigravidae","ANC multigravidae") && nrow(pooled_row) > 0,
      estimate = if (nrow(match_row) > 0) match_row$estimate[1]
      else if (use_pooled) pooled_row$estimate[1] else NA_real_,
      p.value  = if (nrow(match_row) > 0) match_row$p.value[1]
      else if (use_pooled) pooled_row$p.value[1] else NA_real_,
      stat_label = format_stat_label(estimate, p.value, pooled = use_pooled,
                                     increment = effect_increment_for(incidence_variable))
    ) %>%
    ungroup() %>%
    select(incidence_variable, incidence_label, model_group, stat_label)
}

# ============================================================
# CHANGED (v10.21): PACKED GRID, NO BLANK CELLS
# ============================================================

# prevalence_tdr is included as the eighth real metric. There are no
# phantom levels, so facet_wrap() packs the eight panels 3 + 3 + 2.
# The order here sets the reading order.
MARGINAL_GRID_ORDER <- c(
  "annual_incidence_per_1000",
  "trimester_incidence_per_1000",
  "monthly_incidence_per_1000",
  "trimester_incidence_per_1000_1month",
  "monthly_incidence_per_1000_1month",
  "trimester_incidence_per_1000_2months",
  "monthly_incidence_per_1000_2months",
  "prevalence_tdr"
)
MARGINAL_GRID_LABELS <- setNames(
  c("Annual incidence", "Trimester incidence", "Monthly incidence (m)",
    "Trimester incidence (m-1)", "Monthly incidence (m-1)",
    "Trimester incidence (m-2)", "Monthly incidence (m-2)",
    "RDT prevalence (%)"),
  MARGINAL_GRID_ORDER
)

build_interaction_labels <- function(marginal_df, interaction_tests_df, facet_name) {
  interaction_tests_df %>%
    filter(facet_group == facet_name) %>%
    select(incidence_variable, interaction_p) %>%
    inner_join(marginal_df %>% distinct(incidence_variable, incidence_label), by = "incidence_variable") %>%
    mutate(int_label = paste0("Gravidity interaction: ", format_p(interaction_p))) %>%
    select(incidence_variable, incidence_label, int_label)
}

wrap_multiline <- function(text, width = 95) {
  if (is.null(text) || is.na(text)) return(text)
  paragraphs <- strsplit(text, "\n")[[1]]
  wrapped <- vapply(paragraphs, function(p) stringr::str_wrap(p, width = width), character(1))
  paste(wrapped, collapse = "\n")
}

build_marginal_figure <- function(marginal_df, group_levels, group_y_frac,
                                  title, subtitle, output_file,
                                  width = 11, height = 9.5,
                                  interaction_tests_df = NULL,
                                  interaction_facet_name = NULL,
                                  interaction_y_frac = 0.97,
                                  title_size = 18, subtitle_size = 12,
                                  axis_text_size = 13, strip_text_size = 15,
                                  legend_text_size = 15,
                                  subtitle_wrap_width = 95,
                                  panel_box = FALSE, save_files = TRUE) {
  if (nrow(marginal_df) == 0) {
    message("Skipping ", output_file, " -- no marginal prediction data produced.")
    return(invisible(NULL))
  }
  marginal_df <- marginal_df %>%
    mutate(
      incidence_label = factor(MARGINAL_GRID_LABELS[incidence_variable],
                               levels = unname(MARGINAL_GRID_LABELS[MARGINAL_GRID_ORDER])),
      model_group = factor(model_group, levels = group_levels)
    )
  
  stat_labels <- build_stat_labels(marginal_df)
  
  y_range <- range(c(marginal_df$lwr, marginal_df$upr), na.rm = TRUE)
  y_span  <- diff(y_range)
  x_mins  <- marginal_df %>% group_by(incidence_variable) %>%
    summarise(x_pos = min(x_value, na.rm = TRUE), .groups = "drop")
  
  label_df <- stat_labels %>%
    left_join(x_mins, by = "incidence_variable") %>%
    mutate(y_pos = y_range[1] + group_y_frac[as.character(model_group)] * y_span) %>%
    filter(!is.na(stat_label))
  
  # ADDED (v10.15): the gravidity-interaction annotation layer. Only
  # built when interaction_tests_df is supplied (i.e. for the ANC
  # figure -- HFS has no gravidity, so this is simply omitted there).
  interaction_label_df <- NULL
  if (!is.null(interaction_tests_df) && !is.null(interaction_facet_name)) {
    int_labels <- build_interaction_labels(marginal_df, interaction_tests_df, interaction_facet_name)
    interaction_label_df <- int_labels %>%
      left_join(x_mins, by = "incidence_variable") %>%
      mutate(y_pos = y_range[1] + interaction_y_frac * y_span)
  }
  
  p <- ggplot(marginal_df,
              aes(x = x_value, y = fit_parasitemia, color = model_group, fill = model_group)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1) +
    # In-panel stat labels sized up (was size = 3) to match the
    # larger overall text used across this figure.
    geom_text(data = label_df,
              aes(x = x_pos, y = y_pos, label = stat_label, color = model_group),
              inherit.aes = FALSE, hjust = 0, size = MARGINAL_P_TEXT_SIZE, fontface = "bold",
              show.legend = FALSE)
  
  if (!is.null(interaction_label_df) && nrow(interaction_label_df) > 0) {
    p <- p +
      geom_text(data = interaction_label_df,
                aes(x = x_pos, y = y_pos, label = int_label),
                inherit.aes = FALSE, hjust = 0, size = MARGINAL_P_TEXT_SIZE, fontface = "italic", color = "grey20",
                show.legend = FALSE)
  }
  
  p <- p +
    facet_wrap(~incidence_label, ncol = 3, scales = "free_x") +
    scale_color_manual(values = model_colours, breaks = group_levels) +
    scale_fill_manual(values = model_colours, breaks = group_levels) +
    labs(title = title, subtitle = wrap_multiline(subtitle, width = subtitle_wrap_width),
         x = "Transmission metric value", y = "Predicted parasitemia", color = NULL, fill = NULL) +
    theme_minimal(base_size = 19) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "top",
      legend.text = element_text(size = legend_text_size),
      legend.title = element_text(size = legend_text_size),
      strip.text = element_text(face = "bold", size = strip_text_size),
      axis.text = element_text(size = axis_text_size),
      axis.title = element_text(size = axis_text_size + 2),
      plot.title = element_text(size = title_size, face = "bold"),
      plot.subtitle = element_text(size = subtitle_size),
      panel.border = element_rect(colour = "grey35", fill = NA, linewidth = 0.7),
      plot.margin = margin(6,10,6,6)
    )
  
  if (panel_box) {
    p <- p + theme(
      plot.background = element_rect(colour = "grey20", fill = NA, linewidth = 1.3),
      plot.margin = margin(14, 16, 12, 12)
    )
  }
  
  if (save_files) {
    ggsave(output_file, p, width = width, height = height, dpi = 1000,
           limitsize = FALSE, device = ragg::agg_png)
    cat("Marginal prediction plot saved: ", output_file, "\n", sep = "")
    write_csv(marginal_df, paste0(tools::file_path_sans_ext(output_file), "_data.csv"))
  }
  invisible(p)
}

anc_marginal_title <- "ANC: predicted parasitemia across the observed range of each transmission metric"
anc_marginal_caption <- paste0(
  "With immunity adjustment (community score). Lines = predicted parasitemia; ribbons = 95% CI.\n",
  "In-panel labels = % change (p-value) ", EFFECT_INCREMENT_TEXT, ", same regression as the forest plot; ",
  "[pooled] = interaction not significant, primi/multi share one estimate.\n",
  "Italic label = formal incidence x gravidity interaction test for that metric -- read the two ",
  "curves as a confirmed gravidity-specific difference only when this interaction is significant.")
hfs_marginal_title <- "HFS: predicted parasitemia across the observed range of each transmission metric"
hfs_marginal_caption <- paste0(
  "With immunity adjustment (individual antibody score). Lines = predicted parasitemia; ribbons = 95% CI.\n",
  "In-panel label = % change (p-value) ", EFFECT_INCREMENT_TEXT, ", same regression as the forest plot.")

# The text that used to sit under each title, saved for the figure captions.
marg_cap_file <- paste0("7a_marginal_caption_text_", format(Sys.Date(), "%Y%m%d"), ".txt")
{ k <- 1
  while (file.exists(marg_cap_file)) { k <- k + 1
  marg_cap_file <- paste0("7a_marginal_caption_text_", format(Sys.Date(), "%Y%m%d"), "_v", k, ".txt") } }
writeLines(enc2utf8(c("### 06a_marginal_predicted_parasitemia_ANC.png", anc_marginal_caption, "",
                      "### 06b_marginal_predicted_parasitemia_HFS.png", hfs_marginal_caption, "")),
           marg_cap_file, useBytes = TRUE)
cat("Marginal-plot caption text saved: ", marg_cap_file, "\n", sep = "")
# on the figure itself: only when MARGINAL_SUBTITLES is TRUE
anc_marginal_subtitle <- if (MARGINAL_SUBTITLES) anc_marginal_caption else NULL
hfs_marginal_subtitle <- if (MARGINAL_SUBTITLES) hfs_marginal_caption else NULL

build_marginal_figure(
  marginal_anc_all,
  group_levels = c("ANC primigravidae","ANC multigravidae"),
  # ADDED (v10.15): interaction label sits at the top (0.97); the two
  # per-group stat labels moved down slightly (0.86, 0.75) to make
  # room for it without overlapping.
  group_y_frac = c("ANC primigravidae" = 0.86, "ANC multigravidae" = 0.75),
  title = anc_marginal_title,
  subtitle = anc_marginal_subtitle,
  output_file = "06a_marginal_predicted_parasitemia_ANC.png",
  interaction_tests_df = int_tests_parasitemia,
  interaction_facet_name = "With immunity adjustment"
)

build_marginal_figure(
  marginal_hfs_all,
  group_levels = c("HFS"),
  group_y_frac = c("HFS" = 0.90),
  title = hfs_marginal_title,
  subtitle = hfs_marginal_subtitle,
  output_file = "06b_marginal_predicted_parasitemia_HFS.png"
)

# ============================================================
# STAGE 8b (NEW) — COMBINED ANC + HFS MARGINAL FIGURE
# ============================================================

cat("\n============================================================\n")
cat("STAGE 8b: Combined ANC + HFS marginal prediction figure\n")
cat("============================================================\n")

p_marginal_anc_big <- build_marginal_figure(
  marginal_anc_all,
  group_levels = c("ANC primigravidae","ANC multigravidae"),
  group_y_frac = c("ANC primigravidae" = 0.86, "ANC multigravidae" = 0.75),
  title = anc_marginal_title,
  subtitle = anc_marginal_subtitle,
  output_file = "06a_marginal_predicted_parasitemia_ANC.png",
  interaction_tests_df = int_tests_parasitemia,
  interaction_facet_name = "With immunity adjustment",
  title_size = COMBINED_TITLE_SIZE, subtitle_size = COMBINED_SUBTITLE_SIZE,
  axis_text_size = COMBINED_AXIS_TEXT, strip_text_size = COMBINED_STRIP_TEXT,
  legend_text_size = COMBINED_LEGEND_TEXT, panel_box = FALSE, save_files = FALSE
)

p_marginal_hfs_big <- build_marginal_figure(
  marginal_hfs_all,
  group_levels = c("HFS"),
  group_y_frac = c("HFS" = 0.90),
  title = hfs_marginal_title,
  subtitle = hfs_marginal_subtitle,
  output_file = "06b_marginal_predicted_parasitemia_HFS.png",
  title_size = COMBINED_TITLE_SIZE, subtitle_size = COMBINED_SUBTITLE_SIZE,
  axis_text_size = COMBINED_AXIS_TEXT, strip_text_size = COMBINED_STRIP_TEXT,
  legend_text_size = COMBINED_LEGEND_TEXT, panel_box = FALSE, save_files = FALSE
)

if (!is.null(p_marginal_anc_big) && !is.null(p_marginal_hfs_big)) {
  marginal_combined_result <- tryCatch({
    marginal_tagged <- add_panel_tags(list(p_marginal_anc_big, p_marginal_hfs_big), wrap_width = 42)
    marginal_combined <- marginal_tagged[[1]] / marginal_tagged[[2]]
    ggsave("06_marginal_predicted_parasitemia_combined.png", marginal_combined,
           width = 18, height = 26, dpi = COMBINED_DPI, limitsize = FALSE,
           device = ragg::agg_png)
    TRUE
  }, error = function(e) {
    message("ERROR building/saving the combined marginal figure: ", conditionMessage(e))
    FALSE
  })
  if (isTRUE(marginal_combined_result))
    cat("Combined marginal prediction figure saved: 06_marginal_predicted_parasitemia_combined.png\n")
} else {
  message("Skipping combined marginal figure -- one or both marginal plots missing ",
          "(no marginal prediction data produced for ANC and/or HFS, see messages above).")
}

# ============================================================
# STAGE 8c (ADDED 26 Nov 2026, reviewer round 2) — OBSERVED PARASITE
# DENSITY BY GROUP: HFS vs ANC primigravidae vs ANC multigravidae
# ============================================================
# Reviewer: "plotting the median and distribution of parasite densities
# in pregnant women vs the HFS cohort". One panel, one shared log10 y axis
# (the scale the density models use), so HFS and ANC are directly
# comparable. Raw observed densities, no model adjustment.
#   - dots: every infected participant (jittered, semi-transparent)
#   - violin: shape of the distribution
#   - white box with black line: geometric mean with 95% CI
#     (exp(mean(log) +/- t * SE), same formula as script 11)
#   - white diamond: median
# Samples: ANC_pos (infected ANC1 women with known gravidity) and
# HFS_clean (infected HFS participants), as in the 7a density models.
# Outputs: 07_observed_parasite_density_by_group.png and
#          07_observed_parasite_density_by_group_summary.csv
#          (N, GM + 95% CI, median + IQR per group, plus ANC pooled).
# The same plot split by district transmission-history group is made by
# the standalone script 17 (17_density_by_transmission_history.R).

cat("\n============================================================\n")
cat("STAGE 8c: Observed parasite density by group (HFS / ANC primi / ANC multi)\n")
cat("============================================================\n")

# Self-contained: these two are defined earlier in 7a; re-created here only
# if Stage 8c is run on its own after the data-loading step.
if (!exists("model_colours")) {
  .viridis_4 <- viridis::viridis(4, option = "A", begin = 0.15, end = 0.85)
  model_colours <- c("HFS" = .viridis_4[1], "ANC primigravidae" = .viridis_4[2],
                     "ANC (pooled)" = .viridis_4[3], "ANC multigravidae" = .viridis_4[4])
}
if (!exists("wrap_paras"))
  wrap_paras <- function(paras, width) paste(stringr::str_wrap(paras, width), collapse = "\n")

density_group_levels <- c("HFS", "ANC primigravidae", "ANC multigravidae")

density_obs <- bind_rows(
  HFS_clean %>%
    transmute(group = "HFS", parasitemia),
  ANC_pos %>%
    transmute(group = ifelse(pregnancy_status == "primigravidae",
                             "ANC primigravidae", "ANC multigravidae"),
              parasitemia)
) %>%
  filter(!is.na(parasitemia), parasitemia > 0)

summarise_density <- function(df) {
  df %>%
    summarise(
      n        = n(),
      gm       = exp(mean(log(parasitemia))),
      gm_low   = exp(mean(log(parasitemia)) - qt(0.975, n() - 1) * sd(log(parasitemia)) / sqrt(n())),
      gm_high  = exp(mean(log(parasitemia)) + qt(0.975, n() - 1) * sd(log(parasitemia)) / sqrt(n())),
      median   = median(parasitemia),
      q25      = unname(quantile(parasitemia, 0.25)),
      q75      = unname(quantile(parasitemia, 0.75)),
      pct_below_100 = 100 * mean(parasitemia < 100),
      .groups  = "drop")
}

density_summary <- bind_rows(
  density_obs %>% group_by(group) %>% summarise_density(),
  density_obs %>% filter(group != "HFS") %>% mutate(group = "ANC (pooled)") %>%
    group_by(group) %>% summarise_density()
) %>%
  mutate(group = factor(group, levels = c(density_group_levels, "ANC (pooled)"))) %>%
  arrange(group)

write_csv(density_summary, "07_observed_parasite_density_by_group_summary.csv")
cat("\n--- Observed parasite density (parasites/uL) by group ---\n")
density_summary %>%
  mutate(across(c(gm, gm_low, gm_high, median, q25, q75), ~ round(.x, 1)),
         pct_below_100 = round(pct_below_100, 1)) %>%
  as.data.frame() %>% print(row.names = FALSE)
cat("Saved: 07_observed_parasite_density_by_group_summary.csv\n")

fmt_dens <- function(x) formatC(round(x), format = "d", big.mark = ",")

density_plot_summary <- density_summary %>%
  filter(group %in% density_group_levels) %>%
  mutate(group = factor(as.character(group), levels = density_group_levels),
         label = paste0("n = ", fmt_dens(n), "\n",
                        "GM ", fmt_dens(gm), " (", fmt_dens(gm_low), "–", fmt_dens(gm_high), ")\n",
                        "Median ", fmt_dens(median)))

density_obs <- density_obs %>%
  mutate(group = factor(group, levels = density_group_levels))

# shared log10 axis: whole decades covering every observation, with
# headroom above for the n / GM / median labels
dens_y_min <- 10^floor(log10(min(density_obs$parasitemia)))
dens_y_max <- 10^ceiling(log10(max(density_obs$parasitemia)))
dens_label_y <- dens_y_max * 10^0.9
dens_breaks <- 10^seq(log10(dens_y_min), log10(dens_y_max))

p_density_groups <- ggplot(density_obs, aes(x = group, y = parasitemia)) +
  geom_violin(aes(fill = group), colour = NA, alpha = 0.18, scale = "width",
              width = 0.85, trim = TRUE) +
  geom_point(aes(colour = group),
             position = position_jitter(width = 0.25, height = 0, seed = 2026),
             size = 1.2, alpha = 0.35, stroke = 0) +
  geom_crossbar(data = density_plot_summary,
                aes(x = group, y = gm, ymin = gm_low, ymax = gm_high),
                inherit.aes = FALSE, width = 0.5, fill = "white", alpha = 0.9,
                colour = "black", linewidth = 0.7, fatten = 2.2) +
  geom_point(data = density_plot_summary, aes(x = group, y = median),
             inherit.aes = FALSE, shape = 23, size = 4.2, fill = "white",
             colour = "black", stroke = 1.1) +
  geom_text(data = density_plot_summary, aes(x = group, y = dens_label_y, label = label),
            inherit.aes = FALSE, size = 5.6, lineheight = 0.95, vjust = 1) +
  scale_colour_manual(values = model_colours, breaks = density_group_levels, guide = "none") +
  scale_fill_manual(values = model_colours, breaks = density_group_levels, guide = "none") +
  scale_y_log10(breaks = dens_breaks,
                labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE),
                expand = expansion(mult = c(0.02, 0.02))) +
  coord_cartesian(ylim = c(dens_y_min, dens_label_y * 1.05), clip = "off") +
  labs(title = "Parasite density in infected HFS participants and ANC1 women",
       x = NULL, y = "Parasite density (parasites/µL, log scale)",
       caption = wrap_paras(c(
         "Each dot is one infected participant (qPCR density). Shaded area: distribution of densities.",
         "White box: geometric mean (GM) with 95% CI (centre line = GM). White diamond: median.",
         "Text: number of participants, GM (95% CI) and median in parasites/µL."), 95)) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text = element_text(size = 17),
    axis.text.x = element_text(size = 18, face = "bold", colour = "black"),
    axis.title.y = element_text(size = 19),
    plot.title = element_text(size = 21, face = "bold"),
    plot.caption = element_text(size = 14, colour = "grey30", hjust = 0),
    panel.border = element_rect(colour = "grey35", fill = NA, linewidth = 0.7),
    plot.margin = margin(10, 14, 8, 8)
  )

ggsave("07_observed_parasite_density_by_group.png", p_density_groups,
       width = 10, height = 10, dpi = 1000, limitsize = FALSE, device = ragg::agg_png)
write_csv(density_obs, "07_observed_parasite_density_by_group_data.csv")
cat("Saved: 07_observed_parasite_density_by_group.png\n")


# ============================================================
# STAGE 2b — AIC DOT PLOT  (identical to v10, facet labels updated)
# ============================================================

make_aic_dotplot <- function(aic_linear, aic_logistic=NULL,
                             output_prefix="AIC_summary_dotplot") {
  outcome_pretty_aic <- c(
    log_parasitemia="Log parasitemia", score_cumulative="Score: cumulative",
    score_recent="Score: recent", score_protection="Score: protection",
    score_pregnancy="Score: pregnancy", subpatent_infection="Subpatent infection (OR)")
  outcome_order <- names(outcome_pretty_aic)
  model_label_order <- c("ANC - without scores","ANC - with scores",
                         "HFS - without scores","HFS - with scores")
  standard_vars_aic <- c("annual_incidence_per_1000","monthly_incidence_per_1000",
                         "trimester_incidence_per_1000","monthly_incidence_per_1000_1month",
                         "trimester_incidence_per_1000_1month","monthly_incidence_per_1000_2months",
                         "trimester_incidence_per_1000_2months", "prevalence_tdr")
  # REMOVED (v10.2): "predefined_semester_incidence_per_1000" -- no longer
  # a predictor, so no longer plotted here either.
  weighted_vars_aic <- character(0)
  standard_colours  <- setNames(RColorBrewer::brewer.pal(8,"Dark2"), standard_vars_aic)
  var_colours       <- standard_colours
  subpatent_aic <- NULL
  if (!"incidence_variable" %in% names(aic_linear)) {
    stop("AIC plot input is missing incidence_variable. Available columns: ",
         paste(names(aic_linear), collapse=", "))
  }
  if (!is.null(aic_logistic)&&nrow(aic_logistic)>0) {
    if (!"incidence_variable" %in% names(aic_logistic)) {
      stop("Subpatent AIC input is missing incidence_variable. Available columns: ",
           paste(names(aic_logistic), collapse=", "))
    }
    subpatent_aic <- aic_logistic %>%
      filter(!is.na(AIC),!is.na(incidence_variable),
             incidence_variable%in%standard_vars_aic) %>%
      group_by(incidence_variable,facet_group) %>%
      summarise(AIC=mean(AIC,na.rm=TRUE),n=mean(n,na.rm=TRUE),.groups="drop") %>%
      mutate(outcome="subpatent_infection",
             incidence_label=dplyr::recode(incidence_variable,!!!inc_pretty),
             # Only "With immunity adjustment" exists now (v10.5) --
             # mapped to the same "ANC - with scores" label used
             # elsewhere in this dotplot for consistency.
             model_label=case_when(
               facet_group=="With immunity adjustment"~"ANC - with scores",
               TRUE~facet_group),dataset="ANC") %>%
      group_by(model_label) %>%
      mutate(delta_AIC=AIC-min(AIC,na.rm=TRUE),best=delta_AIC==0) %>% ungroup()
  }
  plot_data <- bind_rows(
    aic_linear%>%filter(!is.na(delta_AIC),!is.na(incidence_variable),model_label%in%model_label_order),
    subpatent_aic) %>%
    filter(outcome%in%outcome_order) %>%
    mutate(outcome_label=dplyr::recode(outcome,!!!outcome_pretty_aic),
           outcome_label=factor(outcome_label,levels=unname(outcome_pretty_aic)[
             match(outcome_order,names(outcome_pretty_aic))]),
           model_label=factor(model_label,levels=model_label_order),
           inc_var_col=incidence_variable)
  best_points <- plot_data%>%filter(delta_AIC==0)
  p <- ggplot(plot_data,aes(x=delta_AIC,y=model_label,colour=inc_var_col))+
    annotate("rect",xmin=0,xmax=2,ymin=-Inf,ymax=Inf,fill="grey92",alpha=0.6)+
    annotate("text",x=1,y=Inf,label="\u0394AIC \u2264 2\n(equivalent)",
             vjust=1.4,size=4.0,colour="grey50",fontface="italic")+
    geom_vline(xintercept=0,linetype="dashed",colour="grey40",linewidth=0.5)+
    geom_point(size=3.2,alpha=0.95,position=position_dodge(width=0.7))+
    geom_point(data=best_points,aes(x=delta_AIC,y=model_label),
               shape=8,size=4.5,stroke=0.9,colour="black",
               position=position_dodge(width=0.7),show.legend=FALSE)+
    facet_wrap(~outcome_label,ncol=3,nrow=2,scales="free_x")+
    scale_colour_manual(values=var_colours,breaks=names(var_colours),
                        labels=dplyr::recode(names(var_colours),!!!inc_pretty),name="Transmission metric",
                        guide=guide_legend(ncol=2,override.aes=list(size=3.5,shape=16)))+
    
    scale_x_continuous(
      name="\u0394AIC from best model within outcome \u00d7 model version (lower = better)",
      limits=c(-1,NA),breaks=c(-1,0,2,5,10,20,30,50),expand=expansion(mult=c(0,0.08)))+
    scale_y_discrete(name=NULL)+
    labs(title="AIC comparison across transmission metrics and outcomes",
         subtitle=paste0("Seven incidence metrics plus RDT prevalence. ",
                         "\u2605=best. Grey band=\u0394AIC\u22642. x-axis starts at \u22121.\n",
                         "Subpatent infection panel uses mixed-effects logistic AIC, (1 | us_join) (ANC only)."))+
    # CHANGED (v10.21): every size here raised. This figure is saved
    # 22 x 12 inches, where 9 pt axis text was the smallest type in
    # any output of this script.
    theme_minimal(base_size=16)+
    theme(panel.grid.major.x=element_line(colour="grey85",linewidth=0.3),
          panel.grid.major.y=element_line(colour="grey90",linewidth=0.3),
          panel.grid.minor=element_blank(),strip.text=element_text(face="bold",size=15),
          axis.text.y=element_text(size=14,colour="black"),axis.text.x=element_text(size=13),
          axis.title.x=element_text(size=14),legend.position="bottom",
          legend.title=element_text(size=13,face="bold"),legend.text=element_text(size=12.5),
          legend.box="vertical",plot.title=element_text(face="bold",size=18),
          plot.subtitle=element_text(size=13,colour="grey30"),plot.margin=margin(10,15,10,10))
  print(p)
  ggsave(paste0(output_prefix,".png"),p,width=22,height=12,dpi=300)
  best_summary <- plot_data%>%filter(best)%>%
    select(outcome,model_label,incidence_label,n,AIC,delta_AIC)%>%arrange(outcome,model_label)
  write_csv(best_summary,paste0(output_prefix,"_best_per_outcome.csv"))
  cat("\n--- Best incidence metric per outcome x model version ---\n")
  best_summary%>%mutate(AIC=round(AIC,1))%>%as.data.frame()%>%print(row.names=FALSE)
  invisible(p)
}

make_aic_dotplot(aic_table,aic_logistic=res_subpatent)
# No weighted vars — second dotplot not needed

cat("\n====================================================\n")
cat(" DONE — v10.20 (all models: ", re_term_for(), ";\n", sep = "")
cat("        effects ", EFFECT_INCREMENT_TEXT, ";\n", sep = "")
cat("        HFS covariates: ", paste(hfs_covars_base, collapse = ", "), ";\n", sep = "")
cat("        marginal plots use the forest-plot models (see\n")
cat("        Marginal_vs_forest_model_check.csv);\n")
cat("        interaction tests: mixed-model LRT for all outcomes;\n")
cat("        check ANC_subpatent_glmer_diagnostics.csv for any\n")
cat("        'UNSTABLE across optimizers' rows before reporting)\n")
cat("====================================================\n")

