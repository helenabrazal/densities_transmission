# ============================================================
# 9. LINEAR vs NATURAL CUBIC SPLINE for the incidence term
#    Outcomes: parasite density (log parasitaemia) and subpatent
#    infection (qPCR+/RDT-), ANC1 and HFS.
#
# Adapted (Nov 2026) from linear_vs_spline_AIC.R for the rerun on
# df_incidencia_distrito_2017-2025.xlsx. Changes vs that script:
#   - HIV covariate is hiv_result (Negativo = reference), not hiv_test,
#     and women without a usable HIV result are kept as "Desconhecido"
#     (11 Nov 2026) -- the same rule as 7a / 7b / 7c / 8. Community antibody scores are still
#     built from ALL uninfected ANC women.
#   - Only the two outcomes asked for: parasite density (ANC pooled,
#     HFS, and ANC within each gravidity group) and subpatent
#     infection (ANC pooled, plus each gravidity group if
#     RUN_SUBPATENT_BY_GRAVIDITY = TRUE). Antibody scores dropped.
#   - Optional: RDT prevalence as an extra metric (INCLUDE_PREVALENCE),
#     fitted with year as in 7a (11 Nov 2026).
#
# For every model and every incidence metric, the same model is fitted
# with ONLY the incidence term changed:
#     linear   :  metric
#     ns(df=2) :  splines::ns(metric, df = 2)
#     ns(df=3) :  splines::ns(metric, df = 3)
# Same rows (complete cases built once), same covariates, same random
# effects, maximum likelihood (REML = FALSE), so the AICs are
# comparable. The linear model is nested in each natural spline, so a
# likelihood-ratio test is reported too. A spline is "preferred" only
# if it lowers AIC by more than 2.
#
# Subpatent infection uses glmer (logistic) and is the slow part.
#
# Output: console + linear_vs_spline_parasitemia_subpatent_output.txt
#         and linear_vs_spline_parasitemia_subpatent.csv
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(splines)
})

anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"

MIN_N_COMM <- 5
SPLINE_DFS <- c(2, 3)
MIN_DISTINCT_X <- 10   # below this, no spline is fitted

# DENSITY_ONLY = TRUE runs only the parasite-density models: ANC pooled and
# HFS, with and without the immunity adjustment, seven metrics, three fits
# each. That is 12 linear plus 24 spline fits, all of them lmer, which is
# the quick version. FALSE adds the subpatent-infection models (glmer, the
# slowest of the set) and the four composite antibody scores.
# (kept for reference; this script always runs density + subpatent and
# never the antibody scores)
DENSITY_ONLY <- FALSE

# Block 2 repeats the density comparison within primigravidae and
# multigravidae separately. Another 12 linear plus 24 spline fits on half
# the data each; set FALSE to skip it.
RUN_GRAVIDITY_BLOCK <- TRUE

# Repeat the subpatent comparison within each gravidity group (glmer on
# half the data each: slower, and fewer subpatent events per group).
RUN_SUBPATENT_BY_GRAVIDITY <- TRUE

# Subpatent models (glmer, nested random effects) are slow: each one can
# take a minute or more on the full ANC data, and this script fits up to
# 2 x 8 x 3 of them pooled plus as many again by gravidity.
# GLMER_FAST = TRUE fits them with nAGQ = 0 (much faster, approximate
# likelihood). Linear and spline fits use the same setting, so the AIC
# comparison stays like-for-like, but report the final numbers from a
# run with FALSE.
GLMER_FAST <- FALSE

# Add RDT prevalence (prevalence_tdr, in %) as an eighth metric, as in
# 7a. Year is kept, as in 7a (11 Nov 2026).
INCLUDE_PREVALENCE <- FALSE

METRICS <- c("annual_incidence_per_1000",
             "trimester_incidence_per_1000",
             "trimester_incidence_per_1000_1month",
             "trimester_incidence_per_1000_2months",
             "monthly_incidence_per_1000",
             "monthly_incidence_per_1000_1month",
             "monthly_incidence_per_1000_2months")
if (INCLUDE_PREVALENCE) METRICS <- c(METRICS, "prevalence_tdr")

anc_covars_base <- c("Season", "hiv_result",
                     "age", "preg_week", "year")
hfs_covars_base <- c("Season", "age", "year")
comm_cols_anc   <- c("comm_score_protection", "comm_score_pregnancy",
                     "comm_score_cumulative")
hfs_immun_cols  <- c("score_cumulative", "score_protection")
AB_OUTCOMES     <- c("score_cumulative", "score_recent",
                     "score_protection", "score_pregnancy")
FACTOR_COLS     <- c("Season", "year", "hiv_result", "net_impreg_insec",
                     "pregnancy_status")

# CHANGED: no capture.output({ ... }) wrapper any more, so the script
# runs with source() OR line by line in RStudio. sink(split = TRUE)
# shows the output in the console and copies it to the .txt file.
OUT_TXT <- "linear_vs_spline_parasitemia_subpatent_output.txt"
while (sink.number() > 0) sink()   # close any sink left open by an earlier, interrupted run
sink(OUT_TXT, split = TRUE)

cat("============================================================\n")
cat("LINEAR vs NATURAL CUBIC SPLINE for the incidence term\n")
cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("ANC file:", anc_file, " (modified",
    format(file.mtime(anc_file), "%Y-%m-%d %H:%M"), ")\n")
cat("HFS file:", hfs_file, " (modified",
    format(file.mtime(hfs_file), "%Y-%m-%d %H:%M"), ")\n")
cat("Spline degrees of freedom tested:", paste(SPLINE_DFS, collapse = ", "), "\n")
cat("============================================================\n")

# ---- 1. Read and clean --------------------------------------------
safe_num    <- function(x) suppressWarnings(as.numeric(as.character(x)))
na_strings  <- c("no data", "No data", "NO DATA", "")

# subpatent_infection may arrive as TRUE/FALSE, 1/0 or Yes/No depending on
# how the analysis-ready file was written, so it is mapped explicitly
# rather than coerced with as.numeric().
as_binary01 <- function(x) {
  v <- str_to_lower(str_trim(as.character(x)))
  out <- rep(NA_integer_, length(v))
  out[v %in% c("1", "true", "t", "yes", "y", "subpatent")] <- 1L
  out[v %in% c("0", "false", "f", "no", "n", "patent")]    <- 0L
  out
}

recode_pregnancy_status <- function(ps) {
  ps <- str_trim(as.character(ps))
  ps <- case_when(
    ps %in% c("multigravida","Multigravida","multi","Multigravidae","multigravidae") ~ "multigravidae",
    ps %in% c("primigravida","Primigravida","primi","Primigravidae","primigravidae") ~ "primigravidae",
    TRUE ~ NA_character_)
  factor(ps, levels = c("primigravidae", "multigravidae"))
}

clean_min <- function(df) {
  df <- df %>% mutate(across(everything(), ~ {
    x <- as.character(.x); x[x %in% na_strings] <- NA; x }))
  inc_cols <- grep("incidence_per_1000", names(df), value = TRUE)
  num_cols <- intersect(c("parasitemia", inc_cols, "age", "preg_week",
                          "prevalence_tdr", AB_OUTCOMES), names(df))
  df %>%
    mutate(across(all_of(num_cols), safe_num),
           across(any_of("subpatent_infection"), as_binary01),
           us_join = as.character(us_join),
           log_parasitemia = ifelse(!is.na(parasitemia) & parasitemia > 0,
                                    log(parasitemia), NA_real_)) %>%
    filter(!is.na(parasitemia)) %>%
    filter(if_all(all_of(inc_cols), ~ is.na(.x) | .x > 0)) %>%
    # preg_week 999 = not recorded (already NA after script 3; kept as
    # belt-and-braces, as in 7a's clean_common())
    mutate(across(any_of("preg_week"), ~ ifelse(.x == 999, NA_real_, .x)),
           # proportion -> percent, as in 7a
           across(any_of("prevalence_tdr"),
                  ~ if (isTRUE(max(.x, na.rm = TRUE) <= 1)) .x * 100 else .x))
}

ANC_raw <- read_csv(anc_file, show_col_types = FALSE, col_types = cols(.default = "c"))
HFS_raw <- read_csv(hfs_file, show_col_types = FALSE, col_types = cols(.default = "c"))

ANC_all <- clean_min(ANC_raw) %>%
  mutate(pregnancy_status = recode_pregnancy_status(pregnancy_status),
         # "Negativo"/"Positivo"/NA from 3. data_cleaning_district.R (3b2)
         # CHANGED (11 Nov 2026): no usable HIV result -> "Desconhecido" (kept), as in 7a
         hiv_result = factor(ifelse(str_trim(as.character(hiv_result)) %in% c("Negativo", "Positivo"),
                                    str_trim(as.character(hiv_result)), "Desconhecido"),
                             levels = c("Negativo", "Positivo", "Desconhecido")))
HFS_clean <- clean_min(HFS_raw) %>% filter(parasitemia > 0)

DIST_CANDIDATES <- c("dist_join", "district", "district.factor")
DIST_COL <- DIST_CANDIDATES[DIST_CANDIDATES %in% names(ANC_all) &
                              DIST_CANDIDATES %in% names(HFS_clean)][1]
cat("\nDistrict column for the nested random effect:",
    ifelse(is.na(DIST_COL), "NONE", DIST_COL), "\n")

# community antibody scores, as in the pipeline
score_cols <- intersect(c("score_cumulative", "score_protection",
                          "score_pregnancy"), names(ANC_all))
comm_scores <- ANC_all %>%
  filter(!is.na(parasitemia), parasitemia == 0) %>%
  group_by(us_join, year) %>%
  filter(n() >= MIN_N_COMM) %>%
  summarise(across(all_of(score_cols), ~ median(.x, na.rm = TRUE),
                   .names = "comm_{.col}"),
            n_community = n(), .groups = "drop") %>%
  mutate(year = as.character(year))
cat("Community score cells (>=", MIN_N_COMM, "uninfected women):",
    nrow(comm_scores), "\n")

attach_comm <- function(df) df %>%
  mutate(year = as.character(year)) %>%
  left_join(comm_scores, by = c("us_join", "year"))

# Community scores above use ALL uninfected women; HIV-unknown women
# are kept in the analytic rows (11 Nov 2026), as in 7a.
ANC_pos <- ANC_all %>% filter(parasitemia > 0, !is.na(pregnancy_status)) %>% attach_comm()
ANC_neg <- ANC_all %>% filter(parasitemia == 0, !is.na(pregnancy_status)) %>% attach_comm()
# Subpatent models exclude 2024, as in 7a: 2024 ANC samples were
# selected on RDT positivity (for NGS). Parasitaemia keeps all years.
SUBPATENT_EXCLUDE_YEARS <- c("2024")
ANC_sub <- ANC_pos %>% filter(!as.character(year) %in% SUBPATENT_EXCLUDE_YEARS) %>%
  mutate(year = if (is.factor(year)) droplevels(year) else year)
cat("Subpatent models: excluding year(s)", paste(SUBPATENT_EXCLUDE_YEARS, collapse = ", "),
    "->", nrow(ANC_sub), "of", nrow(ANC_pos), "infected ANC women kept\n")
cat("HIV result among ANC_pos:\n"); print(table(ANC_pos$hiv_result, useNA = "ifany"))

cat("ANC_pos:", nrow(ANC_pos), " ANC_neg:", nrow(ANC_neg),
    " HFS_clean:", nrow(HFS_clean), "\n")
if ("subpatent_infection" %in% names(ANC_sub))
  cat("Subpatent (1):", sum(ANC_sub$subpatent_infection == 1, na.rm = TRUE),
      " Patent (0):", sum(ANC_sub$subpatent_infection == 0, na.rm = TRUE), "\n")

# ---- 2. Fitters ----------------------------------------------------
# The right-hand side is passed as a string: deparse() splits a long
# formula and ns() calls make these formulas long.
.last_fit_error <- NA_character_   # ADDED: last lmer/glmer error, shown when a model is skipped
fit_lmm <- function(outcome, rhs, df) {
  try_re <- function(re) {
    f <- as.formula(paste(outcome, "~", rhs, "+", re))
    tryCatch(suppressMessages(suppressWarnings(
      lme4::lmer(f, data = df, REML = FALSE,
                 control = lmerControl(optimizer = "bobyqa")))),
      error = function(e) { .last_fit_error <<- conditionMessage(e); NULL })
  }
  m <- NULL
  if (!is.na(DIST_COL) && n_distinct(df[[DIST_COL]], na.rm = TRUE) >= 2)
    m <- try_re(paste0("(1 | ", DIST_COL, "/us_join)"))
  if (is.null(m)) m <- try_re("(1 | us_join)")
  m
}

fit_glmm <- function(outcome, rhs, df) {
  try_re <- function(re) {
    f <- as.formula(paste(outcome, "~", rhs, "+", re))
    tryCatch(suppressMessages(suppressWarnings(
      lme4::glmer(f, data = df, family = binomial,
                  nAGQ = if (isTRUE(GLMER_FAST)) 0L else 1L,
                  control = glmerControl(optimizer = "bobyqa",
                                         optCtrl = list(maxfun = 2e5))))),
      error = function(e) { .last_fit_error <<- conditionMessage(e); NULL })
  }
  m <- NULL
  if (!is.na(DIST_COL) && n_distinct(df[[DIST_COL]], na.rm = TRUE) >= 2)
    m <- try_re(paste0("(1 | ", DIST_COL, "/us_join)"))
  if (is.null(m)) m <- try_re("(1 | us_join)")
  m
}

re_label <- function(m) {
  if (is.null(m)) return(NA_character_)
  paste(names(lme4::ranef(m)), collapse = " + ")
}

# ---- 3. One comparison ---------------------------------------------
# Builds the complete-case dataset once, then fits linear and each
# spline on exactly those rows.
compare_one <- function(outcome, metric, data, covars, extra_terms,
                        label_outcome, label_population, label_adjust,
                        binomial = FALSE) {
  
  # ADDED: every skip is now reported, so a block that returns nothing
  # says why instead of disappearing silently.
  skip <- function(why) {
    cat("  SKIPPED:", paste(label_outcome, "|", label_population, "|", label_adjust, "|", metric), "--", why, "\n")
    NULL
  }
  if (!outcome %in% names(data)) return(skip(paste("column", outcome, "not found")))
  if (!metric %in% names(data))  return(skip(paste("column", metric, "not found")))
  covars <- setdiff(intersect(covars, names(data)), c(outcome, metric))
  # RDT prevalence is adjusted for year like every other transmission metric (see 7a).
  needed <- unique(c(outcome, metric, covars, extra_terms, "us_join",
                     if (!is.na(DIST_COL)) DIST_COL))
  needed <- intersect(needed, names(data))
  
  df <- data %>%
    select(all_of(needed)) %>%
    mutate(across(any_of(FACTOR_COLS), factor)) %>%
    filter(if_all(everything(), ~ !is.na(.x))) %>%
    filter(is.finite(.data[[metric]]))
  if (!binomial) df <- df %>% filter(is.finite(.data[[outcome]]))
  
  # ADDED: drop covariates with a single level in these rows (e.g. a
  # year or HIV group absent from one gravidity subset). lmer/glmer
  # stop with a "contrasts" error on them, which tryCatch turned into a
  # silently skipped model.
  one_level <- covars[vapply(covars, function(v) n_distinct(df[[v]]) < 2, logical(1))]
  if (length(one_level) > 0) {
    cat("  NOTE:", paste(label_outcome, "|", label_population, "|", label_adjust, "|", metric), "-- dropped single-level covariate(s):",
        paste(one_level, collapse = ", "), "\n")
    covars <- setdiff(covars, one_level)
  }
  extra_terms <- extra_terms[vapply(extra_terms, function(v) n_distinct(df[[v]]) >= 2, logical(1))]
  
  if (nrow(df) < 30) return(skip(paste0("only ", nrow(df), " complete rows")))
  if (binomial && n_distinct(df[[outcome]]) < 2) return(skip("outcome has a single value"))
  n_distinct_x <- n_distinct(df[[metric]])
  
  rhs_of <- function(term) paste(c(term, covars, extra_terms), collapse = " + ")
  fitter <- if (binomial) fit_glmm else fit_lmm
  
  # ADDED: progress line per fit, so a long run is visibly moving.
  t0 <- Sys.time()
  cat(format(t0, "%H:%M:%S"), " fitting ", label_outcome, " | ", label_population,
      " | ", label_adjust, " | ", metric, " (n = ", nrow(df), ") linear ... ", sep = "")
  flush.console()
  m_lin <- fitter(outcome, rhs_of(metric), df)
  cat(round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n", sep = "")
  if (is.null(m_lin)) return(skip(paste0("linear model failed to fit (n = ", nrow(df), "): ", .last_fit_error)))
  aic_lin <- AIC(m_lin)
  ll_lin  <- as.numeric(logLik(m_lin))
  df_lin  <- attr(logLik(m_lin), "df")
  
  rows <- tibble(
    outcome      = label_outcome,
    population   = label_population,
    adjustment   = label_adjust,
    metric       = metric,
    n            = nrow(df),
    n_distinct_x = n_distinct_x,
    random_effects = re_label(m_lin),
    term         = "linear",
    spline_df    = 1L,
    k_params     = df_lin,
    logLik       = ll_lin,
    AIC          = aic_lin,
    delta_AIC_vs_linear = 0,
    LRT_vs_linear_p     = NA_real_,
    converged    = TRUE)
  
  for (k in SPLINE_DFS) {
    if (n_distinct_x < MIN_DISTINCT_X || n_distinct_x <= k + 1) next
    term <- paste0("splines::ns(", metric, ", df = ", k, ")")
    t1 <- Sys.time()
    cat("           ns(df=", k, ") ... ", sep = ""); flush.console()
    m_s  <- fitter(outcome, rhs_of(term), df)
    cat(round(as.numeric(difftime(Sys.time(), t1, units = "secs")), 1), "s\n", sep = "")
    if (is.null(m_s)) {
      rows <- bind_rows(rows, tibble(
        outcome = label_outcome, population = label_population,
        adjustment = label_adjust, metric = metric, n = nrow(df),
        n_distinct_x = n_distinct_x, random_effects = re_label(m_lin),
        term = paste0("ns(df=", k, ")"), spline_df = as.integer(k),
        k_params = NA_integer_, logLik = NA_real_, AIC = NA_real_,
        delta_AIC_vs_linear = NA_real_, LRT_vs_linear_p = NA_real_,
        converged = FALSE))
      next
    }
    ll_s  <- as.numeric(logLik(m_s))
    df_s  <- attr(logLik(m_s), "df")
    ddf   <- df_s - df_lin
    lr    <- 2 * (ll_s - ll_lin)
    p_lrt <- if (is.na(ddf) || ddf <= 0 || !is.finite(lr) || lr < 0) NA_real_ else
      pchisq(lr, ddf, lower.tail = FALSE)
    rows <- bind_rows(rows, tibble(
      outcome = label_outcome, population = label_population,
      adjustment = label_adjust, metric = metric, n = nrow(df),
      n_distinct_x = n_distinct_x, random_effects = re_label(m_s),
      term = paste0("ns(df=", k, ")"), spline_df = as.integer(k),
      k_params = df_s, logLik = ll_s, AIC = AIC(m_s),
      delta_AIC_vs_linear = AIC(m_s) - aic_lin,
      LRT_vs_linear_p = p_lrt, converged = TRUE))
  }
  rows
}

# ---- 4. The model inventory ----------------------------------------
# Each entry mirrors one row block of Supplementary Tables 1 and 2.
jobs <- list()
add_job <- function(...) jobs[[length(jobs) + 1]] <<- list(...)

# parasite density, ANC pooled
add_job(outcome = "log_parasitemia", data = "ANC_pos",
        covars = anc_covars_base, extra = "pregnancy_status",
        lab_out = "Parasite density", lab_pop = "ANC1 (pooled)",
        lab_adj = "Unadjusted", binomial = FALSE)
add_job(outcome = "log_parasitemia", data = "ANC_pos",
        covars = c(anc_covars_base, comm_cols_anc), extra = "pregnancy_status",
        lab_out = "Parasite density", lab_pop = "ANC1 (pooled)",
        lab_adj = "With immunity adjustment", binomial = FALSE)

# parasite density, HFS
add_job(outcome = "log_parasitemia", data = "HFS_clean",
        covars = hfs_covars_base, extra = character(0),
        lab_out = "Parasite density", lab_pop = "HFS",
        lab_adj = "Unadjusted", binomial = FALSE)
add_job(outcome = "log_parasitemia", data = "HFS_clean",
        covars = c(hfs_covars_base, hfs_immun_cols), extra = character(0),
        lab_out = "Parasite density", lab_pop = "HFS",
        lab_adj = "With immunity adjustment", binomial = FALSE)

# subpatent infection, ANC pooled (pregnancy_status as a main effect)
add_job(outcome = "subpatent_infection", data = "ANC_sub",
        covars = anc_covars_base, extra = "pregnancy_status",
        lab_out = "Subpatent infection", lab_pop = "ANC1 (pooled)",
        lab_adj = "Unadjusted", binomial = TRUE)
add_job(outcome = "subpatent_infection", data = "ANC_sub",
        covars = c(anc_covars_base, comm_cols_anc), extra = "pregnancy_status",
        lab_out = "Subpatent infection", lab_pop = "ANC1 (pooled)",
        lab_adj = "With immunity adjustment", binomial = TRUE)
# No HFS subpatent model: RDT-negative HFS records are excluded upstream,
# so subpatent infection is not defined in HFS.

cat("\nRUN_GRAVIDITY_BLOCK:", RUN_GRAVIDITY_BLOCK,
    " RUN_SUBPATENT_BY_GRAVIDITY:", RUN_SUBPATENT_BY_GRAVIDITY,
    " INCLUDE_PREVALENCE:", INCLUDE_PREVALENCE, "\n")

datasets <- list(ANC_pos = ANC_pos, ANC_sub = ANC_sub, ANC_neg = ANC_neg, HFS_clean = HFS_clean)

cat("\nModels in the inventory:", length(jobs),
    "x", length(METRICS), "metrics\n")

res <- map_dfr(jobs, function(j) {
  map_dfr(METRICS, function(mt) {
    compare_one(outcome = j$outcome, metric = mt, data = datasets[[j$data]],
                covars = j$covars, extra_terms = j$extra,
                label_outcome = j$lab_out, label_population = j$lab_pop,
                label_adjust = j$lab_adj, binomial = j$binomial)
  })
})

# ---- 5. Block 2: density within each gravidity group ---------------
cat("\n--- Block 2: parasite density within each gravidity group ---\n")
res2 <- if (!RUN_GRAVIDITY_BLOCK) {
  cat("skipped (RUN_GRAVIDITY_BLOCK = FALSE)\n"); NULL
} else map_dfr(c("primigravidae", "multigravidae"), function(g) {
  dsub <- ANC_pos %>% filter(as.character(pregnancy_status) == g)
  map_dfr(METRICS, function(mt) {
    bind_rows(
      compare_one("log_parasitemia", mt, dsub, anc_covars_base, character(0),
                  "Parasite density", paste("ANC1", g), "Unadjusted"),
      compare_one("log_parasitemia", mt, dsub,
                  c(anc_covars_base, comm_cols_anc), character(0),
                  "Parasite density", paste("ANC1", g),
                  "With immunity adjustment"))
  })
})

cat("\n--- Block 3: subpatent infection within each gravidity group ---\n")
res3 <- if (!RUN_SUBPATENT_BY_GRAVIDITY) {
  cat("skipped (RUN_SUBPATENT_BY_GRAVIDITY = FALSE)\n"); NULL
} else map_dfr(c("primigravidae", "multigravidae"), function(g) {
  dsub <- ANC_sub %>% filter(as.character(pregnancy_status) == g)
  map_dfr(METRICS, function(mt) {
    bind_rows(
      compare_one("subpatent_infection", mt, dsub, anc_covars_base, character(0),
                  "Subpatent infection", paste("ANC1", g), "Unadjusted",
                  binomial = TRUE),
      compare_one("subpatent_infection", mt, dsub,
                  c(anc_covars_base, comm_cols_anc), character(0),
                  "Subpatent infection", paste("ANC1", g),
                  "With immunity adjustment", binomial = TRUE))
  })
})

res_all <- bind_rows(res, res2, res3)

# ---- 6. Summary ----------------------------------------------------
fmt <- function(x, d = 1) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))

cat("\n============================================================\n")
cat("PER-MODEL AIC (lower is better)\n")
cat("============================================================\n")
res_all %>%
  group_by(outcome, population, adjustment, metric) %>%
  group_walk(function(g, k) {
    cat("\n", k$outcome, " | ", k$population, " | ", k$adjustment,
        " | ", k$metric, "  (n = ", g$n[1], ", ",
        g$n_distinct_x[1], " distinct values of x)\n", sep = "")
    for (i in seq_len(nrow(g)))
      cat("   ", formatC(g$term[i], width = -10), " AIC ", fmt(g$AIC[i], 2),
          "   dAIC ", fmt(g$delta_AIC_vs_linear[i], 2),
          "   LRT p ",
          ifelse(is.na(g$LRT_vs_linear_p[i]), "-",
                 formatC(g$LRT_vs_linear_p[i], format = "g", digits = 3)),
          ifelse(isFALSE(g$converged[i]), "   [did not fit]", ""), "\n", sep = "")
  })

best <- res_all %>%
  filter(!is.na(AIC)) %>%
  group_by(outcome, population, adjustment, metric) %>%
  summarise(n = first(n),
            aic_linear = AIC[term == "linear"][1],
            best_term  = term[which.min(AIC)],
            best_AIC   = min(AIC),
            gain       = aic_linear - min(AIC),
            best_LRT_p = LRT_vs_linear_p[which.min(AIC)],
            .groups = "drop") %>%
  mutate(verdict = case_when(
    best_term == "linear" ~ "linear",
    gain > 2              ~ "spline better (dAIC > 2)",
    TRUE                  ~ "no material difference (dAIC <= 2)"))

cat("\n============================================================\n")
cat("VERDICT PER MODEL\n")
cat("A spline is treated as preferred only when it improves AIC by\n")
cat("more than 2 points, the usual threshold for a difference worth\n")
cat("acting on. 'gain' is AIC(linear) - AIC(best).\n")
cat("============================================================\n")
print(as.data.frame(best %>%
                      mutate(aic_linear = round(aic_linear, 2), best_AIC = round(best_AIC, 2),
                             gain = round(gain, 2),
                             best_LRT_p = ifelse(is.na(best_LRT_p), NA,
                                                 signif(best_LRT_p, 3)))), row.names = FALSE)

cat("\n--- Counts ---\n")
print(table(best$verdict))
cat("\n--- Counts by outcome and population ---\n")
print(with(best, table(paste(outcome, population, sep = " | "), verdict)))

flag <- best %>% filter(verdict == "spline better (dAIC > 2)")
cat("\n============================================================\n")
if (nrow(flag) == 0) {
  cat("No model is improved by more than 2 AIC points by a spline.\n")
  cat("The linear incidence term is adequate throughout.\n")
} else {
  cat("Models where a spline improves AIC by more than 2 points:\n")
  print(as.data.frame(flag %>% mutate(gain = round(gain, 2))), row.names = FALSE)
  cat("\nThese are the ones to look at before claiming linearity.\n")
}
cat("============================================================\n")

# AICs are only comparable when the linear and the spline fit landed on the
# same random-effects structure. Flag any model where they did not.
re_mismatch <- res_all %>%
  group_by(outcome, population, adjustment, metric) %>%
  filter(n_distinct(random_effects) > 1) %>%
  ungroup()
cat("\n--- Random-effects structure check ---\n")
if (nrow(re_mismatch) == 0) {
  cat("Every linear and spline fit within a model used the same random-effects\n")
  cat("structure, so the AICs are directly comparable.\n")
} else {
  cat("The structure differed between fits in the models below. Their AICs\n")
  cat("are NOT comparable and the verdict for them should be ignored.\n")
  print(as.data.frame(re_mismatch %>%
                        select(outcome, population, adjustment, metric, term, random_effects, AIC)),
        row.names = FALSE)
}

write_csv(res_all, "linear_vs_spline_parasitemia_subpatent.csv")
cat("\nWritten: linear_vs_spline_parasitemia_subpatent.csv  (", nrow(res_all), " rows)\n", sep = "")

sink()

cat("\nWritten:", OUT_TXT, "\n")
