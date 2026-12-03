# ============================================================
# 16. Antibody scores vs parasite density (reviewer round 2, 26 Nov 2026)
#
# Question: how is each composite antibody score associated with parasite
#   density in infected participants? Used only to help interpret what each
#   score captures (cumulative exposure, recent exposure, protection,
#   pregnancy-specific). One model per score.
#
# Specification copied from 7a (v10.23, bed-net removed, 20 Nov 2026):
#   outcome   log(parasitemia), infected participants only
#             (ANC_pos: ANC1 women with parasitemia > 0; HFS_clean: HFS > 0)
#   covariates ANC: Season, hiv_result (Negativo ref, Desconhecido kept),
#                   age, preg_week, year + pregnancy_status
#              HFS: Season, age, year
#   random effects (1 | dist_join/us_join), fallback (1 | us_join), then lm
#   CHANGED 26 Nov 2026: every model is ALSO fitted as plain lm() without
#   random effects, on the same rows; tables show both side by side and the
#   log lists any FDR-significant finding or direction that changes.
#   ML fit (REML = FALSE), bobyqa, Wald 95% CI
#   gravidity  score x pregnancy_status LRT in ANC; stratified estimates
#              (emtrends) are added when p < 0.05, as in 7a's adaptive rule
#   FDR        Benjamini-Hochberg across scores, within dataset x model set x
#              group (same grouping as apply_fdr() in 7a)
#
# Model sets:
#   A  score + base covariates                     (main, one model per score)
#   B  score x annual incidence interaction        (CHANGED 26 Nov 2026: was
#      incidence as a main effect). Does the score-density association differ
#      by transmission? LRT of A + incidence vs A + incidence + score:incidence
#      (1 df, same random effects, ML). When P < 0.05 the score's effect is
#      estimated (emtrends) at low and high transmission = 25th and 75th
#      percentile of annual incidence in the analytic sample, mirroring how
#      7a reports the gravidity interaction.
#   (Mutually adjusted model removed 26 Nov 2026: in HFS the cumulative and
#    protection scores were too collinear for separate estimates to be
#    interpretable.)
#
# The pregnancy-specific score exists only in ANC1 women, so it is fitted in
# ANC only; HFS uses whichever of cumulative, recent and protection exist.
#
# Effects: % change in parasite density per 1-unit increase in the score
#   (scores are z-scores, so ~ per 1 SD), and per 1 SD of the score in the
#   analytic sample, as a check.
#
# Inputs : same *_clean_analysis_ready.csv files as 7a
# Outputs: antibody_scores_vs_parasitemia_results.csv     (all rows)
#          antibody_scores_vs_parasitemia_table.csv       (Table 1: model A)
#          antibody_scores_vs_parasitemia_transmission_table.csv (Table 2: model B)
#          antibody_scores_vs_parasitemia_interactions.csv (gravidity LRT)
#          antibody_scores_vs_age_table.csv / _results.csv (Section 3: age)
#          antibody_scores_vs_parasitemia_output.txt      (console log)
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})

anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"

sink("antibody_scores_vs_parasitemia_output.txt", split = TRUE)

score_pretty <- c(score_cumulative = "Cumulative-exposure score",
                  score_recent     = "Recent-exposure score",
                  score_protection = "Protection-associated score",
                  score_pregnancy  = "Pregnancy-specific score")
TRANSMISSION_VAR <- "annual_incidence_per_1000"

# ============================================================
# HELPERS (copied from 7a so the specification is identical)
# ============================================================

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

format_p <- function(p) case_when(is.na(p) ~ "NA",
                                  p < 0.001 ~ "<0.001",
                                  TRUE ~ sprintf("%.3f", p))

recode_pregnancy_status <- function(pregnancy_status) {
  ps <- str_trim(as.character(pregnancy_status))
  ps <- case_when(
    ps %in% c("multigravida","Multigravida","multi",
              "Multigravidae","multigravidae") ~ "multigravidae",
    ps %in% c("primigravida","Primigravida","primi",
              "Primigravidae","primigravidae") ~ "primigravidae",
    TRUE ~ NA_character_)
  factor(ps, levels = c("primigravidae","multigravidae"))
}

clean_common <- function(df) {
  df <- df %>%
    mutate(across(everything(), ~ {
      x <- as.character(.x)
      x[x %in% c("no data","No data","NO DATA","")] <- NA_character_
      x
    }))
  if ("us_join" %in% names(df)) df$us_join <- as.character(df$us_join)
  if ("preg_week" %in% names(df))
    df <- df %>% mutate(preg_week = as.character(preg_week),
                        preg_week = ifelse(preg_week %in% c("999","no data","No data","NO DATA",""),
                                           NA, preg_week))
  numeric_candidates <- c("parasitemia","age","preg_week", names(score_pretty),
                          grep("incidence_per_1000", names(df), value = TRUE))
  df <- df %>% mutate(across(all_of(intersect(numeric_candidates, names(df))), safe_num))
  factor_candidates <- c("year","Season","hiv_result","district","district.factor")
  df <- df %>% mutate(across(all_of(intersect(factor_candidates, names(df))), factor))
  if ("hiv_result" %in% names(df))
    df$hiv_result <- factor(
      ifelse(as.character(df$hiv_result) %in% c("Negativo","Positivo"),
             as.character(df$hiv_result), "Desconhecido"),
      levels = c("Negativo","Positivo","Desconhecido"))
  if (!"district" %in% names(df) && "district.factor" %in% names(df))
    df$district <- df$district.factor
  if ("pregnancy_status" %in% names(df))
    df$pregnancy_status <- recode_pregnancy_status(df$pregnancy_status)
  df %>% mutate(log_parasitemia = ifelse(!is.na(parasitemia) & parasitemia > 0,
                                         log(parasitemia), NA_real_))
}

use_us_re <- function(df) "us_join" %in% names(df) &&
  n_distinct(df$us_join[!is.na(df$us_join)]) >= 2

re_group_vars <- function(re_term) all.vars(as.formula(paste("~", re_term)))

re_label <- function(model) {
  if (is.null(model)) return(NA_character_)
  if (!inherits(model, "merMod")) return("none (lm fallback)")
  bars <- lme4::findbars(formula(model))
  lab  <- paste0("(", vapply(bars, function(b) paste(deparse(b), collapse = ""), ""), ")",
                 collapse = " + ")
  if (grepl("us_join:", lab, fixed = TRUE))
    lab <- paste0("(1 | ", sub(".*us_join:([^) ]+).*", "\\1", lab), "/us_join)")
  lab
}

fit_mixed_lm <- function(formula_fixed, df, re_term = "(1 | us_join)") {
  if (!use_us_re(df))
    return(tryCatch(lm(formula_fixed, data = df), error = function(e) NULL))
  fit_re <- function(re) {
    grp <- setdiff(re_group_vars(re), "us_join")
    if (length(grp) > 0 && any(vapply(grp, function(g) !g %in% names(df) ||
                                      n_distinct(df[[g]], na.rm = TRUE) < 2, logical(1))))
      return(NULL)
    rhs <- paste(paste(deparse(formula_fixed[[3]]), collapse = " "), "+", re)
    f   <- as.formula(paste(paste(deparse(formula_fixed[[2]]), collapse = " "), "~", rhs))
    tryCatch(suppressMessages(suppressWarnings(
      lmerTest::lmer(f, data = df, REML = FALSE, control = lmerControl(optimizer = "bobyqa")))),
      error = function(e) NULL)
  }
  m <- fit_re(re_term)
  if (is.null(m) && re_term != "(1 | us_join)") m <- fit_re("(1 | us_join)")
  if (is.null(m)) tryCatch(lm(formula_fixed, data = df), error = function(e) NULL) else m
}

tidy_fixed <- function(model, term_name) {
  if (is.null(model)) return(NULL)
  if (inherits(model, "merMod")) {
    ct <- as.data.frame(summary(model)$coefficients)
    if (!term_name %in% rownames(ct)) return(NULL)
    row <- ct[term_name, , drop = FALSE]
    pv  <- if ("Pr(>|t|)" %in% names(row)) row[["Pr(>|t|)"]] else row[["Pr(>|z|)"]]
    ci  <- tryCatch(confint(model, parm = term_name, method = "Wald"),
                    error = function(e) matrix(c(NA_real_, NA_real_), nrow = 1))
    tibble(estimate = row[["Estimate"]], std.error = row[["Std. Error"]],
           p.value = pv, conf.low = ci[1], conf.high = ci[2])
  } else {
    ct <- summary(model)$coefficients
    if (!term_name %in% rownames(ct)) return(NULL)
    ci <- confint.default(model, parm = term_name)
    tibble(estimate = ct[term_name, 1], std.error = ct[term_name, 2],
           p.value = ct[term_name, 4], conf.low = ci[1], conf.high = ci[2])
  }
}

# ============================================================
# DATA (same filters as 7a)
# ============================================================

ANC_clean_all <- clean_common(read_csv(anc_file, show_col_types = FALSE)) %>%
  filter(!is.na(parasitemia)) %>%
  filter(if_all(all_of(grep("incidence_per_1000", names(.), value = TRUE)),
                ~ is.na(.x) | .x > 0))
HFS_clean <- clean_common(read_csv(hfs_file, show_col_types = FALSE)) %>%
  filter(!is.na(parasitemia), parasitemia > 0) %>%
  filter(if_all(all_of(grep("incidence_per_1000", names(.), value = TRUE)),
                ~ is.na(.x) | .x > 0))
ANC_pos <- ANC_clean_all %>% filter(parasitemia > 0, !is.na(pregnancy_status))

RE_DISTRICT_CANDIDATES <- c("dist_join","district","district.factor")
RE_DISTRICT_COL <- RE_DISTRICT_CANDIDATES[RE_DISTRICT_CANDIDATES %in% names(ANC_pos) &
                                            RE_DISTRICT_CANDIDATES %in% names(HFS_clean)][1]
RE_TERM <- if (is.na(RE_DISTRICT_COL)) "(1 | us_join)" else paste0("(1 | ", RE_DISTRICT_COL, "/us_join)")
cat("Random effects requested:", RE_TERM, "\n")

# ADDED 26 Nov 2026: every model is fitted twice, with the random effects
# above ("mixed", as in 7a) and as plain lm() without random effects ("lm").
# Both versions use exactly the same rows (rows missing district/facility are
# dropped in both), so differences come only from the clustering structure.
RE_MODE <- "mixed"
fit_model <- function(f, df) {
  if (identical(RE_MODE, "lm")) tryCatch(lm(f, data = df), error = function(e) NULL)
  else fit_mixed_lm(f, df, RE_TERM)
}
spec_label <- c(mixed = "Mixed model (district/facility RE)", lm = "Linear model (no RE)")
cat("ANC_pos:", nrow(ANC_pos), " HFS_clean:", nrow(HFS_clean), "\n\n")

anc_covars_base <- c("Season","hiv_result","age","preg_week","year")
hfs_covars_base <- c("Season","age","year")

anc_scores <- intersect(names(score_pretty), names(ANC_pos))
hfs_scores <- intersect(setdiff(names(score_pretty), "score_pregnancy"), names(HFS_clean))
cat("ANC scores:", paste(anc_scores, collapse = ", "), "\n")
cat("HFS scores:", paste(hfs_scores, collapse = ", "), "\n\n")

# ============================================================
# MODEL FITTING
# ============================================================

# Complete-case analytic frame for a given set of predictors
prep_df <- function(data, preds, covars, anc) {
  vars <- unique(c("log_parasitemia", preds, if (anc) "pregnancy_status",
                   covars, re_group_vars(RE_TERM)))
  data %>% select(any_of(vars)) %>%
    filter(if_all(any_of(vars), ~ !is.na(.x))) %>%
    filter(if_all(all_of(preds), is.finite))
}

result_row <- function(dataset, model_set, score, group, n, sd_score, est, model) {
  if (is.null(est)) est <- tibble(estimate = NA_real_, std.error = NA_real_,
                                  p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  bind_cols(tibble(dataset = dataset, model_set = model_set, score = score,
                   score_label = unname(score_pretty[score]), model_group = group,
                   n = n, sd_score = sd_score), est,
            tibble(random_effects = re_label(model)))
}

# One model per score (model sets A and B); ANC also gets the gravidity LRT
fit_one_score <- function(data, dataset, score, covars, model_set) {
  anc <- dataset == "ANC"
  df  <- prep_df(data, score, covars, anc)
  if (nrow(df) < 20) return(list(res = result_row(dataset, model_set, score, "pooled",
                                                  nrow(df), NA, NULL, NULL), int = NULL))
  sd_s <- sd(df[[score]])
  rhs_add <- unique(c(score, if (anc) "pregnancy_status", covars))
  m_add <- fit_model(as.formula(paste("log_parasitemia ~", paste(rhs_add, collapse = " + "))), df)
  res <- result_row(dataset, model_set, score, if (anc) "ANC (pooled)" else "HFS",
                    nrow(df), sd_s, tidy_fixed(m_add, score), m_add)
  int <- NULL
  if (anc && n_distinct(df$pregnancy_status) == 2) {
    rhs_int <- unique(c(paste0(score, " * pregnancy_status"), covars))
    m_int <- fit_model(as.formula(paste("log_parasitemia ~", paste(rhs_int, collapse = " + "))), df)
    p_int <- NA_real_
    same_mixed <- inherits(m_add, "merMod") && inherits(m_int, "merMod") &&
      identical(re_label(m_add), re_label(m_int))
    both_lm    <- !is.null(m_add) && !is.null(m_int) &&
      !inherits(m_add, "merMod") && !inherits(m_int, "merMod")
    if (same_mixed || both_lm) {   # ML likelihood-ratio test in both specs
      lrt   <- max(0, 2 * (as.numeric(logLik(m_int)) - as.numeric(logLik(m_add))))
      p_int <- pchisq(lrt, df = 1, lower.tail = FALSE)
    } else if (!is.null(m_add) && !is.null(m_int)) {
      p_int <- tryCatch(anova(lm(formula(paste("log_parasitemia ~", paste(rhs_add, collapse = " + "))), df),
                              lm(formula(paste("log_parasitemia ~", paste(rhs_int, collapse = " + "))), df))[2, "Pr(>F)"],
                        error = function(e) NA_real_)
    }
    int <- tibble(dataset = dataset, model_set = model_set, score = score, n = nrow(df),
                  interaction_p = p_int, interaction_sig = !is.na(p_int) & p_int < 0.05)
    if (isTRUE(int$interaction_sig) && !is.null(m_int)) {
      tr <- tryCatch(summary(emtrends(m_int, specs = "pregnancy_status", var = score),
                             infer = c(TRUE, TRUE)) %>% as_tibble(), error = function(e) NULL)
      if (!is.null(tr)) {
        lcl <- intersect(c("lower.CL","asymp.LCL"), names(tr))[1]
        ucl <- intersect(c("upper.CL","asymp.UCL"), names(tr))[1]
        strat <- map_dfr(seq_len(nrow(tr)), function(i) result_row(
          dataset, model_set, score, paste0("ANC ", tr$pregnancy_status[i]),
          sum(df$pregnancy_status == tr$pregnancy_status[i]), sd_s,
          tibble(estimate = tr[[paste0(score, ".trend")]][i], std.error = tr$SE[i],
                 p.value = tr$p.value[i], conf.low = tr[[lcl]][i], conf.high = tr[[ucl]][i]),
          m_int))
        res <- bind_rows(res, strat)
      }
    }
  }
  list(res = res, int = int)
}

# Model set B: score x annual incidence (does the association differ by transmission?)
fit_score_x_transmission <- function(data, dataset, score, covars, inc = TRANSMISSION_VAR) {
  anc <- dataset == "ANC"
  df  <- prep_df(data, c(score, inc), covars, anc)
  int_term <- paste0(score, ":", inc)
  blank <- tibble(dataset = dataset, score = score, score_label = unname(score_pretty[score]),
                  n = nrow(df), inc_low = NA_real_, inc_high = NA_real_,
                  interaction_beta_per10 = NA_real_, interaction_LRT = NA_real_,
                  interaction_p = NA_real_, interaction_sig = NA,
                  est_low = NA_real_, low_l = NA_real_, low_h = NA_real_, p_low = NA_real_,
                  est_high = NA_real_, high_l = NA_real_, high_h = NA_real_, p_high = NA_real_,
                  random_effects = NA_character_)
  if (nrow(df) < 20) return(blank)
  rhs_add <- unique(c(score, inc, if (anc) "pregnancy_status", covars))
  f_add <- as.formula(paste("log_parasitemia ~", paste(rhs_add, collapse = " + ")))
  f_int <- as.formula(paste("log_parasitemia ~", paste(c(rhs_add, int_term), collapse = " + ")))
  m_add <- fit_model(f_add, df)
  m_int <- fit_model(f_int, df)
  if (is.null(m_add) || is.null(m_int)) return(blank)
  # both models must use the same random-effects structure for the LRT
  if (!identical(re_label(m_add), re_label(m_int))) {
    m_add <- lm(f_add, data = df); m_int <- lm(f_int, data = df)
  }
  lrt <- max(0, 2 * (as.numeric(logLik(m_int)) - as.numeric(logLik(m_add))))
  p_int <- pchisq(lrt, df = 1, lower.tail = FALSE)
  ib  <- tidy_fixed(m_int, int_term)
  q   <- unname(quantile(df[[inc]], c(0.25, 0.75)))
  tr  <- tryCatch(summary(emtrends(m_int, specs = as.formula(paste("~", inc)), var = score,
                                   at = setNames(list(q), inc)),
                          infer = c(TRUE, TRUE)) %>% as_tibble(),
                  error = function(e) NULL)
  out <- blank %>% mutate(inc_low = q[1], inc_high = q[2],
                          interaction_beta_per10 = if (is.null(ib)) NA_real_ else ib$estimate * 10,
                          interaction_LRT = lrt, interaction_p = p_int,
                          interaction_sig = !is.na(p_int) & p_int < 0.05,
                          random_effects = re_label(m_int))
  if (!is.null(tr) && nrow(tr) == 2) {
    b   <- tr[[paste0(score, ".trend")]]
    lcl <- tr[[intersect(c("lower.CL","asymp.LCL"), names(tr))[1]]]
    ucl <- tr[[intersect(c("upper.CL","asymp.UCL"), names(tr))[1]]]
    pct <- function(x) (exp(x) - 1) * 100
    out <- out %>% mutate(est_low  = pct(b[1]), low_l  = pct(lcl[1]), low_h  = pct(ucl[1]),
                          p_low  = tr$p.value[1],
                          est_high = pct(b[2]), high_l = pct(lcl[2]), high_h = pct(ucl[2]),
                          p_high = tr$p.value[2])
  }
  out
}

run_all <- function(mode) {
  RE_MODE <<- mode
  fits <- c(map(anc_scores, ~ fit_one_score(ANC_pos,   "ANC", .x, anc_covars_base, "A: base covariates")),
            map(hfs_scores, ~ fit_one_score(HFS_clean, "HFS", .x, hfs_covars_base, "A: base covariates")))
  results <- bind_rows(map(fits, "res")) %>%
    group_by(dataset, model_set, model_group) %>%
    mutate(p.value.fdr = p.adjust(p.value, method = "BH")) %>%
    ungroup()
  transmission <- bind_rows(
    map_dfr(anc_scores, ~ fit_score_x_transmission(ANC_pos,   "ANC", .x, anc_covars_base)),
    map_dfr(hfs_scores, ~ fit_score_x_transmission(HFS_clean, "HFS", .x, hfs_covars_base)))
  list(results      = results %>% mutate(spec = mode),
       interactions = bind_rows(map(fits, "int")) %>% mutate(spec = mode),
       transmission = transmission %>% mutate(spec = mode))
}

runs <- map(c("mixed", "lm"), run_all)
RE_MODE <- "mixed"

results <- map_dfr(runs, "results") %>%
  mutate(pct_change_per_unit = (exp(estimate) - 1) * 100,
         pct_low_per_unit    = (exp(conf.low) - 1) * 100,
         pct_high_per_unit   = (exp(conf.high) - 1) * 100,
         pct_change_per_SD   = (exp(estimate * sd_score) - 1) * 100,
         pct_low_per_SD      = (exp(conf.low * sd_score) - 1) * 100,
         pct_high_per_SD     = (exp(conf.high * sd_score) - 1) * 100) %>%
  arrange(dataset, match(score, names(score_pretty)), model_group, spec)
interactions <- map_dfr(runs, "interactions")
transmission <- map_dfr(runs, "transmission")

write_csv(results,      "antibody_scores_vs_parasitemia_results.csv")
write_csv(interactions, "antibody_scores_vs_parasitemia_interactions.csv")
write_csv(transmission, "antibody_scores_vs_parasitemia_transmission_results.csv")

fmt_eff <- function(e, l, h) ifelse(is.na(e), "", sprintf("%+.1f%% (%+.1f to %+.1f)", e, l, h))

# Table 1: mixed and lm side by side. Gravidity-stratified rows appear when the
# score x gravidity LRT is significant in EITHER specification; the stratified
# estimates for the other specification are filled in from its own fit only if
# its LRT was also significant (otherwise blank, as in 7a's adaptive rule).
t1_long <- results %>%
  left_join(interactions %>% select(dataset, score, spec, gravidity_int_p = interaction_p),
            by = c("dataset","score","spec")) %>%
  transmute(Population = dataset, Score = score_label, Group = model_group, spec,
            N = n,
            eff = fmt_eff(pct_change_per_unit, pct_low_per_unit, pct_high_per_unit),
            P = format_p(p.value), `FDR P` = format_p(p.value.fdr),
            `Gravidity P` = ifelse(dataset == "ANC", format_p(gravidity_int_p), ""),
            RE = random_effects)
table1 <- t1_long %>%
  pivot_wider(id_cols = c(Population, Score, Group),
              names_from = spec, values_from = c(N, eff, P, `FDR P`, `Gravidity P`),
              names_glue = "{.value} [{spec}]") %>%
  select(Population, Score, Group, `N [mixed]`,
         `eff [mixed]`, `P [mixed]`, `FDR P [mixed]`, `Gravidity P [mixed]`,
         `eff [lm]`, `P [lm]`, `FDR P [lm]`, `Gravidity P [lm]`) %>%
  rename(N = `N [mixed]`,
         `% change per unit, mixed (95% CI)` = `eff [mixed]`,
         `% change per unit, lm (95% CI)`    = `eff [lm]`)
write_csv(table1, "antibody_scores_vs_parasitemia_table.csv")

# Table 2: score x incidence, both specifications side by side
table2 <- transmission %>%
  transmute(Population = dataset, Score = score_label, N = n, spec,
            int_p = format_p(interaction_p),
            low  = ifelse(interaction_sig %in% TRUE,
                          paste0(fmt_eff(est_low, low_l, low_h), " at ", round(inc_low), "/1,000"), ""),
            high = ifelse(interaction_sig %in% TRUE,
                          paste0(fmt_eff(est_high, high_l, high_h), " at ", round(inc_high), "/1,000"), "")) %>%
  pivot_wider(id_cols = c(Population, Score, N), names_from = spec,
              values_from = c(int_p, low, high), names_glue = "{.value} [{spec}]") %>%
  rename(`Score x incidence P [mixed]` = `int_p [mixed]`,
         `Score x incidence P [lm]`    = `int_p [lm]`,
         `Low transmission [mixed]`    = `low [mixed]`,
         `Low transmission [lm]`       = `low [lm]`,
         `High transmission [mixed]`   = `high [mixed]`,
         `High transmission [lm]`      = `high [lm]`)
write_csv(table2, "antibody_scores_vs_parasitemia_transmission_table.csv")

# Flag: any score/group whose FDR significance or direction differs between specs
changes <- results %>%
  select(dataset, score_label, model_group, spec, estimate, p.value.fdr) %>%
  pivot_wider(names_from = spec, values_from = c(estimate, p.value.fdr)) %>%
  mutate(sig_mixed = p.value.fdr_mixed < 0.05, sig_lm = p.value.fdr_lm < 0.05,
         conclusion_changes = (sig_mixed %in% TRUE) != (sig_lm %in% TRUE) |
           sign(estimate_mixed) != sign(estimate_lm)) %>%
  filter(conclusion_changes %in% TRUE)

cat("\n=== Table 1. % change in parasite density per 1-unit increase in score ===\n")
print(as.data.frame(table1), row.names = FALSE)
cat("\n=== Table 2. Score x annual incidence interaction ===\n")
print(as.data.frame(table2), row.names = FALSE)
cat("\n=== Random-effects structure actually fitted (mixed spec) ===\n")
print(as.data.frame(t1_long %>% filter(spec == "mixed") %>% distinct(Population, Score, Group, RE)),
      row.names = FALSE)
cat("\n=== Conclusions that differ between mixed and lm (FDR < 0.05 or sign) ===\n")
if (nrow(changes) == 0) cat("None: same FDR-significant findings and directions in both.\n") else
  print(as.data.frame(changes), row.names = FALSE)
cat("\n=== SD of each score in the analytic sample (per-SD effects in results CSV) ===\n")
print(as.data.frame(results %>% filter(spec == "mixed") %>% distinct(dataset, score, sd_score)),
      row.names = FALSE)

# ============================================================
# SECTION 3 (ADDED 26 Nov 2026): antibody scores vs AGE (validation)
#
# Does each score behave as its name claims? Cumulative exposure should rise
# with age; recent exposure should be flat or weaker; the pregnancy-specific
# score should track gravidity more than age.
#   outcome    each score (one model per score), predictor age
#   population ANC: uninfected ANC1 women (ANC_neg), as for the antibody-score
#              outcomes in 7a (infection itself boosts antibodies);
#              HFS: the same HFS_clean sample as above
#   covariates ANC: Season, hiv_result, preg_week, year; reported with and
#              without gravidity (age and gravidity are strongly correlated)
#              HFS: Season, year
#   effect     change in score (z-score units) per 10 years of age, 95% CI
#   linearity  LRT: linear age vs natural spline ns(age, df = 3), 2 df
#   specs      mixed (district/facility RE) and lm, same rows; BH FDR across
#              scores within population x adjustment x spec
# ============================================================

suppressPackageStartupMessages(library(splines))

ANC_neg <- ANC_clean_all %>% filter(parasitemia == 0, !is.na(pregnancy_status))
cat("\nANC_neg (uninfected) for age models:", nrow(ANC_neg), "\n")

age_covars_anc <- c("Season","hiv_result","preg_week","year")
age_covars_hfs <- c("Season","year")

fit_age_score <- function(data, dataset, score, covars, adjust_gravidity) {
  rhs   <- unique(c("age", if (adjust_gravidity) "pregnancy_status", covars))
  vars  <- unique(c(score, rhs, re_group_vars(RE_TERM)))
  df    <- data %>% select(any_of(vars)) %>%
    filter(if_all(any_of(vars), ~ !is.na(.x))) %>%
    filter(is.finite(.data[[score]]), is.finite(age))
  base  <- tibble(dataset = dataset, score = score, score_label = unname(score_pretty[score]),
                  adjustment = if (adjust_gravidity) "Gravidity-adjusted"
                  else if (dataset == "ANC") "Not gravidity-adjusted" else "-",
                  n = nrow(df),
                  age_min = suppressWarnings(min(df$age)), age_median = median(df$age),
                  age_max = suppressWarnings(max(df$age)))
  if (nrow(df) < 20) return(base)
  f_lin <- as.formula(paste(score, "~", paste(rhs, collapse = " + ")))
  f_spl <- as.formula(paste(score, "~", paste(c("ns(age, df = 3)", setdiff(rhs, "age")),
                                              collapse = " + ")))
  m_lin <- fit_model(f_lin, df)
  m_spl <- fit_model(f_spl, df)
  est   <- tidy_fixed(m_lin, "age")
  grav  <- if (adjust_gravidity) tidy_fixed(m_lin, "pregnancy_statusmultigravidae") else NULL
  p_nl  <- NA_real_
  if (!is.null(m_lin) && !is.null(m_spl) &&
      identical(inherits(m_lin, "merMod"), inherits(m_spl, "merMod")) &&
      identical(re_label(m_lin), re_label(m_spl))) {
    lrt  <- max(0, 2 * (as.numeric(logLik(m_spl)) - as.numeric(logLik(m_lin))))
    p_nl <- pchisq(lrt, df = 2, lower.tail = FALSE)
  }
  base %>% mutate(
    per10 = if (is.null(est)) NA_real_ else est$estimate * 10,
    per10_low = if (is.null(est)) NA_real_ else est$conf.low * 10,
    per10_high = if (is.null(est)) NA_real_ else est$conf.high * 10,
    p.value = if (is.null(est)) NA_real_ else est$p.value,
    multi_vs_primi = if (is.null(grav)) NA_real_ else grav$estimate,
    multi_vs_primi_low = if (is.null(grav)) NA_real_ else grav$conf.low,
    multi_vs_primi_high = if (is.null(grav)) NA_real_ else grav$conf.high,
    multi_vs_primi_p = if (is.null(grav)) NA_real_ else grav$p.value,
    nonlinearity_p = p_nl,
    random_effects = re_label(m_lin))
}

run_age <- function(mode) {
  RE_MODE <<- mode
  bind_rows(
    map_dfr(anc_scores, ~ fit_age_score(ANC_neg, "ANC", .x, age_covars_anc, TRUE)),
    map_dfr(anc_scores, ~ fit_age_score(ANC_neg, "ANC", .x, age_covars_anc, FALSE)),
    map_dfr(hfs_scores, ~ fit_age_score(HFS_clean, "HFS", .x, age_covars_hfs, FALSE))) %>%
    group_by(dataset, adjustment) %>%
    mutate(p.value.fdr = p.adjust(p.value, method = "BH")) %>%
    ungroup() %>% mutate(spec = mode)
}
age_results <- map_dfr(c("mixed", "lm"), run_age)
RE_MODE <- "mixed"
write_csv(age_results, "antibody_scores_vs_age_results.csv")

fmt_b <- function(e, l, h) ifelse(is.na(e), "", sprintf("%+.2f (%+.2f to %+.2f)", e, l, h))
table3 <- age_results %>%
  transmute(Population = dataset, Score = score_label, Adjustment = adjustment, spec, N = n,
            `Age range (median)` = sprintf("%.0f-%.0f (%.0f)", age_min, age_max, age_median),
            b   = fmt_b(per10, per10_low, per10_high),
            P = format_p(p.value), `FDR P` = format_p(p.value.fdr),
            `Non-linearity P` = format_p(nonlinearity_p),
            grav = fmt_b(multi_vs_primi, multi_vs_primi_low, multi_vs_primi_high)) %>%
  pivot_wider(id_cols = c(Population, Score, Adjustment, N, `Age range (median)`),
              names_from = spec, values_from = c(b, P, `FDR P`, `Non-linearity P`, grav),
              names_glue = "{.value} [{spec}]") %>%
  rename(`Change in score per 10 y, mixed (95% CI)` = `b [mixed]`,
         `Change in score per 10 y, lm (95% CI)`    = `b [lm]`,
         `Multi vs primi, mixed (95% CI)`           = `grav [mixed]`,
         `Multi vs primi, lm (95% CI)`              = `grav [lm]`) %>%
  arrange(Population, match(Score, score_pretty), Adjustment)
write_csv(table3, "antibody_scores_vs_age_table.csv")

cat("\n=== Table 3. Change in antibody score per 10 years of age ===\n")
print(as.data.frame(table3), row.names = FALSE)

sink()
