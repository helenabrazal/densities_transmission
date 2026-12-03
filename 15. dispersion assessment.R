# ============================================================
# 15f. Transmission pockets: dispersion of antibody scores, ANC and HFS
#      in ONE script (26 Nov 2026)
#
# This file replaces 15d and 15e: it runs both analyses in one go, Part A
# first. 15b is untouched and still produces the published cumulative-
# exposure result.
#
# ------------------------------------------------------------
# TWO SEPARATE ANALYSES IN TWO DIFFERENT POPULATIONS
# ------------------------------------------------------------
# They share the transmission groups, the models and the helper code, and
# NOTHING ELSE. They must never be read as one analysis.
#
# PART A -- ANC, every antibody score.
#   Population: UNINFECTED (qPCR-negative) ANC first-visit women, i.e.
#     exactly 15b's population, so a current infection cannot boost the
#     antibodies being compared.
#   Question: is the rising dispersion at low transmission specific to the
#     CUMULATIVE-EXPOSURE score, or do all the scores do it? If it is about
#     accumulated exposure history it should be strongest for cumulative
#     exposure and weakest or absent for recent exposure, because
#     short-lived responses do not accumulate. If every score behaves the
#     same way, that points to the composition of the sample rather than
#     exposure history, and is a caveat, not support.
#   Outputs: transmission_pockets_ANC_all_scores_output/ , files E_*, figE1.
#   This is the part that bears on the published result, so it runs first.
#
# PART B -- HFS, infected participants.
#   Population: HFS participants with parasitemia > 0 (= HFS_clean in 7a).
#     EVERY HFS PARTICIPANT IS INFECTED: a positive RDT or microscopy is an
#     inclusion criterion, so there is no uninfected HFS group and the
#     scores are not comparable to Part A's in that respect. The Methods
#     already drop the recent-exposure score from the HFS immunity
#     adjustment for a related reverse-causation reason.
#   Question: does the dispersion of cumulative antibodies rise as
#     transmission falls, as it does in ANC?
#   Two things are reported rather than worked around:
#     AGE. HFS participants are mostly young children, and the age mix
#       differs sharply between transmission groups (districts above 250 per
#       1,000 enrolled children of about 2-10 y; the low-incidence districts
#       enrolled all ages, median ~14 y, up to 75). The cumulative score
#       rises with age, so a wider SD at low transmission is partly the
#       arithmetic of a wider age range. Handled by reporting the age
#       distribution per group, putting age in both the mean and the
#       variance of the model (M2), and repeating everything in the
#       OVERLAPPING age range, which is the honest primary comparison. The
#       headline says whether that restricted group is large enough to
#       interpret, with its numbers.
#     RDT PREVALENCE is carried over from the ANC data by district-year, so
#       HFS districts with no ANC sampling have no value and drop out of
#       every prevalence analysis, including one panel of figure H2.
#   Outputs: transmission_pockets_dispersion_HFS_output/ , files H_*, figH1-H3.
#
# NOT treated as an objection: that the low-transmission districts are
#   different places in the two datasets. The question is whether dispersion
#   rises wherever transmission is low, and ANC infections could be imported
#   too. The districts making up each group are reported as a factual note.
#
# Scores are z-standardised WITHIN dataset and each score has its own
#   variance, so compare each score's own low-vs-high RATIO. Never compare
#   one score's absolute SD with another's, or an HFS SD with an ANC SD.
#
# Structure of this file:
#   1. Shared setup and helpers (written once, used by both parts).
#   2. part_anc()  -- Part A, with its own steps, outputs and console header.
#   3. part_hfs()  -- Part B, the same.
#   4. Both are run, Part A first, then ONE combined headline block at the
#      end reporting both plus the comparison with 15b: that block is what
#      to send back.
#   Each part is a function, so its objects are local to it and the two
#   samples cannot be mixed up: nothing crosses between them except the
#   shared helpers and the results handed to the headline.
#
# Steps inside each part (numbered as in 15b):
#   PART A  1 dispersion per group, every score | 2-4 low vs high SD and MAD
#           ratios with facility bootstrap, location-scale test, BH FDR
#           across scores | 5 specificity verdict | 6 leave-one-facility-out
#           and matched subsampling for every FDR-significant score |
#           7 check that the cumulative rows reproduce 15b | figure E1.
#   PART B  0 exposure coverage | 1 composition, then age (+ SD by age band,
#           score-age slope) | 2 dispersion per group | 3 leave-one-facility-
#           out | 4 location-scale models M1-M6 | 5 low vs high with
#           bootstrap | 6 ANC bridge: 15b's test in UNINFECTED and INFECTED
#           ANC women | 7 matched subsampling and capping | 8 district
#           sensitivity | 9 side by side with 15b | 10 every antibody score
#           with FDR | figures H1 (distributions), H2 (facility pockets,
#           A = incidence, B = RDT prevalence), H3 (age).
#
# Inputs:  ANC_Luminex_district_incidence_clean_analysis_ready.csv
#          HFS_Lumi_district_incidence_clean_analysis_ready.csv
#          (optional) transmission_pockets_dispersion_output/ from 15b, for
#          the comparison rows in Part A step 7 and Part B step 9.
# Run time: dominated by the bootstraps and subsampling (the ICC is refitted
#   in every draw). For a quick first look set QUICK <- TRUE below.
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(splines)
  library(patchwork)
  library(viridis)
})
select    <- dplyr::select
filter    <- dplyr::filter
summarise <- dplyr::summarise

anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"
ab_dir   <- "transmission_pockets_dispersion_output"   # 15b outputs (comparison rows)

# ------------------------------------------------------------------
# QUICK = TRUE: 100 bootstrap / subsampling draws instead of 500-1000.
#   Use it tonight if the full run is too slow: every estimate, SD ratio and
#   P value is identical; only the bootstrap CIs and subsampling shares are
#   noisier. The per-score outputs script 18 needs (step 10c/10d) do not
#   depend on QUICK at all. Rerun with FALSE before submission.
# ------------------------------------------------------------------
QUICK    <- FALSE
# Which parts to run (26 Nov 2026). Set RUN_PART_A <- FALSE to rerun only the
# HFS part (e.g. to add the per-score outputs of step 10c/10d) without
# repeating Part A's bootstraps. Part A's saved files are left untouched.
RUN_PART_A <- TRUE
RUN_PART_B <- TRUE
AB_VAR   <- "score_cumulative"        # 15b's score; Part B's main outcome
HAS_TMB  <- requireNamespace("glmmTMB", quietly = TRUE)
if (!HAS_TMB) warning("glmmTMB not installed: every location-scale test will be NA.")

inc_vars <- c("annual_incidence_per_1000", "trimester_incidence_per_1000",
              "monthly_incidence_per_1000", "trimester_incidence_per_1000_1month",
              "monthly_incidence_per_1000_1month", "trimester_incidence_per_1000_2months",
              "monthly_incidence_per_1000_2months")
all_pred_vars <- c("annual_incidence_per_1000", "prevalence_tdr")
inc_pretty <- c(annual_incidence_per_1000 = "Annual incidence (per 1,000)",
                prevalence_tdr            = "RDT prevalence (%)")
# Fixed cut-points, as 15b (Helena, 24 Nov 2026). Low <= first, High > second.
GROUP_CUTS <- list(annual_incidence_per_1000 = c(250, 400),
                   prevalence_tdr            = c(10, 30))
group_labels <- function(pv) {
  u <- if (pv == "prevalence_tdr") "%" else ""
  c(paste0("Low (\u2264", GROUP_CUTS[[pv]][1], u, ")"),
    paste0("Middle (", GROUP_CUTS[[pv]][1], "-", GROUP_CUTS[[pv]][2], u, ")"),
    paste0("High (>", GROUP_CUTS[[pv]][2], u, ")"))
}
score_pretty <- c(score_cumulative = "Cumulative exposure",
                  score_recent     = "Recent exposure",
                  score_protection = "Protection-associated",
                  score_pregnancy  = "Pregnancy-specific")

# ============================================================
# SHARED HELPERS (written once; both parts use them)
# ============================================================
# Every helper works on a data frame with the score in a column called y and
# the cluster columns us_join (facility) and district_. The random-effects
# structure belongs to the dataset being analysed, so each part sets
# RE_TERMS when it loads its data; the helpers read it at call time.
RE_TERMS <- NULL
re_terms_for <- function(dist_col)
  c(if (!is.na(dist_col)) "(1 | district_/us_join)", "(1 | us_join)")

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
blank_to_na <- function(df) df %>%
  mutate(across(everything(), ~ { x <- as.character(.x)
  x[x %in% c("no data", "No data", "NO DATA", "")] <- NA_character_
  x }))
recode_grav <- function(x) {
  x <- tolower(trimws(as.character(x)))
  factor(case_when(
    x %in% c("multigravida", "multigravidae", "multi") ~ "multigravidae",
    x %in% c("primigravida", "primigravidae", "primi") ~ "primigravidae",
    TRUE ~ NA_character_), levels = c("primigravidae", "multigravidae"))
}

zs <- function(x) (x - mean(x)) / sd(x)
fit_lmer <- function(f_fixed, df, re_list = RE_TERMS) {
  for (re in re_list) {
    f <- update(f_fixed, as.formula(paste(". ~ . +", re)))
    m <- tryCatch(suppressMessages(suppressWarnings(
      lme4::lmer(f, data = df, REML = TRUE, control = lmerControl(optimizer = "bobyqa")))),
      error = function(e) NULL)
    if (!is.null(m)) return(m)
  }
  NULL
}
icc_of <- function(d) {
  d <- as.data.frame(droplevels(d))
  if (nrow(d) < 10 || n_distinct(d$us_join) < 3) return(NA_real_)
  m <- fit_lmer(as.formula(paste("y ~", if (nlevels(d$year) > 1) "year" else "1")), d)
  if (is.null(m)) return(NA_real_)
  vc <- as.data.frame(lme4::VarCorr(m))
  sum(vc$vcov[vc$grp != "Residual"]) / sum(vc$vcov)
}
skewness <- function(x) { x <- x - mean(x); mean(x^3) / mean(x^2)^1.5 }
brown_forsythe <- function(y, g) {
  g <- droplevels(factor(g)); if (nlevels(g) < 2) return(NA_real_)
  dev <- abs(y - ave(y, g, FUN = median)); anova(lm(dev ~ g))[["Pr(>F)"]][1]
}
lrt_p <- function(m0, m1) {
  if (is.null(m0) || is.null(m1)) return(NA_real_)
  l0 <- logLik(m0); l1 <- logLik(m1)
  pchisq(max(0, 2 * (as.numeric(l1) - as.numeric(l0))),
         df = attr(l1, "df") - attr(l0, "df"), lower.tail = FALSE)
}
sd_or_na  <- function(x) if (length(x) > 2) sd(x)  else NA_real_
mad_or_na <- function(x) if (length(x) > 2) mad(x) else NA_real_
q95 <- function(x) if (all(is.na(x))) c(NA_real_, NA_real_) else
  quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
`%||%` <- function(a, b) if (length(a) == 0 || is.na(a)) b else a
boot_group <- function(d) {
  fac  <- unique(d$us_join)
  pick <- sample(fac, length(fac), replace = TRUE)
  bind_rows(lapply(seq_along(pick), function(i)
    d %>% filter(us_join == pick[i]) %>% mutate(us_join = paste0(us_join, "_b", i))))
}
pr <- function(x) print(x %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>% as.data.frame(),
                        row.names = FALSE)
# Location-scale model in 15b's specification (used by Part A; Part B has a
# richer version of its own, which adds age to the mean and the variance).
ls_test <- function(d, pv) {
  out <- list(slope = NA_real_, p = NA_real_, pdHess = NA, re = NA_character_)
  if (!HAS_TMB || nrow(d) < 50 || n_distinct(d$us_join) < 3) return(out)
  dd <- d %>% mutate(PV = zs(.data[[pv]])) %>% droplevels() %>% as.data.frame()
  for (re in RE_TERMS) {
    fx <- as.formula(paste("y ~ PV", if (nlevels(dd$year) > 1) "+ year", "+", re))
    m0 <- tryCatch(suppressWarnings(glmmTMB::glmmTMB(fx, data = dd, dispformula = ~ 1)),
                   error = function(e) NULL)
    m1 <- tryCatch(suppressWarnings(glmmTMB::glmmTMB(fx, data = dd, dispformula = ~ PV)),
                   error = function(e) NULL)
    if (is.null(m0) || is.null(m1)) next
    return(list(slope = glmmTMB::fixef(m1)$disp[["PV"]], p = lrt_p(m0, m1),
                pdHess = isTRUE(m0$sdr$pdHess) && isTRUE(m1$sdr$pdHess), re = re))
  }
  out
}

# ============================================================
# PART A -- ANC, every antibody score (15b's population)
# ============================================================
part_anc <- function() {
  cat("\n\n############################################################\n")
  cat("## PART A -- ANC: is the rising dispersion specific to cumulative exposure?\n")
  cat("## Population: UNINFECTED (qPCR-negative) ANC first-visit women (15b's population)\n")
  cat("## Outputs: E_* and figE1 in transmission_pockets_ANC_all_scores_output/\n")
  cat("############################################################\n")
  out_dir <- "transmission_pockets_ANC_all_scores_output"
  dir.create(out_dir, showWarnings = FALSE)
  outp <- function(f) file.path(out_dir, f)
  MIN_N_FAC     <- 5
  N_BOOT        <- if (QUICK) 100 else 500
  N_SUB         <- if (QUICK) 100 else 500
  GRAV_LEVS     <- c("All", "primigravidae", "multigravidae")
  PRIMARY_SCORE <- AB_VAR            # 15b's score
  
  ANC_raw <- read_csv(anc_file, show_col_types = FALSE)
  SCORES <- intersect(names(score_pretty), names(ANC_raw))
  if (!PRIMARY_SCORE %in% SCORES) stop(PRIMARY_SCORE, " not found in ", anc_file)
  cat("Antibody scores found:", paste(SCORES, collapse = ", "), "\n")
  needed <- c("us_join", "year", "parasitemia", "pregnancy_status", all_pred_vars)
  miss <- setdiff(needed, names(ANC_raw))
  if (length(miss) > 0) stop("Missing columns in ", anc_file, ": ", paste(miss, collapse = ", "))
  DIST_COL <- intersect(c("dist_join", "district", "district.factor"), names(ANC_raw))[1]
  if (is.na(DIST_COL)) warning("No district column -- models use (1 | us_join) only.")
  
  num_cols <- c("parasitemia", SCORES, intersect(c(inc_vars, "prevalence_tdr"), names(ANC_raw)))
  ANC <- ANC_raw %>%
    mutate(across(everything(), ~ { x <- as.character(.x)
    x[x %in% c("no data", "No data", "NO DATA", "")] <- NA_character_
    x })) %>%
    mutate(us_join = as.character(us_join), across(all_of(num_cols), safe_num),
           year = factor(year), pregnancy_status = recode_grav(pregnancy_status))
  ANC$district_ <- if (!is.na(DIST_COL)) as.character(ANC[[DIST_COL]]) else NA_character_
  if (isTRUE(max(ANC$prevalence_tdr, na.rm = TRUE) <= 1)) ANC$prevalence_tdr <- ANC$prevalence_tdr * 100
  
  ANC <- ANC %>%
    filter(!is.na(parasitemia), !is.na(pregnancy_status)) %>%
    filter(if_all(any_of(inc_vars), ~ is.na(.x) | .x > 0))
  ANC_neg <- ANC %>% filter(parasitemia == 0)
  cat("Uninfected (qPCR-negative) ANC women:", nrow(ANC_neg), "\n")
  for (s in SCORES) cat("  with", s, ":", sum(!is.na(ANC_neg[[s]])), "\n")
  
  by_grav <- function(d, grav) if (grav == "All") d else d %>% filter(pregnancy_status == grav)
  # One data frame per score x exposure x stratum, with the score in column y
  dat_for <- function(sv, pv, grav) {
    d <- by_grav(ANC_neg, grav) %>% filter(!is.na(.data[[sv]]), !is.na(.data[[pv]]))
    d$tgroup <- cut(d[[pv]], c(-Inf, GROUP_CUTS[[pv]], Inf), labels = c("Low", "Middle", "High"))
    d$y <- d[[sv]]
    d
  }
  grid_all <- expand_grid(sv = SCORES, pv = all_pred_vars, grav = GRAV_LEVS) %>%
    # the pregnancy-specific score is not meaningful split by gravidity in the
    # same way, but 15b reported every stratum, so keep them all and let the
    # numbers speak
    arrange(match(sv, SCORES), pv, match(grav, GRAV_LEVS))
  
  RE_TERMS <<- re_terms_for(DIST_COL)   # used by the shared helpers below
  
  # ============================================================
  # STEP 1 -- dispersion per group, every score
  # ============================================================
  cat("\n============================================================\nSTEP 1: dispersion by group, every score\n")
  dispersion <- pmap_dfr(grid_all, function(sv, pv, grav) {
    d <- dat_for(sv, pv, grav)
    if (nrow(d) < 10) return(tibble(score = sv, incidence_variable = pv, gravidity = grav,
                                    note = "too few women"))
    map_dfr(c("Low", "Middle", "High"), function(g) {
      x <- d %>% filter(tgroup == g)
      base <- tibble(score = sv, score_label = unname(score_pretty[sv]), incidence_variable = pv,
                     gravidity = grav, tgroup = g,
                     group_label = group_labels(pv)[match(g, c("Low", "Middle", "High"))],
                     n = nrow(x), n_facilities = n_distinct(x$us_join),
                     n_districts = n_distinct(x$district_, na.rm = TRUE))
      if (nrow(x) < 3) return(base)
      bind_cols(base, tibble(
        mean = mean(x$y), median = median(x$y), sd = sd(x$y), mad = mad(x$y), iqr = IQR(x$y),
        p10 = quantile(x$y, 0.1, names = FALSE), p90 = quantile(x$y, 0.9, names = FALSE),
        icc_facility_district = icc_of(x)))
    })
  })
  write_csv(dispersion, outp("E_step1_dispersion_by_group_all_scores.csv"))
  pr(dispersion %>% filter(gravidity == "All") %>%
       select(score_label, incidence_variable, group_label, n, n_facilities, n_districts,
              mean, sd, mad, p10, p90, icc_facility_district))
  
  # ============================================================
  # STEPS 2-4 -- Low vs High, location-scale test, FDR across scores
  # ============================================================
  cat("\n============================================================\nSTEPS 2-4: low vs high, location-scale test, FDR\n")
  set.seed(20261126)
  main <- pmap_dfr(grid_all, function(sv, pv, grav) {
    d  <- dat_for(sv, pv, grav)
    lo <- d %>% filter(tgroup == "Low"); hi <- d %>% filter(tgroup == "High")
    base <- tibble(score = sv, score_label = unname(score_pretty[sv]), incidence_variable = pv,
                   gravidity = grav, n = nrow(d), n_low = nrow(lo), n_high = nrow(hi),
                   facilities_low = n_distinct(lo$us_join), facilities_high = n_distinct(hi$us_join),
                   districts_low = n_distinct(lo$district_, na.rm = TRUE))
    if (nrow(lo) < 3 || nrow(hi) < 3)
      return(base %>% mutate(note = "Low or High group too small"))
    bt <- replicate(N_BOOT, {
      bl <- boot_group(lo); bh <- boot_group(hi)
      c(sd_ratio = sd(bl$y) / sd(bh$y), mad_ratio = mad(bl$y) / mad(bh$y))
    })
    t <- ls_test(d, pv)
    base %>% mutate(
      sd_low = sd(lo$y), sd_high = sd(hi$y), sd_ratio_low_high = sd(lo$y) / sd(hi$y),
      sd_ratio_lo95 = q95(bt["sd_ratio", ])[1], sd_ratio_hi95 = q95(bt["sd_ratio", ])[2],
      mad_ratio_low_high = mad(lo$y) / mad(hi$y),
      mad_ratio_lo95 = q95(bt["mad_ratio", ])[1], mad_ratio_hi95 = q95(bt["mad_ratio", ])[2],
      disp_slope = t$slope, location_scale_p = t$p, pdHess = t$pdHess, random_effects = t$re,
      n_boot = N_BOOT, note = "")
  }) %>%
    group_by(incidence_variable, gravidity) %>%
    mutate(location_scale_p_fdr = p.adjust(location_scale_p, method = "BH")) %>%
    ungroup() %>%
    arrange(incidence_variable, gravidity, match(score, SCORES))
  write_csv(main, outp("E_step2to4_all_scores_low_vs_high_and_tests.csv"))
  
  cat("\n--- ONE TABLE: every score, all women (BH FDR across scores within exposure) ---\n")
  pr(main %>% filter(gravidity == "All") %>%
       select(incidence_variable, score_label, n, n_low, n_high, sd_low, sd_high,
              sd_ratio_low_high, sd_ratio_lo95, sd_ratio_hi95, mad_ratio_low_high,
              disp_slope, location_scale_p, location_scale_p_fdr, pdHess, note))
  cat("\n--- The same, by gravidity ---\n")
  pr(main %>% filter(gravidity != "All") %>%
       select(incidence_variable, gravidity, score_label, n_low, n_high, sd_ratio_low_high,
              sd_ratio_lo95, sd_ratio_hi95, location_scale_p, location_scale_p_fdr))
  cat("\nSD ratio > 1 and dispersion slope < 0 both mean MORE spread at LOWER transmission.\n",
      "Scores are z-standardised within dataset but each has its own variance, so compare each\n",
      "score's own low-vs-high ratio, never one score's SD with another's.\n")
  
  # ============================================================
  # STEP 5 -- specificity verdict
  # ============================================================
  cat("\n============================================================\nSTEP 5: is it specific to cumulative exposure?\n")
  verdict <- main %>% filter(!is.na(sd_ratio_low_high)) %>%
    group_by(incidence_variable, gravidity) %>%
    summarise(
      scores_tested = n(),
      sd_ratio_cumulative = sd_ratio_low_high[score == "score_cumulative"][1],
      sd_ratio_recent = if (any(score == "score_recent")) sd_ratio_low_high[score == "score_recent"][1] else NA_real_,
      sd_ratio_protection = if (any(score == "score_protection")) sd_ratio_low_high[score == "score_protection"][1] else NA_real_,
      sd_ratio_pregnancy = if (any(score == "score_pregnancy")) sd_ratio_low_high[score == "score_pregnancy"][1] else NA_real_,
      strongest_score = score_label[which.max(sd_ratio_low_high)],
      weakest_score = score_label[which.min(sd_ratio_low_high)],
      n_fdr_significant = sum(location_scale_p_fdr < 0.05, na.rm = TRUE),
      recent_fdr_significant = if (any(score == "score_recent"))
        isTRUE(location_scale_p_fdr[score == "score_recent"][1] < 0.05) else NA,
      cumulative_fdr_significant = isTRUE(location_scale_p_fdr[score == "score_cumulative"][1] < 0.05),
      .groups = "drop") %>%
    mutate(verdict = case_when(
      !cumulative_fdr_significant ~
        "Cumulative exposure itself is not significant here: check against 15b (step 7) before anything else",
      n_fdr_significant == scores_tested ~
        "EVERY score shows it: more likely sample composition than exposure history -- report as a caveat, not as support",
      strongest_score == unname(score_pretty["score_cumulative"]) & !isTRUE(recent_fdr_significant) ~
        "AS PREDICTED: strongest for cumulative exposure, recent exposure not significant -- supports an exposure-history reading",
      strongest_score == unname(score_pretty["score_cumulative"]) ~
        "Strongest for cumulative exposure, but recent exposure is also significant: partly non-specific",
      TRUE ~ "NOT specific: another score is stronger than cumulative exposure -- read the ratios before writing this up"))
  write_csv(verdict, outp("E_step5_specificity_verdict.csv"))
  pr(verdict)
  
  # ============================================================
  # STEP 6 -- robustness for every score that survives FDR
  # ============================================================
  # A control score that comes out significant gets the same checks 15b applied
  # to the cumulative one, so it is not reported on a single number:
  #   leave-one-facility-out SD in the Low group, and matched subsampling of
  #   the High group to the Low group's facility structure.
  cat("\n============================================================\nSTEP 6: robustness for FDR-significant scores\n")
  sig <- main %>% filter(!is.na(location_scale_p_fdr), location_scale_p_fdr < 0.05, gravidity == "All")
  if (nrow(sig) == 0) {
    robust <- tibble(note = "no score significant after FDR in the all-women stratum")
    cat("No score significant after FDR (all women): step 6 not run.\n")
  } else {
    subsample_like <- function(big, small) {
      sizes <- as.integer(table(small$us_join))
      fac   <- sample(unique(big$us_join), min(length(sizes), n_distinct(big$us_join)))
      sizes <- sample(sizes, length(fac))
      bind_rows(lapply(seq_along(fac), function(i) {
        f <- big %>% filter(us_join == fac[i])
        f[sample(nrow(f), min(nrow(f), sizes[i])), , drop = FALSE]
      }))
    }
    set.seed(20261127)
    robust <- pmap_dfr(sig %>% select(sv = score, pv = incidence_variable), function(sv, pv) {
      d  <- dat_for(sv, pv, "All")
      lo <- d %>% filter(tgroup == "Low"); hi <- d %>% filter(tgroup == "High")
      loo <- map_dfr(unique(lo$us_join), function(f) {
        dd <- lo %>% filter(us_join != f)
        tibble(sd = sd_or_na(dd$y), icc = icc_of(dd))
      })
      sims <- replicate(N_SUB, sd_or_na(subsample_like(hi, lo)$y))
      tibble(score = sv, score_label = unname(score_pretty[sv]), incidence_variable = pv,
             sd_low = sd(lo$y), sd_high = sd(hi$y), sd_ratio = sd(lo$y) / sd(hi$y),
             loo_sd_low_min = min(loo$sd, na.rm = TRUE), loo_sd_low_max = max(loo$sd, na.rm = TRUE),
             subsampled_high_sd_median = median(sims, na.rm = TRUE),
             subsampled_high_sd_p97.5 = quantile(sims, 0.975, na.rm = TRUE, names = FALSE),
             share_draws_high_ge_low = mean(sims >= sd(lo$y), na.rm = TRUE), n_draws = N_SUB)
    })
    write_csv(robust, outp("E_step6_robustness_significant_scores.csv"))
    pr(robust)
    cat("share_draws_high_ge_low near 0 = the Low spread is not reproduced by giving the High group\n",
        "the same facility structure. loo_sd_low_min falling to sd_high = one facility drives it.\n")
  }
  
  # ============================================================
  # STEP 7 -- does the cumulative-exposure row reproduce 15b?
  # ============================================================
  cat("\n============================================================\nSTEP 7: check against 15b\n")
  f15b <- file.path(ab_dir, "D_step5_low_vs_high.csv")
  if (file.exists(f15b)) {
    check <- read_csv(f15b, show_col_types = FALSE) %>%
      transmute(incidence_variable, gravidity, sd_ratio_15b = sd_ratio_low_high,
                sd_low_15b = sd_low, sd_high_15b = sd_high) %>%
      left_join(main %>% filter(score == PRIMARY_SCORE) %>%
                  transmute(incidence_variable, gravidity, sd_ratio_15e = sd_ratio_low_high,
                            sd_low_15e = sd_low, sd_high_15e = sd_high),
                by = c("incidence_variable", "gravidity")) %>%
      mutate(difference = sd_ratio_15e - sd_ratio_15b,
             matches = !is.na(difference) & abs(difference) < 0.02)
    write_csv(check, outp("E_step7_check_vs_15b.csv"))
    pr(check)
    if (any(!check$matches, na.rm = TRUE))
      cat("\n!! Some cumulative-exposure rows do NOT match 15b. Same input file and same cut-points,\n",
          "   so a mismatch means something changed upstream: find out why before using this output.\n")
    else cat("\nCumulative-exposure rows reproduce 15b.\n")
  } else cat("15b output not found at", f15b, "-- run 15b for this check.\n")
  
  # ============================================================
  # FIGURE E1 -- the whole control on one page
  # ============================================================
  grav_lab <- c(All = "All women", primigravidae = "Primigravidae", multigravidae = "Multigravidae")
  row_lab  <- c(annual_incidence_per_1000 = "Annual incidence\n(≤250 vs >400 per 1,000)",
                prevalence_tdr            = "RDT prevalence\n(≤10% vs >30%)")
  dE <- main %>% filter(!is.na(sd_ratio_low_high)) %>%
    mutate(exposure = factor(row_lab[incidence_variable], levels = row_lab),
           gravidity = factor(grav_lab[gravidity], levels = grav_lab),
           score_label = factor(score_label, levels = rev(unname(score_pretty[SCORES]))),
           sig = ifelse(!is.na(location_scale_p_fdr) & location_scale_p_fdr < 0.05,
                        "FDR P < 0.05", "Not significant"),
           lab = paste0(sprintf("%.2f", sd_ratio_low_high), "  P=", fmt_p(location_scale_p_fdr)))
  if (nrow(dE) > 0) {
    cols <- viridis::viridis(2, option = "A", begin = 0.2, end = 0.7)
    pE1 <- ggplot(dE, aes(x = sd_ratio_low_high, y = score_label, colour = sig)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
      geom_errorbarh(aes(xmin = sd_ratio_lo95, xmax = sd_ratio_hi95), height = 0.18, linewidth = 0.6) +
      geom_point(size = 2.6) +
      geom_text(aes(label = lab), vjust = -1.0, size = 3, show.legend = FALSE) +
      scale_colour_manual(values = c("FDR P < 0.05" = cols[1], "Not significant" = cols[2]), name = NULL) +
      facet_grid(exposure ~ gravidity) +
      labs(x = "SD ratio, low vs high transmission (uninfected ANC women)", y = NULL,
           title = "Is the rising dispersion at low transmission specific to cumulative exposure?",
           subtitle = paste0("Each point: one antibody score. SD ratio > 1 = more dispersion at low transmission; ",
                             "bars = 95% CI from a facility cluster bootstrap (", N_BOOT, " replicates).\n",
                             "P: location-scale mixed model (variance ~ transmission), BH-adjusted across scores. ",
                             "Prediction: largest for cumulative exposure, absent for recent exposure.")) +
      theme_minimal(base_size = 13) +
      theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
            strip.text.y = element_text(angle = 0, hjust = 0), legend.position = "bottom",
            plot.subtitle = element_text(size = 9))
    ggsave(outp("figE1_sd_ratio_by_antibody_score.png"), pE1, width = 14, height = 8, dpi = 300)
    cat("\nSaved:", normalizePath(outp("figE1_sd_ratio_by_antibody_score.png")), "\n")
  }
  
  # ============================================================
  # WORKBOOK
  # ============================================================
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    wb <- openxlsx::createWorkbook()
    sheets <- list(step1_dispersion = dispersion, step2to4_main_table = main,
                   step5_specificity = verdict, step6_robustness = robust)
    if (exists("check")) sheets$step7_check_vs_15b <- check
    for (nm in names(sheets)) {
      openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, sheets[[nm]])
    }
    openxlsx::saveWorkbook(wb, outp("transmission_pockets_ANC_all_scores_results.xlsx"), overwrite = TRUE)
  }
  
  invisible(list(
    dispersion = dispersion, main = main, verdict = verdict,
    robust = if (exists("robust")) robust else NULL,
    check  = if (exists("check"))  check  else NULL,
    scores = SCORES, out_dir = out_dir))
}

# ============================================================
# PART B -- HFS, infected participants
# ============================================================
part_hfs <- function() {
  cat("\n\n############################################################\n")
  cat("## PART B -- HFS: does dispersion rise as transmission falls, as in ANC?\n")
  cat("## Population: INFECTED HFS participants (parasitemia > 0). There is no\n")
  cat("##   uninfected HFS group: a positive RDT/microscopy is an inclusion criterion,\n")
  cat("##   so these scores are NOT comparable to Part A's in that respect.\n")
  cat("## Outputs: H_* and figH1-H3 in transmission_pockets_dispersion_HFS_output/\n")
  cat("############################################################\n")
  out_dir <- "transmission_pockets_dispersion_HFS_output"
  dir.create(out_dir, showWarnings = FALSE)
  outp <- function(f) file.path(out_dir, f)
  MIN_N_FAC        <- 5          # min participants per facility (medians, strip plot)
  HIGH_RESPONDER_Q <- 0.80
  N_BOOT           <- if (QUICK) 100 else 500    # step 5 bootstrap replicates
  N_SUB            <- if (QUICK) 100 else 1000   # step 7a subsampling draws
  N_CAP            <- if (QUICK) 10  else 50     # step 7b draws
  CAP_PER_FACILITY <- 20
  MIN_N_GROUP      <- 30         # 15b used 50; HFS groups are smaller
  WINSOR_Q         <- c(0.01, 0.99)
  MIN_FY_PANEL     <- 4          # min facility-years to draw a panel of figure H2
  # Overlapping age range. NULL = taken from the data: the age range of
  # participants in districts with annual incidence > 250 (Middle + High),
  # i.e. the ages at which every group was sampled. Or set by hand, c(2, 10).
  AGE_COMMON       <- NULL
  TRAJ_EXCLUDE     <- "Low, stable"
  SAMPLES <- c(all_ages = "All ages", common_age = "Overlapping age range")
  SCORES  <- c(raw = "Unadjusted score", ageadj = "Age-adjusted score")
  
  HFS_raw <- read_csv(hfs_file, show_col_types = FALSE)
  needed  <- c("us_join", "year", "parasitemia", "age", AB_VAR, all_pred_vars)
  miss <- setdiff(needed, names(HFS_raw))
  if (length(miss) > 0) stop("Missing columns in ", hfs_file, ": ", paste(miss, collapse = ", "))
  DIST_COL <- intersect(c("dist_join", "district", "district.factor"), names(HFS_raw))[1]
  if (is.na(DIST_COL)) warning("No district column -- models use (1 | us_join) only.")
  
  # every antibody score is made numeric here (26 Nov fix: step 10 needs the
  # other scores too, and blank_to_na() turns every column into text)
  num_cols <- c("parasitemia", "age", intersect(c(AB_VAR, names(score_pretty)), names(HFS_raw)),
                intersect(c(inc_vars, "prevalence_tdr"), names(HFS_raw)))
  HFS <- HFS_raw %>% blank_to_na() %>%
    mutate(us_join = as.character(us_join), across(all_of(num_cols), safe_num), year = factor(year))
  HFS$district_ <- if (!is.na(DIST_COL)) as.character(HFS[[DIST_COL]]) else NA_character_
  HFS$Season    <- if ("Season" %in% names(HFS)) factor(HFS$Season) else factor(NA)
  # RDT prevalence: proportion -> percent (same guard as 7a and 15b)
  if (isTRUE(max(HFS$prevalence_tdr, na.rm = TRUE) <= 1)) HFS$prevalence_tdr <- HFS$prevalence_tdr * 100
  
  cat("\n============================================================\nSTEP 0: what the data cover\n")
  cat("HFS rows in file:", nrow(HFS), "\n")
  cat("  parasitemia: NA", sum(is.na(HFS$parasitemia)), "| zero", sum(HFS$parasitemia == 0, na.rm = TRUE),
      "| > 0", sum(HFS$parasitemia > 0, na.rm = TRUE), "\n")
  cat("  A positive RDT/microscopy is an HFS inclusion criterion: there is no uninfected HFS group,\n",
      "  so every score below may carry a boost from the current infection (see header point 2).\n")
  
  HFS_inf <- HFS %>% filter(!is.na(parasitemia), parasitemia > 0) %>%
    filter(if_all(any_of(inc_vars), ~ is.na(.x) | .x > 0))
  HFS_an <- HFS_inf %>% filter(!is.na(.data[[AB_VAR]]), !is.na(age), age > 0)
  cat("Infected HFS participants (HFS_clean):", nrow(HFS_inf),
      "| with", AB_VAR, "and age:", nrow(HFS_an), "\n")
  cat("Age (years): median", median(HFS_an$age), "| range", paste(range(HFS_an$age), collapse = " - "), "\n")
  cat("Facilities:", n_distinct(HFS_an$us_join), "| districts:", n_distinct(HFS_an$district_), "\n")
  
  # Coverage of each exposure (header point 3)
  coverage <- map_dfr(all_pred_vars, function(pv) {
    miss_d <- HFS_an %>% filter(is.na(.data[[pv]]))
    tibble(incidence_variable = pv, n_total = nrow(HFS_an), n_with_exposure = sum(!is.na(HFS_an[[pv]])),
           n_missing = nrow(miss_d), pct_missing = 100 * nrow(miss_d) / nrow(HFS_an),
           districts_missing = paste(sort(unique(miss_d$district_)), collapse = "; "))
  })
  write_csv(coverage, outp("H_step0_exposure_coverage.csv"))
  print(as.data.frame(coverage), row.names = FALSE)
  cat("RDT prevalence is assigned to HFS from the ANC data for the same district x year\n",
      "(filter_and_derive_variables.R), so HFS districts with no ANC sampling have no value\n",
      "and drop out of every prevalence analysis below.\n")
  
  # Age basis: natural spline of log(age), 3 df, fixed on the full analytic
  # sample so every subset uses the same basis (and the same column names).
  age_basis <- ns(log(HFS_an$age), df = 3)
  AGE <- c("ageS1", "ageS2", "ageS3")
  HFS_an[AGE] <- as.data.frame(unclass(age_basis)[, 1:3])
  
  if (is.null(AGE_COMMON)) {
    ref <- HFS_an$age[!is.na(HFS_an$annual_incidence_per_1000) &
                        HFS_an$annual_incidence_per_1000 > GROUP_CUTS$annual_incidence_per_1000[1]]
    AGE_COMMON <- range(ref)
  }
  cat("\nOverlapping age range (ages sampled in Middle + High districts):",
      paste(round(AGE_COMMON, 2), collapse = " - "), "years\n")
  
  # Age-adjusted score: residual from score ~ ns(log age) within the sample at
  # hand, shifted back to the sample mean so it stays on the score scale.
  age_adjust <- function(d) {
    fit <- lm(as.formula(paste(AB_VAR, "~", paste(AGE, collapse = " + "))), data = d)
    d$score_ageadj <- as.numeric(residuals(fit)) + mean(d[[AB_VAR]])
    d
  }
  winsor <- function(x, q = WINSOR_Q) { b <- quantile(x, q, names = FALSE); pmin(pmax(x, b[1]), b[2]) }
  samp_data <- list(all_ages   = HFS_an,
                    common_age = HFS_an %>% filter(age >= AGE_COMMON[1], age <= AGE_COMMON[2])) %>%
    map(~ .x %>% age_adjust() %>% mutate(score_raw = .data[[AB_VAR]], score_w = winsor(.data[[AB_VAR]])))
  
  cat("Sample sizes: all ages", nrow(samp_data$all_ages), "participants /",
      n_distinct(samp_data$all_ages$us_join), "facilities | overlapping age range",
      nrow(samp_data$common_age), "participants /", n_distinct(samp_data$common_age$us_join), "facilities\n")
  
  # One data frame per exposure x sample x score version, with the group
  dat_for <- function(pv, smp, sc = "raw") {
    d <- samp_data[[smp]] %>% filter(!is.na(.data[[pv]]))
    d$tgroup <- cut(d[[pv]], c(-Inf, GROUP_CUTS[[pv]], Inf), labels = c("Low", "Middle", "High"))
    d$y <- d[[paste0("score_", sc)]]
    d
  }
  combos <- expand_grid(pv = all_pred_vars, smp = names(SAMPLES), sc = names(SCORES))
  
  RE_TERMS <<- re_terms_for(DIST_COL)   # used by the shared helpers below
  
  # ============================================================
  # STEP 1 -- composition, then age
  # ============================================================
  cat("\n============================================================\nSTEP 1: composition and age by transmission group\n")
  age_summary <- function(a) tibble(
    age_median = median(a), age_q1 = quantile(a, 0.25, names = FALSE),
    age_q3 = quantile(a, 0.75, names = FALSE), age_min = min(a), age_max = max(a),
    pct_under5 = 100 * mean(a < 5), pct_5_14 = 100 * mean(a >= 5 & a < 15),
    pct_15plus = 100 * mean(a >= 15))
  
  composition <- pmap_dfr(expand_grid(pv = all_pred_vars, smp = names(SAMPLES)), function(pv, smp) {
    d <- dat_for(pv, smp)
    if (nrow(d) == 0) return(tibble(incidence_variable = pv, sample = smp, n_participants = 0L))
    lh  <- d %>% filter(tgroup %in% c("Low", "High")) %>% droplevels()
    kw  <- if (n_distinct(droplevels(d$tgroup)) > 1) kruskal.test(age ~ tgroup, d)$p.value else NA_real_
    wlh <- if (nlevels(lh$tgroup) == 2) wilcox.test(age ~ tgroup, lh, exact = FALSE)$p.value else NA_real_
    map_dfr(c("Low", "Middle", "High"), function(g) {
      x <- d %>% filter(tgroup == g)
      base <- tibble(incidence_variable = pv, sample = smp, tgroup = g,
                     group_label = group_labels(pv)[match(g, c("Low", "Middle", "High"))],
                     n_participants = nrow(x), n_facilities = n_distinct(x$us_join),
                     n_districts = n_distinct(x$district_, na.rm = TRUE))
      if (nrow(x) == 0) return(base)
      tb <- sort(table(x$district_), decreasing = TRUE)
      bind_cols(base, tibble(
        districts = paste0(names(tb), " (", as.integer(tb), ")", collapse = "; "),
        exposure_range = paste(round(range(x[[pv]]), 1), collapse = "-"),
        per_facility_median = median(table(x$us_join)), per_facility_max = max(table(x$us_join)),
        largest_facility_share_pct = 100 * max(table(x$us_join)) / nrow(x),
        largest_district_share_pct = if (all(is.na(x$district_))) NA_real_ else 100 * max(tb) / nrow(x),
        pct_dry_season = 100 * mean(x$Season == "Dry", na.rm = TRUE),
        years = paste(names(table(droplevels(x$year))), table(droplevels(x$year)),
                      sep = ": ", collapse = "; ")),
        age_summary(x$age),
        tibble(kruskal_age_p_3groups = kw, wilcoxon_age_p_low_vs_high = wlh))
    })
  })
  write_csv(composition, outp("H_step1_group_composition_and_age.csv"))
  cat("\n--- Participants, facilities and districts per group (READ THIS FIRST) ---\n")
  pr(composition %>% select(incidence_variable, sample, group_label, n_participants, n_facilities,
                            n_districts, per_facility_median, largest_district_share_pct))
  cat("\n--- Districts making up each group (factual note, not an objection) ---\n")
  print(composition %>% filter(sample == "all_ages") %>%
          select(incidence_variable, tgroup, districts) %>% as.data.frame(), row.names = FALSE)
  cat("\n--- Age by group (years) ---\n")
  pr(composition %>% select(incidence_variable, sample, tgroup, age_median, age_q1, age_q3, age_min,
                            age_max, pct_under5, pct_5_14, pct_15plus,
                            kruskal_age_p_3groups, wilcoxon_age_p_low_vs_high, pct_dry_season))
  cat("\nIf age_median and pct_15plus differ between Low and High in the all-ages sample, the\n",
      "all-ages SD ratio is partly an age effect. The overlapping-age sample is the clean comparison.\n")
  
  # 1b -- SD of the score by age band x group: the most transparent view of
  #       whether the low group's spread is its age mix
  age_band <- function(a) cut(a, c(-Inf, 5, 11, 15, Inf), right = FALSE,
                              labels = c("<5 y", "5-10 y", "11-14 y", "15+ y"))
  by_ageband <- map_dfr(all_pred_vars, function(pv)
    dat_for(pv, "all_ages") %>% mutate(age_band = age_band(age)) %>%
      group_by(tgroup, age_band) %>%
      summarise(n = n(), facilities = n_distinct(us_join), mean = mean(y),
                sd = sd_or_na(y), mad = mad_or_na(y), .groups = "drop") %>%
      mutate(incidence_variable = pv, .before = 1))
  write_csv(by_ageband, outp("H_step1b_score_by_ageband_and_group.csv"))
  cat("\n--- Cumulative score by age band x group (all ages, unadjusted) ---\n")
  pr(by_ageband)
  cat("Empty cells show where a group was not sampled at that age: those are the ages the\n",
      "all-ages SD ratio would be comparing across.\n")
  
  # 1c -- score-age slope per group, and whether it differs by group
  age_slopes <- map_dfr(all_pred_vars, function(pv) {
    d <- dat_for(pv, "all_ages")
    p_int <- tryCatch(anova(lm(y ~ age + tgroup, d), lm(y ~ age * tgroup, d))[["Pr(>F)"]][2],
                      error = function(e) NA_real_)
    map_dfr(c("Low", "Middle", "High"), function(g) {
      x <- d %>% filter(tgroup == g)
      if (nrow(x) < 10 || sd(x$age) == 0)
        return(tibble(incidence_variable = pv, tgroup = g, n = nrow(x)))
      ct <- summary(lm(y ~ age, x))$coefficients
      tibble(incidence_variable = pv, tgroup = g, n = nrow(x),
             age_range = paste(round(range(x$age), 1), collapse = "-"),
             slope_per_10y = 10 * ct["age", 1], se_per_10y = 10 * ct["age", 2],
             p = ct["age", 4], p_slope_differs_by_group = p_int)
    })
  })
  write_csv(age_slopes, outp("H_step1c_score_age_slope_by_group.csv"))
  cat("\n--- Score vs age, per 10 years, by group (descriptive lm) ---\n")
  pr(age_slopes)
  
  # ============================================================
  # STEP 2 -- dispersion per transmission group
  # ============================================================
  cat("\n============================================================\nSTEP 2: dispersion by transmission group\n")
  dispersion <- pmap_dfr(combos, function(pv, smp, sc) {
    d <- dat_for(pv, smp, sc)
    if (nrow(d) == 0) return(tibble())
    thr <- quantile(d$y, HIGH_RESPONDER_Q, names = FALSE)
    map_dfr(c("Low", "Middle", "High"), function(g) {
      x <- d %>% filter(tgroup == g)
      base <- tibble(incidence_variable = pv, sample = smp, score = sc, tgroup = g,
                     group_label = group_labels(pv)[match(g, c("Low", "Middle", "High"))],
                     n = nrow(x), n_facilities = n_distinct(x$us_join))
      if (nrow(x) < 3) return(base)
      fac <- x %>% group_by(us_join) %>% filter(n() >= MIN_N_FAC) %>%
        summarise(med = median(y), .groups = "drop")
      bind_cols(base, tibble(
        mean = mean(x$y), median = median(x$y), sd = sd(x$y), mad = mad(x$y), iqr = IQR(x$y),
        p10 = quantile(x$y, 0.1, names = FALSE), p90 = quantile(x$y, 0.9, names = FALSE),
        skewness = skewness(x$y), pct_high_responders = 100 * mean(x$y > thr),
        icc_facility_district = icc_of(x), n_facilities_with_5plus = nrow(fac),
        sd_facility_medians = if (nrow(fac) >= 3) sd(fac$med) else NA_real_,
        high_responder_threshold = thr))
    })
  })
  write_csv(dispersion, outp("H_step2_dispersion_by_group.csv"))
  pr(dispersion %>% select(incidence_variable, sample, score, tgroup, n, n_facilities, mean, sd, mad,
                           p10, p90, skewness, pct_high_responders, icc_facility_district))
  
  # ============================================================
  # STEP 3 -- leave-one-facility-out
  # ============================================================
  cat("\n============================================================\nSTEP 3: leave-one-facility-out\n")
  loo <- pmap_dfr(combos, function(pv, smp, sc) {
    d <- dat_for(pv, smp, sc)
    map_dfr(c("Low", "Middle", "High"), function(g) {
      dg <- d %>% filter(tgroup == g)
      if (n_distinct(dg$us_join) < 2) return(tibble())
      map_dfr(unique(dg$us_join), function(f) {
        dd <- dg %>% filter(us_join != f)
        tibble(incidence_variable = pv, sample = smp, score = sc, tgroup = g,
               dropped_facility = f, n = nrow(dd), sd = sd_or_na(dd$y), icc = icc_of(dd))
      })
    })
  })
  loo_sum <- loo %>% group_by(incidence_variable, sample, score, tgroup) %>%
    summarise(n_facilities = n(),
              sd_min = suppressWarnings(min(sd, na.rm = TRUE)),
              sd_max = suppressWarnings(max(sd, na.rm = TRUE)),
              icc_min = suppressWarnings(min(icc, na.rm = TRUE)),
              icc_max = suppressWarnings(max(icc, na.rm = TRUE)),
              facility_whose_removal_lowers_sd_most = dropped_facility[which.min(sd)],
              .groups = "drop")
  write_csv(loo, outp("H_step3_leave_one_facility_out_all.csv"))
  write_csv(loo_sum, outp("H_step3_leave_one_facility_out_summary.csv"))
  pr(loo_sum)
  cat("A single facility drives the result if sd_min for the Low group falls to the High group's SD.\n")
  
  # ============================================================
  # STEP 4 -- location-scale mixed models (the formal test)
  # ============================================================
  # Fitted on the raw score. From M2 on, age enters the mean AND the variance,
  # so the exposure slope in the variance is the change in spread with
  # transmission AT A GIVEN AGE. disp_slope < 0 = more spread at LOWER
  # transmission (log scale of the dispersion parameter, as in 15b).
  cat("\n============================================================\nSTEP 4: location-scale models\n")
  ls_data <- function(pv, smp) {
    dat_for(pv, smp, "raw") %>%
      mutate(PV = zs(.data[[pv]]), logpara = log10(parasitemia)) %>%
      droplevels() %>% as.data.frame()
  }
  ls_fit <- function(dd, mean_rhs, disp0, add, yv = "y") {
    mean_rhs <- mean_rhs[!is.na(mean_rhs) & nzchar(mean_rhs)]
    na <- tibble(n = nrow(dd), facilities = n_distinct(dd$us_join), disp_slope = NA_real_,
                 disp_slope_se = NA_real_, LRT_p = NA_real_, pdHess = NA, random_effects = NA_character_)
    if (!HAS_TMB || nrow(dd) < 50 || n_distinct(dd$us_join) < 3) return(na)
    f0 <- as.formula(paste("~", if (length(disp0)) paste(disp0, collapse = " + ") else "1"))
    f1 <- as.formula(paste("~", paste(c(disp0, add), collapse = " + ")))
    for (re in RE_TERMS) {
      fx <- as.formula(paste(yv, "~", paste(c(mean_rhs, re), collapse = " + ")))
      m0 <- tryCatch(suppressWarnings(glmmTMB::glmmTMB(fx, data = dd, dispformula = f0)),
                     error = function(e) NULL)
      m1 <- tryCatch(suppressWarnings(glmmTMB::glmmTMB(fx, data = dd, dispformula = f1)),
                     error = function(e) NULL)
      if (is.null(m0) || is.null(m1)) next
      b  <- glmmTMB::fixef(m1)$disp
      if (!add %in% names(b)) next
      se <- tryCatch(sqrt(diag(vcov(m1)$disp)), error = function(e) rep(NA_real_, length(b)))
      return(na %>% mutate(disp_slope = b[[add]], disp_slope_se = unname(se[match(add, names(b))]),
                           LRT_p = lrt_p(m0, m1),
                           pdHess = isTRUE(m0$sdr$pdHess) && isTRUE(m1$sdr$pdHess),
                           random_effects = re))
    }
    na
  }
  ls_specs <- function(dd) {
    yr <- if (nlevels(dd$year) > 1) "year" else NULL
    se <- if (n_distinct(na.omit(dd$Season)) > 1) "Season" else NULL
    list(
      M1_ANC_spec      = list(mean = c("PV", yr),              disp0 = character(0),      add = "PV"),
      M2_age_adjusted  = list(mean = c("PV", yr, AGE),         disp0 = AGE,               add = "PV"),
      M3_plus_season   = list(mean = c("PV", yr, AGE, se),     disp0 = c(AGE, se),        add = "PV"),
      M4_PV_x_age_mean = list(mean = c(paste0("PV * (", paste(AGE, collapse = " + "), ")"), yr),
                              disp0 = AGE, add = "PV"),
      M5_plus_density  = list(mean = c("PV", yr, AGE, "logpara"), disp0 = c(AGE, "logpara"), add = "PV"),
      M6_winsorised    = list(mean = c("PV", yr, AGE),         disp0 = AGE, add = "PV", y = "score_w"))
  }
  model_notes <- c(
    M1_ANC_spec      = "15b specification, NO age adjustment: not interpretable on its own in HFS",
    M2_age_adjusted  = "ADJUSTED TEST: age spline in mean and variance",
    M3_plus_season   = "M2 + Season (7a HFS covariates)",
    M4_PV_x_age_mean = "M2 + exposure x age in the mean (age-acquisition curve may differ)",
    M5_plus_density  = "M2 + log10 parasitaemia in mean and variance (current infection)",
    M6_winsorised    = "M2 on the score winsorised at P1/P99 (long lower tail)")
  ls_one <- function(pv, smp) {
    dd <- ls_data(pv, smp)
    imap_dfr(ls_specs(dd), function(s, nm)
      bind_cols(tibble(incidence_variable = pv, sample = smp, model = nm),
                ls_fit(dd, s$mean, s$disp0, s$add, if (is.null(s$y)) "y" else s$y),
                tibble(note = unname(model_notes[nm]))))
  }
  spread_tests <- pmap_dfr(expand_grid(pv = all_pred_vars, smp = names(SAMPLES)), function(pv, smp) {
    d <- dat_for(pv, smp)
    if (nrow(d) == 0) return(tibble(incidence_variable = pv, sample = smp))
    ls_one(pv, smp) %>%
      mutate(brown_forsythe_p_unadjusted = brown_forsythe(d$y, d$tgroup),
             brown_forsythe_p_ageadj = brown_forsythe(dat_for(pv, smp, "ageadj")$y, d$tgroup))
  })
  write_csv(spread_tests, outp("H_step4_location_scale_tests.csv"))
  pr(spread_tests %>% select(incidence_variable, sample, model, n, facilities, disp_slope,
                             disp_slope_se, LRT_p, pdHess, random_effects))
  cat("\ndisp_slope < 0 = more spread at LOWER transmission. M1 is 15b's own specification and is\n",
      "shown only for comparability: in HFS it is confounded by age, so M2 is the test to read.\n",
      "pdHess FALSE = the fit did not converge properly; treat that row as missing.\n")
  
  # ============================================================
  # STEP 5 -- Low vs High in one number (facility-cluster bootstrap)
  # ============================================================
  cat("\n============================================================\nSTEP 5: low vs high (bootstrap)\n")
  set.seed(20261126)
  low_high <- pmap_dfr(combos, function(pv, smp, sc) {
    d  <- dat_for(pv, smp, sc)
    lo <- d %>% filter(tgroup == "Low"); hi <- d %>% filter(tgroup == "High")
    base <- tibble(incidence_variable = pv, sample = smp, score = sc,
                   n_low = nrow(lo), n_high = nrow(hi),
                   facilities_low = n_distinct(lo$us_join), facilities_high = n_distinct(hi$us_join),
                   districts_low = n_distinct(lo$district_), districts_high = n_distinct(hi$district_))
    if (nrow(lo) < 3 || nrow(hi) < 3)
      return(base %>% mutate(note = "Low or High group (nearly) empty: nothing to compare"))
    bt <- replicate(N_BOOT, {
      bl <- boot_group(lo); bh <- boot_group(hi)
      c(sd_ratio = sd(bl$y) / sd(bh$y), mad_ratio = mad(bl$y) / mad(bh$y),
        icc_diff = icc_of(bl) - icc_of(bh))
    })
    lh <- d %>% filter(tgroup %in% c("Low", "High"))
    il <- icc_of(lo); ih <- icc_of(hi)
    base %>% mutate(
      sd_low = sd(lo$y), sd_high = sd(hi$y), sd_ratio_low_high = sd(lo$y) / sd(hi$y),
      sd_ratio_lo95 = q95(bt["sd_ratio", ])[1], sd_ratio_hi95 = q95(bt["sd_ratio", ])[2],
      variance_ratio_low_high = (sd(lo$y) / sd(hi$y))^2,
      mad_low = mad(lo$y), mad_high = mad(hi$y), mad_ratio_low_high = mad(lo$y) / mad(hi$y),
      mad_ratio_lo95 = q95(bt["mad_ratio", ])[1], mad_ratio_hi95 = q95(bt["mad_ratio", ])[2],
      icc_low = il, icc_high = ih, icc_diff_low_minus_high = il - ih,
      icc_diff_lo95 = q95(bt["icc_diff", ])[1], icc_diff_hi95 = q95(bt["icc_diff", ])[2],
      brown_forsythe_p_low_vs_high = brown_forsythe(lh$y, lh$tgroup), n_boot = N_BOOT,
      note = if (n_distinct(lo$us_join) < 5)
        "Low group has < 5 facilities: the cluster bootstrap CI is unreliable" else "")
  })
  write_csv(low_high, outp("H_step5_low_vs_high.csv"))
  pr(low_high %>% select(incidence_variable, sample, score, n_low, facilities_low, n_high,
                         facilities_high, sd_low, sd_high, sd_ratio_low_high, sd_ratio_lo95,
                         sd_ratio_hi95, mad_ratio_low_high, icc_diff_low_minus_high, note))
  cat("\nSD ratio > 1 = more dispersion at LOW transmission. Read the age-adjusted score in the\n",
      "overlapping age range as the primary row, and the MAD ratio as the outlier-resistant check.\n")
  
  # ============================================================
  # STEP 6 -- ANC bridge: does 15b's contrast survive in INFECTED women?
  # ============================================================
  # Every HFS participant is infected, which 15b deliberately avoided. This
  # step runs 15b's comparison (gravidity pooled) twice in the ANC data:
  # in uninfected women (should reproduce 15b: SD ratio ~1.41 for incidence,
  # ~1.48 for prevalence) and in infected women (parasitemia > 0). It is the
  # only place where infection status changes and nothing else does.
  #   ratio stays ~1.4 in infected women -> being infected does not by itself
  #     erase the pattern, so an HFS null is more likely about age/design.
  #   ratio collapses in infected women -> an infected-only population cannot
  #     test this question, and the HFS result cannot settle it either way.
  cat("\n============================================================\nSTEP 6: ANC bridge (uninfected vs infected)\n")
  bridge <- tibble(note = paste("ANC file not found:", anc_file, "-- step 6 skipped"))
  if (file.exists(anc_file)) {
    recode_grav <- function(x) {
      x <- tolower(trimws(as.character(x)))
      factor(case_when(x %in% c("multigravida", "multigravidae", "multi") ~ "multigravidae",
                       x %in% c("primigravida", "primigravidae", "primi") ~ "primigravidae",
                       TRUE ~ NA_character_), levels = c("primigravidae", "multigravidae"))
    }
    ANC_raw <- read_csv(anc_file, show_col_types = FALSE)
    ADIST <- intersect(c("dist_join", "district", "district.factor"), names(ANC_raw))[1]
    anum  <- c("parasitemia", "age", AB_VAR, intersect(c(inc_vars, "prevalence_tdr"), names(ANC_raw)))
    ANC <- ANC_raw %>% blank_to_na() %>%
      mutate(us_join = as.character(us_join), across(all_of(anum), safe_num), year = factor(year),
             pregnancy_status = recode_grav(pregnancy_status))
    ANC$district_ <- if (!is.na(ADIST)) as.character(ANC[[ADIST]]) else NA_character_
    if (isTRUE(max(ANC$prevalence_tdr, na.rm = TRUE) <= 1)) ANC$prevalence_tdr <- ANC$prevalence_tdr * 100
    ANC <- ANC %>%
      filter(!is.na(parasitemia), !is.na(pregnancy_status), !is.na(.data[[AB_VAR]])) %>%
      filter(if_all(any_of(inc_vars), ~ is.na(.x) | .x > 0))
    set.seed(20261127)
    bridge <- pmap_dfr(expand_grid(status = c("uninfected", "infected"), pv = all_pred_vars),
                       function(status, pv) {
                         d <- ANC %>% filter(if (status == "uninfected") parasitemia == 0 else parasitemia > 0,
                                             !is.na(.data[[pv]]))
                         d$tgroup <- cut(d[[pv]], c(-Inf, GROUP_CUTS[[pv]], Inf), labels = c("Low", "Middle", "High"))
                         d$y <- d[[AB_VAR]]
                         lo <- d %>% filter(tgroup == "Low"); hi <- d %>% filter(tgroup == "High")
                         bt <- if (nrow(lo) > 2 && nrow(hi) > 2)
                           replicate(N_BOOT, sd(boot_group(lo)$y) / sd(boot_group(hi)$y)) else NA_real_
                         dd <- d %>% mutate(PV = zs(.data[[pv]])) %>% droplevels() %>% as.data.frame()
                         ls <- ls_fit(dd, c("PV", if (nlevels(dd$year) > 1) "year"), character(0), "PV")
                         tibble(population = paste("ANC", status), incidence_variable = pv,
                                n_low = nrow(lo), facilities_low = n_distinct(lo$us_join),
                                age_median_low = median(lo$age, na.rm = TRUE),
                                n_high = nrow(hi), facilities_high = n_distinct(hi$us_join),
                                age_median_high = median(hi$age, na.rm = TRUE),
                                sd_low = sd_or_na(lo$y), sd_high = sd_or_na(hi$y),
                                sd_ratio_low_high = sd_or_na(lo$y) / sd_or_na(hi$y),
                                sd_ratio_lo95 = q95(bt)[1], sd_ratio_hi95 = q95(bt)[2],
                                ls_disp_slope = ls$disp_slope, ls_LRT_p = ls$LRT_p)
                       })
    write_csv(bridge, outp("H_step6_ANC_bridge_uninfected_vs_infected.csv"))
  }
  pr(bridge)
  
  # ============================================================
  # STEP 7 -- sample-size checks (as 15b step 7)
  # ============================================================
  # 7a The High group is repeatedly cut down to the Low group's structure (same
  #    number of facilities, each given the size of a randomly paired Low
  #    facility). share_draws_high_ge_low near 0 = the Low dispersion is NOT
  #    reproduced by giving High the same sample structure.
  # 7b Every facility cut to at most CAP_PER_FACILITY participants.
  cat("\n============================================================\nSTEP 7: sample-size checks\n")
  sd_fac_medians <- function(d) {
    m <- d %>% group_by(us_join) %>% filter(n() >= MIN_N_FAC) %>%
      summarise(med = median(y), .groups = "drop")
    if (nrow(m) >= 3) sd(m$med) else NA_real_
  }
  three_stats <- function(d) c(sd = sd_or_na(d$y), icc = icc_of(d), sd_fac_medians = sd_fac_medians(d))
  subsample_like <- function(big, small) {
    sizes <- as.integer(table(small$us_join))
    fac   <- sample(unique(big$us_join), min(length(sizes), n_distinct(big$us_join)))
    sizes <- sample(sizes, length(fac))
    bind_rows(lapply(seq_along(fac), function(i) {
      f <- big %>% filter(us_join == fac[i])
      f[sample(nrow(f), min(nrow(f), sizes[i])), , drop = FALSE]
    }))
  }
  set.seed(20261128)
  matched_sub <- pmap_dfr(combos, function(pv, smp, sc) {
    d  <- dat_for(pv, smp, sc)
    lo <- d %>% filter(tgroup == "Low"); hi <- d %>% filter(tgroup == "High")
    if (nrow(lo) < 3 || nrow(hi) < 3)
      return(tibble(incidence_variable = pv, sample = smp, score = sc,
                    note = "Low or High group (nearly) empty"))
    if (n_distinct(hi$us_join) < n_distinct(lo$us_join))
      warning(pv, " / ", smp, " / ", sc, ": High has fewer facilities than Low.")
    obs_lo <- three_stats(lo); obs_hi <- three_stats(hi)
    sims <- replicate(N_SUB, three_stats(subsample_like(hi, lo)))
    map_dfr(rownames(sims), function(st) tibble(
      incidence_variable = pv, sample = smp, score = sc, statistic = st,
      low_observed = obs_lo[[st]], high_observed_full = obs_hi[[st]],
      high_subsampled_median = median(sims[st, ], na.rm = TRUE),
      high_subsampled_p2.5 = quantile(sims[st, ], 0.025, na.rm = TRUE, names = FALSE),
      high_subsampled_p97.5 = quantile(sims[st, ], 0.975, na.rm = TRUE, names = FALSE),
      share_draws_high_ge_low = mean(sims[st, ] >= obs_lo[[st]], na.rm = TRUE),
      n_low = nrow(lo), facilities_low = n_distinct(lo$us_join), n_draws = N_SUB))
  })
  write_csv(matched_sub, outp("H_step7a_matched_subsampling.csv"))
  pr(matched_sub %>% filter(is.na(statistic) | statistic == "sd") %>%
       select(any_of(c("incidence_variable", "sample", "score", "statistic", "low_observed",
                       "high_observed_full", "high_subsampled_median", "high_subsampled_p97.5",
                       "share_draws_high_ge_low", "note"))))
  
  set.seed(20261129)
  capped <- pmap_dfr(combos, function(pv, smp, sc) {
    d <- dat_for(pv, smp, sc) %>% group_by(us_join) %>% filter(n() >= MIN_N_FAC) %>% ungroup()
    if (nrow(d) == 0) return(tibble())
    map_dfr(seq_len(N_CAP), function(b) {
      d %>% group_by(us_join) %>% slice_sample(n = CAP_PER_FACILITY) %>% ungroup() %>%
        group_by(tgroup) %>% group_modify(function(x, key) {
          s <- three_stats(x)
          tibble(n = nrow(x), facilities = n_distinct(x$us_join), sd = s[["sd"]],
                 icc = s[["icc"]], sd_fac_medians = s[["sd_fac_medians"]])
        }) %>% ungroup()
    }) %>% group_by(tgroup) %>%
      summarise(across(c(n, facilities, sd, icc, sd_fac_medians), ~ mean(.x, na.rm = TRUE)),
                .groups = "drop") %>%
      mutate(incidence_variable = pv, sample = smp, score = sc,
             cap_per_facility = CAP_PER_FACILITY, n_draws = N_CAP, .before = 1)
  })
  write_csv(capped, outp("H_step7b_equal_per_facility.csv"))
  pr(capped)
  
  # ============================================================
  # STEP 8 -- district sensitivity
  # ============================================================
  # SD ratios use the age-adjusted score; the test is model M2 (age-adjusted).
  cat("\n============================================================\nSTEP 8: district sensitivity\n")
  group_stats <- function(d) {
    lo <- d %>% filter(tgroup == "Low"); hi <- d %>% filter(tgroup == "High")
    ok <- nrow(lo) >= MIN_N_GROUP && nrow(hi) >= MIN_N_GROUP &&
      n_distinct(lo$us_join) >= 3 && n_distinct(hi$us_join) >= 3
    tibble(n_low = nrow(lo), n_high = nrow(hi), districts_low = n_distinct(lo$district_),
           facilities_low = n_distinct(lo$us_join), facilities_high = n_distinct(hi$us_join),
           sd_low = sd_or_na(lo$y), sd_high = sd_or_na(hi$y),
           sd_ratio_low_high = if (ok) sd(lo$y) / sd(hi$y) else NA_real_, comparable = ok)
  }
  m2_on <- function(dsub, pv) {
    dd <- dsub %>% mutate(PV = zs(.data[[pv]]), logpara = log10(parasitemia)) %>%
      droplevels() %>% as.data.frame()
    s <- ls_specs(dd)$M2_age_adjusted
    ls_fit(dd, s$mean, s$disp0, s$add) %>% select(M2_disp_slope = disp_slope, M2_LRT_p = LRT_p)
  }
  loo_dist <- pmap_dfr(expand_grid(pv = all_pred_vars, smp = names(SAMPLES)), function(pv, smp) {
    d_adj <- dat_for(pv, smp, "ageadj"); d_raw <- dat_for(pv, smp, "raw")
    ds <- sort(unique(na.omit(d_adj$district_)))
    if (length(ds) == 0) return(tibble())
    map_dfr(ds, function(dist)
      bind_cols(tibble(incidence_variable = pv, sample = smp, dropped_district = dist,
                       n_dropped = sum(d_adj$district_ == dist, na.rm = TRUE)),
                group_stats(d_adj %>% filter(district_ != dist)),
                m2_on(d_raw %>% filter(district_ != dist), pv)))
  })
  write_csv(loo_dist, outp("H_step8a_leave_one_district_out.csv"))
  pr(loo_dist %>% select(incidence_variable, sample, dropped_district, n_dropped, n_low, n_high,
                         sd_ratio_low_high, M2_disp_slope, M2_LRT_p, comparable))
  
  if (!"trajectory" %in% names(HFS)) {
    warning("No 'trajectory' column in ", hfs_file, " -- step 8b skipped.")
    traj_sens <- tibble(note = "trajectory column absent; step 8b not run")
  } else {
    excl <- HFS %>% filter(str_squish(as.character(trajectory)) == TRAJ_EXCLUDE) %>%
      distinct(district_) %>% pull(district_) %>% sort()
    cat("Districts classified '", TRAJ_EXCLUDE, "': ", paste(excl, collapse = ", "), "\n", sep = "")
    traj_sens <- pmap_dfr(expand_grid(pv = all_pred_vars, smp = names(SAMPLES)), function(pv, smp) {
      d_adj <- dat_for(pv, smp, "ageadj"); d_raw <- dat_for(pv, smp, "raw")
      bind_rows(
        bind_cols(tibble(incidence_variable = pv, sample = smp, analysis = "All districts"),
                  group_stats(d_adj), m2_on(d_raw, pv)),
        bind_cols(tibble(incidence_variable = pv, sample = smp,
                         analysis = paste0("Excluding '", TRAJ_EXCLUDE, "' districts")),
                  group_stats(d_adj %>% filter(!district_ %in% excl)),
                  m2_on(d_raw %>% filter(!district_ %in% excl), pv)))
    }) %>% mutate(excluded_districts = paste(excl, collapse = "; "))
  }
  write_csv(traj_sens, outp("H_step8b_excluding_low_stable_districts.csv"))
  pr(traj_sens)
  cat("\nIf 'comparable' is FALSE the group is too small after the exclusion: the location-scale\n",
      "test (which uses transmission continuously) is then the informative result, not the SD ratio.\n")
  
  # ============================================================
  # STEP 9 -- side by side with 15b, and the headline
  # ============================================================
  cat("\n============================================================\nSTEP 9: HFS vs ANC (15b) and headline\n")
  hfs_side <- low_high %>% filter(!is.na(sd_ratio_low_high)) %>%
    left_join(spread_tests %>% filter(model %in% c("M1_ANC_spec", "M2_age_adjusted")) %>%
                select(incidence_variable, sample, model, LRT_p) %>%
                pivot_wider(names_from = model, values_from = LRT_p,
                            names_prefix = "LS_p_"),
              by = c("incidence_variable", "sample")) %>%
    transmute(analysis = paste0("HFS infected (", SAMPLES[sample], ", ", SCORES[score], ")"),
              incidence_variable, n_low, facilities_low, n_high, facilities_high,
              sd_ratio_low_high, sd_ratio_lo95, sd_ratio_hi95,
              LS_p_unadjusted = LS_p_M1_ANC_spec, LS_p_age_adjusted = LS_p_M2_age_adjusted)
  f15b <- file.path(ab_dir, "D_step5_low_vs_high.csv")
  if (file.exists(f15b)) {
    anc_side <- read_csv(f15b, show_col_types = FALSE) %>% filter(gravidity == "All") %>%
      transmute(analysis = "ANC uninfected, published (15b)", incidence_variable,
                n_low, facilities_low, n_high, facilities_high,
                sd_ratio_low_high, sd_ratio_lo95 = sd_ratio_lo95, sd_ratio_hi95 = sd_ratio_hi95,
                LS_p_unadjusted = NA_real_, LS_p_age_adjusted = NA_real_)
    hfs_side <- bind_rows(anc_side, hfs_side)
  } else cat("15b output not found at", f15b, "-- HFS rows only. Run 15b for the side-by-side.\n")
  if (nrow(bridge) > 0 && "sd_ratio_low_high" %in% names(bridge))
    hfs_side <- bind_rows(hfs_side, bridge %>%
                            transmute(analysis = paste0(population, " (step 6 bridge)"), incidence_variable,
                                      n_low, facilities_low, n_high, facilities_high,
                                      sd_ratio_low_high, sd_ratio_lo95, sd_ratio_hi95,
                                      LS_p_unadjusted = ls_LRT_p, LS_p_age_adjusted = NA_real_))
  write_csv(hfs_side, outp("H_step9_side_by_side_with_15b.csv"))
  pr(hfs_side)
  cat("\nAbsolute SDs are not comparable between datasets (scores are z-standardised within\n",
      "dataset) and the populations differ in infection status and age. Compare RATIOS and\n",
      "DIRECTIONS only.\n")
  
  # ---- HEADLINE: the block to read / send back ----
  headline <- function() {
    cat("\n============================================================\n")
    cat("HEADLINE -- HFS dispersion of cumulative antibodies by transmission\n")
    cat("============================================================\n")
    for (pv in all_pred_vars) {
      cat("\n## ", inc_pretty[[pv]], "\n", sep = "")
      cmp <- composition %>% filter(incidence_variable == pv, sample == "all_ages")
      if (nrow(cmp) == 0 || sum(cmp$n_participants, na.rm = TRUE) == 0) {
        cat("  No participants with this exposure (see step 0): analysis not possible.\n"); next
      }
      for (i in seq_len(nrow(cmp))) with(cmp[i, ], cat(sprintf(
        "  %-18s n=%4d  facilities=%2d  districts=%2d  age median %.1f y (%.1f-%.1f)\n",
        group_label, n_participants, n_facilities, n_districts,
        age_median %||% NA_real_, age_min %||% NA_real_, age_max %||% NA_real_)))
      for (smp in names(SAMPLES)) {
        r <- low_high %>% filter(incidence_variable == pv, sample == smp, score == "ageadj")
        t1 <- spread_tests %>% filter(incidence_variable == pv, sample == smp, model == "M1_ANC_spec")
        t2 <- spread_tests %>% filter(incidence_variable == pv, sample == smp, model == "M2_age_adjusted")
        s7 <- matched_sub %>% filter(incidence_variable == pv, sample == smp, score == "ageadj",
                                     statistic == "sd")
        l3 <- loo_sum %>% filter(incidence_variable == pv, sample == smp, score == "ageadj",
                                 tgroup == "Low")
        cat("  -- ", SAMPLES[[smp]], " --\n", sep = "")
        if (nrow(r) == 0 || is.na(r$sd_ratio_low_high[1])) { cat("     not estimable\n"); next }
        cat(sprintf("     SD ratio low/high (age-adjusted score): %.2f (95%% CI %.2f-%.2f), n_low=%d in %d facilities\n",
                    r$sd_ratio_low_high[1], r$sd_ratio_lo95[1], r$sd_ratio_hi95[1],
                    r$n_low[1], r$facilities_low[1]))
        cat(sprintf("     Location-scale P: unadjusted %s | AGE-ADJUSTED %s (slope %s)\n",
                    fmt_p(t1$LRT_p[1]), fmt_p(t2$LRT_p[1]),
                    ifelse(is.na(t2$disp_slope[1]), "NA", sprintf("%+.3f", t2$disp_slope[1]))))
        if (nrow(s7) > 0) cat(sprintf("     Matched subsampling: share of draws High >= Low = %.2f\n",
                                      s7$share_draws_high_ge_low[1]))
        if (nrow(l3) > 0) cat(sprintf("     Leave-one-facility-out SD in Low: %.2f-%.2f\n",
                                      l3$sd_min[1], l3$sd_max[1]))
        if (nzchar(r$note[1])) cat("     NOTE: ", r$note[1], "\n", sep = "")
      }
      nc <- composition %>% filter(incidence_variable == pv, sample == "common_age")
      if (nrow(nc) > 0) {
        lo <- nc %>% filter(tgroup == "Low"); hi <- nc %>% filter(tgroup == "High")
        enough <- nrow(lo) > 0 && !is.na(lo$n_participants[1]) &&
          lo$n_participants[1] >= MIN_N_GROUP && lo$n_facilities[1] >= 3
        cat(sprintf("  Overlapping age range (%.1f-%.1f y): Low n=%s in %s facilities -> %s\n",
                    AGE_COMMON[1], AGE_COMMON[2],
                    ifelse(nrow(lo) > 0, lo$n_participants[1], 0),
                    ifelse(nrow(lo) > 0, lo$n_facilities[1], 0),
                    if (enough) "large enough to interpret" else
                      "TOO SMALL to interpret: report these numbers, do not rely on the all-ages figure alone"))
      }
    }
    cat("\nAlways report alongside: every HFS participant is infected by inclusion criterion;\n")
    cat("the age mix differs between groups (step 1); RDT prevalence is missing for HFS\n")
    cat("districts without ANC sampling (step 0).\n")
  }
  `%||%` <- function(a, b) if (length(a) == 0 || is.na(a)) b else a
  
  # ============================================================
  # STEP 10 -- ALL antibody scores, not only cumulative exposure
  # ============================================================
  # (Added 26 Nov 2026 at Helena's request.) The other scores act as a control:
  # if rising dispersion at low transmission is about ACCUMULATED exposure
  # history, it should be strongest for the cumulative-exposure score and
  # weakest or absent for the recent-exposure score, because short-lived
  # responses do not accumulate. If every score behaves the same way, that
  # points to sample composition (age, who was enrolled where) rather than
  # exposure history, and should be read as a warning, not as support.
  # For each score: SD ratio Low/High (age-adjusted score, bootstrap CI) and
  # the location-scale test unadjusted (M1) and age-adjusted (M2), in both
  # samples, with BH FDR across scores within exposure x sample.
  cat("\n============================================================\nSTEP 10: all antibody scores (control)\n")
  ALL_SCORES <- intersect(names(score_pretty), names(HFS))
  ALL_SCORES <- setdiff(ALL_SCORES, "score_pregnancy")   # ANC1 only, not in HFS
  cat("Scores found in the HFS file:", paste(ALL_SCORES, collapse = ", "), "\n")
  
  # Per-score data: same rows as the main analysis wherever the score exists,
  # same age basis, each score age-adjusted on its own.
  score_data <- function(sv, smp) {
    d <- samp_data[[smp]] %>% filter(!is.na(.data[[sv]]))
    if (nrow(d) < 20) return(NULL)
    fit <- lm(as.formula(paste(sv, "~", paste(AGE, collapse = " + "))), data = d)
    d$score_raw    <- d[[sv]]
    d$score_ageadj <- as.numeric(residuals(fit)) + mean(d[[sv]])
    d$score_w      <- winsor(d[[sv]])
    d
  }
  set.seed(20261130)
  multi_score <- pmap_dfr(expand_grid(sv = ALL_SCORES, pv = all_pred_vars, smp = names(SAMPLES)),
                          function(sv, pv, smp) {
                            d0 <- score_data(sv, smp)
                            base <- tibble(score = sv, score_label = unname(score_pretty[sv]),
                                           incidence_variable = pv, sample = smp)
                            if (is.null(d0)) return(base %>% mutate(note = "too few participants with this score"))
                            d <- d0 %>% filter(!is.na(.data[[pv]]))
                            d$tgroup <- cut(d[[pv]], c(-Inf, GROUP_CUTS[[pv]], Inf), labels = c("Low", "Middle", "High"))
                            d$y <- d$score_ageadj
                            lo <- d %>% filter(tgroup == "Low"); hi <- d %>% filter(tgroup == "High")
                            dd <- d %>% mutate(PV = zs(.data[[pv]]), logpara = log10(parasitemia),
                                               y = score_raw) %>% droplevels() %>% as.data.frame()
                            sp <- ls_specs(dd)
                            m1 <- ls_fit(dd, sp$M1_ANC_spec$mean, sp$M1_ANC_spec$disp0, "PV")
                            m2 <- ls_fit(dd, sp$M2_age_adjusted$mean, sp$M2_age_adjusted$disp0, "PV")
                            bt <- if (nrow(lo) > 2 && nrow(hi) > 2)
                              replicate(N_BOOT, sd(boot_group(lo)$y) / sd(boot_group(hi)$y)) else NA_real_
                            base %>% mutate(
                              n = nrow(d), n_low = nrow(lo), facilities_low = n_distinct(lo$us_join),
                              n_high = nrow(hi), facilities_high = n_distinct(hi$us_join),
                              sd_low = sd_or_na(lo$y), sd_high = sd_or_na(hi$y),
                              sd_ratio_low_high = sd_or_na(lo$y) / sd_or_na(hi$y),
                              sd_ratio_lo95 = q95(bt)[1], sd_ratio_hi95 = q95(bt)[2],
                              disp_slope_unadjusted = m1$disp_slope, p_unadjusted = m1$LRT_p,
                              disp_slope_age_adjusted = m2$disp_slope, p_age_adjusted = m2$LRT_p,
                              pdHess_age_adjusted = m2$pdHess, note = "")
                          }) %>%
    group_by(incidence_variable, sample) %>%
    mutate(p_unadjusted_fdr = p.adjust(p_unadjusted, method = "BH"),
           p_age_adjusted_fdr = p.adjust(p_age_adjusted, method = "BH")) %>%
    ungroup() %>%
    arrange(incidence_variable, sample, match(score, ALL_SCORES))
  write_csv(multi_score, outp("H_step10_all_antibody_scores.csv"))
  cat("\n--- One table, all scores (BH FDR across scores within exposure x sample) ---\n")
  pr(multi_score %>% select(incidence_variable, sample, score_label, n, n_low, n_high,
                            sd_low, sd_high, sd_ratio_low_high, sd_ratio_lo95, sd_ratio_hi95,
                            disp_slope_age_adjusted, p_age_adjusted, p_age_adjusted_fdr,
                            pdHess_age_adjusted, note))
  
  # Does the predicted pattern hold? (cumulative strongest, recent weakest)
  pattern <- multi_score %>% filter(!is.na(sd_ratio_low_high)) %>%
    group_by(incidence_variable, sample) %>%
    summarise(
      scores_tested = n(),
      sd_ratio_cumulative = sd_ratio_low_high[score == "score_cumulative"][1],
      sd_ratio_recent = sd_ratio_low_high[score == "score_recent"][1],
      sd_ratio_protection = sd_ratio_low_high[score == "score_protection"][1],
      strongest_score = score_label[which.max(sd_ratio_low_high)],
      weakest_score = score_label[which.min(sd_ratio_low_high)],
      n_fdr_significant_age_adjusted = sum(p_age_adjusted_fdr < 0.05, na.rm = TRUE),
      verdict = case_when(
        sum(p_age_adjusted_fdr < 0.05, na.rm = TRUE) == 0 ~
          "No score shows it after age adjustment and FDR",
        identical(score_label[which.max(sd_ratio_low_high)], unname(score_pretty["score_cumulative"])) &
          !isTRUE(p_age_adjusted_fdr[score == "score_recent"][1] < 0.05) ~
          "AS PREDICTED: strongest for cumulative exposure, recent exposure not significant",
        sum(p_age_adjusted_fdr < 0.05, na.rm = TRUE) == scores_tested ~
          "EVERY score shows it: more likely sample composition than exposure history -- treat as a warning",
        TRUE ~ "Mixed: cumulative exposure is not clearly the strongest; read the SD ratios"),
      .groups = "drop")
  write_csv(pattern, outp("H_step10b_score_specificity_verdict.csv"))
  cat("\n--- Is the effect specific to cumulative exposure? ---\n")
  pr(pattern)
  cat("Scores are z-standardised within dataset but NOT on a common variance scale across\n",
      "scores, so compare each score's own low-vs-high RATIO, never one score's SD with another's.\n")
  
  # ============================================================
  # STEP 10c/10d -- per-score distributions, for figures (26 Nov 2026)
  # ============================================================
  # The same per-group description Part A writes in E_step1, now for every
  # HFS score, so script 18 can draw ANC1 and HFS side by side without
  # refitting anything. Descriptive only (no bootstrap, no model beyond the
  # age adjustment already used in step 10).
  #   10c  n, mean, SD, MAD, P10, median, P90 per score x exposure x sample x
  #        score version (raw / age-adjusted) x transmission group.
  #   10d  participant-level values behind 10c (facility, year, district, age,
  #        the two exposures, raw and age-adjusted score), one row per
  #        participant x score x sample. No identifiers beyond the facility.
  cat("\n============================================================\nSTEP 10c/10d: per-score distributions for the figures\n")
  fig_scores <- map_dfr(ALL_SCORES, function(sv) map_dfr(names(SAMPLES), function(smp) {
    d0 <- score_data(sv, smp)
    if (is.null(d0)) return(tibble())
    d0 %>% transmute(score = sv, sample = smp, us_join, year = as.character(year), district_, age,
                     annual_incidence_per_1000, prevalence_tdr, score_raw, score_ageadj)
  }))
  write_csv(fig_scores, outp("H_step10d_participant_scores_for_figures.csv"))
  disp_all <- fig_scores %>%
    pivot_longer(c(score_raw, score_ageadj), names_to = "version", values_to = "y") %>%
    mutate(version = sub("^score_", "", version)) %>%
    pivot_longer(c(annual_incidence_per_1000, prevalence_tdr), names_to = "incidence_variable",
                 values_to = "exposure") %>%
    filter(!is.na(exposure)) %>%
    mutate(cut1 = sapply(GROUP_CUTS, `[`, 1)[incidence_variable],    # same cut-points as every step
           cut2 = sapply(GROUP_CUTS, `[`, 2)[incidence_variable],
           tgroup = case_when(exposure <= cut1 ~ "Low", exposure <= cut2 ~ "Middle", TRUE ~ "High")) %>%
    group_by(score, incidence_variable, sample, version, tgroup) %>%
    summarise(n = n(), n_facilities = n_distinct(us_join),
              mean = mean(y), sd = sd_or_na(y), mad = mad_or_na(y),
              p10 = quantile(y, 0.1, names = FALSE), median = median(y),
              p90 = quantile(y, 0.9, names = FALSE), .groups = "drop") %>%
    mutate(score_label = unname(score_pretty[score]), .after = score) %>%
    arrange(incidence_variable, sample, version, match(score, ALL_SCORES),
            match(tgroup, c("Low", "Middle", "High")))
  write_csv(disp_all, outp("H_step10c_dispersion_by_group_all_scores.csv"))
  pr(disp_all %>% filter(sample == "common_age", version == "ageadj") %>%
       select(incidence_variable, score_label, tgroup, n, sd, p10, median, p90))
  cat("Groups absent from 10c had no participants (e.g. no Low group for RDT prevalence).\n")
  
  # ============================================================
  # FIGURES (colours as the 7a forest plots: viridis "magma")
  # ============================================================
  .viridis_4 <- viridis::viridis(4, option = "A", begin = 0.15, end = 0.85)
  grp_cols <- setNames(viridis::viridis(3, option = "A", begin = 0.15, end = 0.85),
                       c("Low", "Middle", "High"))
  HIGH_COL <- .viridis_4[2]
  theme_p <- theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "bottom")
  row_lab <- c(annual_incidence_per_1000 = "Annual incidence\n(≤250 / 250-400 / >400 per 1,000)",
               prevalence_tdr            = "RDT prevalence\n(≤10 / 10-30 / >30%)")
  
  # ---- H1: distribution by group; rows = exposure, columns = sample x score
  cat("\nDrawing figures...\n")
  d1 <- pmap_dfr(combos, function(pv, smp, sc) {
    d <- dat_for(pv, smp, sc)
    if (nrow(d) == 0) return(tibble())
    d %>% select(y, tgroup, us_join, district_) %>%
      mutate(exposure = row_lab[[pv]], panel = paste0(SAMPLES[[smp]], "\n", SCORES[[sc]]),
             incidence_variable = pv, sample = smp, score = sc)
  })
  if (nrow(d1) > 0) {
    d1 <- d1 %>% mutate(exposure = factor(exposure, levels = row_lab),
                        panel = factor(panel, levels = unique(panel)))
    med1 <- d1 %>% group_by(exposure, panel, tgroup, us_join) %>% filter(n() >= MIN_N_FAC) %>%
      summarise(med = median(y), .groups = "drop")
    txt1 <- dispersion %>% filter(!is.na(sd)) %>%
      transmute(exposure = factor(row_lab[incidence_variable], levels = row_lab),
                panel = factor(paste0(SAMPLES[sample], "\n", SCORES[score]), levels = levels(d1$panel)),
                tgroup = factor(tgroup, levels = c("Low", "Middle", "High")),
                txt = paste0("n=", n, "\nSD ", sprintf("%.2f", sd)))
    top1 <- low_high %>% filter(!is.na(sd_ratio_low_high)) %>%
      transmute(exposure = factor(row_lab[incidence_variable], levels = row_lab),
                panel = factor(paste0(SAMPLES[sample], "\n", SCORES[score]), levels = levels(d1$panel)),
                txt = paste0("SD ratio ", sprintf("%.2f", sd_ratio_low_high),
                             " (", sprintf("%.2f", sd_ratio_lo95), "-", sprintf("%.2f", sd_ratio_hi95), ")"))
    yr1 <- range(d1$y, na.rm = TRUE)
    pH1 <- ggplot(d1, aes(x = tgroup, y = y)) +
      geom_violin(aes(fill = tgroup), colour = NA, alpha = 0.35, scale = "width") +
      geom_boxplot(width = 0.15, outlier.shape = NA, colour = "grey25", fill = NA) +
      geom_jitter(data = med1, aes(y = med), width = 0.12, size = 1.6, colour = "black", alpha = 0.75) +
      geom_text(data = txt1, aes(x = tgroup, y = yr1[1] - 0.07 * diff(yr1), label = txt),
                vjust = 1, size = 3, lineheight = 0.9, colour = "grey20") +
      geom_text(data = top1, aes(x = 2, y = yr1[2] + 0.18 * diff(yr1), label = txt),
                inherit.aes = FALSE, vjust = 1, size = 3.2, colour = "grey15") +
      scale_fill_manual(values = grp_cols, guide = "none") +
      scale_y_continuous(expand = expansion(mult = c(0.28, 0.18))) +
      facet_grid(exposure ~ panel) +
      labs(x = "Transmission group", y = "Cumulative antibody score (infected HFS participants)",
           title = "Dispersion of cumulative antibodies by transmission: HFS participants",
           subtitle = paste0("Black points: facility medians (≥", MIN_N_FAC, " participants). ",
                             "SD ratio > 1 = more dispersion at low transmission (95% CI: facility bootstrap).\n",
                             "ALL HFS participants are infected (inclusion criterion). The age-adjusted score and the ",
                             "overlapping age range (", round(AGE_COMMON[1], 1), "-", round(AGE_COMMON[2], 1),
                             " y) panels are the interpretable ones: see the age mix per group in step 1.")) +
      theme_p + theme(strip.text.y = element_text(angle = 0, hjust = 0),
                      plot.subtitle = element_text(size = 9))
    ggsave(outp("figH1_dispersion_by_transmission_group.png"), pH1, width = 16, height = 10, dpi = 300)
  }
  
  # ---- H2: facility pockets (15b's combined D2 for HFS)
  #      A = annual incidence, B = RDT prevalence. The prevalence panel is
  #      drawn only if it has >= MIN_FY_PANEL facility-years; otherwise the
  #      figure carries incidence alone and says why (header point 3).
  thr_h2 <- quantile(HFS_an[[AB_VAR]], HIGH_RESPONDER_Q, names = FALSE)
  make_h2 <- function(pv) {
    d <- dat_for(pv, "all_ages", "raw") %>%
      group_by(us_join, year) %>% filter(n() >= MIN_N_FAC) %>%
      mutate(fy_exposure = mean(.data[[pv]]), fy_median = median(y),
             fy_pct_high = 100 * mean(y > thr_h2), fy_age_median = median(age)) %>% ungroup()
    if (nrow(d) == 0 || n_distinct(paste(d$us_join, d$year)) < MIN_FY_PANEL) return(NULL)
    d <- d %>% mutate(fy = paste(us_join, year, sep = " | "),
                      high = ifelse(y > thr_h2, "High responder (top 20%)", "Other"),
                      tg = cut(fy_exposure, c(-Inf, GROUP_CUTS[[pv]], Inf),
                               labels = c("Low", "Middle", "High")))
    ord <- d %>% distinct(fy, fy_exposure) %>% arrange(fy_exposure, fy)
    d$fy <- factor(d$fy, levels = unique(ord$fy))
    fy_lab <- setNames(sprintf(if (pv == "prevalence_tdr") "%.0f%%" else "%.0f", ord$fy_exposure), ord$fy)
    fy_sum <- d %>% distinct(fy, tg, fy_median, fy_pct_high, fy_age_median)
    tg_lab <- setNames(group_labels(pv), c("Low", "Middle", "High"))
    ptxt <- dispersion %>% filter(incidence_variable == pv, sample == "all_ages", score == "raw",
                                  !is.na(sd)) %>%
      transmute(tg = factor(tgroup, levels = c("Low", "Middle", "High")),
                txt = paste0("SD ", sprintf("%.2f", sd), " · ICC ",
                             ifelse(is.na(icc_facility_district), "NA",
                                    sprintf("%.2f", icc_facility_district)))) %>%
      semi_join(d %>% distinct(tg), by = "tg")
    r  <- low_high %>% filter(incidence_variable == pv, sample == "all_ages", score == "ageadj")
    t2 <- spread_tests %>% filter(incidence_variable == pv, sample == "all_ages",
                                  model == "M2_age_adjusted")
    sub <- paste0("Each column = one facility-year (≥", MIN_N_FAC, " infected participants), ordered by ",
                  tolower(inc_pretty[[pv]]), ". Dots = participants; black dash = facility median; ",
                  "dashed line = top-20% threshold.\n",
                  if (nrow(r) && !is.na(r$sd_ratio_low_high[1]))
                    sprintf("Low vs high, age-adjusted score: SD ratio %.2f (95%% CI %.2f-%.2f). Location-scale model, age-adjusted: P %s.",
                            r$sd_ratio_low_high[1], r$sd_ratio_lo95[1], r$sd_ratio_hi95[1],
                            fmt_p(t2$LRT_p[1])) else "Low vs high not estimable.")
    top <- ggplot(d, aes(x = fy, y = y)) +
      geom_hline(yintercept = thr_h2, linetype = "dashed", colour = "grey50") +
      geom_jitter(aes(colour = high), width = 0.25, height = 0, size = 1.1, alpha = 0.75) +
      geom_point(data = fy_sum, aes(y = fy_median), shape = 95, size = 7, colour = "black") +
      geom_label(data = ptxt, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE,
                 hjust = -0.05, vjust = 1.2, size = 3.3, label.size = 0, fill = "white", alpha = 0.8) +
      scale_colour_manual(values = c("High responder (top 20%)" = HIGH_COL, Other = "grey70"), name = NULL) +
      facet_grid(. ~ tg, scales = "free_x", space = "free_x", labeller = labeller(tg = tg_lab)) +
      labs(x = NULL, y = "Cumulative antibody score", title = inc_pretty[[pv]], subtitle = sub) +
      theme_p + theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(),
                      plot.title = element_text(face = "bold", size = 14),
                      plot.subtitle = element_text(size = 9))
    bottom <- ggplot(fy_sum, aes(x = fy, y = fy_pct_high, fill = tg)) +
      geom_col(width = 0.8) +
      geom_hline(yintercept = 100 * (1 - HIGH_RESPONDER_Q), linetype = "dashed", colour = "grey50") +
      scale_fill_manual(values = grp_cols, guide = "none") +
      scale_x_discrete(labels = fy_lab) +
      facet_grid(. ~ tg, scales = "free_x", space = "free_x") +
      labs(x = paste0(inc_pretty[[pv]], " of the facility-year"), y = "% high\nresponders") +
      theme_p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
                      strip.text.x = element_blank(), panel.grid.major.x = element_blank())
    # Age per facility-year: the same columns, so a wide low-group spread can be
    # checked against its age mix by eye
    age_row <- ggplot(fy_sum, aes(x = fy, y = fy_age_median, fill = tg)) +
      geom_col(width = 0.8) +
      scale_fill_manual(values = grp_cols, guide = "none") +
      scale_x_discrete(labels = fy_lab) +
      facet_grid(. ~ tg, scales = "free_x", space = "free_x") +
      labs(x = NULL, y = "Median\nage (y)") +
      theme_p + theme(axis.text.x = element_blank(), strip.text.x = element_blank(),
                      panel.grid.major.x = element_blank())
    write_csv(fy_sum %>% arrange(fy), outp(paste0("figH2_facility_year_summary_", pv, ".csv")))
    list(top = top, age = age_row, bottom = bottom, n_cols = nlevels(d$fy))
  }
  h2 <- set_names(map(all_pred_vars, make_h2), all_pred_vars)
  drawn <- names(h2)[!map_lgl(h2, is.null)]
  if (length(drawn) == 0) {
    cat("Figure H2 not drawn: no facility-year with >=", MIN_N_FAC, "infected participants.\n")
  } else {
    parts <- list(); tags <- c("A", "B"); hts <- c()
    for (i in seq_along(drawn)) {
      r <- h2[[drawn[i]]]
      parts <- c(parts, list(r$top + labs(tag = tags[i]) +
                               theme(plot.tag = element_text(face = "bold", size = 22),
                                     plot.tag.position = c(0, 1)),
                             r$age, r$bottom))
      hts <- c(hts, 3, 0.8, 1.2)
    }
    miss_note <- if (length(drawn) < length(all_pred_vars))
      paste0("\nOnly ", paste(inc_pretty[drawn], collapse = " and "),
             " is shown: ", paste(inc_pretty[setdiff(all_pred_vars, drawn)], collapse = " and "),
             " has fewer than ", MIN_FY_PANEL,
             " facility-years, because HFS gets RDT prevalence from the ANC data for the same district-year and HFS districts without ANC sampling have no value.")
    else ""
    pH2 <- wrap_plots(parts, ncol = 1) + plot_layout(heights = hts, guides = "collect") +
      plot_annotation(
        title = "Facility pockets of exposure: cumulative antibodies in infected HFS participants",
        subtitle = paste0("All HFS participants are infected (inclusion criterion). Middle row of each block: median age of the facility-year, since the age mix differs by transmission group.",
                          miss_note),
        theme = theme(plot.title = element_text(face = "bold", size = 15),
                      plot.subtitle = element_text(size = 10))) &
      theme(legend.position = "bottom")
    f_h2 <- outp("figH2_combined_facility_pockets_incidence_prevalence.png")
    ggsave(f_h2, pH2, width = max(15, 0.18 * max(map_dbl(h2[drawn], ~ .x$n_cols)) + 5),
           height = 5 + 7 * length(drawn), dpi = 300, limitsize = FALSE)
    cat("Saved:", normalizePath(f_h2), "\n")
    if (nzchar(miss_note)) cat(miss_note, "\n")
  }
  
  # ---- H3: why age matters here
  dH3 <- dat_for("annual_incidence_per_1000", "all_ages", "raw")
  pH3a <- ggplot(dH3, aes(x = tgroup, y = age, fill = tgroup)) +
    geom_violin(colour = NA, alpha = 0.35, scale = "width") +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = NA, colour = "grey25") +
    geom_hline(yintercept = AGE_COMMON, linetype = "dashed", colour = "grey40") +
    scale_fill_manual(values = grp_cols, guide = "none") +
    scale_y_log10() +
    labs(x = "Transmission group", y = "Age (years, log scale)",
         title = "A. Age by transmission group",
         subtitle = paste0("Dashed lines: overlapping age range (", round(AGE_COMMON[1], 1), "-",
                           round(AGE_COMMON[2], 1), " y)")) + theme_p
  pH3b <- ggplot(dH3, aes(x = age, y = y, colour = tgroup)) +
    geom_point(size = 1, alpha = 0.5) +
    geom_smooth(method = "loess", se = FALSE, formula = y ~ x) +
    geom_vline(xintercept = AGE_COMMON, linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = grp_cols, name = NULL) + scale_x_log10() +
    labs(x = "Age (years, log scale)", y = "Cumulative antibody score",
         title = "B. Score vs age, by transmission group") + theme_p
  ggsave(outp("figH3_age_by_group_and_score_vs_age.png"), pH3a + pH3b + plot_layout(widths = c(1, 1.4)),
         width = 14, height = 6, dpi = 300)
  
  # ============================================================
  # WORKBOOK
  # ============================================================
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    wb <- openxlsx::createWorkbook()
    sheets <- list(step0_coverage = coverage, step1_composition_age = composition,
                   step1b_by_ageband = by_ageband, step1c_age_slopes = age_slopes,
                   step2_dispersion = dispersion, step3_loo_summary = loo_sum,
                   step4_location_scale = spread_tests, step5_low_vs_high = low_high,
                   step6_ANC_bridge = bridge, step7a_matched_subsampling = matched_sub,
                   step7b_capped = capped, step8a_loo_district = loo_dist,
                   step8b_excl_low_stable = traj_sens, step9_side_by_side = hfs_side,
                   step10_all_scores = multi_score, step10b_specificity = pattern)
    for (nm in names(sheets)) {
      openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, sheets[[nm]])
    }
    openxlsx::saveWorkbook(wb, outp("transmission_pockets_dispersion_HFS_results.xlsx"), overwrite = TRUE)
  }
  
  invisible(list(
    coverage = coverage, composition = composition, by_ageband = by_ageband,
    age_slopes = age_slopes, dispersion = dispersion, loo_sum = loo_sum,
    spread_tests = spread_tests, low_high = low_high, bridge = bridge,
    matched_sub = matched_sub, capped = capped, loo_dist = loo_dist,
    traj_sens = traj_sens, side = hfs_side, multi_score = multi_score, disp_all = disp_all,
    pattern = pattern, age_common = AGE_COMMON, min_n_group = MIN_N_GROUP,
    headline = headline, out_dir = out_dir))
}

# ============================================================
# RUN BOTH PARTS -- Part A first (it bears on the published result)
# ============================================================
A <- if (RUN_PART_A) part_anc() else NULL
B <- if (RUN_PART_B) part_hfs() else NULL

# ============================================================
# COMBINED HEADLINE -- this is the block to read and send back
# ============================================================
cat("\n\n")
cat("############################################################\n")
cat("## COMBINED HEADLINE\n")
cat("## Two separate analyses in two different populations. Do not read them\n")
cat("## as one: Part A is UNINFECTED ANC first-visit women, Part B is INFECTED\n")
cat("## HFS participants, and the scores are z-standardised within dataset, so\n")
cat("## only RATIOS and DIRECTIONS are comparable between them.\n")
cat("############################################################\n")

# ---- Part A ----
cat("\n============================================================\n")
cat("PART A -- ANC, uninfected women: is it specific to cumulative exposure?\n")
cat("============================================================\n")
if (is.null(A$main) || nrow(A$main) == 0 || !"sd_ratio_low_high" %in% names(A$main)) {
  cat("Part A produced no results.\n")
} else {
  cat("\nAll women, every score (SD ratio low/high, and the location-scale test\n")
  cat("with BH FDR across scores):\n")
  pr(A$main %>% filter(gravidity == "All") %>%
       select(any_of(c("incidence_variable", "score_label", "n_low", "n_high",
                       "sd_ratio_low_high", "sd_ratio_lo95", "sd_ratio_hi95",
                       "location_scale_p", "location_scale_p_fdr", "note"))))
  cat("\nVerdict per exposure and stratum:\n")
  for (i in seq_len(nrow(A$verdict))) with(A$verdict[i, ], cat(sprintf(
    "  %-28s %-15s strongest: %-22s  %d/%d scores FDR-significant\n    -> %s\n",
    incidence_variable, gravidity, strongest_score, n_fdr_significant, scores_tested, verdict)))
  if (!is.null(A$robust) && "share_draws_high_ge_low" %in% names(A$robust)) {
    cat("\nRobustness of every FDR-significant score (all women):\n")
    pr(A$robust %>% select(any_of(c("score_label", "incidence_variable", "sd_ratio",
                                    "loo_sd_low_min", "loo_sd_low_max",
                                    "share_draws_high_ge_low"))))
  }
  if (!is.null(A$check)) {
    cat("\nCheck against 15b (the cumulative-exposure rows should reproduce it):\n")
    pr(A$check)
    if (any(!A$check$matches, na.rm = TRUE))
      cat("  !! Some rows do NOT match 15b. Same input file and cut-points, so something\n",
          "     changed upstream: find out why before using any of this output.\n")
    else cat("  Cumulative-exposure rows reproduce 15b.\n")
  } else cat("\n15b output not found, so the check against 15b was skipped (run 15b for it).\n")
}

# ---- Part B ----
cat("\n============================================================\n")
cat("PART B -- HFS, infected participants\n")
cat("============================================================\n")
if (is.null(B$headline)) cat("Part B produced no results.\n") else B$headline()

if (!is.null(B$multi_score) && nrow(B$multi_score) > 0) {
  cat("\nHFS, every antibody score (same control as Part A, in the infected HFS sample):\n")
  pr(B$multi_score %>% select(any_of(c("incidence_variable", "sample", "score_label",
                                       "n_low", "n_high", "sd_ratio_low_high",
                                       "p_age_adjusted", "p_age_adjusted_fdr", "note"))))
  if (!is.null(B$pattern) && nrow(B$pattern) > 0)
    for (i in seq_len(nrow(B$pattern))) with(B$pattern[i, ], cat(sprintf(
      "  %-28s %-22s -> %s\n", incidence_variable, sample, verdict)))
}

# ---- The two together, and what each one can and cannot say ----
cat("\n============================================================\n")
cat("ANC AND HFS SIDE BY SIDE (ratios and directions only)\n")
cat("============================================================\n")
if (!is.null(B$side) && nrow(B$side) > 0) pr(B$side)
cat("\nWhen reporting these together, always state:\n")
cat("  - Part A is uninfected women; EVERY Part B participant is infected by\n")
cat("    inclusion criterion, which is exactly what 15b avoided.\n")
cat("  - The HFS age mix differs between transmission groups (Part B step 1), so\n")
cat("    the age-adjusted model (M2) and the overlapping age range are the\n")
cat("    interpretable HFS results; M1 is shown only to line the two scripts up.\n")
cat("  - Part B's bridge (step 6) is what makes an HFS null interpretable: it runs\n")
cat("    15b's own test in uninfected AND infected ANC women, where infection\n")
cat("    status is the only thing that changes.\n")
cat("  - HFS RDT prevalence comes from the ANC data by district-year, so HFS\n")
cat("    districts without ANC sampling drop out of every prevalence analysis.\n")

# ---- Where the outputs are ----
cat("\n============================================================\n")
cat("OUTPUTS\n")
cat("============================================================\n")
cat("PART A (ANC, uninfected):", if (is.null(A)) "not run this time (RUN_PART_A = FALSE)" else
  normalizePath(A$out_dir, mustWork = FALSE), "\n")
cat("  E_step1_dispersion_by_group_all_scores.csv\n")
cat("  E_step2to4_all_scores_low_vs_high_and_tests.csv   <- the one table\n")
cat("  E_step5_specificity_verdict.csv                   <- the verdict\n")
cat("  E_step6_robustness_significant_scores.csv, E_step7_check_vs_15b.csv\n")
cat("  figE1_sd_ratio_by_antibody_score.png              <- the whole control on one page\n")
cat("  transmission_pockets_ANC_all_scores_results.xlsx\n")
cat("PART B (HFS, infected):", if (is.null(B)) "not run this time (RUN_PART_B = FALSE)" else
  normalizePath(B$out_dir, mustWork = FALSE), "\n")
cat("  H_step0_exposure_coverage.csv, H_step1_group_composition_and_age.csv  <- read first\n")
cat("  H_step1b_score_by_ageband_and_group.csv, H_step1c_score_age_slope_by_group.csv\n")
cat("  H_step2_dispersion_by_group.csv, H_step3_leave_one_facility_out_*.csv\n")
cat("  H_step4_location_scale_tests.csv                   <- read model M2, not M1\n")
cat("  H_step5_low_vs_high.csv, H_step6_ANC_bridge_uninfected_vs_infected.csv\n")
cat("  H_step7a_matched_subsampling.csv, H_step7b_equal_per_facility.csv\n")
cat("  H_step8a_leave_one_district_out.csv, H_step8b_excluding_low_stable_districts.csv\n")
cat("  H_step9_side_by_side_with_15b.csv, H_step10_all_antibody_scores.csv\n")
cat("  H_step10c_dispersion_by_group_all_scores.csv, H_step10d_participant_scores_for_figures.csv  <- used by script 18\n")
cat("  figH1_dispersion_by_transmission_group.png\n")
cat("  figH2_combined_facility_pockets_incidence_prevalence.png  <- A = incidence, B = prevalence\n")
cat("  figH3_age_by_group_and_score_vs_age.png\n")
cat("  transmission_pockets_dispersion_HFS_results.xlsx\n")
cat("\nNo file name is shared between the two parts, so nothing overwrites anything.\n")
cat("\nDONE. Send back: this combined headline block, plus\n")
cat("  Part A: E_step2to4_all_scores_low_vs_high_and_tests.csv, E_step5_specificity_verdict.csv, figE1\n")
cat("  Part B: H_step1_group_composition_and_age.csv, H_step10_all_antibody_scores.csv, figH2\n")
