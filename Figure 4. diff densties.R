# ============================================================
# 17. Observed parasite density by transmission-history group
#     (reviewer round 2, 26 Nov 2026)
#
# Reviewer: "plotting the median and distribution of parasite densities
# in pregnant women vs the HFS cohort". Same panel as 7a Stage 8c
# (07_observed_parasite_density_by_group.png), repeated by district
# transmission history:
#   A  All participants (pooled)          -- large panel, left, full height
#   B  Low transmission                   -- right, top
#   C  Medium/High transmission           -- right, bottom
# NOTE: "Low" here COMBINES the two low transmission-history groups of the
# manuscript ("Low, stable" + "Low, previously high"). It is NOT one of the
# manuscript's three trajectory groups; it is used only in this figure,
# because each low group alone has only one or two districts.
# Each panel: HFS, ANC primigravidae, ANC multigravidae; all three panels
# share ONE log10 y axis, so groups and panels compare directly.
#   - dots: every infected participant (jittered, semi-transparent)
#   - violin: shape of the distribution (only drawn when n >= MIN_N_SUMMARY)
#   - white box with black line: geometric mean with 95% CI
#     (exp(mean(log) +/- t * SE), same formula as script 11)
#   - white diamond: median
#   - brackets: pairwise comparisons, BH-corrected asterisks (section 2b)
# Cells with fewer than MIN_N_SUMMARY participants show the dots, n and
# median only (no GM box, no violin): a GM CI from so few values spans
# about an order of magnitude and would look more certain than it is.
# Cells with no participants say so in the panel.
#
# Samples (same rules as 7a / script 11, so pooled numbers match 7a 07_*):
#   ANC_pos:   ANC1 women, parasitemia > 0, gravidity known
#   HFS_clean: HFS participants, parasitemia > 0
#   both:      every *incidence_per_1000 column NA or > 0
# Trajectory: the 'trajectory' column written by scripts 2-3 (one label
#   per district; past = 2017-2019 mean, recent = mean of the 2 years before
#   first sampling; cut-off 250), with the same three labels as script 8.
#   Not redefined here; the two low labels are only merged (TRANS_GROUP).
#
# Inputs:  ANC_Luminex_district_incidence_clean_analysis_ready.csv
#          HFS_Lumi_district_incidence_clean_analysis_ready.csv
# Outputs (density_by_transmission_history_output/):
#   17_density_by_transmission_history.png        three-panel figure
#   17_density_by_transmission_history_summary.csv n, GM (95% CI), median,
#       IQR, % < 100 per panel x group (+ ANC pooled), and whether the
#       GM box was drawn
#   17_density_by_transmission_history_contrasts.csv  fold differences, 95% CI,
#       raw and BH P, n per comparison, minimum detectable fold
#   17_density_by_transmission_history_cells.txt  console log (n per cell,
#       districts per group, contrasts, check vs script 11)
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(viridis)
  library(ragg)
  library(lme4)
  library(lmerTest)
})
select    <- dplyr::select
filter    <- dplyr::filter
summarise <- dplyr::summarise
# PvSTATEM can mask plot_layout(); always use patchwork's
plot_layout <- patchwork::plot_layout

anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"
out_dir  <- "density_by_transmission_history_output"
dir.create(out_dir, showWarnings = FALSE)
outp <- function(f) file.path(out_dir, f)

MIN_N_SUMMARY <- 30   # below this: dots, n and median only

TRAJ_LEVELS  <- c("Low, stable", "Low, previously high", "Medium/High")   # as in script 8
# Figure grouping: the two low trajectory groups merged into one "Low"
TRANS_GROUP  <- c("Low, stable" = "Low", "Low, previously high" = "Low",
                  "Medium/High" = "Medium/High")
PANEL_LEVELS <- c("All participants", "Low", "Medium/High")
GROUP_LEVELS <- c("HFS", "ANC primigravidae", "ANC multigravidae")

# Same colours as the 7a forest / marginal plots
.viridis_4 <- viridis::viridis(4, option = "A", begin = 0.15, end = 0.85)
model_colours <- c("HFS" = .viridis_4[1], "ANC primigravidae" = .viridis_4[2],
                   "ANC (pooled)" = .viridis_4[3], "ANC multigravidae" = .viridis_4[4])

wrap_paras <- function(paras, width) paste(stringr::str_wrap(paras, width), collapse = "\n")
fmt_dens   <- function(x) formatC(round(x), format = "d", big.mark = ",")

log_lines <- capture.output({
  
  # ---- 1. Read and clean (same rules as 7a / script 11) ------------------
  safe_num   <- function(x) suppressWarnings(as.numeric(as.character(x)))
  na_strings <- c("no data", "No data", "NO DATA", "")
  
  recode_pregnancy_status <- function(ps) {
    ps <- str_trim(as.character(ps))
    ps <- case_when(
      ps %in% c("multigravida","Multigravida","multi","Multigravidae","multigravidae") ~ "multigravidae",
      ps %in% c("primigravida","Primigravida","primi","Primigravidae","primigravidae") ~ "primigravidae",
      TRUE ~ NA_character_)
    factor(ps, levels = c("primigravidae", "multigravidae"))
  }
  
  clean_min <- function(df) {
    df <- df %>% mutate(across(everything(), ~ { x <- as.character(.x); x[x %in% na_strings] <- NA; x }))
    inc_cols <- grep("incidence_per_1000", names(df), value = TRUE)
    df %>%
      mutate(across(all_of(c("parasitemia", inc_cols)), safe_num)) %>%
      filter(!is.na(parasitemia)) %>%
      filter(if_all(all_of(inc_cols), ~ is.na(.x) | .x > 0))
  }
  
  add_trajectory <- function(df) {
    if (!"trajectory" %in% names(df))
      stop("No 'trajectory' column in the analysis files -- rerun scripts 2 and 3.", call. = FALSE)
    df %>% mutate(trajectory = str_squish(as.character(trajectory)),
                  trajectory = ifelse(trajectory %in% TRAJ_LEVELS, trajectory, NA_character_))
  }
  
  ANC_raw <- read_csv(anc_file, show_col_types = FALSE, col_types = cols(.default = "c"))
  HFS_raw <- read_csv(hfs_file, show_col_types = FALSE, col_types = cols(.default = "c"))
  
  # ANC covariates as in 7a / script 11 Part C: HIV without a usable result
  # kept as "Desconhecido"; preg_week 999 -> NA; numeric age, scores.
  ANC_all <- clean_min(ANC_raw) %>%
    mutate(pregnancy_status = recode_pregnancy_status(pregnancy_status),
           preg_week = ifelse(preg_week %in% c("999"), NA, preg_week),
           across(any_of(c("age", "preg_week", "score_cumulative",
                           "score_protection", "score_pregnancy")), safe_num),
           hiv_result = factor(ifelse(str_trim(as.character(hiv_result)) %in% c("Negativo", "Positivo"),
                                      str_trim(as.character(hiv_result)), "Desconhecido"),
                               levels = c("Negativo", "Positivo", "Desconhecido")),
           year = as.character(year))
  
  # Community antibody scores from uninfected ANC women (median per
  # us_join x year cell with >= 5 women), exactly as script 11 Part C / 7a.
  MIN_N_COMM <- 5
  COMM_COLS  <- c("comm_score_protection", "comm_score_pregnancy", "comm_score_cumulative")
  comm_scores <- ANC_all %>%
    filter(parasitemia == 0) %>%
    group_by(us_join, year) %>%
    filter(n() >= MIN_N_COMM) %>%
    summarise(across(all_of(intersect(c("score_cumulative", "score_protection", "score_pregnancy"),
                                      names(ANC_all))),
                     ~ median(.x, na.rm = TRUE), .names = "comm_{.col}"),
              .groups = "drop")
  
  ANC_pos <- ANC_all %>%
    filter(parasitemia > 0, !is.na(pregnancy_status)) %>%
    left_join(comm_scores, by = c("us_join", "year")) %>%
    add_trajectory()
  HFS_clean <- clean_min(HFS_raw) %>% filter(parasitemia > 0) %>%
    mutate(year = as.character(year)) %>% add_trajectory()
  
  DIST_COL <- c("dist_join", "district", "district.factor")
  DIST_COL <- DIST_COL[DIST_COL %in% names(ANC_pos) & DIST_COL %in% names(HFS_clean)][1]
  get_dist <- function(df) if (is.na(DIST_COL)) NA_character_ else as.character(df[[DIST_COL]])
  
  ANC_EXTRA <- c("hiv_result", "age", "preg_week", "annual_incidence_per_1000", COMM_COLS)
  dens <- bind_rows(
    HFS_clean %>% mutate(district = get_dist(.)) %>%
      transmute(group = "HFS", parasitemia, trajectory, district,
                us_join = as.character(us_join), Season, year),
    ANC_pos %>% mutate(district = get_dist(.)) %>%
      transmute(group = ifelse(pregnancy_status == "primigravidae",
                               "ANC primigravidae", "ANC multigravidae"),
                parasitemia, trajectory, district,
                us_join = as.character(us_join), Season, year,
                across(any_of(ANC_EXTRA)))
  ) %>%
    mutate(group = factor(group, levels = GROUP_LEVELS),
           log_parasitemia = log(parasitemia))
  
  cat("============================================================\n")
  cat("17. Observed parasite density by transmission-history group\n")
  cat("Run:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
  cat("============================================================\n")
  cat("ANC_pos:", nrow(ANC_pos), "  HFS_clean:", nrow(HFS_clean), "\n")
  cat("Participants with no trajectory label (in panel A only):",
      sum(is.na(dens$trajectory)), "\n")
  
  # Panel A = everyone; B-D = one trajectory group each
  dens_panels <- bind_rows(
    dens %>% mutate(panel = "All participants"),
    dens %>% filter(!is.na(trajectory)) %>% mutate(panel = unname(TRANS_GROUP[trajectory]))
  ) %>%
    mutate(panel = factor(panel, levels = PANEL_LEVELS))
  
  # ---- 2. Numbers ---------------------------------------------------------
  summarise_density <- function(df) {
    df %>%
      summarise(
        n       = n(),
        gm      = exp(mean(log(parasitemia))),
        gm_low  = exp(mean(log(parasitemia)) - qt(0.975, pmax(n() - 1, 1)) * sd(log(parasitemia)) / sqrt(n())),
        gm_high = exp(mean(log(parasitemia)) + qt(0.975, pmax(n() - 1, 1)) * sd(log(parasitemia)) / sqrt(n())),
        median  = median(parasitemia),
        q25     = unname(quantile(parasitemia, 0.25)),
        q75     = unname(quantile(parasitemia, 0.75)),
        pct_below_100 = 100 * mean(parasitemia < 100),
        n_districts   = n_distinct(district, na.rm = TRUE),
        .groups = "drop")
  }
  
  # every panel x group cell, including empty ones (n = 0)
  all_cells <- expand_grid(panel = factor(PANEL_LEVELS, levels = PANEL_LEVELS),
                           group = factor(GROUP_LEVELS, levels = GROUP_LEVELS))
  dens_summary <- all_cells %>%
    left_join(dens_panels %>% group_by(panel, group) %>% summarise_density(),
              by = c("panel", "group")) %>%
    mutate(n = replace_na(n, 0L),
           summary_drawn = n >= MIN_N_SUMMARY)
  
  anc_pooled <- dens_panels %>% filter(group != "HFS") %>%
    group_by(panel) %>% summarise_density() %>%
    mutate(group = "ANC (pooled)", summary_drawn = NA)
  summary_out <- bind_rows(dens_summary %>% mutate(group = as.character(group)), anc_pooled) %>%
    mutate(group = factor(group, levels = c(GROUP_LEVELS, "ANC (pooled)"))) %>%
    arrange(panel, group)
  write_csv(summary_out, outp("17_density_by_transmission_history_summary.csv"))
  
  cat("\n--- n per cell (panel x group); GM box drawn only when n >=", MIN_N_SUMMARY, "---\n")
  dens_summary %>%
    select(panel, group, n) %>%
    pivot_wider(names_from = group, values_from = n) %>%
    as.data.frame() %>% print(row.names = FALSE)
  
  cat("\n--- Density (parasites/uL) per cell ---\n")
  summary_out %>%
    mutate(across(c(gm, gm_low, gm_high, median, q25, q75), ~ round(.x, 1)),
           pct_below_100 = round(pct_below_100, 1),
           ci_fold_width = round(gm_high / gm_low, 1)) %>%
    as.data.frame() %>% print(row.names = FALSE)
  
  cat("\n--- Districts in each trajectory group (Low panel = both low groups) ---\n")
  dens %>% filter(!is.na(trajectory)) %>%
    count(trajectory, district, group) %>%
    pivot_wider(names_from = group, values_from = n, values_fill = 0) %>%
    arrange(trajectory, district) %>%
    as.data.frame() %>% print(row.names = FALSE)
  
  small <- dens_summary %>% filter(!summary_drawn)
  if (nrow(small) > 0) {
    cat("\nCells shown without GM box (n <", MIN_N_SUMMARY, "):\n")
    print(small %>% select(panel, group, n) %>% as.data.frame(), row.names = FALSE)
  }
  
  # ---- 2b. Pairwise comparisons (brackets + asterisks on the figure) ------
  # Reuses script 11 so the figure's P values match what the paper reports:
  #
  #  HFS vs ANC (script 11 Part A, the manuscript's 20.9-fold figure):
  #    lmer(log_parasitemia ~ group + Season + year + (1 | dist_join/us_join)),
  #    ML (REML = FALSE), bobyqa; fallback (1 | us_join), then lm().
  #    Fold = exp(beta), Wald 95% CI, Satterthwaite P (lmerTest).
  #    ANC is split into primi / multi here, so the model has a 3-level
  #    group (HFS reference) and gives HFS vs primi and HFS vs multi.
  #    HFS has no HIV / gestational age / community scores, so (as in
  #    script 11) only Season and year can be adjusted for.
  #  Primi vs multi (script 11 Part C, the manuscript's ~2.9-fold figure):
  #    ANC-only model, gravidity pooled (Part C: gravidity x incidence
  #    interaction not significant for any metric), annual incidence +
  #    Season + hiv_result + age + preg_week + year + community antibody
  #    scores, same random effects. Fold primi / multi.
  #  One model per panel, fitted on that panel's participants. A covariate
  #  with a single level in a panel (e.g. one year) is dropped and logged.
  #  Multiple testing: Benjamini-Hochberg across all 9 tests (3 per panel x
  #  3 panels), the correction the manuscript uses elsewhere. Asterisks use
  #  the BH-adjusted P. Panels A and C share most participants, so their
  #  tests are not independent (said in the caption).
  #  min_detectable_fold = exp(2.8 * SE): roughly the smallest fold
  #  difference that comparison had 80% power to detect at alpha 0.05.
  
  cat("\n============================================================\n")
  cat("Pairwise comparisons (script 11 specification)\n")
  cat("============================================================\n")
  
  fit_mixed <- function(rhs, df) {
    try_re <- function(re) {
      f <- as.formula(paste("log_parasitemia ~", rhs, "+", re))
      tryCatch(suppressMessages(suppressWarnings(
        lmerTest::lmer(f, data = df, REML = FALSE, control = lmerControl(optimizer = "bobyqa")))),
        error = function(e) NULL)
    }
    m <- NULL
    if (!is.na(DIST_COL) && n_distinct(df$district, na.rm = TRUE) >= 2)
      m <- try_re("(1 | district/us_join)")
    if (is.null(m) && n_distinct(df$us_join, na.rm = TRUE) >= 2) m <- try_re("(1 | us_join)")
    if (is.null(m)) m <- tryCatch(lm(as.formula(paste("log_parasitemia ~", rhs)), data = df),
                                  error = function(e) NULL)
    m
  }
  re_lab <- function(m) {
    if (is.null(m)) return(NA_character_)
    if (!inherits(m, "merMod")) return("none (lm fallback)")
    paste(vapply(lme4::findbars(formula(m)), function(b) paste(deparse(b), collapse = ""), ""),
          collapse = " + ")
  }
  # keep covariates that vary in this panel's data
  usable_covars <- function(df, covars) {
    keep <- covars[vapply(covars, function(v) v %in% names(df) &&
                            n_distinct(df[[v]], na.rm = TRUE) >= 2, logical(1))]
    dropped <- setdiff(covars, keep)
    if (length(dropped) > 0) cat("   dropped (no variation in this panel):", paste(dropped, collapse = ", "), "\n")
    keep
  }
  # term -> fold for 'ref vs other' with fold = exp(-beta) (reference / other)
  get_fold <- function(m, term) {
    if (is.null(m)) return(tibble(fold = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                                  p_value = NA_real_, se = NA_real_))
    ct <- summary(m)$coefficients
    if (!term %in% rownames(ct)) return(tibble(fold = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                                               p_value = NA_real_, se = NA_real_))
    est <- ct[term, "Estimate"]; se <- ct[term, "Std. Error"]
    pcol <- grep("^Pr\\(", colnames(ct), value = TRUE)[1]
    ci <- if (inherits(m, "merMod")) confint(m, parm = term, method = "Wald") else confint(m, term)
    tibble(fold = exp(-est), ci_low = exp(-ci[2]), ci_high = exp(-ci[1]),
           p_value = if (is.na(pcol)) NA_real_ else ct[term, pcol], se = se)
  }
  
  compare_panel <- function(pan) {
    cat("\n-- Panel:", pan, "--\n")
    d <- dens_panels %>% filter(panel == pan) %>%
      mutate(grp = factor(dplyr::recode(as.character(group), "HFS" = "HFS",
                                        "ANC primigravidae" = "primi", "ANC multigravidae" = "multi"),
                          levels = c("HFS", "primi", "multi")),
             Season = factor(Season), year = factor(year))
    out <- list()
    
    # HFS vs primi, HFS vs multi
    dA <- d %>% filter(!is.na(Season), !is.na(year), !is.na(us_join))
    if (all(c("HFS") %in% dA$grp) && any(dA$grp != "HFS")) {
      covA <- usable_covars(dA, c("Season", "year"))
      mA <- fit_mixed(paste(c("grp", covA), collapse = " + "), dA)
      cat("   HFS vs ANC model: n =", nrow(dA), " RE:", re_lab(mA), "\n")
      for (g in c("primi", "multi")) {
        out[[g]] <- get_fold(mA, paste0("grp", g)) %>%
          mutate(group1 = "HFS",
                 group2 = ifelse(g == "primi", "ANC primigravidae", "ANC multigravidae"),
                 n1 = sum(dA$grp == "HFS"), n2 = sum(dA$grp == g),
                 model = "HFS vs ANC: Season + year (script 11 Part A)",
                 covariates = paste(covA, collapse = ", "), re_structure = re_lab(mA))
      }
    }
    
    # primi vs multi
    covC_all <- c("annual_incidence_per_1000", "Season", "hiv_result", "age", "preg_week", "year", COMM_COLS)
    dC <- d %>% filter(grp != "HFS") %>%
      mutate(pregnancy_status = factor(as.character(grp), levels = c("primi", "multi")),
             hiv_result = factor(hiv_result)) %>%
      filter(!is.na(us_join), if_all(any_of(covC_all), ~ !is.na(.x)))
    if (n_distinct(dC$pregnancy_status) == 2) {
      covC <- usable_covars(dC, covC_all)
      mC <- fit_mixed(paste(c("pregnancy_status", covC), collapse = " + "), dC)
      cat("   primi vs multi model: n =", nrow(dC), " RE:", re_lab(mC), "\n")
      out[["pm"]] <- get_fold(mC, "pregnancy_statusmulti") %>%
        mutate(group1 = "ANC primigravidae", group2 = "ANC multigravidae",
               n1 = sum(dC$pregnancy_status == "primi"), n2 = sum(dC$pregnancy_status == "multi"),
               model = "Primi vs multi: ANC covariates + community scores + annual incidence (script 11 Part C)",
               covariates = paste(covC, collapse = ", "), re_structure = re_lab(mC))
    }
    bind_rows(out) %>% mutate(panel = pan)
  }
  
  contrasts <- map_dfr(PANEL_LEVELS, compare_panel) %>%
    mutate(panel = factor(panel, levels = PANEL_LEVELS),
           p_bh  = p.adjust(p_value, method = "BH"),
           stars = case_when(is.na(p_bh) ~ "",
                             p_bh < 0.001 ~ "***", p_bh < 0.01 ~ "**",
                             p_bh < 0.05 ~ "*", TRUE ~ "ns"),
           min_detectable_fold = exp(2.8 * se)) %>%
    select(panel, group1, group2, n1, n2, fold, ci_low, ci_high, p_value, p_bh, stars,
           min_detectable_fold, model, covariates, re_structure)
  write_csv(contrasts, outp("17_density_by_transmission_history_contrasts.csv"))
  
  cat("\n--- Fold difference in density (group1 / group2), BH across all 9 tests ---\n")
  contrasts %>%
    mutate(across(c(fold, ci_low, ci_high, min_detectable_fold), ~ round(.x, 2)),
           p_value = signif(p_value, 3), p_bh = signif(p_bh, 3)) %>%
    select(panel, group1, group2, n1, n2, fold, ci_low, ci_high, p_value, p_bh, stars,
           min_detectable_fold, re_structure) %>%
    as.data.frame() %>% print(row.names = FALSE)
  cat("\nmin_detectable_fold ~ smallest fold difference with 80% power; a 'ns'",
      "\nwhere this is larger than the effect seen in the pooled panel means",
      "\n'not detectable here', not 'no difference'.\n")
  
  # Check against script 11 / manuscript: HFS vs ANC1 (pooled), panel A,
  # Season + year adjusted -- this is the manuscript's 20.9-fold model.
  dchk <- dens %>% filter(!is.na(Season), !is.na(year), !is.na(us_join)) %>%
    mutate(pop = factor(ifelse(group == "HFS", "HFS", "ANC1"), levels = c("ANC1", "HFS")),
           Season = factor(Season), year = factor(year))
  mchk <- fit_mixed("pop + Season + year", dchk)
  chk <- get_fold(mchk, "popHFS") %>%
    mutate(fold = 1 / fold, tmp = 1 / ci_low, ci_low = 1 / ci_high, ci_high = tmp) %>% select(-tmp)
  cat(sprintf("\nCheck vs script 11 / manuscript: HFS vs ANC1 (all participants) = %.1f-fold (95%% CI %.1f-%.1f), p = %.2g, n = %d, RE: %s\n",
              chk$fold, chk$ci_low, chk$ci_high, chk$p_value, nrow(dchk), re_lab(mchk)))
  cat("Manuscript (11 Nov run): 20.9-fold (95% CI 15.7-27.8). Should match script 11 run on the same files.\n")
  
}, split = TRUE)
writeLines(log_lines, outp("17_density_by_transmission_history_cells.txt"))

# ---- 3. Figure ------------------------------------------------------------
y_min   <- 10^floor(log10(min(dens$parasitemia)))
y_max   <- 10^ceiling(log10(max(dens$parasitemia)))
# headroom above the data: comparison brackets, then the n / GM / median text
BRACKET_L1 <- log10(y_max) + 0.35   # HFS-primi and primi-multi
BRACKET_L2 <- log10(y_max) + 1.15   # HFS-multi
label_y    <- y_max * 10^2.95

make_brackets <- function(pan) {
  xpos <- c("HFS" = 1, "ANC primigravidae" = 2, "ANC multigravidae" = 3)
  contrasts %>% filter(panel == pan, stars != "") %>%
    mutate(x1 = xpos[group1], x2 = xpos[group2],
           lvl = ifelse(x2 - x1 > 1, BRACKET_L2, BRACKET_L1),
           # adjacent brackets share x = 2: pull their ends apart a little
           adjacent = (x2 - x1) == 1,
           x1 = ifelse(adjacent, x1 + 0.06, x1),
           x2 = ifelse(adjacent, x2 - 0.06, x2),
           y = 10^lvl, y_tick = 10^(lvl - 0.18), y_txt = 10^(lvl + 0.06),
           xm = (x1 + x2) / 2)
}

make_panel <- function(pan, title, label_size = 5.4, text_scale = 1, star_size = 6.5) {
  br <- make_brackets(pan) %>%
    mutate(sz = ifelse(stars == "ns", star_size * 0.7, star_size))
  obs  <- dens_panels %>% filter(panel == pan)
  summ <- dens_summary %>% filter(panel == pan) %>%
    mutate(label = case_when(
      n == 0         ~ "no participants",
      summary_drawn  ~ paste0("n = ", fmt_dens(n), "\n",
                              "GM ", fmt_dens(gm), " (", fmt_dens(gm_low), "\u2013", fmt_dens(gm_high), ")\n",
                              "Median ", fmt_dens(median)),
      TRUE           ~ paste0("n = ", fmt_dens(n), "\n",
                              "too few for GM\n",
                              "Median ", fmt_dens(median))))
  big_groups <- summ$group[summ$summary_drawn]
  
  ggplot(obs, aes(x = group, y = parasitemia)) +
    geom_violin(data = obs %>% filter(group %in% big_groups),
                aes(fill = group), colour = NA, alpha = 0.18, scale = "width",
                width = 0.85, trim = TRUE) +
    geom_point(aes(colour = group),
               position = position_jitter(width = 0.25, height = 0, seed = 2026),
               size = 1.3, alpha = 0.40, stroke = 0) +
    geom_crossbar(data = summ %>% filter(summary_drawn),
                  aes(x = group, y = gm, ymin = gm_low, ymax = gm_high),
                  inherit.aes = FALSE, width = 0.5, fill = "white", alpha = 0.9,
                  colour = "black", linewidth = 0.7, fatten = 2.2) +
    geom_point(data = summ %>% filter(n > 0), aes(x = group, y = median),
               inherit.aes = FALSE, shape = 23, size = 4.2, fill = "white",
               colour = "black", stroke = 1.1) +
    geom_segment(data = br, aes(x = x1, xend = x2, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6, colour = "grey15") +
    geom_segment(data = br, aes(x = x1, xend = x1, y = y, yend = y_tick),
                 inherit.aes = FALSE, linewidth = 0.6, colour = "grey15") +
    geom_segment(data = br, aes(x = x2, xend = x2, y = y, yend = y_tick),
                 inherit.aes = FALSE, linewidth = 0.6, colour = "grey15") +
    geom_text(data = br, aes(x = xm, y = y_txt, label = stars, size = sz),
              inherit.aes = FALSE, vjust = 0, colour = "grey10") +
    scale_size_identity() +
    geom_text(data = summ, aes(x = group, y = label_y, label = label),
              inherit.aes = FALSE, size = label_size, lineheight = 0.92, vjust = 1) +
    scale_x_discrete(drop = FALSE, limits = GROUP_LEVELS) +
    scale_colour_manual(values = model_colours, breaks = GROUP_LEVELS, guide = "none") +
    scale_fill_manual(values = model_colours, breaks = GROUP_LEVELS, guide = "none") +
    scale_y_log10(breaks = 10^seq(log10(y_min), log10(y_max)),
                  labels = function(x) format(x, big.mark = ",", scientific = FALSE,
                                              trim = TRUE, drop0trailing = TRUE)) +
    coord_cartesian(ylim = c(y_min, label_y * 1.05), clip = "off") +
    labs(title = title, x = NULL, y = "Parasite density (parasites/\u00b5L, log scale)") +
    theme_minimal(base_size = 19) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text = element_text(size = 16 * text_scale),
      axis.text.x = element_text(size = 17 * text_scale, face = "bold", colour = "black"),
      axis.title.y = element_text(size = 18 * text_scale),
      plot.title = element_text(size = 20 * text_scale, face = "bold"),
      panel.border = element_rect(colour = "grey35", fill = NA, linewidth = 0.7),
      plot.margin = margin(10, 14, 8, 8)
    )
}

# A large on the left (full height); B over C on the right, together the
# same height as A. B and C are half height, so their text is slightly smaller.
p_A <- make_panel("All participants", "All participants")
p_B <- make_panel("Low", "Low transmission",
                  label_size = 4.6, text_scale = 0.9, star_size = 5.5)
p_C <- make_panel("Medium/High", "Medium/high transmission",
                  label_size = 4.6, text_scale = 0.9, star_size = 5.5)

fig <- (p_A | (p_B / p_C)) + plot_layout(widths = c(1.15, 1)) +
  plot_annotation(
    tag_levels = "A",
    caption = wrap_paras(c(
      paste0("Each dot is one infected participant. White box: geometric mean with 95% CI; white diamond: median. ",
             "Brackets: Benjamini-Hochberg-corrected pairwise comparisons (* P < 0.05, ** P < 0.01, *** P < 0.001; ns, not significant). ",
             "Low: districts with mean annual incidence below 250 cases per 1,000 in the two years before sampling began; ",
             "medium/high: 250 cases per 1,000 or above.")), 170)) &
  theme(plot.tag = element_text(face = "bold", size = 22, colour = "grey15"),
        plot.caption = element_text(size = 15, colour = "grey30", hjust = 0))

ggsave(outp("17_density_by_transmission_history.png"), fig,
       width = 22, height = 18, dpi = 1000, limitsize = FALSE, device = ragg::agg_png)
cat("Saved:", outp("17_density_by_transmission_history.png"), "\n")

# Full figure legend, for pasting into the manuscript (kept off the figure
# itself so the panels are not crowded by caption text).
writeLines(c(
  "Figure. Observed parasite density by participant group and district transmission history.",
  "",
  paste0("Observed parasite density (qPCR) in infected participants: (A) all participants, ",
         "(B) low-transmission districts and (C) medium/high-transmission districts. ",
         "Each dot is one participant; the shaded area shows the distribution of densities. ",
         "White boxes give the geometric mean with its 95% CI (centre line = geometric mean) ",
         "and white diamonds the median. Cells with fewer than ", MIN_N_SUMMARY,
         " participants show individual values and the median only."),
  "",
  paste0("Brackets give pairwise comparisons of log density from linear mixed models with random ",
         "intercepts for health facility nested within district. HFS versus ANC comparisons are ",
         "adjusted for season and year; primigravidae versus multigravidae for season, year, HIV ",
         "status, age, gestational age, community antibody scores and annual incidence. P values are ",
         "Benjamini-Hochberg-corrected across all nine comparisons (* P < 0.05, ** P < 0.01, ",
         "*** P < 0.001; ns, not significant). Panels A and C share most participants, so their ",
         "comparisons are not independent, and ns in panel B reflects small numbers rather than ",
         "evidence that the groups are equal."),
  "",
  paste0("Low-transmission districts are those with a mean annual incidence below 250 cases per 1,000 ",
         "in the two years before sampling began; medium/high-transmission districts are those at or ",
         "above 250 cases per 1,000. All panels share the same y axis.")),
  outp("17_density_by_transmission_history_legend.txt"))
cat("Saved:", outp("17_density_by_transmission_history_legend.txt"), "\n")
cat("Send me 17_density_by_transmission_history_cells.txt\n")
