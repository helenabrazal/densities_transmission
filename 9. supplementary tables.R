# ============================================================
# SUPPLEMENTARY TABLES 1–3 (+ 5) — main regression results
#
# UPDATED (Nov 2026) for the rerun on df_incidencia_distrito_2017-2025
# with 7a v10.22:
#   - RDT PREVALENCE IS HANDLED AUTOMATICALLY. 7a v10.22 tests
#     prevalence_tdr again, so its results CSVs carry prevalence rows.
#     This script now detects them (HAS_PREVALENCE below): if present,
#     prevalence gets its own label, its +10 percentage-point increment,
#     a footnote, and the titles say "transmission metrics"; if 7a is
#     run without prevalence, the tables are the seven-metric version
#     as before. Previously prevalence rows would have come out with a
#     blank metric label and no effect estimate.
#   - Nothing else changes: HIV status (hiv_result) and the trajectory
#     definition are set in the scripts that write the CSVs read here.
#
# Companion to: "7. regression_incidence_mainindependent_district.R"
#               (v10.21: seven incidence metrics, no RDT prevalence)
#
# UPDATED for main v10.20: every effect is reported per +10 cases/1,000
# for annual and trimester incidence and per +1 case/1,000 for monthly
# incidence (the main script's EFFECT_INCREMENT), for all outcomes.
#
# CHANGES vs the "+ prevalence_tdr" version:
#
#   1) RDT PREVALENCE IS GONE from Tables 1-3. Seven incidence metrics,
#      matching the main script's all_pred_vars. The prevalence
#      footnote (PREV_NOTE) and the subpatent-circularity caveat that
#      went with it are removed, since neither applies any more.
#
#   2) SUPPLEMENTARY TABLE 5 IS BUILT FROM THE INTERACTION TEST ALONE.
#      The district bootstrap no longer exists, so
#      Trajectory_bootstrap_slope_difference.csv is never written and
#      this table is now driven by Trajectory_interaction_tests.csv.
#      ## NOTE: READ THIS BEFORE COMPARING WITH THE CIRCULATED
#      ## SUPPLEMENTARY TABLE 13. That table carries a gravidity-group
#      ## column with per-group Ns (57 and 179 for the 2-month-lagged
#      ## trimester metric). Those came from the bootstrap output,
#      ## which recorded one row per model_group. The interaction CSV
#      ## has one row per metric x population x trajectory group and a
#      ## single model-level n_in_group, so the gravidity column cannot
#      ## be rebuilt from it without also changing the trajectory
#      ## script to write per-gravidity Ns. This table therefore has
#      ## four columns, not five, and says in its footnote that one
#      ## test covers both gravidity groups.
#
#   3) Table 3's title says "seven incidence metrics" and the metric
#      column is headed "Incidence metric" throughout, both to match
#      the Supplementary Information as circulated.
#
# Reads the results CSVs saved by the main script (it does NOT refit
# any model, so it runs in seconds) and builds the publication
# tables, each saved as Word (.docx, landscape, editable) and PNG
# (300 dpi), in the folder supplementary_tables/:
#
#   Supplementary_Table_1_antibody_scores
#       antibody composite scores ~ transmission metric (ANC and HFS)
#       <- results_score_*_fdr.csv
#   Supplementary_Table_2_parasite_density_subpatent
#       log-parasitaemia and subpatent infection ~ transmission metric,
#       without and with antibody adjustment
#       <- results_parasitemia_fdr.csv, results_subpatent_fdr.csv
#   Supplementary_Table_3_gravidity_stratified
#       the same outcomes, primigravidae vs multigravidae for every
#       metric (immunity-adjusted), with the interaction p-value
#       <- results_*_always_stratified_fdr.csv,
#          ANC_interaction_significance_tests.csv,
#          ANC_subpatent_interaction_tests.csv
#   Supplementary_Table_5_trajectory_formal_tests
#       does the association differ inside the excluded districts?
#       <- sensitivity_district_trajectory/Trajectory_interaction_tests.csv
#   Supplementary_Table_6_districts_trajectory_incidence  (ADDED Nov 2026)
#       every district x sample year: N, trajectory (one per district), incidence metrics
#       <- the analysis-ready ANC/HFS files + district_trajectory_classification.csv
#       (+ Supplementary_Data_6_district_month_incidence.csv)
#
# ## NOTE: built with flextable (the engine gtsummary uses to export to
## Word): these tables report results the main script already computed,
## which is not what gtsummary's tbl_regression() is designed for (one
## model per table). Estimates, CIs, p-values and FDR p-values are
## taken unchanged from the main script's CSVs.
##
## Run the main script FIRST. Titles and captions are in CAPTIONS below.
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

OUT_DIR   <- "supplementary_tables"
TRAJ_DIR  <- "sensitivity_district_trajectory"   # trajectory sensitivity outputs (Table 5)
FONT      <- "Arial"
FONT_SIZE <- 8

for (pkg in c("flextable", "officer")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  library(tidyverse)
  library(flextable)
  library(officer)
})
dir.create(OUT_DIR, showWarnings = FALSE)
out_path <- function(x) file.path(OUT_DIR, x)

need <- c("results_parasitemia_fdr.csv", "results_subpatent_fdr.csv",
          "results_parasitemia_always_stratified_fdr.csv",
          "results_subpatent_always_stratified_fdr.csv",
          "ANC_interaction_significance_tests.csv", "ANC_subpatent_interaction_tests.csv",
          paste0("results_", c("score_cumulative", "score_protection",
                               "score_pregnancy", "score_recent"), "_fdr.csv"))
missing <- need[!file.exists(need)]
if (length(missing)) stop("Not found (run the main script first): ", paste(missing, collapse = ", "))
rd <- function(f) read_csv(f, show_col_types = FALSE)

# ADDED (Nov 2026): does the main run include RDT prevalence as an exposure?
HAS_PREVALENCE <- any(rd("results_parasitemia_fdr.csv")$incidence_variable == "prevalence_tdr",
                      na.rm = TRUE)
cat("RDT prevalence rows in the main results:", HAS_PREVALENCE, "\n")
METRIC_HEADER <- if (HAS_PREVALENCE) "Transmission metric" else "Incidence metric"

# ------------------------------------------------------------
# Titles and captions (edit here)
# ------------------------------------------------------------
TITLES <- c(
  t1 = "Supplementary Table 1. Association between transmission intensity metrics and antibody composite score outcomes in ANC and HFS participants.",
  t2 = "Supplementary Table 2. Association between transmission intensity metrics and parasite density (log-parasitaemia) or subpatent infection.",
  t3 = paste0("Supplementary Table 3. Association between transmission intensity metrics and parasite density or subpatent infection, by gravidity, for all seven incidence metrics",
              if (HAS_PREVALENCE) " and RDT prevalence" else "", "."),
  t5 = "Supplementary Table 5. Formal test of whether the transmission intensity\u2013parasitaemia association differs by district transmission history."
)

# ------------------------------------------------------------
# Labels and ordering
# ------------------------------------------------------------
INC_LEVELS <- c(
  "annual_incidence_per_1000", "trimester_incidence_per_1000",
  "trimester_incidence_per_1000_1month", "trimester_incidence_per_1000_2months",
  "monthly_incidence_per_1000", "monthly_incidence_per_1000_1month",
  "monthly_incidence_per_1000_2months",
  if (HAS_PREVALENCE) "prevalence_tdr")
INC_LABELS <- c(
  annual_incidence_per_1000            = "Annual",
  trimester_incidence_per_1000         = "Trimester, current",
  trimester_incidence_per_1000_1month  = "Trimester, 1-month lag",
  trimester_incidence_per_1000_2months = "Trimester, 2-month lag",
  monthly_incidence_per_1000           = "Monthly, current",
  monthly_incidence_per_1000_1month    = "Monthly, 1-month lag",
  monthly_incidence_per_1000_2months   = "Monthly, 2-month lag",
  prevalence_tdr                       = "RDT prevalence (%)")
SCORE_LABELS <- c(
  score_cumulative = "Cumulative-exposure score",
  score_protection = "Protection-associated score",
  score_pregnancy  = "Pregnancy-specific score",
  score_recent     = "Recent-infection score")
GROUP_LABELS <- c("ANC (pooled)" = "Pooled", "ANC primigravidae" = "Primigravidae",
                  "ANC multigravidae" = "Multigravidae", "HFS" = "\u2014")
GROUP_ORDER  <- names(GROUP_LABELS)

# ------------------------------------------------------------
# Formatting helpers
# ------------------------------------------------------------
DASH <- "\u2014"
f3   <- function(x) ifelse(is.na(x), DASH, sub("\\.$", "", formatC(x, digits = 3, format = "fg", flag = "#")))
f2   <- function(x) ifelse(is.na(x), DASH, formatC(x, format = "f", digits = 2))
f1   <- function(x) ifelse(is.na(x), DASH, formatC(x, format = "f", digits = 1))
fp   <- function(p) ifelse(is.na(p), DASH, ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
fn   <- function(n) ifelse(is.na(n), DASH, format(n, big.mark = ","))
ci   <- function(est, lo, hi, f) ifelse(is.na(est), DASH, paste0(f(est), " (", f(lo), " to ", f(hi), ")"))
blank_repeats <- function(x) { x[c(FALSE, x[-1] == x[-length(x)])] <- ""; x }

# Effect on the reporting scale of each outcome, per reporting increment
# (+10 cases/1,000 annual and trimester, +1 case/1,000 monthly, +10
# percentage points RDT prevalence) -- same as the main script's
# EFFECT_INCREMENT / effect_* columns.
EFFECT_INCREMENT <- c(
  annual_incidence_per_1000 = 10, trimester_incidence_per_1000 = 10,
  trimester_incidence_per_1000_1month = 10, trimester_incidence_per_1000_2months = 10,
  monthly_incidence_per_1000 = 1, monthly_incidence_per_1000_1month = 1,
  monthly_incidence_per_1000_2months = 1,
  prevalence_tdr = 10)   # +10 percentage points (7a converts prevalence to %)
INCREMENT_TEXT <- if (HAS_PREVALENCE) {
  paste("per increase of 10 cases/1,000 in annual and trimester incidence, of",
        "1 case/1,000 in monthly incidence and of 10 percentage points in RDT prevalence")
} else {
  paste("per increase of 10 cases/1,000 in annual and trimester incidence and of",
        "1 case/1,000 in monthly incidence")
}
add_effect <- function(df) {
  df %>% mutate(
    inc = unname(EFFECT_INCREMENT[incidence_variable]),
    eff = case_when(
      outcome == "log_parasitemia" ~ ci((exp(estimate * inc) - 1) * 100, (exp(conf.low * inc) - 1) * 100,
                                        (exp(conf.high * inc) - 1) * 100, f3),
      outcome == "subpatent_infection" ~ ci(exp(estimate * inc), exp(conf.low * inc),
                                            exp(conf.high * inc), f3),
      TRUE ~ ci(estimate * inc, conf.low * inc, conf.high * inc, f3)))
}

# Insert a section-header row above each block; keeps the raw p-values
# alongside so they can be bolded after formatting.
with_sections <- function(df, section_col) {
  if (nrow(df) == 0) return(mutate(df, .section_row = logical(0)))
  out <- list()
  for (sec in unique(df[[section_col]])) {
    block <- df[df[[section_col]] == sec, , drop = FALSE]
    hdr <- block[1, , drop = FALSE]; hdr[] <- NA
    hdr[[section_col]] <- sec; hdr$.section_row <- TRUE
    block$.section_row <- FALSE
    out[[length(out) + 1]] <- bind_rows(hdr, block)
  }
  bind_rows(out)
}

# Build the flextable from a display frame + parallel p-value columns
make_ft <- function(disp, is_section, bold_map, header_map, spanner = NULL, footer) {
  ft <- flextable(disp) %>% set_header_labels(values = header_map)
  if (!is.null(spanner))
    ft <- ft %>% add_header_row(values = spanner$values, colwidths = spanner$widths)
  sec_rows <- which(is_section)
  ft <- ft %>%
    font(fontname = FONT, part = "all") %>%
    fontsize(size = FONT_SIZE, part = "all") %>%
    bold(part = "header") %>%
    align(align = "center", part = "header") %>%
    align(j = 1:3, align = "left", part = "all") %>%
    align(j = 4:ncol(disp), align = "center", part = "body") %>%
    valign(valign = "top", part = "body") %>%
    padding(padding.top = 1.2, padding.bottom = 1.2, part = "all") %>%
    border_remove() %>%
    hline_top(border = fp_border(width = 1), part = "header") %>%
    hline_bottom(border = fp_border(width = 0.75), part = "header") %>%
    hline_bottom(border = fp_border(width = 1), part = "body")
  if (!is.null(spanner))
    ft <- ft %>% hline(i = 1, j = which(spanner$line), border = fp_border(width = 0.5), part = "header")
  for (r in sec_rows) ft <- ft %>% merge_at(i = r, j = 1:ncol(disp), part = "body")
  ft <- ft %>%
    bold(i = sec_rows, part = "body") %>%
    align(i = sec_rows, align = "left", part = "body") %>%
    bg(i = sec_rows, bg = "#F2F2F2", part = "body")
  # bold significant p-values (numbers in bold_map are TRUE/FALSE per row)
  for (col in names(bold_map)) {
    rows <- which(bold_map[[col]] %in% TRUE)
    if (length(rows)) ft <- ft %>% bold(i = rows, j = col, part = "body")
  }
  ft %>%
    add_footer_lines(values = footer) %>%
    font(fontname = FONT, part = "footer") %>%
    fontsize(size = FONT_SIZE - 1, part = "footer") %>%
    autofit()
}

save_table <- function(ft, stem, title) {
  ft_doc <- ft %>% set_caption(caption = as_paragraph(as_chunk(title,
                                                               props = fp_text(font.family = FONT, font.size = FONT_SIZE + 1, bold = TRUE))))
  landscape <- prop_section(page_size = page_size(orient = "landscape"),
                            page_margins = page_mar(left = 0.6, right = 0.6, top = 0.7, bottom = 0.7))
  save_as_docx(ft_doc, path = out_path(paste0(stem, ".docx")), pr_section = landscape)
  ft_png <- ft %>%
    add_header_lines(values = title) %>%
    bold(i = 1, part = "header") %>% align(i = 1, align = "left", part = "header") %>%
    fontsize(i = 1, size = FONT_SIZE + 1, part = "header") %>%
    border(i = 1, border.top = fp_border(width = 0), part = "header") %>%
    hline(i = 1, border = fp_border(width = 1), part = "header")
  save_as_image(ft_png, path = out_path(paste0(stem, ".png")), res = 300)
  cat("Saved:", out_path(paste0(stem, ".docx")), "and .png\n")
}

COMMON_FOOTER <- c(
  paste("P values in bold: p < 0.05. P (FDR): Benjamini\u2013Hochberg false-discovery-rate-corrected",
        "p value; bold when < 0.05."),
  "ANC, antenatal-care participants; HFS, health-facility survey participants; AIC, Akaike information criterion; CI, confidence interval; RDT, rapid diagnostic test."
)
SUBPATENT_NOTE <- paste("Subpatent infection models include 2022\u20132023 ANC participants only: 2024 ANC samples were",
                        "selected on RDT positivity for genomic surveillance, so RDT-negative infections were not sampled.")
if (HAS_PREVALENCE)
  COMMON_FOOTER <- c(COMMON_FOOTER, paste(
    "RDT prevalence: proportion of RDT-positive ANC attendees per district and year (all screened",
    "women), before any exclusion for laboratory data. Prevalence models are adjusted for year, like every other transmission metric.",
    "For subpatent infection the prevalence association is not fully independent, since both rest on the same ANC RDT results,",
    "although prevalence is computed in every woman screened rather than in the subset analysed here.",
    "FDR correction is applied within each family of eight transmission metrics."))

# ============================================================
# SUPPLEMENTARY TABLE 1 — antibody composite scores
# ============================================================
t1 <- map_dfr(names(SCORE_LABELS), ~ rd(paste0("results_", .x, "_fdr.csv"))) %>%
  filter(!is.na(estimate)) %>%
  mutate(dataset = ifelse(model_group == "HFS", "HFS", "ANC"),
         section = SCORE_LABELS[outcome]) %>%
  add_effect() %>%
  arrange(match(outcome, names(SCORE_LABELS)), match(incidence_variable, INC_LEVELS),
          match(dataset, c("ANC", "HFS")), match(model_group, GROUP_ORDER)) %>%
  group_by(section) %>%
  mutate(metric = blank_repeats(unname(INC_LABELS[incidence_variable]))) %>%
  ungroup() %>%
  with_sections("section")

disp1 <- t1 %>% transmute(
  metric = ifelse(.section_row, section, metric),
  population = ifelse(.section_row, "", dataset),
  group = ifelse(.section_row, "", unname(GROUP_LABELS[model_group])),
  n = ifelse(.section_row, "", fn(n)),
  eff = ifelse(.section_row, "", eff),
  stat = ifelse(.section_row, "", f2(statistic)),
  p = ifelse(.section_row, "", fp(p.value)),
  pfdr = ifelse(.section_row, "", fp(p.value.fdr)),
  aic = ifelse(.section_row, "", f1(AIC)))

ft1 <- make_ft(
  disp1, t1$.section_row,
  bold_map = list(p = t1$p.value < 0.05, pfdr = t1$p.value.fdr < 0.05),
  header_map = c(metric = METRIC_HEADER, population = "Population", group = "Gravidity group",
                 n = "N", eff = "\u03B2 (95% CI)", stat = "t", p = "P", pfdr = "P (FDR)", aic = "AIC"),
  footer = c(
    paste("\u03B2, change in the composite antibody score", paste0(INCREMENT_TEXT, ","),
          "from linear mixed models with random intercepts for health facility nested within district.",
          "Each transmission metric was modelled separately. ANC analyses include parasitaemia-negative women only."),
    paste("Gravidity group: pooled, gravidity \u00D7 metric interaction not significant (likelihood-ratio",
          "test p \u2265 0.05), estimate adjusted for gravidity; primigravidae and multigravidae rows are shown",
          "for metrics with a significant interaction. t, t statistic of the metric coefficient."),
    COMMON_FOOTER))
save_table(ft1, "Supplementary_Table_1_antibody_scores", TITLES[["t1"]])

# ============================================================
# SUPPLEMENTARY TABLE 2 — parasite density and subpatent infection
# ============================================================
FACETS <- c("Without immunity adjustment" = "without antibody adjustment",
            "With immunity adjustment"    = "with antibody adjustment")
t2 <- bind_rows(rd("results_parasitemia_fdr.csv"), rd("results_subpatent_fdr.csv")) %>%
  filter(!is.na(estimate)) %>%
  mutate(dataset = ifelse(model_group == "HFS", "HFS", "ANC"),
         section = paste0(ifelse(outcome == "log_parasitemia",
                                 "Parasite density (log-parasitaemia)",
                                 "Subpatent infection (ANC only)"),
                          ", ", FACETS[facet_group])) %>%
  add_effect() %>%
  arrange(match(outcome, c("log_parasitemia", "subpatent_infection")),
          match(facet_group, names(FACETS)), match(incidence_variable, INC_LEVELS),
          match(dataset, c("ANC", "HFS")), match(model_group, GROUP_ORDER)) %>%
  group_by(section) %>%
  mutate(metric = blank_repeats(unname(INC_LABELS[incidence_variable]))) %>%
  ungroup() %>%
  with_sections("section")

disp2 <- t2 %>% transmute(
  metric = ifelse(.section_row, section, metric),
  population = ifelse(.section_row, "", dataset),
  group = ifelse(.section_row, "", unname(GROUP_LABELS[model_group])),
  n = ifelse(.section_row, "", fn(n)),
  eff = ifelse(.section_row, "", eff),
  stat = ifelse(.section_row, "", f2(statistic)),
  p = ifelse(.section_row, "", fp(p.value)),
  pfdr = ifelse(.section_row, "", fp(p.value.fdr)),
  aic = ifelse(.section_row, "", f1(AIC)))

ft2 <- make_ft(
  disp2, t2$.section_row,
  bold_map = list(p = t2$p.value < 0.05, pfdr = t2$p.value.fdr < 0.05),
  header_map = c(metric = METRIC_HEADER, population = "Population", group = "Gravidity group",
                 n = "N", eff = "Effect (95% CI)", stat = "t / z", p = "P", pfdr = "P (FDR)", aic = "AIC"),
  footer = c(
    paste("Effect: for parasite density, percentage change in parasite density, from linear mixed models of",
          "log-parasitaemia; for subpatent infection (qPCR-positive, RDT-negative), odds ratio, from",
          "mixed-effects logistic models; both", paste0(INCREMENT_TEXT, "."), "All models include",
          "random intercepts for health facility nested within district."),
    paste("Antibody adjustment: community-level composite antibody scores in ANC, individual-level scores",
          "in HFS. Gravidity group as in Supplementary Table 1. t / z, t statistic (parasite density) or",
          "z statistic (subpatent infection) of the metric coefficient."),
    SUBPATENT_NOTE,
    COMMON_FOOTER))
save_table(ft2, "Supplementary_Table_2_parasite_density_subpatent", TITLES[["t2"]])

# ============================================================
# SUPPLEMENTARY TABLE 3 — gravidity-stratified (all metrics)
# ============================================================
int_par <- rd("ANC_interaction_significance_tests.csv") %>%
  filter(outcome == "log_parasitemia") %>%
  distinct(outcome, incidence_variable, .keep_all = TRUE) %>%
  select(outcome, incidence_variable, interaction_p)
int_sub <- rd("ANC_subpatent_interaction_tests.csv") %>%
  filter(outcome == "subpatent_infection") %>%
  select(outcome, incidence_variable, interaction_p)
int_all <- bind_rows(int_par, int_sub)

strat <- bind_rows(rd("results_parasitemia_always_stratified_fdr.csv"),
                   rd("results_subpatent_always_stratified_fdr.csv")) %>%
  filter(model_group %in% c("ANC primigravidae", "ANC multigravidae"),
         facet_group == "With immunity adjustment", !is.na(estimate)) %>%
  add_effect() %>%
  mutate(grp = ifelse(model_group == "ANC primigravidae", "primi", "multi")) %>%
  select(outcome, incidence_variable, grp, n, eff, p.value, p.value.fdr, AIC) %>%
  pivot_wider(names_from = grp, values_from = c(eff, p.value, p.value.fdr)) %>%
  left_join(int_all, by = c("outcome", "incidence_variable")) %>%
  mutate(section = ifelse(outcome == "log_parasitemia",
                          "Parasite density (log-parasitaemia), with antibody adjustment",
                          "Subpatent infection, with antibody adjustment")) %>%
  arrange(match(outcome, c("log_parasitemia", "subpatent_infection")),
          match(incidence_variable, INC_LEVELS)) %>%
  with_sections("section")

disp3 <- strat %>% transmute(
  metric   = ifelse(.section_row, section, unname(INC_LABELS[incidence_variable])),
  n        = ifelse(.section_row, "", fn(n)),
  aic      = ifelse(.section_row, "", f1(AIC)),
  eff_p    = ifelse(.section_row, "", eff_primi),
  p_p      = ifelse(.section_row, "", fp(p.value_primi)),
  pf_p     = ifelse(.section_row, "", fp(p.value.fdr_primi)),
  eff_m    = ifelse(.section_row, "", eff_multi),
  p_m      = ifelse(.section_row, "", fp(p.value_multi)),
  pf_m     = ifelse(.section_row, "", fp(p.value.fdr_multi)),
  p_int    = ifelse(.section_row, "", fp(interaction_p)))

ft3 <- make_ft(
  disp3, strat$.section_row,
  bold_map = list(p_p = strat$p.value_primi < 0.05, pf_p = strat$p.value.fdr_primi < 0.05,
                  p_m = strat$p.value_multi < 0.05, pf_m = strat$p.value.fdr_multi < 0.05,
                  p_int = strat$interaction_p < 0.05),
  header_map = c(metric = METRIC_HEADER, n = "N", aic = "AIC",
                 eff_p = "Effect (95% CI)", p_p = "P", pf_p = "P (FDR)",
                 eff_m = "Effect (95% CI)", p_m = "P", pf_m = "P (FDR)",
                 p_int = "P interaction"),
  spanner = list(values = c("", "Primigravidae", "Multigravidae", "Gravidity \u00D7 metric"),
                 widths = c(3, 3, 3, 1),
                 line = c(rep(FALSE, 3), rep(TRUE, 7))),
  footer = c(
    paste("Gravidity-specific slopes for every transmission metric, from a single model per metric including a",
          "gravidity \u00D7 metric interaction (ANC participants, adjusted for the community-level composite",
          "antibody score), shown for descriptive comparison regardless of the interaction test.",
          "P interaction: likelihood-ratio test of the gravidity \u00D7 metric interaction; where it is \u2265 0.05,",
          "the two slopes are not statistically distinguishable and the pooled estimate",
          "(Supplementary Table 2) is the primary result."),
    paste("Effect and model specification as in Supplementary Table 2 (random intercepts for health facility",
          "nested within district). N and AIC refer to the single model fitted for each metric."),
    SUBPATENT_NOTE,
    COMMON_FOOTER))
save_table(ft3, "Supplementary_Table_3_gravidity_stratified", TITLES[["t3"]])

# ============================================================
# SUPPLEMENTARY TABLE 5 — trajectory sensitivity: the formal test
#
# One row per metric x population x excluded trajectory group: the
# number of participants of that model who sit in the excluded
# districts, and the metric x trajectory-group interaction p from
# all districts. Built only if the trajectory sensitivity script has
# been run.
#
# ## NOTE: ONE TEST, AND WHY THERE IS NO GRAVIDITY COLUMN
## The district bootstrap was removed from the trajectory script, so
## there is no Trajectory_bootstrap_slope_difference.csv to read and
## nothing here reports a ratio of effects. The estimates in all
## districts and after each exclusion live in Supplementary Table 4,
## which is where the methods point; this table carries the test.
##
## The bootstrap output had one row per model_group, which is where the
## circulated table's gravidity column and its per-group Ns came from.
## Trajectory_interaction_tests.csv has one row per metric x population
## x trajectory group and a single model-level n_in_group, and for a
## metric fitted with a gravidity x metric interaction one test covers
## both gravidity groups anyway. So there is no honest way to split
## these rows by gravidity from this input, and the column is gone
## rather than filled with a repeated model-level N. To get it back,
## have traj_interaction_test() in the trajectory script also write
## n_in_group per gravidity group, then pivot those to rows here.
# ============================================================
traj_int_f <- file.path(TRAJ_DIR, "Trajectory_interaction_tests.csv")
# Skip (rather than fail) if script 8 has not been run, or was run on
# files that still carry the old trajectory labels.
traj_int_ok <- file.exists(traj_int_f) &&
  any(rd(traj_int_f)$trajectory_group %in% c("Low, stable", "Low, previously high"))
if (file.exists(traj_int_f) && !traj_int_ok)
  warning(traj_int_f, " has no 'Low, stable' / 'Low, previously high' rows (old labels?). ",
          "Re-run scripts 2, 3, 4 and 8, then this script. Supplementary Table 5 skipped.")
if (traj_int_ok) {
  # CHANGED (Nov 2026): district-level classification from script 2.
  # "Low, previously high" is no longer tested (one district).
  TRAJ_LABELS <- c("Low, stable" = "Low, stable")
  t5 <- rd(traj_int_f) %>%
    select(incidence_variable, trajectory_group, dataset, n_in_group, interaction_p) %>%
    filter(incidence_variable %in% INC_LEVELS,
           trajectory_group %in% names(TRAJ_LABELS),
           # no participant of the model in the excluded group = nothing
           # was excluded, so there is no comparison to report
           !(n_in_group %in% 0), !is.na(n_in_group)) %>%
    mutate(section = paste0("Excluding districts with a \"", tolower(trajectory_group),
                            "\" transmission history")) %>%
    arrange(match(trajectory_group, names(TRAJ_LABELS)), match(incidence_variable, INC_LEVELS),
            match(dataset, c("ANC", "HFS"))) %>%
    group_by(section) %>%
    mutate(metric = blank_repeats(unname(INC_LABELS[incidence_variable]))) %>%
    ungroup() %>%
    with_sections("section")
  
  disp5 <- t5 %>% transmute(
    metric     = ifelse(.section_row, section, metric),
    population = ifelse(.section_row, "", dataset),
    n_g        = ifelse(.section_row, "", fn(n_in_group)),
    p_int      = ifelse(.section_row, "", fp(interaction_p)))
  
  ft5 <- make_ft(
    disp5, t5$.section_row,
    bold_map = list(p_int = t5$interaction_p < 0.05),
    header_map = c(metric = METRIC_HEADER, population = "Population",
                   n_g = "N in excluded group", p_int = "P interaction"),
    footer = c(
      paste("P interaction: likelihood-ratio test, in all districts, of the interaction between the metric",
            "and an indicator for the trajectory group (districts in the group vs all others), added to",
            "the main-analysis model; it tests whether the association differs within the excluded",
            "districts. ANC models follow the main analysis (pooled, or with a gravidity \u00D7 metric",
            "interaction where that interaction was significant); where a metric is fitted with a gravidity",
            "interaction, one test covers both gravidity groups."),
      paste("Models are the main-analysis linear mixed models of log-parasitaemia (random intercepts for",
            "health facility nested within district; covariates as in Supplementary Table 2, with antibody",
            "adjustment). The estimates in all districts and after each exclusion are in Supplementary",
            "Table 4. N in excluded group: participants in the model who belong to the excluded",
            "districts."),
      paste("Trajectory, as in Supplementary Table 4, is one label per district: past, mean annual incidence 2017\u20132019; recent, mean",
            "annual incidence in the two years before the first sampling year. Low, stable: both < 250",
            "cases/1,000; low, previously high: recent < 250 and past \u2265 250; medium/high: recent \u2265 250."),
      "P values are not corrected for multiple comparisons.",
      COMMON_FOOTER[2]))
  # make_ft() left-aligns columns 1:3, which suited the nine-column
  # version; with four columns that would left-align the N. Centre the
  # two numeric columns on the data rows only (section rows are merged
  # across the table and keep their own left alignment).
  ft5 <- ft5 %>% align(i = which(!t5$.section_row), j = 3:4, align = "center", part = "body")
  save_table(ft5, "Supplementary_Table_5_trajectory_formal_tests", TITLES[["t5"]])
} else {
  message("Supplementary Table 5 skipped: run the trajectory sensitivity script first (needs ",
          traj_int_f, ").")
}

# ============================================================
# SUPPLEMENTARY TABLE 6 — districts by sample year: trajectory and
# transmission metrics   (ADDED Nov 2026)
#
# One row per district x sample year contributing participants:
# province, district, year, N ANC / N HFS, trajectory (one label per
# district; its past and recent means from
# district_trajectory_classification.csv written by script 2 go in the
# CSV only, to keep the Word table narrow), annual incidence in the sample year, trimester and monthly
# incidence (current, 1- and 2-month lag) as median (min-max) across
# the months sampled, and RDT prevalence if present.
# Also writes Supplementary_Data_6_district_month_incidence.csv with
# every metric per district x year x month.
# Reads the analysis-ready ANC/HFS files (not the results CSVs), so it
# runs even if the model outputs are missing. Wrapped in local() so its
# helper names cannot clash with the ones used for Tables 1-5.
# Renumber "Supplementary Table 6" in TITLE below if needed.
# ============================================================
local({
  anc_file  <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
  hfs_file  <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"
  traj_file <- "district_trajectory_classification.csv"   # from script 2
  
  MATCH_MODEL_ROWS <- TRUE   # FALSE = count every row in the files
  DIST_FONT_SIZE   <- 7      # smaller than the other tables: 17 columns
  
  TITLE <- paste("Supplementary Table 6. Districts contributing samples, by sample year: transmission",
                 "trajectory and transmission intensity metrics.")
  
  METRICS <- c(
    trimester_incidence_per_1000         = "Trimester, current",
    trimester_incidence_per_1000_1month  = "Trimester, 1-month lag",
    trimester_incidence_per_1000_2months = "Trimester, 2-month lag",
    monthly_incidence_per_1000           = "Monthly, current",
    monthly_incidence_per_1000_1month    = "Monthly, 1-month lag",
    monthly_incidence_per_1000_2months   = "Monthly, 2-month lag")
  TRAJ_LEVELS <- c("Low, stable", "Low, previously high", "Medium/High")
  
  # ---------- read ----------
  safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  rd <- function(f) read_csv(f, show_col_types = FALSE, col_types = cols(.default = "c"),
                             na = c("", "NA", "no data", "No data", "NO DATA"))
  ANC <- rd(anc_file) %>% mutate(dataset = "ANC")
  HFS <- rd(hfs_file) %>% mutate(dataset = "HFS")
  
  inc_cols <- c("annual_incidence_per_1000", names(METRICS))
  prep <- function(df) {
    df %>%
      mutate(across(any_of(c(inc_cols, "parasitemia", "prevalence_tdr")), safe_num),
             year  = as.integer(safe_num(year)),
             month = as.integer(safe_num(month)))
  }
  ANC <- prep(ANC); HFS <- prep(HFS)
  
  if (MATCH_MODEL_ROWS) {
    inc_ok <- function(df) df %>%
      filter(if_all(any_of(grep("incidence_per_1000", names(df), value = TRUE)),
                    ~ is.na(.x) | .x > 0))
    ANC <- ANC %>%
      filter(!is.na(parasitemia), !is.na(pregnancy_status)) %>% inc_ok()
    HFS <- HFS %>% filter(!is.na(parasitemia), parasitemia > 0) %>% inc_ok()
  }
  cat("Rows counted -- ANC:", nrow(ANC), " HFS:", nrow(HFS), "\n")
  
  # District display name and province (first non-missing per dist_join)
  prov_col <- intersect(c("province", "Provincia", "province.factor"), c(names(ANC), names(HFS)))[1]
  both <- bind_rows(ANC, HFS) %>%
    mutate(province_out = if (!is.na(prov_col)) str_to_title(str_squish(.data[[prov_col]])) else NA_character_,
           district_out = str_squish(district.factor))
  names_lookup <- both %>%
    filter(!is.na(dist_join)) %>%
    group_by(dist_join) %>%
    summarise(province = first(na.omit(province_out)), district = first(na.omit(district_out)),
              .groups = "drop") %>%
    # fallback so a district never shows up without a name
    mutate(district = coalesce(district, str_to_title(dist_join)))
  
  # ---------- month-level detail (supplementary data CSV) ----------
  month_level <- both %>%
    filter(!is.na(dist_join), !is.na(year), !is.na(month)) %>%
    group_by(dist_join, year, month) %>%
    summarise(n_anc = sum(dataset == "ANC"), n_hfs = sum(dataset == "HFS"),
              trajectory = first(na.omit(trajectory)),
              across(any_of(c(inc_cols, "prevalence_tdr")), ~ first(na.omit(.x))),
              .groups = "drop") %>%
    left_join(names_lookup, by = "dist_join") %>%
    relocate(province, district, .before = dist_join) %>%
    arrange(province, district, year, month)
  
  # Each district x year x month must carry one value per metric (they are
  # district-level). Flag it if not -- it would mean a join problem upstream.
  multi <- both %>%
    filter(!is.na(dist_join), !is.na(year), !is.na(month)) %>%
    group_by(dist_join, year, month) %>%
    summarise(across(any_of(inc_cols), ~ n_distinct(na.omit(.x))), .groups = "drop") %>%
    filter(if_any(any_of(inc_cols), ~ .x > 1))
  if (nrow(multi) > 0)
    warning(nrow(multi), " district x year x month cell(s) carry more than one value of an ",
            "incidence metric -- check the district join in script 2.")
  
  write_csv(month_level, out_path("Supplementary_Data_6_district_month_incidence.csv"), na = "")
  cat("Saved:", out_path("Supplementary_Data_6_district_month_incidence.csv"), "\n")
  
  # ---------- trajectory inputs from script 2 ----------
  # CHANGED (Nov 2026): one row per district (past = 2017-2019 mean,
  # recent = mean of the 2 years before first sampling).
  traj <- if (file.exists(traj_file)) {
    read_csv(traj_file, show_col_types = FALSE) %>%
      transmute(dist_join, traj_script2 = trajectory,
                past_mean, recent_mean, past_n_years, recent_n_years)
  } else {
    warning("'", traj_file, "' not found -- run script 2 first. The past/recent mean ",
            "columns of the CSV will be empty.")
    tibble(dist_join = character(), traj_script2 = character(), past_mean = numeric(),
           recent_mean = numeric(), past_n_years = numeric(), recent_n_years = numeric())
  }
  
  # ---------- district x year summary ----------
  med_range <- function(x, d = 1) {
    x <- x[!is.na(x)]
    if (!length(x)) return("\u2014")
    f <- function(v) formatC(v, format = "f", digits = d, big.mark = ",")
    if (length(unique(round(x, d))) == 1) return(f(x[1]))
    paste0(f(median(x)), " (", f(min(x)), "\u2013", f(max(x)), ")")
  }
  f1 <- function(x, d = 1) ifelse(is.na(x), "\u2014", formatC(x, format = "f", digits = d, big.mark = ","))
  
  has_prev <- "prevalence_tdr" %in% names(month_level) && any(!is.na(month_level$prevalence_tdr))
  
  dy <- month_level %>%
    group_by(province, district, dist_join, year) %>%
    summarise(
      months     = if (n_distinct(month) == 12) "All" else
        paste(month.abb[sort(unique(month))], collapse = ", "),
      n_anc      = sum(n_anc), n_hfs = sum(n_hfs),
      trajectory = first(na.omit(trajectory)),
      annual     = first(na.omit(annual_incidence_per_1000)),
      prev       = if (has_prev) first(na.omit(prevalence_tdr)) else NA_real_,
      across(all_of(names(METRICS)), ~ med_range(.x), .names = "{.col}"),
      .groups = "drop") %>%
    left_join(traj, by = "dist_join") %>%
    mutate(trajectory = factor(coalesce(trajectory, traj_script2), levels = TRAJ_LEVELS),
           prev = ifelse(!is.na(prev) & max(prev, na.rm = TRUE) <= 1, prev * 100, prev)) %>%
    arrange(province, district, year)
  
  write_csv(dy %>% select(-traj_script2), out_path("Supplementary_Table_6_districts_trajectory_incidence.csv"), na = "")
  
  cat("\nDistrict-years:", nrow(dy), " districts:", n_distinct(dy$dist_join), "\n")
  print(table(dy$trajectory, useNA = "ifany"))
  # Each district must carry a single label, and it must match script 2.
  n_lab <- dy %>% filter(!is.na(trajectory)) %>% distinct(dist_join, trajectory) %>% count(dist_join) %>% filter(n > 1)
  if (nrow(n_lab) > 0)
    warning(nrow(n_lab), " district(s) carry more than one trajectory label: ",
            paste(n_lab$dist_join, collapse = ", "), " -- re-run script 2 and the cleaning script.")
  mism <- dy %>% filter(!is.na(traj_script2), as.character(trajectory) != traj_script2)
  if (nrow(mism) > 0)
    warning(nrow(mism), " row(s) where the trajectory in the analysis-ready files differs from ",
            traj_file, " -- the analysis-ready files are out of date.")
  dy <- dy %>% select(-traj_script2)
  
  # ---------- flextable ----------
  disp <- dy %>% transmute(
    province   = province,
    district   = district,
    year       = as.character(year),
    n_anc      = ifelse(n_anc == 0, "\u2014", format(n_anc, big.mark = ",")),
    n_hfs      = ifelse(n_hfs == 0, "\u2014", format(n_hfs, big.mark = ",")),
    trajectory = ifelse(is.na(trajectory), "Unclassified", as.character(trajectory)),
    annual     = f1(annual),
    across(all_of(names(METRICS))),
    prev       = f1(prev))
  if (!has_prev) disp <- disp %>% select(-prev)
  
  # Blank repeated province / district names for readability
  blank_rep <- function(x) { x[c(FALSE, x[-1] == x[-length(x)])] <- ""; x }
  # CHANGED: province and district are printed on every row (no
  # blanking of repeats), so each row can be read on its own.
  district_start <- c(TRUE, paste(disp$province[-1], disp$district[-1]) !=
                        paste(disp$province[-nrow(disp)], disp$district[-nrow(disp)]))
  
  header <- c(province = "Province", district = "District", year = "Year",
              n_anc = "ANC", n_hfs = "HFS", trajectory = "Trajectory",
              annual = "Annual", setNames(unname(METRICS), names(METRICS)),
              prev = "RDT prevalence (%)")
  header <- header[names(disp)]
  
  spanner_vals <- c("", "N", "",
                    "Incidence in the sample year (cases/1,000)",
                    if (has_prev) "")
  spanner_w <- c(3, 2, 1, 1 + length(METRICS), if (has_prev) 1)
  
  ft <- flextable(disp) %>%
    set_header_labels(values = header) %>%
    add_header_row(values = spanner_vals, colwidths = spanner_w) %>%
    font(fontname = FONT, part = "all") %>%
    fontsize(size = DIST_FONT_SIZE, part = "all") %>%
    bold(part = "header") %>%
    align(align = "center", part = "header") %>%
    align(j = c("province", "district", "trajectory"), align = "left", part = "body") %>%
    align(j = setdiff(names(disp), c("province", "district", "trajectory")),
          align = "center", part = "body") %>%
    padding(padding.top = 1, padding.bottom = 1, part = "all") %>%
    border_remove() %>%
    hline_top(border = fp_border(width = 1), part = "header") %>%
    hline(i = 1, j = 4:5, border = fp_border(width = 0.5), part = "header") %>%
    hline(i = 1, j = 7:(6 + spanner_w[4]), border = fp_border(width = 0.5), part = "header") %>%
    hline_bottom(border = fp_border(width = 0.75), part = "header") %>%
    hline_bottom(border = fp_border(width = 1), part = "body")
  
  # thin line between districts
  new_district <- which(district_start)[-1] - 1
  if (length(new_district))
    ft <- ft %>% hline(i = new_district, border = fp_border(width = 0.25, color = "grey70"), part = "body")
  
  footer <- c(
    paste("One row per district and sample year contributing participants to the analysis",
          if (MATCH_MODEL_ROWS) "(the same participants as the regression models)." else "."),
    paste("Trajectory is one label per district: past, mean annual incidence 2017\u20132019; recent, mean",
          "annual incidence in the two years before the first sampling year. Low, stable: both < 250",
          "cases/1,000; low, previously high: recent < 250 and past \u2265 250; medium/high: recent \u2265 250."),
    paste("Annual incidence is for the sample year. Trimester and monthly incidence change from month to",
          "month: values are the median (minimum\u2013maximum) across the months sampled in that district and",
          "year, each month counted once; a single value means one month or no variation.",
          "Lags are 1 and 2 months before the month of sampling."),
    if (has_prev) "RDT prevalence: proportion of RDT-positive ANC attendees in the district and year.",
    "ANC, antenatal-care participants; HFS, health-facility survey participants; RDT, rapid diagnostic test.")
  
  ft <- ft %>%
    add_footer_lines(values = footer) %>%
    font(fontname = FONT, part = "footer") %>%
    fontsize(size = DIST_FONT_SIZE - 0.5, part = "footer") %>%
    autofit()
  
  ft_doc <- ft %>% set_caption(caption = as_paragraph(as_chunk(TITLE,
                                                               props = fp_text(font.family = FONT, font.size = DIST_FONT_SIZE + 2, bold = TRUE))))
  landscape <- prop_section(page_size = page_size(orient = "landscape"),
                            page_margins = page_mar(left = 0.4, right = 0.4, top = 0.6, bottom = 0.6))
  save_as_docx(ft_doc, path = out_path("Supplementary_Table_6_districts_trajectory_incidence.docx"),
               pr_section = landscape)
  save_as_image(ft %>% add_header_lines(values = TITLE) %>% bg(bg = "white", part = "all"),
                path = out_path("Supplementary_Table_6_districts_trajectory_incidence.png"), res = 300)
  cat("Saved:", out_path("Supplementary_Table_6_districts_trajectory_incidence.docx"), "and .png and .csv\n")
})

cat("\nDone. Tables in:", normalizePath(OUT_DIR), "\n")

