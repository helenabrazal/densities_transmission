# ============================================================
# 18. Dispersion figures only (26 Nov 2026, round 2: ANC1 + HFS)
#
# FIGURES ONLY. This script fits no model and runs no bootstrap. It loads the
# participant-level ANC and HFS files exactly as 15b / 15f do (for the dots
# and the distributions) and READS every SD ratio, CI, ICC and P value it
# prints from the CSVs that 15b and 15f saved.
#
# RUN ORDER: 15b (once) -> 15f (Part B must be the 26 Nov version, which
#   writes H_step10c / H_step10d) -> this script, as often as needed.
#   If 15f Part B has not been rerun yet, this script still runs: the HFS
#   column of figure 2 is left out (console message) and the HFS facility-
#   year block uses whatever HFS CSVs exist.
#
# FIGURE 1  Facility pockets, ANC1 + HFS in ONE figure (layout of 15b's figD2):
#   A = ANC1 (uninfected women), B = HFS (infected participants). Each block:
#   one column per facility-year in ascending order of the exposure, coloured
#   by transmission group; dots = participants; black dash = facility-year
#   median; % high responders beneath. Same y axis in both blocks.
#   High responder (top 20%) is defined WITHIN each population (80th
#   percentile of ANC1 uninfected women / of HFS infected participants), as
#   15b and 15f already do: HFS participants are all infected and mostly
#   children, so one shared cut-off would mark most of one population and
#   few of the other.
#     - annual incidence: main figure
#     - RDT prevalence: supplementary; the HFS block is flagged INCOMPLETE,
#       because HFS has no low-transmission group there (RDT prevalence comes
#       from ANC district-years; HFS districts without ANC sampling have none).
#   Also (MAKE_ANC_ONLY_SUPPFIG3): the ANC-only version from round 1,
#   A = incidence, B = RDT prevalence.
#
# FIGURE 2  Every antibody score, low vs high transmission (replaces figE1):
#   rows = score, columns = ANC1 | HFS, ONE shared x axis and ONE shared
#   density scale. Low transmission above the line, high below (mirrored).
#   Curves are densities (area 1 each), so a wider distribution is flatter
#   and lower. The thick bar is the 10th-90th percentile: the comparison to
#   make. Panel titles: SD ratio (95% CI), FDR P and n, read from 15f.
#   ANC1 = uninfected women, all women. HFS = age-adjusted score, sample set
#   by FIG2_HFS_SAMPLE (default: overlapping age range, 15f's primary).
#   The pregnancy-specific score is not measured in HFS: that panel says so.
#
# Outputs (dated; an existing file is never overwritten, _v2, _v3 ... added):
#   transmission_pockets_dispersion_output/
#     Fig_facility_pockets_ANC1_HFS_annual_incidence_per_1000_<date>.png
#     SuppFig_facility_pockets_ANC1_HFS_prevalence_tdr_<date>.png
#     SuppFig3_facility_pockets_incidence_prevalence_<date>.png  (ANC only)
#   transmission_pockets_ANC_all_scores_output/
#     figE2_score_distributions_ANC1_HFS_<exposure>_<date>.png
#     18_check_against_saved_csvs_<date>.csv
# Guide: 18_figures_what_to_look_for.md
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

if (!requireNamespace("ragg", quietly = TRUE)) install.packages("ragg")
suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(viridis)
  library(ragg)
})
select    <- dplyr::select
filter    <- dplyr::filter
summarise <- dplyr::summarise
plot_layout <- patchwork::plot_layout

anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"
dir_15b  <- "transmission_pockets_dispersion_output"
dir_15f  <- "transmission_pockets_ANC_all_scores_output"
dir_hfs  <- "transmission_pockets_dispersion_HFS_output"
dir_fig  <- "figures"   # two-panel figure E3 (1 Dec 2026) is saved here
dir.create(dir_fig, showWarnings = FALSE)
DATE_TAG <- format(Sys.Date(), "%Y%m%d")

# ---- Figure settings (change here) -------------------------------------
BASE_SIZE      <- 26       # 15b used 13: doubled
TEXT_COL       <- "grey10" # all text near-black
DPI_FIG1       <- 300      # canvas ~30 in wide: 300 dpi is >1,000 dpi at print width
DPI_FIG2       <- 600
LABEL_EVERY    <- NULL     # NULL = thin facility-year axis labels automatically; or 2, 3 ...
MAKE_ANC_ONLY_SUPPFIG3 <- TRUE
SHOW_TITLE     <- TRUE     # one main title per figure (1 Dec, Helena: "a title at least")
SHOW_TITLES    <- FALSE    # FALSE (1 Dec): no subtitles on the figures; the explanatory
# text goes to 18_figure_legend_text_<date>.txt for the figure legends
FIG2_EXPOSURES <- c("annual_incidence_per_1000",   # main
                    "prevalence_tdr")              # supplement; drop to skip
FIG2_HFS_SAMPLE <- "common_age"  # "common_age" (overlapping age range, 15f primary) or "all_ages"
# ------------------------------------------------------------------------

AB_VAR           <- "score_cumulative"
MIN_N_FAC        <- 5
HIGH_RESPONDER_Q <- 0.80
inc_vars <- c("annual_incidence_per_1000", "trimester_incidence_per_1000",
              "monthly_incidence_per_1000", "trimester_incidence_per_1000_1month",
              "monthly_incidence_per_1000_1month", "trimester_incidence_per_1000_2months",
              "monthly_incidence_per_1000_2months")
all_pred_vars <- c("annual_incidence_per_1000", "prevalence_tdr")
inc_pretty <- c(annual_incidence_per_1000 = "Annual incidence (per 1,000)",
                prevalence_tdr            = "RDT prevalence (%)")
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
pop_lab <- c(ANC = "ANC1 (uninfected women)", HFS = "HFS (infected participants)")
expo_word <- function(pv) sub("^Annual", "annual", sub(" \\(.*", "", inc_pretty[[pv]]))

safe_path <- function(dir, stem, ext = ".png") {
  f <- file.path(dir, paste0(stem, "_", DATE_TAG, ext)); k <- 1
  while (file.exists(f)) { k <- k + 1; f <- file.path(dir, paste0(stem, "_", DATE_TAG, "_v", k, ext)) }
  f
}
need_csv <- function(f) {
  if (!file.exists(f)) stop("Saved output not found: ", f, "\nRun 15b / 15f first; this script only draws.")
  read_csv(f, show_col_types = FALSE)
}
opt_csv <- function(f) if (file.exists(f)) read_csv(f, show_col_types = FALSE) else {
  message("Not found (optional): ", f); NULL }
fmt_p  <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0.001", paste("=", sprintf("%.3f", p))))
fmt_p2 <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
wrap_to <- function(txt, width_in, pt) {
  n <- floor((width_in - 0.8) * 72 / (0.52 * pt))
  paste(map_chr(strsplit(txt, "\n", fixed = TRUE)[[1]], ~ str_wrap(.x, n)), collapse = "\n")
}
cut_group <- function(x, pv) cut(x, c(-Inf, GROUP_CUTS[[pv]], Inf), labels = c("Low", "Middle", "High"))

# ============================================================
# DATA (identical to 15b / 15f)
# ============================================================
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
# ---- ANC1 (15b / 15f Part A)
ANC_raw <- read_csv(anc_file, show_col_types = FALSE)
SCORES  <- intersect(names(score_pretty), names(ANC_raw))
miss <- setdiff(c("us_join", "year", "parasitemia", "pregnancy_status", AB_VAR, all_pred_vars), names(ANC_raw))
if (length(miss) > 0) stop("Missing columns in ", anc_file, ": ", paste(miss, collapse = ", "))
num_cols <- c("parasitemia", SCORES, intersect(c(inc_vars, "prevalence_tdr"), names(ANC_raw)))
ANC <- ANC_raw %>% blank_to_na() %>%
  mutate(us_join = as.character(us_join), across(all_of(num_cols), safe_num),
         year = factor(year), pregnancy_status = recode_grav(pregnancy_status))
if (isTRUE(max(ANC$prevalence_tdr, na.rm = TRUE) <= 1)) ANC$prevalence_tdr <- ANC$prevalence_tdr * 100
ANC <- ANC %>%
  filter(!is.na(parasitemia), !is.na(pregnancy_status)) %>%
  filter(if_all(any_of(inc_vars), ~ is.na(.x) | .x > 0))
ANC_neg_all <- ANC %>% filter(parasitemia == 0)                       # 15f Part A
ANC_neg     <- ANC_neg_all %>% filter(!is.na(.data[[AB_VAR]]))       # 15b
cat("ANC1 uninfected women:", nrow(ANC_neg_all), "| with", AB_VAR, ":", nrow(ANC_neg), "\n")

# ---- HFS (15f Part B: infected participants with the score and age)
HFS_an <- NULL
if (file.exists(hfs_file)) {
  HFS_raw <- read_csv(hfs_file, show_col_types = FALSE)
  hnum <- c("parasitemia", "age", intersect(c(AB_VAR, names(score_pretty)), names(HFS_raw)),
            intersect(c(inc_vars, "prevalence_tdr"), names(HFS_raw)))
  HFS <- HFS_raw %>% blank_to_na() %>%
    mutate(us_join = as.character(us_join), across(all_of(hnum), safe_num), year = factor(year))
  if (isTRUE(max(HFS$prevalence_tdr, na.rm = TRUE) <= 1)) HFS$prevalence_tdr <- HFS$prevalence_tdr * 100
  HFS_an <- HFS %>% filter(!is.na(parasitemia), parasitemia > 0) %>%
    filter(if_all(any_of(inc_vars), ~ is.na(.x) | .x > 0)) %>%
    filter(!is.na(.data[[AB_VAR]]), !is.na(age), age > 0)
  cat("HFS infected participants with", AB_VAR, "and age:", nrow(HFS_an), "\n")
} else message("HFS file not found: HFS blocks are skipped.")

# ============================================================
# STYLE (15b conventions: magma colours, theme_minimal; larger, dark text)
# ============================================================
.viridis_4 <- viridis::viridis(4, option = "A", begin = 0.15, end = 0.85)
grp_cols   <- setNames(viridis::viridis(3, option = "A", begin = 0.15, end = 0.85), c("Low", "Middle", "High"))
HIGH_COL   <- .viridis_4[2]
theme_p <- theme_minimal(base_size = BASE_SIZE) +
  theme(panel.grid.minor = element_blank(),
        text = element_text(colour = TEXT_COL), axis.text = element_text(colour = TEXT_COL),
        axis.title = element_text(colour = TEXT_COL),
        strip.text = element_text(colour = TEXT_COL, face = "bold"),
        legend.text = element_text(colour = TEXT_COL), plot.title = element_text(colour = TEXT_COL),
        plot.subtitle = element_text(colour = TEXT_COL), plot.caption = element_text(colour = TEXT_COL),
        legend.position = "bottom")
check_rows <- list()   # data vs saved-CSV comparison, written at the end
legend_txt <- character(0)   # text taken off the figures, written to a file at the end
add_legend <- function(file, ...) legend_txt <<- c(legend_txt, paste0("### ", basename(file)), paste0(...), "")
add_check <- function(...) check_rows[[length(check_rows) + 1]] <<- tibble(...)

# ============================================================
# FIGURE 1 -- facility pockets, ANC1 + HFS
# ============================================================
cat("\n== FIGURE 1: facility pockets ==\n")
D2 <- need_csv(file.path(dir_15b, "D_step2_dispersion_by_group.csv"))
D4 <- need_csv(file.path(dir_15b, "D_step4_spread_tests.csv"))
D5 <- need_csv(file.path(dir_15b, "D_step5_low_vs_high.csv"))
H0 <- opt_csv(file.path(dir_hfs, "H_step0_exposure_coverage.csv"))
H2 <- opt_csv(file.path(dir_hfs, "H_step2_dispersion_by_group.csv"))
H4 <- opt_csv(file.path(dir_hfs, "H_step4_location_scale_tests.csv"))
H5 <- opt_csv(file.path(dir_hfs, "H_step5_low_vs_high.csv"))

# Top-20% thresholds, WITHIN each population, as 15b (figD2) and 15f (figH2)
# do. Neither script saves the value it uses, so computed here (a percentile).
thr <- c(ANC = quantile(ANC_neg[[AB_VAR]], HIGH_RESPONDER_Q, names = FALSE),
         HFS = if (!is.null(HFS_an)) quantile(HFS_an[[AB_VAR]], HIGH_RESPONDER_Q, names = FALSE) else NA_real_)
cat("Top-20% thresholds (cumulative score): ANC1", round(thr[["ANC"]], 2), "| HFS", round(thr[["HFS"]], 2), "\n")

# Everything one block needs, per population x exposure. Stats from the CSVs.
pocket_inputs <- function(pop, pv) {
  if (pop == "ANC") {
    d0 <- ANC_neg
    st <- D2 %>% filter(incidence_variable == pv, gravidity == "All")
    r  <- D5 %>% filter(incidence_variable == pv, gravidity == "All")
    t  <- D4 %>% filter(incidence_variable == pv, gravidity == "All")
    line <- if (nrow(r)) paste0(
      "Low vs high: SD ratio ", sprintf("%.2f", r$sd_ratio_low_high),
      " (95% CI ", sprintf("%.2f", r$sd_ratio_lo95), "-", sprintf("%.2f", r$sd_ratio_hi95), "); ",
      "ICC difference ", sprintf("%+.2f", r$icc_diff_low_minus_high),
      " (", sprintf("%.2f", r$icc_diff_lo95), " to ", sprintf("%.2f", r$icc_diff_hi95), "). ",
      "Location-scale model, more spread at lower transmission: P ", fmt_p2(t$location_scale_LRT_p), ".") else ""
    f_sum <- file.path(dir_15b, paste0("figD2_facility_year_summary_", pv, ".csv"))
    who <- "uninfected women"; dots <- "women"
  } else {
    if (is.null(HFS_an)) return(NULL)
    d0 <- HFS_an
    st <- if (!is.null(H2)) H2 %>% filter(incidence_variable == pv, sample == "all_ages", score == "raw") else NULL
    r  <- if (!is.null(H5)) H5 %>% filter(incidence_variable == pv, sample == "all_ages", score == "ageadj") else NULL
    t  <- if (!is.null(H4)) H4 %>% filter(incidence_variable == pv, sample == "all_ages", model == "M2_age_adjusted") else NULL
    line <- if (!is.null(r) && nrow(r) && !is.na(r$sd_ratio_low_high[1])) sprintf(
      "Low vs high, age-adjusted score: SD ratio %.2f (95%% CI %.2f-%.2f). Location-scale model, age-adjusted: P %s.",
      r$sd_ratio_low_high[1], r$sd_ratio_lo95[1], r$sd_ratio_hi95[1],
      if (!is.null(t) && nrow(t)) fmt_p2(t$LRT_p[1]) else "NA") else "Low vs high: not estimable."
    f_sum <- file.path(dir_hfs, paste0("figH2_facility_year_summary_", pv, ".csv"))
    who <- "infected participants"; dots <- "participants"
  }
  d <- d0 %>% filter(!is.na(.data[[pv]])) %>% mutate(y = .data[[AB_VAR]]) %>%
    group_by(us_join, year) %>% filter(n() >= MIN_N_FAC) %>%
    mutate(fy_exposure = mean(.data[[pv]]),                     # descriptive: column order + labels
           fy_median_data = median(y), fy_pct_high_data = 100 * mean(y > thr[[pop]])) %>% ungroup() %>%
    mutate(high = ifelse(y > thr[[pop]], "High responder (top 20% within population)", "Other"),
           tg = cut_group(fy_exposure, pv), fy = paste(us_join, year, sep = " | "))
  if (nrow(d) == 0) return(NULL)
  ord <- d %>% distinct(fy, fy_exposure) %>% arrange(fy_exposure, fy)
  d$fy <- factor(d$fy, levels = unique(ord$fy))
  fy_sum <- d %>% distinct(fy, tg, fy_exposure, fy_median_data, fy_pct_high_data) %>%
    mutate(fy = as.character(fy))
  if (file.exists(f_sum)) {
    saved <- read_csv(f_sum, show_col_types = FALSE, col_types = cols(fy = col_character()))
    if ("gravidity" %in% names(saved)) saved <- saved %>% filter(gravidity == "All women")
    fy_sum <- fy_sum %>% left_join(saved %>% select(fy, fy_median, fy_pct_high), by = "fy")
  } else {
    message(f_sum, " not found: facility-year median and % high computed from the data.")
    fy_sum <- fy_sum %>% mutate(fy_median = NA_real_, fy_pct_high = NA_real_)
  }
  add_check(figure = "Fig1", population = pop, exposure = pv,
            item = "facility-year median / % high: max |data - saved CSV|",
            value = suppressWarnings(max(abs(c(fy_sum$fy_median - fy_sum$fy_median_data,
                                               fy_sum$fy_pct_high - fy_sum$fy_pct_high_data)), na.rm = TRUE)))
  fy_sum <- fy_sum %>% mutate(fy_median = coalesce(fy_median, fy_median_data),
                              fy_pct_high = coalesce(fy_pct_high, fy_pct_high_data),
                              fy = factor(fy, levels = levels(d$fy)))
  ptxt <- if (!is.null(st) && nrow(st)) st %>% filter(!is.na(sd)) %>%
    transmute(tg = factor(tgroup, levels = c("Low", "Middle", "High")),
              txt = paste0("SD ", sprintf("%.2f", sd), "\nICC ",
                           ifelse(is.na(icc_facility_district), "NA", sprintf("%.2f", icc_facility_district)))) %>%
    filter(tg %in% unique(d$tg)) else tibble(tg = factor(character(0)), txt = character(0))
  # No Low group (HFS + RDT prevalence) -> flag it (numbers from H_step0)
  flag <- ""
  if (!"Low" %in% as.character(d$tg)) {
    cov <- if (pop == "HFS" && !is.null(H0)) H0 %>% filter(incidence_variable == pv) else NULL
    flag <- paste0("INCOMPLETE: no low-transmission group",
                   if (!is.null(cov) && nrow(cov))
                     paste0(" (", inc_pretty[[pv]], " is missing for ", cov$n_missing[1],
                            " participants, in districts without ANC sampling: ", cov$districts_missing[1], ")")
                   else "", ". Not a low-vs-high comparison.")
  }
  list(pop = pop, pv = pv, d = d, fy_sum = fy_sum, ord = ord, ptxt = ptxt, line = line,
       who = who, dots = dots, flag = flag)
}

pocket_block <- function(x, tag, width_in, ylim) {
  d <- x$d; fy_sum <- x$fy_sum; pv <- x$pv
  n_cols <- nlevels(d$fy)
  col_w  <- (width_in - 3.5) / n_cols
  lab_pt <- 0.55 * BASE_SIZE
  k <- if (is.null(LABEL_EVERY)) max(1, ceiling(1.5 * (lab_pt / 72) / col_w)) else LABEL_EVERY
  brks <- levels(d$fy)[seq(1, n_cols, by = k)]
  fy_lab <- setNames(sprintf(if (pv == "prevalence_tdr") "%.0f%%" else "%.0f", x$ord$fy_exposure), x$ord$fy)
  cat(x$pop, "/", pv, ":", n_cols, "facility-year columns; axis label every", k,
      if (k > 1) "columns (thinned)" else "column", "\n")
  tg_lab <- setNames(group_labels(pv), c("Low", "Middle", "High"))
  sub <- wrap_to(paste0(
    if (nzchar(x$flag)) paste0(x$flag, "\n") else "",
    "Each column = one facility-year (\u2265", MIN_N_FAC, " ", x$who, "), in ascending order of ",
    expo_word(pv), ". Dots = ", x$dots,
    "; black dash = facility-year median; dashed line = top-20% threshold within this population.\n", x$line),
    width_in, 0.77 * BASE_SIZE)
  top <- ggplot(d, aes(x = fy, y = y)) +
    geom_hline(yintercept = thr[[x$pop]], linetype = "dashed", colour = "grey50") +
    geom_jitter(aes(colour = high), width = 0.25, height = 0, size = 1.1, alpha = 0.75) +
    geom_point(data = fy_sum, aes(y = fy_median), shape = 95, size = 7, colour = "black") +
    geom_label(data = x$ptxt, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE,
               hjust = -0.05, vjust = 1.1, size = 0.26 * BASE_SIZE, colour = TEXT_COL,
               label.size = 0, fill = "white", alpha = 0.8) +
    scale_colour_manual(values = c("High responder (top 20% within population)" = HIGH_COL, Other = "grey70"),
                        name = NULL) +
    scale_y_continuous(limits = ylim) +
    guides(colour = guide_legend(override.aes = list(size = 5, alpha = 1))) +
    facet_grid(. ~ tg, scales = "free_x", space = "free_x", labeller = labeller(tg = tg_lab)) +
    labs(x = NULL, y = "Cumulative antibody score", tag = tag,
         title = if (SHOW_TITLES) paste0(pop_lab[[x$pop]], ": ", inc_pretty[[pv]]) else
           paste0(pop_lab[[x$pop]], if (nzchar(x$flag)) ": no low-transmission group (incomplete)" else ""),
         subtitle = if (SHOW_TITLES) sub else NULL) +
    theme_p + theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(),
                    plot.subtitle = element_text(size = 0.77 * BASE_SIZE, colour = TEXT_COL),
                    plot.title = element_text(face = "bold", size = 1.08 * BASE_SIZE, colour = TEXT_COL),
                    plot.tag = element_text(face = "bold", size = 1.7 * BASE_SIZE, colour = TEXT_COL),
                    plot.tag.position = c(0, 1))
  bottom <- ggplot(fy_sum, aes(x = fy, y = fy_pct_high, fill = tg)) +
    geom_col(width = 0.8) +
    geom_hline(yintercept = 100 * (1 - HIGH_RESPONDER_Q), linetype = "dashed", colour = "grey50") +
    scale_fill_manual(values = grp_cols, guide = "none") +
    scale_x_discrete(breaks = brks, labels = unname(fy_lab[brks])) +
    facet_grid(. ~ tg, scales = "free_x", space = "free_x") +
    labs(x = paste0(inc_pretty[[pv]], " of the facility-year"), y = "% high\nresponders") +
    theme_p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = lab_pt, colour = TEXT_COL),
                    strip.text.x = element_blank(), panel.grid.major.x = element_blank())
  list(top = top, bottom = bottom, legend = gsub("\n", " ", sub))
}

draw_pockets <- function(inputs, title, file_stem) {
  inputs <- compact(inputs)
  if (length(inputs) == 0) return(invisible(NULL))
  W <- max(15, 0.18 * max(map_int(inputs, ~ nlevels(.x$d$fy))) + 5)
  ylim <- range(unlist(map(inputs, ~ .x$d$y)))           # one y axis for every block
  blocks <- imap(unname(inputs), ~ pocket_block(.x, LETTERS[.y], W, ylim))
  parts <- unlist(map(blocks, ~ list(.x$top, .x$bottom)), recursive = FALSE)
  p <- wrap_plots(parts, ncol = 1) +
    plot_layout(heights = rep(c(3, 1.2), length(blocks)), guides = "collect") +
    plot_annotation(title = if (SHOW_TITLE) title else NULL, theme = theme(plot.title = element_text(face = "bold",
                                                                                                     size = 1.15 * BASE_SIZE, colour = TEXT_COL))) &
    theme(legend.position = "bottom")
  f <- safe_path(dir_15b, file_stem)
  H <- 2 + 10 * length(blocks)
  ggsave(f, p, width = W, height = H, dpi = DPI_FIG1, limitsize = FALSE, device = ragg::agg_png, bg = "white")
  cat("Saved:", normalizePath(f), "(", round(W, 1), "x", H, "in )\n")
  add_legend(f, title, ". ", paste0(LETTERS[seq_along(blocks)], ", ", map_chr(inputs, ~ pop_lab[[.x$pop]]), ": ",
                                    map_chr(blocks, "legend"), collapse = " "))
}

for (pv in all_pred_vars) {
  draw_pockets(list(pocket_inputs("ANC", pv), pocket_inputs("HFS", pv)),
               title = paste0("Facility pockets of exposure: cumulative antibodies by ", expo_word(pv),
                              ", ANC1 and HFS"),
               file_stem = paste0(if (pv == "annual_incidence_per_1000") "Fig" else "SuppFig",
                                  "_facility_pockets_ANC1_HFS_", pv))
}
if (MAKE_ANC_ONLY_SUPPFIG3)
  draw_pockets(list(pocket_inputs("ANC", "annual_incidence_per_1000"), pocket_inputs("ANC", "prevalence_tdr")),
               title = "Facility pockets of exposure: cumulative antibodies among uninfected ANC women (all women)",
               file_stem = "SuppFig3_facility_pockets_incidence_prevalence")

# ============================================================
# FIGURE 2 -- every score, low vs high, ANC1 | HFS, shared axes
# ============================================================
cat("\n== FIGURE 2: score distributions, low vs high transmission ==\n")
E24 <- need_csv(file.path(dir_15f, "E_step2to4_all_scores_low_vs_high_and_tests.csv"))
E1  <- need_csv(file.path(dir_15f, "E_step1_dispersion_by_group_all_scores.csv"))
H10  <- opt_csv(file.path(dir_hfs, "H_step10_all_antibody_scores.csv"))
H10c <- opt_csv(file.path(dir_hfs, "H_step10c_dispersion_by_group_all_scores.csv"))
H10d <- opt_csv(file.path(dir_hfs, "H_step10d_participant_scores_for_figures.csv"))
HAS_HFS2 <- !is.null(H10) && !is.null(H10c) && !is.null(H10d)
if (!HAS_HFS2) message("Figure 2: HFS column left out -- rerun 15f Part B (26 Nov version) to write ",
                       "H_step10c / H_step10d, then rerun this script.")

# One cell = one population x score: values, stats, percentiles (or a note)
cell_inputs <- function(pop, sv, pv) {
  if (pop == "ANC") {
    st <- E24 %>% filter(incidence_variable == pv, gravidity == "All", score == sv)
    if (!sv %in% names(ANC_neg_all) || nrow(st) == 0) return(list(note = "Not available"))
    d <- ANC_neg_all %>% filter(!is.na(.data[[sv]]), !is.na(.data[[pv]])) %>%
      transmute(tgroup = as.character(cut_group(.data[[pv]], pv)), y = .data[[sv]])
    q <- E1 %>% filter(incidence_variable == pv, gravidity == "All", score == sv) %>%
      select(tgroup, n, sd, p10, median, p90)
    p <- st$location_scale_p_fdr
  } else {
    if (sv == "score_pregnancy") return(list(note = "Not measured in HFS\n(pregnancy-specific antigens)"))
    st <- H10 %>% filter(incidence_variable == pv, sample == FIG2_HFS_SAMPLE, score == sv)
    if (nrow(st) == 0) return(list(note = "Score not in the HFS output"))
    d <- H10d %>% filter(score == sv, sample == FIG2_HFS_SAMPLE, !is.na(.data[[pv]])) %>%
      transmute(tgroup = as.character(cut_group(.data[[pv]], pv)), y = score_ageadj)
    q <- H10c %>% filter(incidence_variable == pv, sample == FIG2_HFS_SAMPLE, version == "ageadj", score == sv) %>%
      select(tgroup, n, sd, p10, median, p90)
    p <- st$p_age_adjusted_fdr
  }
  d <- d %>% filter(tgroup %in% c("Low", "High"))
  q <- q %>% filter(tgroup %in% c("Low", "High"))
  if (sum(d$tgroup == "Low") < 3 || sum(d$tgroup == "High") < 3)
    return(list(note = paste0("No low-transmission group\n(",
                              if (pop == "HFS") "RDT prevalence missing in those districts" else "too few women", ")")))
  chk <- d %>% group_by(tgroup) %>% summarise(n_d = n(), sd_d = sd(y), .groups = "drop") %>%
    left_join(q, by = "tgroup")
  add_check(figure = "Fig2", population = pop, exposure = pv, item = paste(sv, "max |n|, |SD| data vs CSV"),
            value = max(abs(c(chk$n_d - chk$n, chk$sd_d - chk$sd)), na.rm = TRUE))
  list(d = d, q = q,
       title = paste0("SD ratio ", sprintf("%.2f", st$sd_ratio_low_high[1]),
                      " (", sprintf("%.2f", st$sd_ratio_lo95[1]), "\u2013", sprintf("%.2f", st$sd_ratio_hi95[1]), ")",
                      "  \u00b7  FDR P ", fmt_p(p[1]),
                      if (SHOW_TITLES) paste0("\nn ", format(st$n_low[1], big.mark = ","), " low / ",
                                              format(st$n_high[1], big.mark = ","), " high") else ""),
       nums = tibble(population = pop, score = sv, n_low = st$n_low[1], n_high = st$n_high[1],
                     sd_ratio = round(st$sd_ratio_low_high[1], 2), lo95 = round(st$sd_ratio_lo95[1], 2),
                     hi95 = round(st$sd_ratio_hi95[1], 2), fdr_p = fmt_p2(p[1])))
}

fig2 <- function(pv) {
  pops <- c("ANC", if (HAS_HFS2) "HFS")
  cells <- map(set_names(pops), function(pop) map(set_names(SCORES), ~ cell_inputs(pop, .x, pv)))
  # shared x axis: 0.5-99.5% of every value drawn; one density scale for all panels
  ally <- unlist(map(cells, ~ map(.x, ~ .x$d$y)))
  xl <- quantile(ally, c(0.005, 0.995), names = FALSE); xl <- xl + c(-0.08, 0.08) * diff(xl)
  grid_x <- c(xl[1] - diff(xl), xl[2] + diff(xl))
  dens_of <- function(cell) {     # one bandwidth per cell (pooled low + high): same smoothing for both
    if (is.null(cell$d)) return(NULL)
    bw <- bw.nrd0(cell$d$y)
    map_dfr(c("Low", "High"), function(g) {
      k <- density(cell$d$y[cell$d$tgroup == g], bw = bw, from = grid_x[1], to = grid_x[2], n = 1024)
      tibble(tgroup = g, x = k$x, dens = if (g == "Low") k$y else -k$y)
    })
  }
  dens <- map(cells, ~ map(.x, dens_of))
  D <- max(unlist(map(dens, ~ map(.x, ~ if (is.null(.x)) 0 else max(abs(.x$dens))))))
  ylim <- c(-1.42, 1.42) * D
  lab_low  <- paste0("Low transmission, ",  gsub("^Low \\(|\\)$", "", group_labels(pv)[1]), " (above the line)")
  lab_high <- paste0("High transmission, ", gsub("^High \\(|\\)$", "", group_labels(pv)[3]), " (below the line)")
  
  one_panel <- function(cell, dn, sv, is_left, is_bottom) {
    base <- ggplot() + coord_cartesian(xlim = xl, ylim = ylim, expand = FALSE) +
      labs(x = if (is_bottom) "Antibody score (z-score within dataset)" else NULL,
           y = if (is_left) score_pretty[[sv]] else NULL) +
      theme_p + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
                      panel.grid.minor = element_blank(),
                      axis.title.y = element_text(face = "bold", size = 0.8 * BASE_SIZE, colour = TEXT_COL),
                      axis.title.x = element_text(size = 0.8 * BASE_SIZE, colour = TEXT_COL),
                      plot.title = element_text(size = 0.62 * BASE_SIZE, colour = TEXT_COL, lineheight = 1.05),
                      plot.margin = margin(6, 14, 6, 6))
    if (is.null(cell$d))
      return(base + annotate("text", x = mean(xl), y = 0, label = cell$note, size = 0.25 * BASE_SIZE,
                             colour = TEXT_COL, lineheight = 0.95) + labs(title = " \n "))
    q <- cell$q %>% mutate(yb = ifelse(tgroup == "Low", 1.22, -1.22) * D)
    base +
      geom_area(data = dn, aes(x = x, y = dens, fill = tgroup), alpha = 0.35, colour = NA, position = "identity") +
      geom_line(data = dn, aes(x = x, y = dens, group = tgroup), colour = TEXT_COL, linewidth = 0.35) +
      geom_hline(yintercept = 0, colour = TEXT_COL, linewidth = 0.5) +
      geom_segment(data = q, aes(x = p10, xend = p90, y = yb, yend = yb, colour = tgroup),
                   linewidth = 6.5, lineend = "butt") +
      geom_point(data = q, aes(x = median, y = yb), shape = 124, size = 9, colour = "white") +
      scale_fill_manual(values = grp_cols[c("Low", "High")], breaks = c("Low", "High"),
                        labels = c(Low = lab_low, High = lab_high), name = NULL) +
      scale_colour_manual(values = grp_cols[c("Low", "High")], breaks = c("Low", "High"),
                          labels = c(Low = lab_low, High = lab_high), name = NULL) +
      labs(title = cell$title)
  }
  panels <- list()
  for (i in seq_along(SCORES)) for (j in seq_along(pops)) {
    sv <- SCORES[i]
    panels[[length(panels) + 1]] <- one_panel(cells[[pops[j]]][[sv]], dens[[pops[j]]][[sv]], sv,
                                              is_left = j == 1, is_bottom = i == length(SCORES))
  }
  header <- map(pops, ~ ggplot() + annotate("text", x = 0, y = 0, label = pop_lab[[.x]], fontface = "bold",
                                            size = 0.33 * BASE_SIZE, colour = TEXT_COL) + theme_void())
  hfs_txt <- if (HAS_HFS2) paste0(" HFS: age-adjusted score, ",
                                  if (FIG2_HFS_SAMPLE == "common_age") "overlapping age range" else "all ages",
                                  "; P from the age-adjusted location-scale model.") else " (HFS not shown: rerun 15f Part B.)"
  p <- wrap_plots(c(header, panels), ncol = length(pops)) +
    plot_layout(heights = c(0.25, rep(1, length(SCORES))), guides = "collect") +
    plot_annotation(
      title = if (SHOW_TITLE) paste0("Does every antibody score spread out at low transmission? (", expo_word(pv), ")"),
      subtitle = if (SHOW_TITLES) wrap_to(paste0(
        "Low transmission above the line, high below. Curves are densities (each of area 1) on one ",
        "shared axis, so a wider distribution is flatter. Thick bar = 10th-90th percentile, white tick = median. ",
        "SD ratio = SD low / SD high (> 1: wider at low transmission; 95% CI, facility bootstrap). ",
        "FDR P = location-scale mixed model, BH-adjusted across scores.", hfs_txt), max(16, 9 * length(pops)), 0.62 * BASE_SIZE),
      theme = theme(plot.title = element_text(face = "bold", size = 1.0 * BASE_SIZE, colour = TEXT_COL),
                    plot.subtitle = element_text(size = 0.62 * BASE_SIZE, colour = TEXT_COL))) &
    theme(legend.position = "bottom", legend.text = element_text(size = 0.7 * BASE_SIZE, colour = TEXT_COL))
  f <- safe_path(dir_15f, paste0("figE2_score_distributions_ANC1_HFS_", pv))
  nn <- bind_rows(map(cells, ~ bind_rows(map(.x, "nums"))))
  add_legend(f, "Antibody score distributions at low vs high ", expo_word(pv), ", ",
             paste(pop_lab[pops], collapse = " and "), ". Low transmission above the line, high below; curves are ",
             "densities (area 1) on one shared axis, so a wider distribution is flatter. Thick bar = 10th-90th ",
             "percentile; white tick = median. SD ratio = SD low / SD high (> 1: wider at low transmission), 95% CI ",
             "from a facility cluster bootstrap. FDR P = location-scale mixed model, BH-adjusted across scores.",
             hfs_txt, " n (low / high): ",
             paste0(nn$population, " ", score_pretty[nn$score], " ", nn$n_low, " / ", nn$n_high, collapse = "; "), ".")
  ggsave(f, p, width = max(16, 9 * length(pops)), height = 4 + 4.3 * length(SCORES), dpi = DPI_FIG2,
         device = ragg::agg_png, bg = "white", limitsize = FALSE)
  cat("Saved:", normalizePath(f), "\n  Numbers shown:\n")
  print(bind_rows(map(cells, ~ bind_rows(map(.x, "nums")))) %>%
          mutate(score = score_pretty[score]) %>% as.data.frame(), row.names = FALSE)
}
for (pv in FIG2_EXPOSURES) fig2(pv)

# ============================================================
# FIGURE E3 (1 Dec 2026) -- ANC1, two panels side by side, one row per score
# ============================================================
# A (left)  = figE2's ANC1 column: low vs high transmission, mirrored
#             densities (area 1) on one shared axis, 10th-90th percentile bars.
# B (right) = horizontal violins of the same score across the THREE groups
#             (low / middle / high), on the SAME x axis as A, each with its
#             10th-90th percentile bar and median, and the group SD.
# What each number is:
#   - Spread is shown by the P10-P90 bar and the SD (E_step1). A 95% CI of
#     the MEAN is deliberately not drawn: it shows location, not spread.
#   - Low vs high: SD ratio with facility-bootstrap 95% CI and the FDR-
#     adjusted location-scale P (E_step2to4) -- the same numbers as A. The
#     location-scale P tests the trend in variance over the continuous
#     exposure, so it covers all three groups.
#   - Middle vs high: SD ratio as a point estimate only (SD middle / SD high,
#     both from E_step1). 15f has no bootstrap for middle vs high, so no CI
#     is shown; adding one needs a 15f Part A rerun.
cat("\n== FIGURE E3: ANC1 two-panel (densities + violins) ==\n")
fig_e3 <- function(pv) {
  cells <- map(set_names(SCORES), ~ cell_inputs("ANC", .x, pv))
  ok <- !map_lgl(cells, ~ is.null(.x$d))
  if (!any(ok)) { message("Figure E3 (", pv, "): nothing to draw."); return(invisible(NULL)) }
  sc <- SCORES[ok]
  dall <- map(set_names(sc), function(sv)
    ANC_neg_all %>% filter(!is.na(.data[[sv]]), !is.na(.data[[pv]])) %>%
      transmute(tgroup = factor(as.character(cut_group(.data[[pv]], pv)), levels = c("High", "Middle", "Low")),
                y = .data[[sv]]))
  ally <- unlist(map(dall, "y"))
  xl <- quantile(ally, c(0.005, 0.995), names = FALSE); xl <- xl + c(-0.08, 0.08) * diff(xl)
  grid_x <- c(xl[1] - diff(xl), xl[2] + diff(xl))
  dens <- map(cells[sc], function(cell) {
    bw <- bw.nrd0(cell$d$y)
    map_dfr(c("Low", "High"), function(g) {
      k <- density(cell$d$y[cell$d$tgroup == g], bw = bw, from = grid_x[1], to = grid_x[2], n = 1024)
      tibble(tgroup = g, x = k$x, dens = if (g == "Low") k$y else -k$y)
    })
  })
  D <- max(map_dbl(dens, ~ max(abs(.x$dens))))
  glab <- setNames(group_labels(pv), c("Low", "Middle", "High"))
  lab_low  <- paste0("Low transmission, ",  gsub("^Low \\(|\\)$", "", glab[["Low"]]))
  lab_mid  <- paste0("Middle, ",            gsub("^Middle \\(|\\)$", "", glab[["Middle"]]))
  lab_high <- paste0("High transmission, ", gsub("^High \\(|\\)$", "", glab[["High"]]))
  fill_sc <- scale_fill_manual(values = grp_cols, breaks = c("Low", "Middle", "High"),
                               labels = c(Low = lab_low, Middle = lab_mid, High = lab_high), name = NULL,
                               drop = FALSE)
  col_sc  <- scale_colour_manual(values = grp_cols, breaks = c("Low", "Middle", "High"),
                                 labels = c(Low = lab_low, Middle = lab_mid, High = lab_high), name = NULL,
                                 drop = FALSE)
  th <- theme_p + theme(panel.grid.minor = element_blank(),
                        axis.title.y = element_text(face = "bold", size = 0.85 * BASE_SIZE, colour = TEXT_COL),
                        axis.title.x = element_text(size = 0.8 * BASE_SIZE, colour = TEXT_COL),
                        plot.title = element_text(size = 0.66 * BASE_SIZE, colour = TEXT_COL, lineheight = 1.05),
                        plot.margin = margin(8, 18, 8, 8))
  rows <- list()
  for (i in seq_along(sc)) {
    sv <- sc[i]; cell <- cells[[sv]]; last <- i == length(sc)
    st <- E24 %>% filter(incidence_variable == pv, gravidity == "All", score == sv)
    q3 <- E1 %>% filter(incidence_variable == pv, gravidity == "All", score == sv,
                        tgroup %in% c("Low", "Middle", "High")) %>%
      select(tgroup, n, sd, p10, median, p90)
    sdg <- setNames(q3$sd, q3$tgroup)
    # ---- A: mirrored densities, low vs high
    qa <- cell$q %>% mutate(yb = ifelse(tgroup == "Low", 1.22, -1.22) * D)
    pa <- ggplot() + coord_cartesian(xlim = xl, ylim = c(-1.42, 1.42) * D, expand = FALSE) +
      geom_area(data = dens[[sv]], aes(x = x, y = dens, fill = tgroup), alpha = 0.35, colour = NA,
                position = "identity") +
      geom_line(data = dens[[sv]], aes(x = x, y = dens, group = tgroup), colour = TEXT_COL, linewidth = 0.35) +
      geom_hline(yintercept = 0, colour = TEXT_COL, linewidth = 0.5) +
      geom_segment(data = qa, aes(x = p10, xend = p90, y = yb, yend = yb, colour = tgroup),
                   linewidth = 6.5, lineend = "butt") +
      geom_point(data = qa, aes(x = median, y = yb), shape = 124, size = 9, colour = "white") +
      fill_sc + col_sc + guides(fill = "none", colour = "none") +   # legend comes from B (all 3 groups)
      labs(title = cell$title, x = if (last) "Antibody score (z-score)" else NULL, y = score_pretty[[sv]],
           tag = if (i == 1) "A" else NULL) +
      th + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
                 plot.tag = element_text(face = "bold", size = 1.6 * BASE_SIZE, colour = TEXT_COL))
    # ---- B: violins, three groups, same x axis
    dv <- dall[[sv]]
    qb <- q3 %>% mutate(tgroup = factor(tgroup, levels = c("High", "Middle", "Low")))
    ylab_b <- setNames(paste0(c(Low = "Low", Middle = "Middle", High = "High")[as.character(qb$tgroup)],
                              "\nSD ", sprintf("%.2f", qb$sd)), as.character(qb$tgroup))
    titl_b <- if (!SHOW_TITLES) paste0("Middle vs high: SD ratio ", sprintf("%.2f", sdg[["Middle"]] / sdg[["High"]])) else
      paste0("SD ratio vs high:  low ", sprintf("%.2f", st$sd_ratio_low_high[1]),
             " (", sprintf("%.2f", st$sd_ratio_lo95[1]), "\u2013", sprintf("%.2f", st$sd_ratio_hi95[1]), ")",
             "  \u00b7  middle ", sprintf("%.2f", sdg[["Middle"]] / sdg[["High"]]), " (point estimate)",
             "\nLocation-scale trend in variance over ", expo_word(pv), ": FDR P ",
             fmt_p(st$location_scale_p_fdr[1]))
    pb <- ggplot(dv, aes(x = y, y = tgroup)) +
      geom_violin(aes(fill = tgroup), colour = NA, alpha = 0.35, scale = "area", orientation = "y",
                  bw = bw.nrd0(dv$y)) +
      geom_segment(data = qb, aes(x = p10, xend = p90, y = tgroup, yend = tgroup, colour = tgroup),
                   inherit.aes = FALSE, linewidth = 5, lineend = "butt") +
      geom_point(data = qb, aes(x = median, y = tgroup), inherit.aes = FALSE, shape = 124, size = 8,
                 colour = "white") +
      coord_cartesian(xlim = xl, ylim = c(0.45, 3.55), expand = FALSE) +   # same x range as A
      scale_y_discrete(labels = ylab_b) + fill_sc + col_sc +
      labs(title = titl_b, x = if (last) "Antibody score (z-score)" else NULL, y = NULL,
           tag = if (i == 1) "B" else NULL) +
      th + theme(panel.grid.major.y = element_blank(),
                 axis.text.y = element_text(size = 0.62 * BASE_SIZE, colour = TEXT_COL, lineheight = 0.95),
                 plot.tag = element_text(face = "bold", size = 1.6 * BASE_SIZE, colour = TEXT_COL))
    rows <- c(rows, list(pa, pb))
    add_check(figure = "FigE3", population = "ANC", exposure = pv, item = paste(sv, "violin n / SD vs E_step1"),
              value = { chk <- dv %>% group_by(tgroup) %>% summarise(n_d = n(), sd_d = sd(y), .groups = "drop") %>%
                mutate(tgroup = as.character(tgroup)) %>% left_join(q3, by = "tgroup")
              max(abs(c(chk$n_d - chk$n, chk$sd_d - chk$sd)), na.rm = TRUE) })
  }
  W <- 28
  p <- wrap_plots(rows, ncol = 2) + plot_layout(guides = "collect") +
    plot_annotation(
      title = if (SHOW_TITLE) paste0("Antibody dispersion by transmission among uninfected ANC1 women (", expo_word(pv), ")"),
      subtitle = if (SHOW_TITLES) wrap_to(paste0(
        "A: low (above the line) vs high (below) transmission; curves are densities of area 1 on one shared axis, ",
        "so a wider distribution is flatter. B: all three transmission groups, same axis; violins of equal area. ",
        "In both, thick bar = 10th-90th percentile and white tick = median, i.e. the spread of individual women. ",
        "SD ratio = SD of the group / SD of the high group (> 1: wider than at high transmission); 95% CI from a ",
        "facility cluster bootstrap. FDR P = location-scale mixed model (residual variance changing with transmission), ",
        "BH-adjusted across the ", length(sc), " scores."), W, 0.62 * BASE_SIZE),
      theme = theme(plot.title = element_text(face = "bold", size = 1.05 * BASE_SIZE, colour = TEXT_COL),
                    plot.subtitle = element_text(size = 0.62 * BASE_SIZE, colour = TEXT_COL))) &
    theme(legend.position = "bottom", legend.text = element_text(size = 0.72 * BASE_SIZE, colour = TEXT_COL))
  f <- safe_path(dir_fig, paste0("FigE3_ANC1_dispersion_densities_and_violins_", pv))
  ns <- E1 %>% filter(incidence_variable == pv, gravidity == "All", score == sc[1]) %>%
    mutate(tgroup = factor(tgroup, levels = c("Low", "Middle", "High"))) %>% arrange(tgroup)
  add_legend(f, "Dispersion of antibody scores by ", expo_word(pv), " among uninfected ANC1 women. ",
             "A, low (", gsub("^Low \\(|\\)$", "", glab[["Low"]]), ", above the line) vs high (",
             gsub("^High \\(|\\)$", "", glab[["High"]]), ", below) transmission: ",
             "densities of area 1 on one shared axis, so a wider distribution is flatter. B, all three transmission ",
             "groups on the same axis, violins of equal area; the SD of each group is given under its label. ",
             "In both panels the thick bar is the 10th-90th percentile and the white tick the median. SD ratio = SD of ",
             "the low (A) or middle (B) group / SD of the high group (> 1: wider than at high transmission); the low-",
             "vs-high ratio has a 95% CI from a facility cluster bootstrap; the middle-vs-high ratio is a point ",
             "estimate. FDR P = location-scale mixed model (residual variance changing with transmission, continuous ",
             "exposure), Benjamini-Hochberg adjusted across the ", length(sc), " scores. n = ",
             paste0(ns$n, " ", tolower(as.character(ns$tgroup)), collapse = ", "), " women (", score_pretty[[sc[1]]],
             "; other scores may differ slightly with missing values).")
  ggsave(f, p, width = W, height = 5 + 4.6 * length(sc), dpi = DPI_FIG2, device = ragg::agg_png,
         bg = "white", limitsize = FALSE)
  cat("Saved:", normalizePath(f), "\n")
}
for (pv in FIG2_EXPOSURES) fig_e3(pv)

# ============================================================
# CHECK: data loaded here vs what 15b / 15f saved
# ============================================================
checks <- bind_rows(check_rows) %>% mutate(ok = is.finite(value) & value < 1e-6)
cat("\n== Check: data loaded here vs saved CSVs (0 = identical; -Inf/Inf = CSV missing) ==\n")
print(as.data.frame(checks), row.names = FALSE)
if (any(!checks$ok)) cat("!! Some rows differ from (or are missing in) the saved CSVs. If a value is not ~0,\n",
                         "the input file changed after 15b/15f were run: rerun them before using these figures.\n")
write_csv(checks, safe_path(dir_15f, "18_check_against_saved_csvs", ".csv"))
f_leg <- safe_path(dir_fig, "18_figure_legend_text", ".txt")
writeLines(enc2utf8(c("Text removed from the figures (SHOW_TITLES = FALSE), with this run's numbers, for the figure legends.",
                      "", legend_txt)), f_leg, useBytes = TRUE)
cat("Legend text:", normalizePath(f_leg), "\n")
cat("\nDone. Nothing was fitted; every SD ratio, CI, ICC and P shown was read from 15b/15f output.\n")
