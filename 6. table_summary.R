
# ============================================================
# Publication-ready summary tables — gtsummary  v13
#
# CHANGES FROM v12:
#   1) Table 4a/4b (by-district) district columns now ordered LEFT TO
#      RIGHT from HIGHEST to LOWEST mean annual incidence (previously
#      alphabetical) -- see order_by_mean_incidence().
#   2) Incidence metrics (all a7, wherever they appear as rows) now
#      shown as MEAN (SD) instead of median (IQR) -- every other
#      continuous variable is unchanged. Captions updated to say so
#      explicitly.
#   3) NEW: Table 5a (ANC) and Table 5b (HFS) -- the exact same
#      epidemiological + antibody + incidence variables as Table
#      4a/4b, but grouped BY YEAR instead of by district. district_tbl()
#      generalised into group_tbl() to serve both.
#
# CHANGES FROM v11:
#   1) subpatent_infection now shown alongside tdr_result everywhere
#      tdr_result appears (it's only defined where an RDT result
#      exists, so the two travel together).
#   2) "TDR" relabelled "RDT" throughout (display label only -- the
#      underlying column name `tdr_result` is left as-is since it's
#      the raw column name from upstream files; only what's PRINTED
#      changed).
#   3) Incidence variables (annual/monthly incidence per 1,000) REMOVED
#      as row variables from Tables 1a/1b/2a/2b/3a/3b/3c -- incidence
#      now lives in the two new by-district tables instead (see 5
#      below). Table 3's transmission-intensity STRATIFICATION (the
#      inc_bin low/medium/high grouping) is unchanged; only the raw
#      incidence VALUE as an extra row is removed.
#   4) Table 2b (ANC uninfected, "all variables") now shows ANTIBODIES
#      ONLY (scores + antigen MFI values) -- age/gravidity/HIV/ITN/
#      gestational age/season/year moved out (Table 1b already covers
#      those for the same population). Table 3c (uninfected by
#      transmission intensity) inherits this same antibody-only scope,
#      since it reuses Table 2b's variable list by design -- flagged
#      explicitly below in case that cascade isn't wanted.
#   5) NEW: Table 4a (ANC) and Table 4b (HFS) -- epidemiological +
#      antibody + incidence information BY DISTRICT (one column per
#      district, 13-16 columns depending on dataset). All 7 incidence
#      metrics used elsewhere in this project are included as ROWS
#      here (this is now the only place incidence appears in this
#      script's tables). See ## NOTE above district_tbl() for the
#      population choice for each dataset.
#
# CHANGES FROM v10 (still in effect):
#   - New Table 1: ALL participants (infected + uninfected),
#     ANC vs HFS, no incidence variables
#   - Former Table 1a/1b retained as before
#
# CHANGES (var rename pass, still in effect):
#   - hiv_status -> hiv_result (Nov 2026: now the test RESULT, Negativo/Positivo; old note:
#     exactly "Sim" collapsed to "Nao", displayed as Yes/No)
#   - net_impreg_insec.factor -> net_impreg_insec (same collapse)
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(
  # ADDED: officer, needed for the landscape-page docx export used by
  # the wide by-district tables (Table 4a/4b) below.
  dplyr, readr, stringr, gtsummary, gt, tibble, flextable, glue, webshot2, officer
)

# ============================================================
# HELPERS
# ============================================================

safe_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

# ADDED (10 Nov 2026): subpatent infection is not assessed in these
# years -- see the note at the subpatent_infection derivation below.
SUBPATENT_EXCLUDE_YEARS <- c("2024")

# ADDED (10 Nov 2026): caption footnote for every table carrying a
# subpatent_infection row, so the denominator is never read as the
# whole infected sample.
SUBPATENT_NOTE <- paste0(
  "\n", "Subpatent infection was not assessed in 2024: the 2024 ANC samples were ",
  "selected on RDT positivity for genomic surveillance, so RDT-negative infections ",
  "were not sampled. Subpatent rows therefore cover 2022-2023 only, as in the models."
)

make_transmission_bins <- function(x) {
  case_when(
    x <  100             ~ "Low (<100)",
    x >= 100 & x <= 450  ~ "Medium (100-450)",
    x >  450             ~ "High (>450)",
    TRUE                 ~ NA_character_
  ) %>%
    factor(levels = c("Low (<100)", "Medium (100-450)", "High (>450)"),
           ordered = TRUE)
}

# MOVED HERE (v16) from just above group_tbl() -- geometric_mean()/
# geometric_sd() are now used by combined_tbl()/strat_tbl() as well as
# group_tbl() (see parasitemia_stat_override() below), so they're
# defined once in the shared HELPERS section instead. Parasitemia is
# heavily right-skewed and is log-transformed everywhere it's used in
# the actual regression analysis, so wherever it appears in these
# tables it's summarised as the geometric mean (and geometric SD, i.e.
# the multiplicative spread factor: values scatter within
# [gm / gsd, gm * gsd]) rather than an arithmetic mean or median. Both
# are computed on the natural log scale and back-transformed, which is
# equivalent to summarising log_parasitemia directly. NA values are
# dropped; non-positive parasitemia would make log() undefined, so
# parasitemia must only be added to variable lists used on
# INFECTED-ONLY populations (parasitemia > 0) -- never to a table that
# includes uninfected participants (parasitemia == 0).
geometric_mean <- function(x) exp(mean(log(x), na.rm = TRUE))
geometric_sd   <- function(x) exp(sd(log(x), na.rm = TRUE))

# ADDED (v16): shared helper so every table-builder (combined_tbl(),
# strat_tbl(), group_tbl()) applies the SAME parasitemia override --
# geometric mean (geometric SD) instead of the default median (min,
# max)/median (Q1, Q3) -- with one definition instead of three copies.
# Appended LAST in the returned list, matching gtsummary's own
# behaviour of taking the LAST matching entry in `statistic` for a
# given variable, so this correctly overrides the general
# all_continuous() rule for parasitemia alone without disturbing any
# other continuous variable.
parasitemia_stat_override <- function(stat_list, vars) {
  if ("parasitemia" %in% vars) {
    stat_list <- c(stat_list, list(parasitemia ~ "{geometric_mean} ({geometric_sd})"))
  }
  stat_list
}

# ============================================================
# READ + CLEAN
# ============================================================

ANC_raw <- read_csv("ANC_Luminex_district_incidence_clean_analysis_ready.csv",
                    show_col_types = FALSE)
HFS_raw <- read_csv("HFS_Lumi_district_incidence_clean_analysis_ready.csv",
                    show_col_types = FALSE)

# ADDED: district name fallback, same convention used in the main
# ANC/HFS regression pipeline -- prefer a plain 'district' column if
# present, otherwise fall back to 'district.factor'. Needed for the
# new by-district tables (Tables 4a/4b) below.
if (!"district" %in% names(ANC_raw) && "district.factor" %in% names(ANC_raw)) {
  ANC_raw$district <- ANC_raw$district.factor
}
if (!"district" %in% names(HFS_raw) && "district.factor" %in% names(HFS_raw)) {
  HFS_raw$district <- HFS_raw$district.factor
}
if (!"district" %in% names(ANC_raw)) {
  stop("Neither 'district' nor 'district.factor' found in the ANC file -- ",
       "cannot build the new by-district tables (Table 4a). Check the raw column name.")
}
if (!"district" %in% names(HFS_raw)) {
  stop("Neither 'district' nor 'district.factor' found in the HFS file -- ",
       "cannot build the new by-district tables (Table 4b). Check the raw column name.")
}
# ADDED (v16): same guard for `trajectory` (ANC only), needed for the
# new by-trajectory table (Table 6a).
if (!"trajectory" %in% names(ANC_raw)) {
  stop("'trajectory' not found in the ANC file -- cannot build the new ",
       "by-trajectory table (Table 6a). Check the raw column name.")
}

# ---- ANC ----
ANC <- ANC_raw %>%
  mutate(
    dataset          = "ANC",
    district         = factor(str_trim(as.character(district))),
    parasitemia      = safe_numeric(parasitemia),
    log_parasitemia  = ifelse(!is.na(parasitemia) & parasitemia > 0,
                              log(parasitemia), NA_real_),
    age              = safe_numeric(age),
    preg_week        = safe_numeric(preg_week),
    score_protection = safe_numeric(score_protection),
    score_pregnancy  = safe_numeric(score_pregnancy),
    score_cumulative = safe_numeric(score_cumulative),
    score_recent     = safe_numeric(score_recent),
    annual_incidence_per_1000  = safe_numeric(annual_incidence_per_1000),
    monthly_incidence_per_1000 = safe_numeric(monthly_incidence_per_1000),
    # ADDED: the remaining incidence metrics used elsewhere in this
    # project (trimester + lagged monthly/trimester), needed for the
    # new by-district tables (Table 4a) -- any_of()/select() below
    # tolerate these being absent, so this is safe even if a given
    # extract doesn't carry every lag column.
    across(any_of(c(
      "trimester_incidence_per_1000",
      "trimester_incidence_per_1000_1month", "monthly_incidence_per_1000_1month",
      "trimester_incidence_per_1000_2months", "monthly_incidence_per_1000_2months"
    )), ~ safe_numeric(.x)),
    across(any_of(c(
      "AMA.1","MSP1.1.19","GEXP18","ETRAMP.5.Ag1","HSP40.Ag1",
      "PfRH4","PfRh2.20.30","PfRh1","PfRh5","CSP",
      "EBA175.III.IV","EBA175.Pf2","EBA140.III.IV","Pfs48.45",
      "DBL34","DBL1x2x","DBLa","DBL5e","DBL6e","P1","PD"
    )), ~ safe_numeric(.x)),
    tdr_result = case_when(
      str_trim(as.character(tdr_result)) %in%
        c("Positivo","positivo","Positive","positive","pos","1") ~ "Positivo",
      str_trim(as.character(tdr_result)) %in%
        c("Negativo","negativo","Negative","negative","neg","0") ~ "Negativo",
      TRUE ~ NA_character_
    ),
    tdr_result = factor(tdr_result, levels = c("Positivo","Negativo")),
    subpatent_infection = case_when(
      !is.na(parasitemia) & parasitemia > 0 & tdr_result == "Negativo" ~ "Yes",
      !is.na(parasitemia) & parasitemia > 0 & tdr_result == "Positivo" ~ "No",
      TRUE ~ NA_character_
    ),
    # ADDED (10 Nov 2026): not assessed in 2024. The 2024 ANC samples
    # were selected on RDT positivity for genomic surveillance, so
    # RDT-negative infections -- which is what defines a subpatent
    # infection -- were not sampled that year. Same rule as the 7a
    # subpatent models, which fit 2022-2023 only. Without this the
    # tables counted 2024 women in the subpatent row while the models
    # excluded them.
    subpatent_infection = if_else(as.character(safe_numeric(year)) %in% SUBPATENT_EXCLUDE_YEARS,
                                  NA_character_, subpatent_infection),
    subpatent_infection = factor(subpatent_infection, levels = c("Yes","No")),
    # ADDED (10 Nov 2026): display labels only. Applied AFTER the
    # subpatent derivation above, which compares against the raw
    # "Positivo"/"Negativo" values.
    tdr_result = factor(as.character(tdr_result),
                        levels = c("Positivo","Negativo"),
                        labels = c("Positive","Negative")),
    pregnancy_status = str_trim(as.character(pregnancy_status)),
    pregnancy_status = case_when(
      pregnancy_status %in% c("multigravida","Multigravida","multi",
                              "Multigravidae","multigravidae") ~ "Multigravidae",
      pregnancy_status %in% c("primigravida","Primigravida","primigravidae",
                              "Primigravidae","primi")         ~ "Primigravidae",
      TRUE ~ NA_character_
    ),
    pregnancy_status = factor(pregnancy_status,
                              levels = c("Primigravidae","Multigravidae")),
    # ADDED (v16): trajectory -- ANC-only categorical grouping variable
    # (district transmission trajectory, one label per district), used as
    # the grouping column for the new by-trajectory table (Table 6a),
    # the same way `district`/`year` are used to group Tables 4/5.
    # Levels are given their natural semantic order (matches
    # table(ANC_raw$trajectory)) rather than alphabetical or
    # incidence-based, since there's no equivalent "highest to lowest
    # incidence" ordering that applies to trajectory categories.
    trajectory = factor(
      str_trim(as.character(trajectory)),
      # CHANGED (Nov 2026): one label per district from script 2
      # (past = 2017-2019 mean, recent = mean of the 2 years before
      # first sampling; 250 cut-off).
      levels = c("Low, stable", "Low, previously high", "Medium/High")
    ),
    # CHANGED (Nov 2026): hiv_result is the HIV test RESULT, normalised
    # to "Negativo"/"Positivo"/NA in 3. data_cleaning_district.R
    # (section 3b2). The old code treated it as Sim/Nao (that is
    # hiv_test) and turned everything that wasn't "Sim" into "No".
    # NA is kept as missing, not folded into a category.
    hiv_result = case_when(
      str_trim(as.character(hiv_result)) == "Positivo" ~ "Positive",
      str_trim(as.character(hiv_result)) == "Negativo" ~ "Negative",
      # CHANGED (11 Nov 2026): no usable result -> "Unknown" (kept, as in the models)
      TRUE                                             ~ "Unknown"
    ),
    hiv_result = factor(hiv_result, levels = c("Negative","Positive","Unknown")),
    # itn_use: raw column is net_impreg_insec (not net_impreg_insec.factor).
    # Anything not exactly "Sim" -> "No".
    itn_use = case_when(
      str_trim(as.character(net_impreg_insec)) == "Sim" ~ "Yes",
      TRUE                                                ~ "No"
    ),
    itn_use = factor(itn_use, levels = c("Yes","No")),
    Season = factor(str_trim(as.character(Season))),
    year   = factor(as.character(safe_numeric(year)))
  ) %>%
  filter(
    !is.na(parasitemia),
    !is.na(pregnancy_status),
    !is.na(annual_incidence_per_1000),
    annual_incidence_per_1000 > 0
  )

# ADDED (Nov 2026): the ANC regression models (7a, 7b, 8) only use women
# with a known HIV result. With this TRUE the ANC tables describe the
# same women as the models; set FALSE to describe everyone and show
# missing HIV results instead.
# CHANGED (11 Nov 2026): FALSE -- the models now keep women without an
# HIV result as "Unknown", so the tables must keep them too.
MATCH_MODEL_HIV_RESTRICTION <- FALSE
if (MATCH_MODEL_HIV_RESTRICTION) {
  n_anc_before_hiv <- nrow(ANC)
  ANC <- ANC %>% filter(!is.na(hiv_result))
  cat("ANC rows without a known HIV result removed (to match the models):",
      n_anc_before_hiv - nrow(ANC), "of", n_anc_before_hiv, "\n")
}

# ---- HFS ----
HFS <- HFS_raw %>%
  mutate(
    dataset          = "HFS",
    district         = factor(str_trim(as.character(district))),
    parasitemia      = safe_numeric(parasitemia),
    log_parasitemia  = ifelse(!is.na(parasitemia) & parasitemia > 0,
                              log(parasitemia), NA_real_),
    age              = safe_numeric(age),
    score_protection = safe_numeric(score_protection),
    score_cumulative = safe_numeric(score_cumulative),
    annual_incidence_per_1000  = safe_numeric(annual_incidence_per_1000),
    monthly_incidence_per_1000 = safe_numeric(monthly_incidence_per_1000),
    # ADDED: same rationale as ANC above -- remaining incidence metrics
    # for the new by-district table (Table 4b).
    across(any_of(c(
      "trimester_incidence_per_1000",
      "trimester_incidence_per_1000_1month", "monthly_incidence_per_1000_1month",
      "trimester_incidence_per_1000_2months", "monthly_incidence_per_1000_2months"
    )), ~ safe_numeric(.x)),
    across(any_of(c(
      "AMA.1","MSP1.1.19","GEXP18","ETRAMP.5.Ag1","HSP40.Ag1",
      "PfRH4","PfRh2.20.30","PfRh1","PfRh5","CSP",
      "EBA175.III.IV","EBA175.Pf2","EBA140.III.IV","Pfs48.45"
    )), ~ safe_numeric(.x)),
    Season = factor(str_trim(as.character(Season))),
    year   = factor(as.character(safe_numeric(year)))
  ) %>%
  filter(
    !is.na(parasitemia), parasitemia > 0,
    !is.na(annual_incidence_per_1000),
    annual_incidence_per_1000 > 0
  )

cat("ANC total n =", nrow(ANC), "\n")
cat("  ANC infected:",   sum(ANC$parasitemia > 0),  "\n")
cat("  ANC uninfected:", sum(ANC$parasitemia == 0), "\n")
cat("HFS (infected) n =", nrow(HFS), "\n")
cat("ANC districts (", nlevels(ANC$district), "):", paste(levels(ANC$district), collapse = ", "), "\n")
cat("HFS districts (", nlevels(HFS$district), "):", paste(levels(HFS$district), collapse = ", "), "\n")

# ============================================================
# SUBSETS
# ============================================================

ANC_inf   <- filter(ANC, parasitemia > 0)
ANC_uninf <- filter(ANC, parasitemia == 0)

# ============================================================
# BUILD COMBINED DATASETS
# ============================================================

antigens_general <- c(
  "AMA.1","MSP1.1.19","GEXP18","ETRAMP.5.Ag1","HSP40.Ag1",
  "PfRH4","PfRh2.20.30","PfRh1","PfRh5","CSP",
  "EBA175.III.IV","EBA175.Pf2","EBA140.III.IV","Pfs48.45"
)
antigens_var2csa <- c("DBL34","DBL1x2x","DBLa","DBL5e","DBL6e","P1","PD")
all_antigens     <- c(antigens_general, antigens_var2csa)

anc_antigens_present <- intersect(all_antigens,     names(ANC))
hfs_antigens_present <- intersect(antigens_general, names(HFS))
shared_antigens      <- intersect(anc_antigens_present, hfs_antigens_present)
anc_only_antigens    <- setdiff(anc_antigens_present, hfs_antigens_present)

# ADDED: the full set of incidence metrics used elsewhere in this
# project (matches inc_vars in the main ANC/HFS regression pipeline
# and the SMC pipeline), now used ONLY by the new by-district tables
# (Table 4a/4b) -- see change (3)/(5) in the header.
inc_vars_all <- c(
  "annual_incidence_per_1000",
  "trimester_incidence_per_1000",
  "monthly_incidence_per_1000",
  "trimester_incidence_per_1000_1month",
  "monthly_incidence_per_1000_1month",
  "trimester_incidence_per_1000_2months",
  "monthly_incidence_per_1000_2months"
)

shared_vars <- c(
  "dataset",
  "score_protection", "score_cumulative",
  "age", "Season", "year",
  # ADDED (v17): parasitemia -- both ANC and HFS carry this column, and
  # it's needed in shared_vars so it survives the select(any_of(...))
  # step that builds combined_inf/combined_all (used by combined_tbl()
  # for Tables 1/1a/2a). It's harmless in combined_all (Table 1, mixed
  # infected+uninfected) since vars_table1 doesn't list "parasitemia"
  # as a row, so tbl_summary() never touches it there.
  "parasitemia",
  shared_antigens
)
# REMOVED: "annual_incidence_per_1000", "monthly_incidence_per_1000"
# from shared_vars -- incidence no longer appears in the combined
# ANC-vs-HFS tables (Tables 1/1a/2a); it's still computed above and
# used by the new by-district tables instead.

anc_only_vars <- c(
  "tdr_result", "subpatent_infection",
  "pregnancy_status", "hiv_result", "itn_use",
  "preg_week", "score_pregnancy", "score_recent",
  anc_only_antigens
)

anc_only_var_names <- c(
  "tdr_result", "subpatent_infection",
  "pregnancy_status", "hiv_result", "itn_use",
  "preg_week", "score_pregnancy", "score_recent",
  anc_only_antigens
)

# HFS wide with ANC-only cols as NA
hfs_wide <- HFS %>%
  select(any_of(shared_vars)) %>%
  mutate(
    tdr_result          = factor(NA_character_, levels = c("Positivo","Negativo")),
    subpatent_infection = factor(NA_character_, levels = c("Yes","No")),
    pregnancy_status    = factor(NA_character_, levels = c("Primigravidae","Multigravidae")),
    hiv_result             = factor(NA_character_, levels = c("Negative","Positive","Unknown")),
    itn_use             = factor(NA_character_, levels = c("Yes","No")),
    preg_week           = NA_real_,
    score_pregnancy     = NA_real_,
    score_recent        = NA_real_,
    across(any_of(anc_only_antigens), ~ NA_real_)
  )

# Combined ALL participants (ANC all + HFS) for Table 1
anc_all_wide <- ANC %>% select(any_of(c(shared_vars, anc_only_vars)))
combined_all <- bind_rows(anc_all_wide, hfs_wide) %>%
  mutate(dataset = factor(dataset, levels = c("ANC","HFS")))

# Combined INFECTED only (ANC inf + HFS) for Tables 1a, 2a
anc_inf_wide <- ANC_inf %>% select(any_of(c(shared_vars, anc_only_vars)))
combined_inf <- bind_rows(anc_inf_wide, hfs_wide) %>%
  mutate(dataset = factor(dataset, levels = c("ANC","HFS")))

# ============================================================
# VARIABLE LABELS
# ============================================================

var_labels <- list(
  # ADDED: parasitemia label -- previously absent from this list since
  # parasitemia didn't appear as a row in any table; now needed for
  # Tables 4a/4b/5a/5b, which show it as a geometric mean (see the
  # geometric_mean()/geometric_sd() helpers and group_tbl() below).
  parasitemia                          = "Parasitemia (parasites/\u00B5L)",
  # CHANGED: incidence labels now spell out "Mean" explicitly, since
  # these rows (Tables 4a/4b/5a/5b, via group_tbl()) are shown as
  # mean (SD), not median (IQR) like every other continuous row.
  annual_incidence_per_1000            = "Mean annual incidence (per 1,000)",
  monthly_incidence_per_1000           = "Mean monthly incidence (per 1,000)",
  trimester_incidence_per_1000         = "Mean trimestral incidence (per 1,000)",
  trimester_incidence_per_1000_1month  = "Mean trimestral incidence, 1 month prior (per 1,000)",
  monthly_incidence_per_1000_1month    = "Mean monthly incidence, 1 month prior (per 1,000)",
  trimester_incidence_per_1000_2months = "Mean trimestral incidence, 2 months prior (per 1,000)",
  monthly_incidence_per_1000_2months   = "Mean monthly incidence, 2 months prior (per 1,000)",
  # CHANGED: "TDR" -> "RDT" (display label only; underlying column
  # name tdr_result unchanged).
  tdr_result                 = "RDT result \u2020",
  # ADDED: subpatent_infection label -- shown alongside RDT result
  # everywhere the latter appears (see header change 1).
  subpatent_infection        = "Subpatent infection \u2020",
  score_protection           = "Protection score (z-score)",
  score_pregnancy            = "Pregnancy score (z-score) \u2020",
  score_cumulative           = "Cumulative exposure score (z-score)",
  score_recent               = "Recent exposure score (z-score) \u2020",
  AMA.1                      = "AMA-1 (MFI)",
  MSP1.1.19                  = "MSP1-19 (MFI)",
  GEXP18                     = "GEXP18 (MFI)",
  ETRAMP.5.Ag1               = "ETRAMP5.Ag1 (MFI)",
  HSP40.Ag1                  = "HSP40.Ag1 (MFI)",
  PfRH4                      = "PfRH4 (MFI)",
  PfRh2.20.30                = "PfRh2.20-30 (MFI)",
  PfRh1                      = "PfRh1 (MFI)",
  PfRh5                      = "PfRh5 (MFI)",
  CSP                        = "CSP (MFI)",
  EBA175.III.IV              = "EBA175-III/IV (MFI)",
  EBA175.Pf2                 = "EBA175-Pf2 (MFI)",
  EBA140.III.IV              = "EBA140-III/IV (MFI)",
  Pfs48.45                   = "Pfs48/45 (MFI)",
  DBL34                      = "DBL3\u03b4 (MFI) \u2020",
  DBL1x2x                    = "DBL1\u03c7-2\u03c7 (MFI) \u2020",
  DBLa                       = "DBL\u03b1 (MFI) \u2020",
  DBL5e                      = "DBL5\u03b5 (MFI) \u2020",
  DBL6e                      = "DBL6\u03b5 (MFI) \u2020",
  P1                         = "P1 (MFI) \u2020",
  PD                         = "PD (MFI) \u2020",
  pregnancy_status           = "Gravidity \u2020",
  hiv_result                   = "HIV \u2020",
  itn_use                    = "ITN use \u2020",
  age                        = "Age (years)",
  preg_week                  = "Gestational age (weeks) \u2020",
  Season                     = "Season",
  year                       = "Study year"
)

# ============================================================
# BLANK ANC-ONLY ROWS IN HFS COLUMN
# ============================================================

blank_anc_only <- function(tbl, anc_only_vars) {
  tbl %>%
    modify_table_body(
      ~ .x %>%
        mutate(stat_2 = ifelse(variable %in% anc_only_vars, "", stat_2))
    )
}

# ============================================================
# TABLE BUILDER HELPERS
# ============================================================

combined_tbl <- function(data, vars) {
  # ADDED (v16): parasitemia (when present in `vars`) shown as
  # geometric mean (geometric SD) instead of median (Q1, Q3) -- see
  # parasitemia_stat_override() in HELPERS. Only ever add "parasitemia"
  # to a `vars` list built on an INFECTED-only population/subset
  # (parasitemia > 0); combined_tbl() is also used for Table 1, whose
  # population mixes infected + uninfected, so parasitemia is
  # deliberately NOT in vars_table1 for that reason.
  stat_list <- parasitemia_stat_override(
    list(
      all_continuous()  ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    vars
  )
  
  data %>%
    select(dataset, any_of(vars)) %>%
    tbl_summary(
      by        = dataset,
      missing   = "no",
      type      = list(all_dichotomous() ~ "categorical"),
      statistic = stat_list,
      digits = list(
        all_continuous()  ~ 1,
        all_categorical() ~ c(0, 1)
      ),
      label = var_labels[intersect(vars, names(var_labels))]
    ) %>%
    add_overall(last = FALSE) %>%
    add_n() %>%
    modify_header(
      label  ~ "**Variable**",
      stat_0 ~ "**Overall**\nN = {N}",
      stat_1 ~ "**ANC**\nN = {n}",
      stat_2 ~ "**HFS**\nN = {n}"
    ) %>%
    modify_spanning_header(c(stat_1, stat_2) ~ "**Dataset**") %>%
    bold_labels() %>%
    italicize_levels() %>%
    blank_anc_only(anc_only_var_names)
}

single_tbl <- function(data, vars) {
  data %>%
    select(any_of(vars)) %>%
    tbl_summary(
      missing   = "no",
      type      = list(all_dichotomous() ~ "categorical"),
      statistic = list(
        all_continuous()  ~ "{median} ({p25}, {p75})",
        all_categorical() ~ "{n} ({p}%)"
      ),
      digits = list(
        all_continuous()  ~ 1,
        all_categorical() ~ c(0, 1)
      ),
      label = var_labels[intersect(vars, names(var_labels))]
    ) %>%
    add_n() %>%
    bold_labels() %>%
    italicize_levels()
}

strat_tbl <- function(data, vars) {
  bin_counts <- data %>% count(inc_bin) %>% deframe()
  n_low    <- bin_counts["Low (<100)"]
  n_medium <- bin_counts["Medium (100-450)"]
  n_high   <- bin_counts["High (>450)"]
  n_total  <- nrow(data)
  
  h_low    <- if (!is.na(n_low))    glue("**Low**\n(<100)\nN = {n_low}")               else "**Low**\n(<100)"
  h_medium <- if (!is.na(n_medium)) glue("**Medium**\n(100\u2013450)\nN = {n_medium}") else "**Medium**\n(100\u2013450)"
  h_high   <- if (!is.na(n_high))   glue("**High**\n(>450)\nN = {n_high}")             else "**High**\n(>450)"
  
  # ADDED (v16): same parasitemia override as combined_tbl()/group_tbl()
  # -- see parasitemia_stat_override() in HELPERS.
  stat_list <- parasitemia_stat_override(
    list(
      all_continuous()  ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    vars
  )
  
  data %>%
    select(inc_bin, any_of(vars)) %>%
    tbl_summary(
      by        = inc_bin,
      missing   = "no",
      type      = list(all_dichotomous() ~ "categorical"),
      statistic = stat_list,
      digits = list(
        all_continuous()  ~ 1,
        all_categorical() ~ c(0, 1)
      ),
      label = var_labels[intersect(vars, names(var_labels))]
    ) %>%
    add_overall(last = FALSE) %>%
    add_p(
      test = list(
        all_continuous()  ~ "kruskal.test",
        all_categorical() ~ "chisq.test"
      ),
      pvalue_fun = function(x) style_pvalue(x, digits = 3)
    ) %>%
    modify_header(
      label   ~ "**Variable**",
      stat_0  ~ glue("**Overall**\nN = {n_total}"),
      stat_1  ~ h_low,
      stat_2  ~ h_medium,
      stat_3  ~ h_high,
      p.value ~ "**p-value**\u00B9"
    ) %>%
    modify_spanning_header(
      c(stat_1, stat_2, stat_3) ~ "**Annual incidence category (per 1,000)**"
    ) %>%
    modify_footnote(
      p.value ~ paste0(
        "\u00B9 Kruskal-Wallis test for continuous variables; ",
        "\u03c7\u00b2 test for categorical variables."
      )
    ) %>%
    bold_labels() %>%
    italicize_levels()
}

# ============================================================
# ADDED: district_tbl() -- builder for the new Table 4a/4b.
#
# ## NOTE: POPULATION CHOICE PER DATASET
## ANC: uses ANC_inf (infected, parasitemia > 0) -- the same
## population Table 2a uses -- because tdr_result/subpatent_infection
## are only defined for infected participants, and this keeps the
## table to ONE coherent population rather than mixing infected and
## uninfected rows together. If you'd rather this cover ALL ANC
## participants (infected + uninfected) instead, swap the `ANC_inf`
## argument at the Table 4a call site below for `ANC` -- note that
## would leave tdr_result/subpatent_infection undefined (NA) for the
## uninfected rows folded in.
## HFS: uses HFS directly -- HFS is already infected-only throughout
## this whole pipeline (filtered to parasitemia > 0 at the top of this
## script), so there's no equivalent ambiguity there.
##
## No significance testing (add_p()) is included here, unlike
## strat_tbl() -- with 13-16 districts (or up to 4 years) as separate
## groups, an omnibus test across that many arms is rarely useful on
## its own (it would almost always be significant with enough
## groups/cells, and doesn't tell you WHICH groups differ). Say the
## word if you'd like a pairwise or omnibus test added anyway.
#
# CHANGED: renamed district_tbl() -> group_tbl() and generalised to
# accept ANY grouping column name (group_var), not just "district" --
# used for both the by-district tables (4a/4b) and the new by-year
# tables (5a/5b), which share the exact same variable lists.
#
# ADDED: incidence metrics (any column in inc_vars_all that's also in
# this table's `vars`) now use MEAN (SD) instead of the median (IQR)
# used for every other continuous variable -- per request, to be
# explicit that the incidence value shown per district/year is a
# MEAN across that group's person-records (each already itself a
# district x year value), not a median.
# ============================================================

group_tbl <- function(data, vars, group_var) {
  # FIXED: vars_table4_anc/vars_table4_hfs already include "year" as a
  # row variable (relevant for the by-district tables, 4a/4b) -- but
  # when group_tbl() is used to group BY year instead (Table 5a/5b),
  # leaving "year" in the row list too would produce a trivial,
  # redundant "year" row showing 100% within its own column. Excluding
  # the grouping variable from the row list here handles this
  # generically for either grouping (district or year).
  vars <- setdiff(vars, group_var)
  inc_vars_in_vars <- intersect(inc_vars_all, vars)
  
  # CHANGED (v15): continuous rows now show median (min, max) instead
  # of median (Q1, Q3) -- per request, for the by-district/by-year
  # tables only. Incidence (mean/SD) and parasitemia (geometric
  # mean/SD) overrides below are unaffected, since they don't use
  # quartiles either way.
  stat_list <- list(
    all_continuous()  ~ "{median} ({min}, {max})",
    all_categorical() ~ "{n} ({p}%)"
  )
  if (length(inc_vars_in_vars) > 0) {
    # Appended AFTER the general all_continuous() rule -- gtsummary
    # resolves variable-specific overrides by taking the LAST matching
    # entry in the list, so this correctly overrides the median rule
    # for just the incidence columns without needing to enumerate every
    # other continuous variable individually.
    stat_list <- c(stat_list, list(all_of(inc_vars_in_vars) ~ "{mean} ({sd})"))
  }
  # CHANGED (v16): now calls the shared parasitemia_stat_override()
  # helper (see HELPERS section) instead of an inline duplicate.
  stat_list <- parasitemia_stat_override(stat_list, vars)
  
  data %>%
    select(all_of(group_var), any_of(vars)) %>%
    tbl_summary(
      by        = all_of(group_var),
      missing   = "no",
      type      = list(all_dichotomous() ~ "categorical"),
      statistic = stat_list,
      digits = list(
        all_continuous()  ~ 1,
        all_categorical() ~ c(0, 1)
      ),
      label = var_labels[intersect(vars, names(var_labels))]
    ) %>%
    add_overall(last = FALSE) %>%
    modify_header(label ~ "**Variable**", stat_0 ~ "**Overall**\nN = {N}") %>%
    bold_labels() %>%
    italicize_levels()
}

# ============================================================
# ADDED: order_by_mean_incidence() -- relevels a data frame's
# `district` factor by DESCENDING mean annual incidence, so
# tbl_summary's district columns run from highest to lowest annual
# incidence (left to right, right after the Overall column) instead
# of the previous alphabetical order. Only used for the by-district
# tables (4a/4b) -- by-year tables (5a/5b) keep chronological order,
# which is already correct via `year`'s existing factor levels.
# ============================================================

order_by_mean_incidence <- function(df) {
  district_order <- df %>%
    filter(!is.na(district)) %>%
    group_by(district) %>%
    summarise(mean_inc = mean(annual_incidence_per_1000, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(mean_inc)) %>%
    pull(district)
  df %>% mutate(district = factor(as.character(district), levels = as.character(district_order)))
}

# ============================================================
# VARIABLE LISTS
# ============================================================

# Table 1: all participants, no incidence vars
# CHANGED: subpatent_infection added alongside tdr_result (header
# change 1).
vars_table1 <- c(
  "tdr_result", "subpatent_infection", "age", "pregnancy_status", "hiv_result",
  "itn_use", "preg_week", "Season", "year"
)

# CHANGED: incidence vars removed (header change 3); subpatent_infection added.
# ADDED (v16): parasitemia -- this table's population is infected-only
# (combined_inf), so parasitemia > 0 throughout; shown as geometric
# mean (geometric SD) via parasitemia_stat_override() inside
# combined_tbl().
vars_table1_inf <- c(
  "tdr_result", "subpatent_infection", "age", "pregnancy_status", "hiv_result",
  "itn_use", "preg_week", "Season", "year", "parasitemia"
)

# CHANGED: incidence vars removed (header change 3); subpatent_infection added
# (kept here for structural symmetry with vars_table1_inf even though it will
# always be NA for the uninfected population -- single_tbl()'s missing="no"
# will simply omit it from the printed table if entirely missing).
# CHANGED (10 Nov 2026): subpatent_infection removed. It is undefined
# for uninfected women, and single_tbl()'s missing = "no" did NOT drop
# it as the note below predicted -- Table 1b printed an empty row with
# "0 (NA%)" in both categories.
vars_table1_uninf <- c(
  "tdr_result", "age", "pregnancy_status", "hiv_result",
  "itn_use", "preg_week", "Season", "year"
)

# CHANGED: incidence vars removed (header change 3); subpatent_infection added.
# ADDED (v16): parasitemia -- population is infected-only, same
# rationale as vars_table1_inf above. Also flows into vars_table3_anc
# (Table 3a), which reuses this list by reference.
vars_table2_inf <- c(
  "tdr_result", "subpatent_infection",
  "score_protection", "score_cumulative", "score_pregnancy", "score_recent",
  "AMA.1","MSP1.1.19","GEXP18","ETRAMP.5.Ag1","HSP40.Ag1",
  "PfRH4","PfRh2.20.30","PfRh1","PfRh5","CSP",
  "EBA175.III.IV","EBA175.Pf2","EBA140.III.IV","Pfs48.45",
  "DBL34","DBL1x2x","DBLa","DBL5e","DBL6e","P1","PD",
  "age", "pregnancy_status", "hiv_result", "itn_use", "preg_week",
  "Season", "year", "parasitemia"
)

# CHANGED (header change 4): antibodies ONLY -- age/gravidity/HIV/ITN/
# gestational age/season/year and tdr_result/subpatent_infection all
# removed (Table 1b already covers the epidemiological/clinical side
# for this same uninfected population). Incidence vars were already
# absent from this list even before this change.
vars_table2_uninf <- c(
  "score_protection", "score_cumulative", "score_pregnancy", "score_recent",
  "AMA.1","MSP1.1.19","GEXP18","ETRAMP.5.Ag1","HSP40.Ag1",
  "PfRH4","PfRh2.20.30","PfRh1","PfRh5","CSP",
  "EBA175.III.IV","EBA175.Pf2","EBA140.III.IV","Pfs48.45",
  "DBL34","DBL1x2x","DBLa","DBL5e","DBL6e","P1","PD"
)

vars_table3_anc   <- vars_table2_inf
# NOTE: vars_table3_uninf reuses vars_table2_uninf BY REFERENCE, so
# Table 3c (uninfected by transmission intensity) now inherits the
# antibodies-only scope too (see header change 4). If you'd rather
# Table 3c keep the full epidemiological + antibody variable list
# regardless of Table 2b's new scope, define vars_table3_uninf
# separately instead of reusing vars_table2_uninf here.
# ADDED (v16): parasitemia -- HFS is infected-only throughout this
# whole pipeline (parasitemia > 0 by construction).
vars_table3_hfs   <- c(
  "score_protection", "score_cumulative",
  "AMA.1","MSP1.1.19","GEXP18","ETRAMP.5.Ag1","HSP40.Ag1",
  "PfRH4","PfRh2.20.30","PfRh1","PfRh5","CSP",
  "EBA175.III.IV","EBA175.Pf2","EBA140.III.IV","Pfs48.45",
  "age", "Season", "year", "parasitemia"
)
# REMOVED: incidence vars from vars_table3_hfs (header change 3) --
# Table 3b's STRATIFICATION by transmission intensity (inc_bin) is
# unaffected; only the raw incidence value as an extra row is gone.
vars_table3_uninf <- vars_table2_uninf

# CHANGED (v14): MFI antigen columns REMOVED from the by-district /
# by-year variable lists -- these tables now show antibody SCORES
# only (score_protection/score_cumulative/score_pregnancy/
# score_recent), not the individual antigen MFI values. `parasitemia`
# ADDED (shown as geometric mean -- see group_tbl() above).
vars_table4_anc <- c(
  "age", "pregnancy_status", "hiv_result", "itn_use", "preg_week", "Season", "year",
  "tdr_result", "subpatent_infection",
  "score_protection", "score_cumulative", "score_pregnancy", "score_recent",
  "parasitemia",
  inc_vars_all
)

vars_table4_hfs <- c(
  "age", "Season", "year",
  "score_protection", "score_cumulative",
  "parasitemia",
  inc_vars_all
)

# ADDED (v18): for the new "ALL ANC by year" table (Table 5c) -- same
# list as vars_table4_anc but WITHOUT "parasitemia", since this table's
# population is ALL ANC participants (infected + uninfected), and
# parasitemia == 0 for the uninfected rows makes geometric_mean()'s
# log(0) undefined. Incidence metrics are safe to keep as-is: they're
# district x year values (defined for every ANC row regardless of
# individual infection status), unlike parasitemia which is an
# individual-level measurement.
vars_table5_anc_all <- setdiff(vars_table4_anc, "parasitemia")

# ============================================================
# TABLE 1 — ALL participants, no incidence vars
# ============================================================

tbl1 <- combined_tbl(combined_all, vars_table1) %>%
  modify_caption(paste0(
    "**Table 1. Characteristics of study participants**",
    "\n\n",
    "Values are median (IQR) for continuous and n (%) for categorical variables.\n",
    "\u2020 ANC only.",
    SUBPATENT_NOTE
  ))

# ============================================================
# TABLES 1a & 1b — infected / uninfected with incidence vars
# ============================================================

tbl1_inf <- combined_tbl(combined_inf, vars_table1_inf) %>%
  modify_caption(paste0(
    "**Table 1a. Characteristics — epidemiological and clinical variables ",
    "(infected participants, parasitemia > 0)**",
    "\n\n",
    "Values are median (IQR) for continuous and n (%) for categorical variables, EXCEPT ",
    "parasitemia, which is shown as geometric mean (geometric SD), consistent with the ",
    "log-transform used for parasitemia in the regression analysis.\n",
    "\u2020 ANC only.",
    SUBPATENT_NOTE
  ))

tbl1_uninf <- single_tbl(ANC_uninf, vars_table1_uninf) %>%
  modify_caption(paste0(
    "**Table 1b. ANC characteristics — epidemiological and clinical variables ",
    "(uninfected participants, parasitemia = 0)**",
    "\n\n",
    "Values are median (IQR) for continuous and n (%) for categorical variables."
  ))

# ============================================================
# TABLES 2a & 2b — all variables, infected / uninfected
# (2b is now ANTIBODIES ONLY -- see header change 4)
# ============================================================

tbl2_inf <- combined_tbl(combined_inf, vars_table2_inf) %>%
  modify_caption(paste0(
    "**Table 2a. Characteristics — all variables ",
    "(infected participants, parasitemia > 0)**",
    "\n\n",
    "Values are median (IQR) for continuous and n (%) for categorical variables, EXCEPT ",
    "parasitemia, which is shown as geometric mean (geometric SD), consistent with the ",
    "log-transform used for parasitemia in the regression analysis.\n",
    "\u2020 ANC only. Antibody scores are z-standardised within dataset.",
    SUBPATENT_NOTE
  ))

tbl2_uninf <- single_tbl(ANC_uninf, vars_table2_uninf) %>%
  modify_caption(paste0(
    "**Table 2b. ANC characteristics — antibody variables ",
    "(uninfected participants, parasitemia = 0)**",
    "\n\n",
    "Values are median (IQR) for continuous variables.\n",
    "Antibody scores are z-standardised within dataset. See Table 1b for ",
    "epidemiological and clinical characteristics of this same population."
  ))

print(tbl1)
print(tbl1_inf);   print(tbl1_uninf)
print(tbl2_inf);   print(tbl2_uninf)

# ============================================================
# TRANSMISSION BINS
# ============================================================

ANC_inf_t3 <- ANC_inf %>%
  mutate(inc_bin = make_transmission_bins(annual_incidence_per_1000)) %>%
  filter(!is.na(inc_bin))

HFS_t3 <- HFS %>%
  mutate(inc_bin = make_transmission_bins(annual_incidence_per_1000)) %>%
  filter(!is.na(inc_bin))

ANC_uninf_t3 <- ANC_uninf %>%
  mutate(inc_bin = make_transmission_bins(annual_incidence_per_1000)) %>%
  filter(!is.na(inc_bin))

cat("\nANC infected transmission group sizes:\n")
print(table(ANC_inf_t3$inc_bin))
cat("\nHFS infected transmission group sizes:\n")
print(table(HFS_t3$inc_bin))
cat("\nANC uninfected transmission group sizes:\n")
print(table(ANC_uninf_t3$inc_bin))

# ============================================================
# TABLES 3a, 3b, 3c
# ============================================================

tbl3_anc_inf <- strat_tbl(ANC_inf_t3, vars_table3_anc) %>%
  modify_caption(paste0(
    "**Table 3a. ANC characteristics by transmission intensity ",
    "(infected, parasitemia > 0)**",
    "\n\n",
    "Low: <100; Medium: 100\u2013450; High: >450 per 1,000 per year.\n",
    "Values are median (IQR) for continuous and n (%) for categorical variables, EXCEPT ",
    "parasitemia, which is shown as geometric mean (geometric SD), consistent with the ",
    "log-transform used for parasitemia in the regression analysis.\n",
    "Antibody scores are z-standardised within dataset."
  ))

tbl3_hfs <- strat_tbl(HFS_t3, vars_table3_hfs) %>%
  modify_caption(paste0(
    "**Table 3b. HFS characteristics by transmission intensity ",
    "(infected, parasitemia > 0)**",
    "\n\n",
    "Low: <100; Medium: 100\u2013450; High: >450 per 1,000 per year.\n",
    "Values are median (IQR) for continuous and n (%) for categorical variables, EXCEPT ",
    "parasitemia, which is shown as geometric mean (geometric SD), consistent with the ",
    "log-transform used for parasitemia in the regression analysis.\n",
    "Antibody scores are z-standardised within dataset."
  ))

tbl3_anc_uninf <- strat_tbl(ANC_uninf_t3, vars_table3_uninf) %>%
  modify_caption(paste0(
    "**Table 3c. ANC antibody characteristics by transmission intensity ",
    "(uninfected, parasitemia = 0)**",
    "\n\n",
    "Low: <100; Medium: 100\u2013450; High: >450 per 1,000 per year.\n",
    "Values are median (IQR) for continuous variables.\n",
    "Antibody scores are z-standardised within dataset."
  ))

print(tbl3_anc_inf)
print(tbl3_hfs)
print(tbl3_anc_uninf)

# ============================================================
# TABLES 4a & 4b — epidemiological + antibody + incidence
# information BY DISTRICT, ordered by descending mean annual incidence
# ============================================================

# ADDED: district columns now ordered highest-to-lowest mean annual
# incidence (left to right, right after Overall) instead of
# alphabetically -- see order_by_mean_incidence() above.
ANC_inf_by_inc <- order_by_mean_incidence(ANC_inf)
HFS_by_inc     <- order_by_mean_incidence(HFS)

tbl4_anc <- group_tbl(ANC_inf_by_inc, vars_table4_anc, "district") %>%
  modify_caption(paste0(
    "**Table 4a. ANC characteristics by district (infected, parasitemia > 0), ",
    "ordered by descending mean annual incidence**",
    "\n\n",
    "Districts are ordered left to right from highest to lowest mean annual incidence. ",
    "Values are median (min, max) for continuous and n (%) for categorical variables, EXCEPT ",
    "incidence metrics, which are shown as mean (SD) -- district x year values, averaged ",
    "here across all person-records for that district -- and parasitemia, which is shown ",
    "as geometric mean (geometric SD), consistent with the log-transform used for ",
    "parasitemia in the regression analysis.\n",
    "Antibody scores are z-standardised within dataset."
  ))

tbl4_hfs <- group_tbl(HFS_by_inc, vars_table4_hfs, "district") %>%
  modify_caption(paste0(
    "**Table 4b. HFS characteristics by district (infected, parasitemia > 0), ",
    "ordered by descending mean annual incidence**",
    "\n\n",
    "Districts are ordered left to right from highest to lowest mean annual incidence. ",
    "Values are median (min, max) for continuous and n (%) for categorical variables, EXCEPT ",
    "incidence metrics, which are shown as mean (SD) -- district x year values, averaged ",
    "here across all person-records for that district -- and parasitemia, which is shown ",
    "as geometric mean (geometric SD), consistent with the log-transform used for ",
    "parasitemia in the regression analysis.\n",
    "Antibody scores are z-standardised within dataset."
  ))

print(tbl4_anc)
print(tbl4_hfs)

# ============================================================
# TABLES 5a & 5b — the SAME epidemiological + antibody +
# incidence variables as Table 4a/4b, but BY YEAR instead of by
# district. Year keeps its natural chronological factor order (already
# correct via how `year` was built above) -- no reordering needed here,
# unlike the district tables.
# ============================================================

tbl5_anc <- group_tbl(ANC_inf, vars_table4_anc, "year") %>%
  modify_caption(paste0(
    "**Table 5a. ANC characteristics by year (infected, parasitemia > 0)**",
    "\n\n",
    "Values are median (min, max) for continuous and n (%) for categorical variables, EXCEPT ",
    "incidence metrics, which are shown as mean (SD) -- district x year values, averaged ",
    "here across all person-records for that year -- and parasitemia, which is shown ",
    "as geometric mean (geometric SD), consistent with the log-transform used for ",
    "parasitemia in the regression analysis.\n",
    "Antibody scores are z-standardised within dataset.",
    SUBPATENT_NOTE
  ))

tbl5_hfs <- group_tbl(HFS, vars_table4_hfs, "year") %>%
  modify_caption(paste0(
    "**Table 5b. HFS characteristics by year (infected, parasitemia > 0)**",
    "\n\n",
    "Values are median (min, max) for continuous and n (%) for categorical variables, EXCEPT ",
    "incidence metrics, which are shown as mean (SD) -- district x year values, averaged ",
    "here across all person-records for that year -- and parasitemia, which is shown ",
    "as geometric mean (geometric SD), consistent with the log-transform used for ",
    "parasitemia in the regression analysis.\n",
    "Antibody scores are z-standardised within dataset."
  ))

print(tbl5_anc)
print(tbl5_hfs)

# ============================================================
# TABLE 5c — NEW: ANC by year, but for ALL participants (infected +
# uninfected) rather than infected-only like Table 5a. Uses `ANC` (the
# full, mixed dataset) rather than `ANC_inf`.
#
# ## NOTE
## tdr_result and subpatent_infection are only meaningfully defined
## for infected participants (subpatent_infection is NA by
## construction whenever parasitemia == 0); with missing = "no" (set
## inside group_tbl()), their rows simply summarise whichever subset
## of each year's participants has a non-missing value -- i.e. the
## infected subset -- same behaviour as Table 1's combined_all, which
## already mixes infected + uninfected this same way.
# ============================================================

tbl5_anc_all <- group_tbl(ANC, vars_table5_anc_all, "year") %>%
  modify_caption(paste0(
    "**Table 5c. ANC characteristics by year (ALL participants, infected + uninfected)**",
    "\n\n",
    "Values are median (min, max) for continuous and n (%) for categorical variables, EXCEPT ",
    "incidence metrics, which are shown as mean (SD) -- district x year values, averaged ",
    "here across all person-records for that year.\n",
    "RDT result and subpatent infection are undefined for uninfected participants, so these ",
    "two rows reflect only the infected subset of each year. Parasitemia is not shown here ",
    "(unlike Table 5a) since a geometric mean is undefined for uninfected participants ",
    "(parasitemia = 0); see Table 5a for parasitemia among infected participants by year.\n",
    "Antibody scores are z-standardised within dataset.",
    SUBPATENT_NOTE
  ))

print(tbl5_anc_all)

# ============================================================
# TABLE 6a — NEW: the SAME epidemiological + antibody + incidence
# variables as Table 4a/5a, but grouped BY TRAJECTORY instead of by
# district or year. ANC only -- `trajectory` was only reported for
# ANC_raw; no HFS equivalent, so there is no Table 6b.
#
# ## NOTE: POPULATION CHOICE
## Uses ANC_inf (infected, parasitemia > 0), same as Table 4a -- for
## the same reason (tdr_result/subpatent_infection are only defined
## for infected participants, and vars_table4_anc reuses that same
## variable list wholesale, including "parasitemia" itself, which
## requires parasitemia > 0 for the geometric mean to be defined). If
## `trajectory` is actually recorded for ALL ANC participants
## (infected + uninfected) and you'd rather this table cover that
## wider population, swap `ANC_inf` below for `ANC` -- but note that
## would need "parasitemia" removed from the variable list for that
## call (or a separate vars_table6_anc without it), since
## geometric_mean(log(0)) is undefined for the uninfected rows.
#
# trajectory keeps its natural semantic factor order (already set when
# the column was built above) -- no reordering function needed here,
# same as the by-year tables.
# ============================================================

tbl6_anc <- group_tbl(ANC_inf, vars_table4_anc, "trajectory") %>%
  modify_caption(paste0(
    "**Table 6a. ANC characteristics by disease trajectory (infected, parasitemia > 0)**",
    "\n\n",
    "Values are median (min, max) for continuous and n (%) for categorical variables, EXCEPT ",
    "incidence metrics, which are shown as mean (SD) -- district x year values, averaged ",
    "here across all person-records for that trajectory group -- and parasitemia, which is ",
    "shown as geometric mean (geometric SD), consistent with the log-transform used for ",
    "parasitemia in the regression analysis.\n",
    "Antibody scores are z-standardised within dataset.",
    SUBPATENT_NOTE
  ))

print(tbl6_anc)

# ============================================================
# EXPORT ALL TABLES
#
# CHANGED: save_tbl() now accepts optional arguments -- all default
# to values that reproduce the EXACT previous behaviour, so every
# existing call below (Tables 1/1a/1b/2a/2b/3a/3b/3c) is completely
# unaffected. They're used only for the wide by-district tables
# (4a/4b), which have too many columns (13-16 districts + an Overall
# column) to render well at the previous defaults:
#
#   landscape          -- when TRUE, the .docx page is set to
#                         landscape orientation (via
#                         officer::prop_section()).
#   font_size          -- when set, applied to the WHOLE table before
#                         sizing columns. Left NULL (the flextable
#                         default, ~11pt) for every table except 4a/4b.
#   docx_page_width_in -- a FALLBACK/minimum page width, used only if
#                         the table's actual rendered width can't be
#                         measured (see ## NOTE below -- normally the
#                         measured width wins).
#   png_vwidth         -- passed to gt::gtsave() as the webshot
#                         viewport WIDTH (in pixels).
#   png_vheight        -- passed to gt::gtsave() as the webshot
#                         viewport HEIGHT (in pixels). If left NULL,
#                         estimated automatically from the table's own
#                         row count (see ## NOTE below).
#
# ## NOTE: FIX #1 -- BLANK DOCX
## The previous version guessed the docx page width from a per-column
## heuristic (0.75in/column). That guess was too narrow: a cell like
## "27,969.8 (21,240.8, 31,057.4)" needs well over 1in even at a small
## font, so flextable::autofit() produced a table substantially WIDER
## than the page we told it to use -- the most likely reason the
## resulting .docx came back blank (content rendered entirely outside
## the page's margins). Fixed by MEASURING the table's actual width
## after autofit() (flextable::flextable_dim()), and sizing the page
## to that measurement (+ a small buffer) instead of guessing.
##
## ## NOTE: FIX #2 -- PNG CUT OFF VERTICALLY
## The previous version set a custom png_vwidth but never set a
## matching vheight, so webshot2 fell back to its normal (short)
## default viewport height -- which only captured the TOP portion of
## a table this tall (30+ rows once every antigen and incidence metric
## is included), leaving everything below cut off. Fixed by estimating
## a generous vheight from the table's actual row count
## (nrow(tbl$table_body)) whenever one isn't explicitly supplied.
# ============================================================

save_tbl <- function(tbl, stem, landscape = FALSE, font_size = NULL,
                     docx_page_width_in = NULL, png_vwidth = NULL, png_vheight = NULL,
                     png_zoom = 600 / 96) {
  ft <- tbl %>% as_flex_table()
  
  if (!is.null(font_size)) {
    ft <- ft %>% flextable::fontsize(size = font_size, part = "all")
  }
  # autofit() sizes each column to its own content's natural width at
  # the current font size -- unlike fit_to_width(), it never fails
  # with a "negative font size" error, since it isn't trying to force
  # the table into a fixed total width.
  ft <- ft %>% flextable::autofit()
  
  # ADDED: measure the table's ACTUAL rendered width (in inches) after
  # autofit(), instead of trusting a guessed docx_page_width_in -- see
  # ## FIX #1 above. Falls back to docx_page_width_in (or a generic
  # 11in) only if the measurement itself fails for some reason.
  measured_width_in <- tryCatch(flextable::flextable_dim(ft)$widths, error = function(e) NA_real_)
  page_width_in <- if (!is.na(measured_width_in)) {
    max(measured_width_in + 0.6, if (!is.null(docx_page_width_in)) docx_page_width_in else 0)
  } else if (!is.null(docx_page_width_in)) {
    docx_page_width_in
  } else {
    11
  }
  
  # ADDED: the docx save is wrapped in tryCatch(). If the file is
  # currently open elsewhere (e.g. in Word), or any other save error
  # occurs, this prints a clear, actionable message and lets the rest
  # of the script continue (saving every other table's .docx/.png)
  # instead of stopping the whole run partway through.
  docx_ok <- tryCatch({
    if (landscape) {
      # FIXED (v18): officer::page_size() SWAPS width/height internally
      # when orient = "landscape" ("If the orientation is in landscape
      # mode then the length becomes the width and the width becomes
      # the length" -- see ?officer::page_size). The previous call
      # passed width = page_width_in, height = 8.27 -- which, after
      # that internal swap, produced an ACTUAL page 8.27in wide and
      # page_width_in (15-20+in) tall: a narrow, absurdly tall page,
      # with the wide district table rendered almost entirely off the
      # visible page. This is the most likely reason the district
      # tables' .docx came back blank/not visible in Word. Fixed by
      # swapping our own width/height arguments passed IN, so that
      # after officer's internal swap the ACTUAL page comes out
      # page_width_in wide x 8.27in tall, as intended.
      sect_properties <- officer::prop_section(
        page_size    = officer::page_size(orient = "landscape", width = 8.27, height = page_width_in),
        page_margins = officer::page_mar(left = 0.3, right = 0.3, top = 0.4, bottom = 0.4, gutter = 0)
      )
      ft %>% flextable::save_as_docx(path = paste0(stem, ".docx"), pr_section = sect_properties)
    } else {
      ft %>% flextable::save_as_docx(path = paste0(stem, ".docx"))
    }
    TRUE
  }, error = function(e) {
    extra <- if (grepl("is open", conditionMessage(e), ignore.case = TRUE)) {
      " -- close the file in Word, then re-run this save_tbl() call (or the whole script) to retry."
    } else ""
    message("  COULD NOT SAVE ", stem, ".docx: ", conditionMessage(e), extra)
    FALSE
  })
  
  # ADDED: png_vheight auto-estimated from the table's real row count
  # when not explicitly supplied -- see ## FIX #2 above. 60px/row plus
  # a 400px allowance for the title/caption/column-header rows is a
  # generous estimate; tune if a particular table is still cut off or
  # comes out with a lot of extra blank space at the bottom.
  if (is.null(png_vheight)) {
    n_rows_est <- tryCatch(nrow(tbl$table_body), error = function(e) 30)
    png_vheight <- max(1500, 400 + 60 * n_rows_est)
  }
  
  # ADDED: explicit render delay, passed through to webshot2::webshot().
  # webshot2's own default (0.2s) is tuned for ordinary pages -- a
  # table this large (many columns x many rows, once every antigen and
  # incidence metric is counted) can take noticeably longer to finish
  # laying out in the headless browser.
  png_delay <- max(1, 0.02 * (if (is.null(png_vwidth)) 1000 else png_vwidth / 1000))
  
  # ## NOTE: WHY png_zoom EXISTS, AND WHY THE DISTRICT TABLES USE A
  ## MUCH LOWER VALUE THAN THE DEFAULT
  ## gt::gtsave()'s final output canvas is (vwidth x zoom) by
  ## (vheight x zoom) PIXELS -- zoom is a device-pixel-ratio multiplier
  ## applied ON TOP of the viewport, not an independent setting. The
  ## default here (600/96 ~ 6.25x) makes sense for small tables (like
  ## Table 1) at webshot2's ordinary default viewport, where you need a
  ## high multiplier to get a crisp image from a small canvas.
  ##
  ## For the by-district tables, we ALREADY set a large custom
  ## vwidth/vheight to fit many columns/rows -- stacking a 6.25x
  ## multiplier on TOP of that compounds into an enormous final canvas
  ## (tens of thousands of pixels per side once ANC's larger row count,
  ## from gravidity/HIV/ITN/RDT/subpatent, pushed vheight up further
  ## than HFS's). That's the most likely reason ANC's table failed to
  ## save at all where HFS's (smaller) table at least partially
  ## rendered: the combined canvas size very plausibly exceeded what
  ## headless Chrome can allocate/render, causing webshot2 to fail
  ## outright rather than merely crop. Since the district tables' calls
  ## below pass a much lower png_zoom (2, a normal "retina" multiplier)
  ## instead of the default, the final canvas stays a reasonable size
  ## even with a large vwidth/vheight.
  gt_obj <- tbl %>% as_gt()
  gtsave_args <- list(data = gt_obj, filename = paste0(stem, ".png"),
                      expand = 10, zoom = png_zoom, vheight = png_vheight, delay = png_delay)
  if (!is.null(png_vwidth)) gtsave_args$vwidth <- png_vwidth
  
  # ADDED: the png save is now ALSO wrapped in tryCatch() (previously
  # only the docx save was) -- this is what let ANC's table fail
  # completely silently (no file, no message) while the script moved
  # on. Now any webshot2/Chrome failure here prints a clear message
  # and lets the rest of the script keep going, exactly like the docx
  # error handling above.
  png_ok <- tryCatch({
    do.call(gt::gtsave, gtsave_args)
    TRUE
  }, error = function(e) {
    message("  COULD NOT SAVE ", stem, ".png: ", conditionMessage(e),
            " -- the requested canvas (", if (!is.null(png_vwidth)) png_vwidth else "default",
            " x ", png_vheight, " px, zoom ", round(png_zoom, 2),
            ") may be too large for headless Chrome to render; try a lower png_zoom or a smaller ",
            "png_vheight/png_vwidth for this call.")
    FALSE
  })
  
  cat("  Saved:", stem,
      paste0("(", if (docx_ok) "docx" else "docx FAILED", " + ", if (png_ok) "png" else "png FAILED", ")"),
      "\n")
}

save_tbl(tbl1,           "Table1_all_participants")
save_tbl(tbl1_inf,       "Table1a_infected_epidemiological")
save_tbl(tbl1_uninf,     "Table1b_ANC_uninfected_epidemiological")
save_tbl(tbl2_inf,       "Table2a_infected_all_variables")
save_tbl(tbl2_uninf,     "Table2b_ANC_uninfected_antibodies")
save_tbl(tbl3_anc_inf,   "Table3a_ANC_infected_by_transmission")
save_tbl(tbl3_hfs,       "Table3b_HFS_infected_by_transmission")
save_tbl(tbl3_anc_uninf, "Table3c_ANC_uninfected_by_transmission")

# CHANGED: docx_page_width_in is now only a FALLBACK (used if
# flextable_dim() measurement fails) -- the actual page width is
# measured from the real table, not guessed from a per-column formula
# (see ## FIX #1 above). png_vheight is left unset so save_tbl()
# auto-estimates it from each table's real row count (see ## FIX #2).
# png_zoom = 2 (instead of the ~6.25x default) -- see the ## NOTE
# inside save_tbl() above for why stacking the default zoom on top of
# an already-large custom vwidth/vheight is what most likely caused
# ANC's table (more rows than HFS) to fail to save at all.
anc_n_districts <- dplyr::n_distinct(ANC_inf$district)
hfs_n_districts <- dplyr::n_distinct(HFS$district)

anc_district_vwidth <- max(3000, 220 * (anc_n_districts + 2))
hfs_district_vwidth <- max(3000, 220 * (hfs_n_districts + 2))

save_tbl(tbl4_anc, "Table4a_ANC_by_district",
         landscape = TRUE, font_size = 6,
         docx_page_width_in = 11, png_vwidth = anc_district_vwidth, png_zoom = 2)
save_tbl(tbl4_hfs, "Table4b_HFS_by_district",
         landscape = TRUE, font_size = 6,
         docx_page_width_in = 11, png_vwidth = hfs_district_vwidth, png_zoom = 2)

# The two by-year tables (5a/5b). Only 3-4a year columns, so no
# landscape/small-font/custom-width needed (the default portrait page
# and font are fine) -- but they share Table 4's many ROWS (same
# variable list), so a lower png_zoom is still used for the same
# reason explained in the ## NOTE inside save_tbl() above (a tall
# auto-estimated vheight at the default ~6.25x zoom could still
# compound into an oversized canvas, even with few columns).
save_tbl(tbl5_anc, "Table5a_ANC_by_year", png_zoom = 2)
save_tbl(tbl5_hfs, "Table5b_HFS_by_year", png_zoom = 2)
save_tbl(tbl5_anc_all, "Table5c_ANC_all_by_year", png_zoom = 2)

# Table 6a (by trajectory): only 3 trajectory columns + Overall, so no
# landscape/small-font/custom-width needed, same reasoning as Table 5a/5b --
# but shares Table 4/5's many ROWS, so png_zoom = 2 again for the same
# canvas-size reason explained in the ## NOTE inside save_tbl() above.
save_tbl(tbl6_anc, "Table6a_ANC_by_trajectory", png_zoom = 2)