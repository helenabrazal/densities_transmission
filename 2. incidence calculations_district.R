# ============================================================
# DISTRICT-LEVEL INCIDENCE PIPELINE + MERGE INTO HFS & ANC
#
# Standard metrics (monthly, trimester, semestral, annual) +
# INCIDENCE SLOPE + TRAJECTORY CLASSIFICATION, computed at the
# DISTRICT level (not US / health-facility level).
#
# CHANGES FROM THE US-LEVEL VERSION:
#   - Weighted historical incidence (equal/linear/exp0.5/exp0.7)
#     REMOVED entirely.
#   - Incidence input is now an Excel file with incidence per
#     DISTRICT (not per health facility "us").
#   - All merges into HFS/ANC now key on district + year (+month),
#     not on us + district + year (+month).
#
# INCIDENCE SLOPE computed per sample:
#   For each sample collected in year Y in district D,
#   fits lm(annual_incidence ~ year) using years available
#   from 2017 up to Y-1. Requires at least 2 prior years,
#   otherwise NA.
#   Negative slope = declining transmission,
#   Positive slope = rising transmission.
#
# TRAJECTORY CLASSIFICATION (one label per district; CHANGED Nov 2026):
#   past = mean annual incidence 2017-2019; recent = mean of the 2
#   years before sampling began; cutoff 250/1,000 for both:
#     Low, stable          — recent <250 AND past <250
#     Low, previously high — recent <250 AND past >=250
#     Medium/High          — recent >=250
#
# Input:
#   * HFS_full_luminex.csv
#   * ANC_full_luminex.csv
#   * df_incidencia_distrito_2017-2025.xlsx
#     columns: Distrito, Provincia, Ano, Mes, `Monthly Cases`, N1,
#              Population, Adjusted_Monthly_Cases,
#              Monthly_Incidence_per_1000,
#              Adjusted_Monthly_Incidence_per_1000
#
# Output:
#   * HFS_Lumi_district_incidence.csv
#   * ANC_Luminex_district_incidence.csv
#   * district_trajectory_classification.csv
#   * QC_HFS_missing_from_incidence.csv
#   * QC_ANC_missing_from_incidence.csv
#
# STEPS:
#   1.  Read cleaned HFS & ANC, harmonise year/month columns
#   2.  Read + clean the district incidence Excel file
#   3.  Annual incidence by district x year
#   4.  Incidence slope, computed per (district, sample year)
#   5.  Trajectory classification per district
#   6.  Monthly table + 1/2/3-month lags
#   7.  Trimester windows + lags
#   8.  Predefined semesters (jan-jun / jul-dec)
#   9.  Build join tables (normalised district keys)
#  10.  Merge everything into HFS and into ANC
#  11.  Coverage checks
#  12.  Write outputs
#  13.  QC: district x year x month combos missing from incidence
# ============================================================

# ---------- Setup ----------
setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(stringr)
  library(lubridate)
  library(stringi)
  library(tidyr)
  library(purrr)
})

# ---------- Paths ----------
hfs_kept_file  <- "HFS_full_luminex.csv"
anc_kept_file  <- "ANC_full_luminex.csv"
inc_dist_file  <- "df_incidencia_distrito_2017-2025.xlsx"

hfs_out <- "G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/HFS_Lumi_district_incidence.csv"
anc_out <- "G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/ANC_Luminex_district_incidence.csv"

# ---------- Helpers ----------
norm_district <- function(x) {
  x %>%
    as.character() %>%
    str_squish() %>%
    str_to_lower() %>%
    stringi::stri_trans_general("Latin-ASCII")
}

# ---------- Known name corrections ----------
# Districts in HFS/ANC that don't match the incidence data because
# of a genuine spelling/naming difference (not just accents/case).
# Key = normalised name as it appears in HFS/ANC.
# Value = corrected name to use instead, matching the incidence data.
district_name_corrections <- c(
  "mandlakazi"    = "Manjacaze",
  "lalaua"        = "Lalalua",
  "nlhamankulu"   = "Nhlamakulu",
  "kamaxakene"    = "Kamaxakeni",
  "pemba"         = "Cidade de Pemba"
)

# "Angonia" is handled separately with a regex instead of an exact
# match. The source data has an encoding problem: the accented "o"
# in "Angónia" sometimes arrives as a corrupted byte (shows up as
# "Ang\xf3nia" when printed) instead of a proper UTF-8 character.
# stri_trans_general("Latin-ASCII") can fail silently on a corrupted
# byte like that, so an exact match on the "cleaned" string can miss
# it. Matching "ang" + ANY single character + "nia" catches the
# correct spelling, the accented spelling, and the corrupted-byte
# spelling all at once.
angonia_pattern <- "^ang.nia$"

apply_district_corrections <- function(x) {
  key_raw   <- x %>% as.character() %>% str_squish() %>% str_to_lower()
  key_ascii <- norm_district(x)
  
  is_angonia <- grepl(angonia_pattern, key_raw, perl = TRUE, useBytes = TRUE) |
    grepl(angonia_pattern, key_ascii, perl = TRUE)
  
  corrected <- unname(district_name_corrections[key_ascii])
  
  dplyr::case_when(
    is_angonia          ~ "Angonia",
    !is.na(corrected)   ~ corrected,
    TRUE                ~ x
  )
}

pt_months <- c(
  "janeiro","fevereiro","marco","abril","maio","junho",
  "julho","agosto","setembro","outubro","novembro","dezembro"
)

es_months <- c(
  "enero","febrero","marzo","abril","mayo","junio",
  "julio","agosto","septiembre","octubre","noviembre","diciembre"
)

month_pt_to_num <- function(x) {
  x %>%
    as.character() %>%
    str_squish() %>%
    str_to_lower() %>%
    stringi::stri_trans_general("Latin-ASCII") %>%
    match(pt_months)
}

moving_trimester_label <- function(year, month) {
  m_end   <- month
  m_mid   <- ((m_end - 1 - 1) %% 12) + 1
  m_start <- ((m_end - 1 - 2) %% 12) + 1
  paste0(
    es_months[m_start], "-",
    es_months[m_mid], "-",
    es_months[m_end], " ",
    year
  )
}

semester_from_month <- function(month) {
  dplyr::case_when(
    month %in% 1:6  ~ "jan-jun",
    month %in% 7:12 ~ "jul-dec",
    TRUE            ~ NA_character_
  )
}

semester_label_es <- function(month, year) {
  dplyr::case_when(
    month %in% 1:6  ~ paste0("enero-junio ", year),
    month %in% 7:12 ~ paste0("julio-diciembre ", year),
    TRUE            ~ NA_character_
  )
}

# ============================================================
# 1) READ CLEANED HFS & ANC
# ============================================================

HFS <- read_csv(hfs_kept_file, show_col_types = FALSE)
ANC <- read_csv(anc_kept_file, show_col_types = FALSE)

cat("HFS kept rows:", nrow(HFS), "\n")
cat("ANC kept rows:", nrow(ANC), "\n")

HFS[HFS == ""] <- NA
ANC[ANC == ""] <- NA

# Harmonise year/month — HFS
hfs_year_col <- case_when(
  "year"  %in% names(HFS) ~ "year",
  "Year"  %in% names(HFS) ~ "Year",
  TRUE                    ~ NA_character_
)
hfs_month_num_col <- case_when(
  "month" %in% names(HFS) ~ "month",
  "Month" %in% names(HFS) ~ "Month",
  TRUE                    ~ NA_character_
)
hfs_month_name_col <- if ("Mes" %in% names(HFS)) "Mes" else NA_character_

if (is.na(hfs_year_col))
  stop("No year column found in HFS.")
if (is.na(hfs_month_num_col) && is.na(hfs_month_name_col))
  stop("No month column found in HFS.")

hfs_month_values <- if (!is.na(hfs_month_num_col)) {
  suppressWarnings(as.integer(HFS[[hfs_month_num_col]]))
} else {
  month_pt_to_num(HFS[[hfs_month_name_col]])
}

HFS <- HFS %>%
  mutate(
    us              = as.character(us),
    district.factor = apply_district_corrections(district.factor),
    year            = as.integer(.data[[hfs_year_col]]),
    month           = as.integer(hfs_month_values)
  )

# Harmonise year/month — ANC
anc_year_col <- case_when(
  "year"  %in% names(ANC) ~ "year",
  "Year"  %in% names(ANC) ~ "Year",
  TRUE                    ~ NA_character_
)
anc_month_num_col <- case_when(
  "month" %in% names(ANC) ~ "month",
  "Month" %in% names(ANC) ~ "Month",
  TRUE                    ~ NA_character_
)
anc_month_name_col <- if ("Mes" %in% names(ANC)) "Mes" else NA_character_

if (is.na(anc_year_col))
  stop("No year column found in ANC.")
if (is.na(anc_month_num_col) && is.na(anc_month_name_col))
  stop("No month column found in ANC.")

anc_month_values <- if (!is.na(anc_month_num_col)) {
  suppressWarnings(as.integer(ANC[[anc_month_num_col]]))
} else {
  month_pt_to_num(ANC[[anc_month_name_col]])
}

ANC <- ANC %>%
  mutate(
    us              = as.character(us),
    district.factor = apply_district_corrections(district.factor),
    year            = as.integer(.data[[anc_year_col]]),
    month           = as.integer(anc_month_values)
  )

cat("HFS rows with missing year/month:",
    sum(is.na(HFS$year) | is.na(HFS$month)), "\n")
cat("ANC rows with missing year/month:",
    sum(is.na(ANC$year) | is.na(ANC$month)), "\n")

# ============================================================
# 2) READ + CLEAN DISTRICT INCIDENCE FILE (EXCEL)
# ============================================================

inc_dist_raw <- read_excel(inc_dist_file)

# Column names as provided: Distrito, Provincia, Ano, Mes,
# `Monthly Cases`, N1, Population, Adjusted_Monthly_Cases,
# Monthly_Incidence_per_1000, Adjusted_Monthly_Incidence_per_1000
missing_inc_cols <- setdiff(
  c("Distrito", "Provincia", "Ano", "Mes", "Population",
    "Adjusted_Monthly_Cases", "Adjusted_Monthly_Incidence_per_1000"),
  colnames(inc_dist_raw)
)
if (length(missing_inc_cols) > 0) {
  stop("District incidence file is missing required column(s): ",
       paste(missing_inc_cols, collapse = ", "))
}

inc_dist_clean <- inc_dist_raw %>%
  mutate(
    district.factor = apply_district_corrections(str_squish(as.character(Distrito))),
    province.factor = str_squish(as.character(Provincia)),
    
    Ano      = suppressWarnings(as.integer(Ano)),
    
    Mes_char = str_squish(as.character(Mes)),
    
    month_num = suppressWarnings(as.integer(Mes_char)),
    
    Mes_clean = Mes_char %>%
      str_to_lower() %>%
      stringi::stri_trans_general("Latin-ASCII") %>%
      str_squish(),
    
    Mes_clean = case_when(
      Mes_clean == "mar" ~ "marco",
      TRUE ~ Mes_clean
    ),
    
    month_num = if_else(
      is.na(month_num),
      match(Mes_clean, pt_months),
      month_num
    ),
    
    month = as.integer(month_num),
    
    Population = suppressWarnings(as.numeric(Population)),
    
    Adjusted_Monthly_Cases =
      suppressWarnings(as.numeric(Adjusted_Monthly_Cases)),
    
    Adjusted_Monthly_Incidence_per_1000 =
      suppressWarnings(as.numeric(Adjusted_Monthly_Incidence_per_1000))
    
  ) %>%
  
  filter(!is.na(Ano), !is.na(month)) %>%
  
  transmute(
    district.factor,
    province.factor,
    Ano,
    month,
    Population,
    Adjusted_Monthly_Cases,
    Adjusted_Monthly_Incidence_per_1000
  )

cat("District incidence data year range:",
    min(inc_dist_clean$Ano), "-", max(inc_dist_clean$Ano), "\n")

# ============================================================
# 3) ANNUAL INCIDENCE BY DISTRICT × YEAR
# ============================================================

pop_dist_year <- inc_dist_clean %>%
  group_by(district.factor, Ano) %>%
  summarise(pop = suppressWarnings(max(Population, na.rm = TRUE)),
            .groups = "drop")

annual_incidence_df <- inc_dist_clean %>%
  group_by(district.factor, Ano) %>%
  summarise(
    total_adj_cases = sum(Adjusted_Monthly_Cases, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(pop_dist_year, by = c("district.factor", "Ano")) %>%
  mutate(
    annual_incidence_per_1000 =
      if_else(pop > 0, (total_adj_cases / pop) * 1000, NA_real_),
    se_adj = if_else(
      pop > 0,
      sqrt(pmax(total_adj_cases, 0)) / pop * 1000,
      NA_real_
    ),
    ci_lower_adj = pmax(annual_incidence_per_1000 - 1.96 * se_adj, 0),
    ci_upper_adj = annual_incidence_per_1000 + 1.96 * se_adj
  ) %>%
  left_join(
    inc_dist_clean %>% distinct(district.factor, province.factor),
    by = "district.factor"
  )

# Annual incidence lookup (normalised district key) -- used for
# both the slope calculation and the trajectory classification
annual_lookup <- annual_incidence_df %>%
  mutate(dist_join = norm_district(district.factor)) %>%
  select(dist_join, year = Ano, annual_incidence_per_1000) %>%
  filter(!is.na(annual_incidence_per_1000))

# ============================================================
# 4) INCIDENCE SLOPE — COMPUTED PER SAMPLE
#
# For each (district, sample_year):
#   Fit lm(annual_incidence_per_1000 ~ year) on years 2017 to Y-1
#   Extract the slope coefficient (incidence per 1,000 per year)
#   Negative = declining, Positive = rising, ~0 = stable
#   Requires >= 2 prior years, otherwise NA
# ============================================================

# All unique (dist_join, sample_year) combinations in HFS + ANC
sample_years <- bind_rows(
  HFS %>% mutate(dist_join = norm_district(district.factor)) %>%
    distinct(dist_join, sample_year = year),
  ANC %>% mutate(dist_join = norm_district(district.factor)) %>%
    distinct(dist_join, sample_year = year)
) %>%
  distinct() %>%
  filter(!is.na(dist_join), !is.na(sample_year))

compute_slope_for_sample <- function(dist_key, s_year) {
  
  empty <- tibble(
    dist_join         = dist_key,
    sample_year       = s_year,
    inc_slope         = NA_real_,
    inc_slope_n_years = NA_integer_
  )
  
  hist <- annual_lookup %>%
    filter(dist_join == dist_key, year >= 2017, year < s_year) %>%
    arrange(year)   # chronological for lm
  
  n_years <- nrow(hist)
  if (n_years < 2) return(empty %>% mutate(inc_slope_n_years = as.integer(n_years)))
  
  model <- tryCatch(
    lm(annual_incidence_per_1000 ~ year, data = hist),
    error = function(e) NULL
  )
  if (is.null(model)) return(empty %>% mutate(inc_slope_n_years = as.integer(n_years)))
  
  tibble(
    dist_join         = dist_key,
    sample_year       = s_year,
    inc_slope         = tryCatch(coef(model)[["year"]], error = function(e) NA_real_),
    inc_slope_n_years = as.integer(n_years)
  )
}

cat("\nComputing incidence slope for",
    nrow(sample_years), "unique district x year combinations...\n")

slope_lookup <- map2_dfr(
  sample_years$dist_join,
  sample_years$sample_year,
  compute_slope_for_sample
)

cat("Done. Slope n_years distribution:\n")
print(table(slope_lookup$inc_slope_n_years, useNA = "ifany"))
cat("Slope summary:\n")
print(summary(slope_lookup$inc_slope))
cat("Negative slopes (declining):",
    sum(slope_lookup$inc_slope < 0, na.rm = TRUE), "\n")
cat("Positive slopes (rising):   ",
    sum(slope_lookup$inc_slope > 0, na.rm = TRUE), "\n")

slope_join <- slope_lookup %>% rename(year = sample_year)

# ============================================================
# 5) TRAJECTORY CLASSIFICATION -- ONE LABEL PER DISTRICT
#    (CHANGED Nov 2026, agreed with Helena)
#
# Two period means of annual incidence (cases/1,000) per district:
#   past   = mean over TRAJ_PAST_YEARS   (default 2017-2019)
#   recent = mean over TRAJ_RECENT_YEARS (default: the 2 years just
#            before the first sampling year in HFS + ANC, e.g.
#            2020-2021 if sampling starts in 2022)
# with the same 250/1,000 cutoff for both:
#   Low, stable           : recent <  250 and past <  250
#   Low, previously high  : recent <  250 and past >= 250
#   Medium/High           : recent >= 250 (whatever the past)
# Every sample in a district gets the same label. Only years before
# sampling began are used, and each label rests on period means, so
# one unusual year cannot flip a district.
# Districts missing either mean stay unclassified (NA).
#
# Replaces the earlier per-district x sample-year rule (Y-1 incidence
# and the maximum 2017..Y-1), which gave the same district different
# labels in different sample years.
#
# district_trajectory_classification.csv: one row per district with
# annual incidence for every year, months of data per year, both
# means, the new label, and -- for comparison -- the labels the old
# per-sample-year rule gave. Check the 2020 column: if COVID-era
# reporting made 2020 artificially low, set TRAJ_RECENT_YEARS by hand.
# ============================================================

TRAJ_CUTOFF       <- 250
TRAJ_PAST_YEARS   <- 2017:2019
TRAJ_RECENT_YEARS <- NULL      # NULL = the 2 years before the first sampling year
TRAJ_LEVELS       <- c("Low, stable", "Low, previously high", "Medium/High")

first_sample_year <- min(sample_years$sample_year, na.rm = TRUE)
if (is.null(TRAJ_RECENT_YEARS))
  TRAJ_RECENT_YEARS <- (first_sample_year - 2L):(first_sample_year - 1L)
if (length(intersect(TRAJ_PAST_YEARS, TRAJ_RECENT_YEARS)) > 0)
  stop("TRAJ_PAST_YEARS and TRAJ_RECENT_YEARS overlap -- set them by hand.")
cat("\nTrajectory: first sampling year", first_sample_year,
    "| past =", paste(range(TRAJ_PAST_YEARS), collapse = "-"),
    "| recent =", paste(range(TRAJ_RECENT_YEARS), collapse = "-"),
    "| cutoff", TRAJ_CUTOFF, "\n")

months_per_year <- inc_dist_clean %>%
  mutate(dist_join = norm_district(district.factor)) %>%
  group_by(dist_join, year = Ano) %>%
  summarise(n_months = n_distinct(month), .groups = "drop")

traj_years <- annual_lookup %>%
  left_join(months_per_year, by = c("dist_join", "year"))

# Period means must rest on complete years: flag any year in either
# period with < 12 months of data.
incomplete_period_years <- traj_years %>%
  filter(year %in% c(TRAJ_PAST_YEARS, TRAJ_RECENT_YEARS), n_months < 12)
if (nrow(incomplete_period_years) > 0)
  warning(nrow(incomplete_period_years), " district-year(s) inside the trajectory periods have ",
          "fewer than 12 months of incidence (that year's annual incidence is too low). ",
          "See n_months_* in district_trajectory_classification.csv.")

trajectory_df <- traj_years %>%
  group_by(dist_join) %>%
  summarise(
    past_n_years   = sum(year %in% TRAJ_PAST_YEARS),
    recent_n_years = sum(year %in% TRAJ_RECENT_YEARS),
    past_mean      = if (past_n_years   > 0) mean(annual_incidence_per_1000[year %in% TRAJ_PAST_YEARS])   else NA_real_,
    recent_mean    = if (recent_n_years > 0) mean(annual_incidence_per_1000[year %in% TRAJ_RECENT_YEARS]) else NA_real_,
    .groups = "drop") %>%
  mutate(
    # rounded so a mean of exactly 250 is not misclassified by floating-point error
    past_mean   = round(past_mean, 6),
    recent_mean = round(recent_mean, 6),
    trajectory = case_when(
      recent_mean <  TRAJ_CUTOFF & past_mean <  TRAJ_CUTOFF ~ "Low, stable",
      recent_mean <  TRAJ_CUTOFF & past_mean >= TRAJ_CUTOFF ~ "Low, previously high",
      recent_mean >= TRAJ_CUTOFF                            ~ "Medium/High",
      TRUE                                                  ~ NA_character_),
    trajectory = factor(trajectory, levels = TRAJ_LEVELS))

# For comparison only: what the old per-sample-year rule gave
# (incidence in Y-1 < 250, maximum 2017..Y-1 > 250)
old_rule <- sample_years %>%
  mutate(reference_year = as.integer(sample_year) - 1L) %>%
  left_join(traj_years %>% select(dist_join, reference_year = year,
                                  inc_ref = annual_incidence_per_1000),
            by = c("dist_join", "reference_year")) %>%
  rowwise() %>%
  mutate(max_ref = {
    h <- traj_years$annual_incidence_per_1000[traj_years$dist_join == dist_join &
                                                traj_years$year >= 2017 &
                                                traj_years$year <= reference_year]
    if (length(h)) max(h) else NA_real_
  }) %>%
  ungroup() %>%
  mutate(old = case_when(
    inc_ref <  250 & max_ref <= 250 ~ "Low, always low",
    inc_ref <  250 & max_ref >  250 ~ "Low, formerly high",
    inc_ref >= 250                  ~ "Medium/High",
    TRUE ~ "NA")) %>%
  arrange(dist_join, sample_year) %>%
  group_by(dist_join) %>%
  summarise(sample_years = paste(sample_year, collapse = ", "),
            old_rule_by_sample_year = paste0(sample_year, ": ", old, collapse = "; "),
            .groups = "drop")

annual_wide <- traj_years %>%
  select(dist_join, year, annual_incidence_per_1000) %>%
  mutate(annual_incidence_per_1000 = round(annual_incidence_per_1000, 1)) %>%
  pivot_wider(names_from = year, values_from = annual_incidence_per_1000,
              names_prefix = "inc_", names_sort = TRUE)
months_wide <- traj_years %>%
  select(dist_join, year, n_months) %>%
  pivot_wider(names_from = year, values_from = n_months,
              names_prefix = "n_months_", names_sort = TRUE)

district_names <- annual_incidence_df %>%
  mutate(dist_join = norm_district(district.factor)) %>%
  distinct(dist_join, district.factor, province.factor) %>%
  group_by(dist_join) %>% slice(1) %>% ungroup()

trajectory_out <- trajectory_df %>%
  left_join(district_names, by = "dist_join") %>%
  left_join(old_rule, by = "dist_join") %>%
  left_join(annual_wide, by = "dist_join") %>%
  left_join(months_wide, by = "dist_join") %>%
  mutate(in_samples = !is.na(sample_years)) %>%
  relocate(province.factor, district.factor, dist_join, in_samples, sample_years,
           trajectory, past_mean, recent_mean, past_n_years, recent_n_years,
           old_rule_by_sample_year) %>%
  arrange(desc(in_samples), trajectory, province.factor, district.factor)

cat("\nTrajectory classification, districts with samples:\n")
print(table(trajectory_out$trajectory[trajectory_out$in_samples], useNA = "ifany"))

write_csv(trajectory_out, "district_trajectory_classification.csv", na = "")
cat("Saved: district_trajectory_classification.csv\n")

# Join table: one label per district
trajectory_join <- trajectory_df %>%
  select(dist_join, trajectory)

# ============================================================
# 6) MONTHLY TABLE + LAGS
# ============================================================

monthly_base <- inc_dist_clean %>%
  group_by(district.factor, Ano, month) %>%
  summarise(
    monthly_adjusted_cases_sum = sum(Adjusted_Monthly_Cases, na.rm = TRUE),
    monthly_population_sum     = suppressWarnings(max(Population, na.rm = TRUE)),
    monthly_incidence_per_1000 = mean(Adjusted_Monthly_Incidence_per_1000, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(year = Ano) %>%
  arrange(district.factor, year, month) %>%
  group_by(district.factor) %>%
  mutate(
    monthly_incidence_per_1000_1month  = dplyr::lag(monthly_incidence_per_1000, 1),
    monthly_incidence_per_1000_2months = dplyr::lag(monthly_incidence_per_1000, 2),
    monthly_incidence_per_1000_3months = dplyr::lag(monthly_incidence_per_1000, 3)
  ) %>%
  ungroup()

# ============================================================
# 7) TRIMESTER WINDOWS + LAGS
# ============================================================

pop_year_lookup <- pop_dist_year %>% rename(year = Ano)

monthly_base <- monthly_base %>%
  left_join(pop_year_lookup, by = c("district.factor", "year")) %>%
  arrange(district.factor, year, month) %>%
  group_by(district.factor) %>%
  mutate(
    tri_cases_m0 =
      monthly_adjusted_cases_sum +
      dplyr::lag(monthly_adjusted_cases_sum, 1) +
      dplyr::lag(monthly_adjusted_cases_sum, 2),
    
    trimester_incidence_per_1000 =
      dplyr::if_else(
        pop > 0 & !is.na(tri_cases_m0),
        tri_cases_m0 / pop * 1000,
        NA_real_
      ),
    
    trimester_incidence_per_1000_1month  = dplyr::lag(trimester_incidence_per_1000, 1),
    trimester_incidence_per_1000_2months = dplyr::lag(trimester_incidence_per_1000, 2),
    trimester_incidence_per_1000_3months = dplyr::lag(trimester_incidence_per_1000, 3),
    
    seasonal_trimester =
      dplyr::if_else(
        !is.na(month) & !is.na(year),
        moving_trimester_label(year, month),
        NA_character_
      ),
    
    seasonal_trimester_1month  = dplyr::lag(seasonal_trimester, 1),
    seasonal_trimester_2months = dplyr::lag(seasonal_trimester, 2),
    seasonal_trimester_3months = dplyr::lag(seasonal_trimester, 3),
    
    tri_start_year_m = dplyr::case_when(
      month >= 3 ~ year,
      TRUE       ~ year - 1L
    ),
    tri_start_year_m1 = dplyr::lag(tri_start_year_m, 1),
    tri_start_year_m2 = dplyr::lag(tri_start_year_m, 2),
    tri_start_year_m3 = dplyr::lag(tri_start_year_m, 3)
  ) %>%
  ungroup()

monthly_by_district <- monthly_base %>%
  select(
    district.factor, year, month,
    monthly_adjusted_cases_sum, monthly_population_sum,
    monthly_incidence_per_1000,
    monthly_incidence_per_1000_1month,
    monthly_incidence_per_1000_2months,
    monthly_incidence_per_1000_3months,
    trimester_incidence_per_1000,
    trimester_incidence_per_1000_1month,
    trimester_incidence_per_1000_2months,
    trimester_incidence_per_1000_3months,
    seasonal_trimester,
    seasonal_trimester_1month,
    seasonal_trimester_2months,
    seasonal_trimester_3months,
    tri_start_year_m,
    tri_start_year_m1,
    tri_start_year_m2,
    tri_start_year_m3
  )

# ============================================================
# 8) PREDEFINED SEMESTERS (JAN-JUN / JUL-DEC)
# ============================================================

predefined_semester_df <- inc_dist_clean %>%
  mutate(predefined_semester = semester_from_month(month)) %>%
  filter(!is.na(predefined_semester)) %>%
  group_by(district.factor, Ano, predefined_semester) %>%
  summarise(
    predefined_semester_cases = sum(Adjusted_Monthly_Cases, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(pop_dist_year, by = c("district.factor", "Ano")) %>%
  mutate(
    predefined_semester_population = pop,
    predefined_semester_incidence_per_1000 =
      dplyr::if_else(
        predefined_semester_population > 0,
        predefined_semester_cases / predefined_semester_population * 1000,
        NA_real_
      ),
    predefined_semester_label = dplyr::case_when(
      predefined_semester == "jan-jun" ~ paste0("enero-junio ", Ano),
      predefined_semester == "jul-dec" ~ paste0("julio-diciembre ", Ano),
      TRUE ~ NA_character_
    ),
    predefined_semester_key = paste0(predefined_semester, "_", Ano)
  ) %>%
  select(
    district.factor, Ano,
    predefined_semester,
    predefined_semester_label,
    predefined_semester_key,
    predefined_semester_cases,
    predefined_semester_population,
    predefined_semester_incidence_per_1000
  )

# ============================================================
# 9) BUILD JOIN TABLES (normalised district key)
# ============================================================

annual_join <- annual_incidence_df %>%
  mutate(dist_join = norm_district(district.factor),
         year = as.integer(Ano)) %>%
  select(dist_join, year,
         annual_incidence_per_1000, se_adj, ci_lower_adj, ci_upper_adj)

monthly_join <- monthly_by_district %>%
  mutate(dist_join = norm_district(district.factor),
         year = as.integer(year), month = as.integer(month)) %>%
  select(dist_join, year, month,
         monthly_adjusted_cases_sum, monthly_population_sum,
         monthly_incidence_per_1000,
         monthly_incidence_per_1000_1month,
         monthly_incidence_per_1000_2months,
         monthly_incidence_per_1000_3months,
         trimester_incidence_per_1000,
         trimester_incidence_per_1000_1month,
         trimester_incidence_per_1000_2months,
         trimester_incidence_per_1000_3months,
         seasonal_trimester,
         seasonal_trimester_1month,
         seasonal_trimester_2months,
         seasonal_trimester_3months,
         tri_start_year_m,
         tri_start_year_m1,
         tri_start_year_m2,
         tri_start_year_m3)

semester_join <- predefined_semester_df %>%
  mutate(dist_join = norm_district(district.factor),
         year = as.integer(Ano)) %>%
  select(dist_join, year,
         predefined_semester,
         predefined_semester_label,
         predefined_semester_key,
         predefined_semester_cases,
         predefined_semester_population,
         predefined_semester_incidence_per_1000)

# ============================================================
# 10) MERGE ALL INTO HFS AND INTO ANC
# ============================================================

HFS_out <- HFS %>%
  mutate(
    dist_join = norm_district(district.factor),
    year      = as.integer(year),
    month     = as.integer(month),
    predefined_semester = semester_from_month(month),
    predefined_semester_label_sample = semester_label_es(month, year),
    predefined_semester_key_sample =
      dplyr::if_else(
        !is.na(predefined_semester) & !is.na(year),
        paste0(predefined_semester, "_", year),
        NA_character_
      )
  ) %>%
  left_join(annual_join,     by = c("dist_join", "year")) %>%
  left_join(monthly_join,    by = c("dist_join", "year", "month")) %>%
  left_join(semester_join,   by = c("dist_join", "year", "predefined_semester")) %>%
  left_join(slope_join,      by = c("dist_join", "year")) %>%
  left_join(trajectory_join, by = "dist_join")

ANC_out <- ANC %>%
  mutate(
    dist_join = norm_district(district.factor),
    year      = as.integer(year),
    month     = as.integer(month),
    predefined_semester = semester_from_month(month),
    predefined_semester_label_sample = semester_label_es(month, year),
    predefined_semester_key_sample =
      dplyr::if_else(
        !is.na(predefined_semester) & !is.na(year),
        paste0(predefined_semester, "_", year),
        NA_character_
      )
  ) %>%
  left_join(annual_join,     by = c("dist_join", "year")) %>%
  left_join(monthly_join,    by = c("dist_join", "year", "month")) %>%
  left_join(semester_join,   by = c("dist_join", "year", "predefined_semester")) %>%
  left_join(slope_join,      by = c("dist_join", "year")) %>%
  left_join(trajectory_join, by = "dist_join")

# ============================================================
# 11) CHECKS
# ============================================================

cat("\n--- Coverage checks ---\n")
cat("HFS rows with annual incidence:              ",
    sum(!is.na(HFS_out$annual_incidence_per_1000)), "/", nrow(HFS_out), "\n")
cat("HFS rows with inc_slope:                     ",
    sum(!is.na(HFS_out$inc_slope)), "/", nrow(HFS_out), "\n")
cat("HFS rows with trajectory:                    ",
    sum(!is.na(HFS_out$trajectory)), "/", nrow(HFS_out), "\n")
cat("ANC rows with annual incidence:              ",
    sum(!is.na(ANC_out$annual_incidence_per_1000)), "/", nrow(ANC_out), "\n")
cat("ANC rows with inc_slope:                     ",
    sum(!is.na(ANC_out$inc_slope)), "/", nrow(ANC_out), "\n")
cat("ANC rows with trajectory:                    ",
    sum(!is.na(ANC_out$trajectory)), "/", nrow(ANC_out), "\n")

cat("\nHFS inc_slope_n_years distribution:\n")
print(table(HFS_out$inc_slope_n_years, useNA = "ifany"))
cat("\nANC inc_slope_n_years distribution:\n")
print(table(ANC_out$inc_slope_n_years, useNA = "ifany"))

cat("\nHFS inc_slope summary:\n")
print(summary(HFS_out$inc_slope))
cat("\nANC inc_slope summary:\n")
print(summary(ANC_out$inc_slope))

cat("\nHFS trajectory distribution:\n")
print(table(HFS_out$trajectory, useNA = "ifany"))
cat("\nANC trajectory distribution:\n")
print(table(ANC_out$trajectory, useNA = "ifany"))

# ============================================================
# 12) WRITE OUTPUTS
# ============================================================

write.csv(ANC_out, file = anc_out, row.names = FALSE, na = "")
write.csv(HFS_out, file = hfs_out, row.names = FALSE, na = "")

cat(
  "\n Done.\n",
  "New columns added to both output files:\n",
  "  annual_incidence_per_1000  - annual incidence per 1,000, by district x year\n",
  "  se_adj / ci_lower_adj / ci_upper_adj - SE and 95% CI for annual incidence\n",
  "  monthly / trimester / semester incidence metrics (with lags), by district\n",
  "  inc_slope                  - OLS slope of annual incidence (2017 to Y-1, per year)\n",
  "  inc_slope_n_years          - number of prior years used for slope\n",
  "  trajectory                 - district transmission trajectory one label per district from past (2017-19) vs recent (2 yrs before sampling) mean incidence, 250 cutoff (Low stable / Low previously high / Medium-High)\n",
  "\n",
  "HFS output:", hfs_out, "\n",
  "ANC output:", anc_out, "\n"
)

cat("\nUnique month values in incidence:\n")
print(sort(unique(inc_dist_raw$Mes)))

cat("\nRows with missing parsed month:\n")
print(
  inc_dist_raw %>%
    mutate(
      Mes_clean = Mes %>%
        as.character() %>%
        str_to_lower() %>%
        stringi::stri_trans_general("Latin-ASCII") %>%
        str_squish()
    ) %>%
    filter(!(Mes_clean %in% pt_months))
)

# ============================================================
# 13) QC: WHICH HFS / ANC DISTRICT x YEAR x MONTH COMBINATIONS
# ARE MISSING FROM INCIDENCE?
# ============================================================

inc_keys <- inc_dist_clean %>%
  mutate(
    dist_join = norm_district(district.factor),
    year      = as.integer(Ano),
    month     = as.integer(month)
  ) %>%
  distinct(dist_join, year, month)

hfs_keys <- HFS %>%
  mutate(
    dist_join = norm_district(district.factor),
    year      = as.integer(year),
    month     = as.integer(month)
  ) %>%
  distinct(district.factor, dist_join, year, month)

anc_keys <- ANC %>%
  mutate(
    dist_join = norm_district(district.factor),
    year      = as.integer(year),
    month     = as.integer(month)
  ) %>%
  distinct(district.factor, dist_join, year, month)

hfs_missing_from_incidence <- hfs_keys %>%
  anti_join(inc_keys, by = c("dist_join", "year", "month")) %>%
  arrange(district.factor, year, month)

anc_missing_from_incidence <- anc_keys %>%
  anti_join(inc_keys, by = c("dist_join", "year", "month")) %>%
  arrange(district.factor, year, month)

cat("\n====================================")
cat("\nQC SUMMARY")
cat("\n====================================\n")
cat("\nHFS combinations missing from incidence: ", nrow(hfs_missing_from_incidence))
cat("\nANC combinations missing from incidence: ", nrow(anc_missing_from_incidence))

cat("\n\nTop HFS districts with missing incidence:\n")
print(hfs_missing_from_incidence %>% count(district.factor, sort = TRUE) %>% head(20))
cat("\nTop ANC districts with missing incidence:\n")
print(anc_missing_from_incidence %>% count(district.factor, sort = TRUE) %>% head(20))

write_csv(hfs_missing_from_incidence, "QC_HFS_missing_from_incidence.csv", na = "")
write_csv(anc_missing_from_incidence, "QC_ANC_missing_from_incidence.csv", na = "")
cat("\n\nQC files written.\n")
