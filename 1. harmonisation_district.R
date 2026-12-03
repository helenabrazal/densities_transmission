# ============================================================
# IDENTIFY DISTRICTS IN HFS / ANC NOT FOUND IN INCIDENCE DATA
#
# Reads HFS_full_luminex.csv, ANC_full_luminex.csv, and the
# district incidence Excel file, normalises district names the
# same way the main pipeline does (accents removed, lowercase,
# whitespace squished), and reports which districts appear in
# HFS/ANC but have NO match at all in the incidence data --
# along with how many sample rows each one affects.
#
# Output:
#   * districts_missing_from_incidence.csv
#
# STEPS:
#   1. Read HFS, ANC, and district incidence file
#   2. Normalise district names in all three
#   3. Find HFS/ANC districts with no match in incidence
#   4. Count affected sample rows per missing district (HFS + ANC)
#   5. Print and save the result
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(stringr)
  library(stringi)
})

# ---------- Paths ----------
hfs_kept_file <- "HFS_full_luminex.csv"
anc_kept_file <- "ANC_full_luminex.csv"
inc_dist_file <- "df_incidencia_n3_distrito_mensual.xlsx"

out_file <- "districts_missing_from_incidence.csv"

# ---------- Helper ----------
# Same normalisation used in the main pipeline, so a district
# only shows up here if it truly has no match (not just a
# formatting difference in accents/case/whitespace).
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
  key_raw <- x %>% as.character() %>% str_squish() %>% str_to_lower()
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

# ============================================================
# 1) READ FILES
# ============================================================

HFS <- read_csv(hfs_kept_file, show_col_types = FALSE)
ANC <- read_csv(anc_kept_file, show_col_types = FALSE)
inc_dist_raw <- read_excel(inc_dist_file)

if (!"district.factor" %in% names(HFS)) stop("HFS is missing 'district.factor'.")
if (!"district.factor" %in% names(ANC)) stop("ANC is missing 'district.factor'.")
if (!"Distrito" %in% names(inc_dist_raw)) stop("Incidence file is missing 'Distrito'.")

# ============================================================
# 2) NORMALISE DISTRICT NAMES
# ============================================================

HFS <- HFS %>%
  mutate(district.factor = apply_district_corrections(district.factor),
         dist_join = norm_district(district.factor))

ANC <- ANC %>%
  mutate(district.factor = apply_district_corrections(district.factor),
         dist_join = norm_district(district.factor))

inc_districts <- inc_dist_raw %>%
  mutate(
    district.factor = apply_district_corrections(str_squish(as.character(Distrito))),
    dist_join = norm_district(district.factor)
  ) %>%
  distinct(dist_join) %>%
  filter(!is.na(dist_join), dist_join != "") %>%
  pull(dist_join)

# ============================================================
# 3) COUNT ROWS PER DISTRICT IN HFS + ANC (before filtering)
# ============================================================

hfs_counts <- HFS %>%
  filter(!is.na(dist_join), dist_join != "") %>%
  count(district.factor, dist_join, name = "n_hfs")

anc_counts <- ANC %>%
  filter(!is.na(dist_join), dist_join != "") %>%
  count(district.factor, dist_join, name = "n_anc")

# ============================================================
# 4) FIND DISTRICTS WITH NO MATCH IN INCIDENCE DATA
# ============================================================

all_counts <- full_join(hfs_counts, anc_counts, by = c("district.factor", "dist_join")) %>%
  mutate(
    n_hfs = coalesce(n_hfs, 0L),
    n_anc = coalesce(n_anc, 0L),
    n_total = n_hfs + n_anc
  )

missing_districts <- all_counts %>%
  filter(!(dist_join %in% inc_districts)) %>%
  arrange(desc(n_total)) %>%
  select(district.factor, n_hfs, n_anc, n_total)

# ============================================================
# 5) PRINT + SAVE
# ============================================================

cat("\n====================================")
cat("\nDISTRICTS IN HFS/ANC MISSING FROM INCIDENCE DATA")
cat("\n====================================\n")

if (nrow(missing_districts) == 0) {
  cat("None -- every district in HFS/ANC has a match in the incidence data.\n")
} else {
  print(missing_districts, n = Inf)
  cat(sprintf("\n%d district(s) with no match in incidence data, affecting %d row(s) total (%d HFS, %d ANC).\n",
              nrow(missing_districts), sum(missing_districts$n_total),
              sum(missing_districts$n_hfs), sum(missing_districts$n_anc)))
}

write_csv(missing_districts, out_file, na = "")
cat(sprintf("\nSaved: %s\n", out_file))
