# =============================================================================
# Merge ANC_luminex.csv (Luminex QC pipeline output: background-adjusted
# MFI, controls/background already excluded) into GenMoz Master ANC.
# Joins by nida ("Sample" in the Luminex file = "nida_sample" in master).
# CHANGED: master's join key is now 'nida_sample' (renamed to 'nida' right
# after reading, so the rest of the script is unchanged). Master's old
# 'nida' column, if present, is kept as 'nida_original'.
# Also brings in the "Plate" column and "PlatePosition".
# parasitemia: unified from TWO sources, by nida --
#   1) ANC_Luminex_parasitemia.csv (primary source)
#   2) ANC24.csv (fills in remaining gaps, mainly 2024)
# NEW: prevalence_tdr -- RDT prevalence by district x Year, computed from
# ALL master samples (before any filtering) and joined onto the final
# merged data by district + Year.
# Output: ANC_full_luminex.csv
# =============================================================================
library(dplyr)
library(readr)
library(stringr)

# --- Paths -------------------------------------------------------------------
dir_path            <- r"(G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/)"
luminex_f           <- file.path(dir_path, "ANC_luminex.csv")
master_f            <- file.path(dir_path, "GenMoz_Master_ANC.csv")
output_f            <- file.path(dir_path, "ANC_full_luminex.csv")
parasitemia_main_f  <- file.path(dir_path, "ANC_Luminex_parasitemia.csv")
parasitemia_24_f    <- file.path(dir_path, "ANC24.csv")

# --- NEW: column names used for prevalence_tdr -------------------------------
# RDT result in master: 'tdr_result', coded "Positivo" / "Negativo".
# District: 'district.factor'. Year: derived from 'date' (m/d/Y, e.g.
# "8/26/2023") in the Year/Mes/month block below.
rdt_col_candidates      <- c("tdr_result")
district_col_candidates <- c("district", "district.factor")

# RDT coding (case-insensitive, trimmed). Not all samples have a result:
# anything that is not Positivo/Negativo (blank, NA, other) is excluded, so
# the denominator per district x Year = Negativo + Positivo.
rdt_positive_values <- c("positivo")
rdt_negative_values <- c("negativo")


# --- Column name translation: pipeline names -> GenMoz Master naming --------
# The pipeline keeps analyte names exactly as exported by the Luminex
# software (spaces, dashes, slashes). GenMoz_Master_ANC.csv expects
# R-syntactic names (dots). This is an explicit lookup, not a regex,
# because the target naming is inconsistent (e.g. "S.sonnei Flex" keeps an
# internal space, but "V..cholera.OSP.Inaba" doesn't).
# Names on the LEFT = pipeline column names. Values on the RIGHT = target
# GenMoz Master column names.
antigen_name_map <- c(
  "DBL34"                  = "DBL34",
  "DBL1x2x"                = "DBL1x2x",
  "S. sonnei Flex"         = "S.sonnei Flex",
  "HlyE"                   = "HlyE",
  "DBLa"                   = "DBLa",
  "DBL5e"                  = "DBL5e",
  "DBL6e"                  = "DBL6e",
  "P1"                     = "P1",
  "P5"                     = "P5",
  "PD"                     = "PD",
  "AMA-1"                  = "AMA.1",
  "MSP1-1.19"              = "MSP1.1.19",
  "PfTRAMP"                = "PfTRAMP",
  "PfRH4"                  = "PfRH4",
  "MSP3 fl"                = "MSP3.fl",
  "PfRh2 20.30"            = "PfRh2.20.30",
  "PfRh1"                  = "PfRh1",
  "PfRh5"                  = "PfRh5",
  "GEXP18"                 = "GEXP18",
  "Sm25"                   = "Sm25",
  "MEA"                    = "MEA",
  "EBA175 III IV"          = "EBA175.III.IV",
  "EBA175 Pf2"             = "EBA175.Pf2",
  "CyrPA"                  = "CyrPA",
  "PfAARP"                 = "PfAARP",
  "EBA140 III IV"          = "EBA140.III.IV",
  "yPf39"                  = "yPf39",
  "HSP40 Ag1"              = "HSP40.Ag1",
  "CSP"                    = "CSP",
  "ETRAMP 5 Ag1"           = "ETRAMP.5.Ag1",
  "Tetanus"                = "Tetanus",
  "SARSCoV2 N"             = "SARSCoV2.N",
  "Pfs48/45"               = "Pfs48.45",
  "CtxB"                   = "CtxB",
  "IpaB"                   = "IpaB",
  "Shigella 2a"            = "Shigella.2a",
  "Shigella 3a"            = "Shigella.3a",
  "Shigella 6"             = "Shigella.6",
  "V. cholera OSP Inaba"   = "V..cholera.OSP.Inaba",
  "V. cholera OSP Ogawa"   = "V..cholera.OSP.Ogawa"
)
# NOTE: GenMoz_Master_ANC.csv also expects a "SARSCoV2.S" column, but the
# Luminex panel only has "SARSCoV2 N" (no "S" target) -- SARSCoV2.S will be
# absent/NA after this merge, same as with the old ANC_luminex.csv.

# --- Read files --------------------------------------------------------------
cat("Reading ANC_luminex.csv (QC pipeline output) ...\n")
luminex_raw <- read_csv(luminex_f, show_col_types = FALSE)

cat("Reading GenMoz_Master_ANC.csv ...\n")
master <- read_csv(master_f, show_col_types = FALSE)

# --- CHANGED: use 'nida_sample' from master as the join key -----------------
# The database changed: the ID that matches "Sample" in ANC_luminex.csv and
# 'nida' in the parasitemia files is now master$nida_sample. It is renamed
# to 'nida' here so every join/check below works unchanged. The old master
# 'nida' (if it still exists) is kept as 'nida_original' rather than dropped.
if (!"nida_sample" %in% colnames(master)) {
  stop("GenMoz_Master_ANC.csv has no 'nida_sample' column.\n  Available columns: ",
       paste(colnames(master), collapse = ", "))
}
if ("nida" %in% colnames(master)) {
  master <- master %>% rename(nida_original = nida)
}
master <- master %>% rename(nida = nida_sample)

# --- Derive 'Year' and 'month' from the 'date' column ------------------------
# master$date is in m/d/Y format (confirmed by values like "2/29/2024" --
# only valid if the first number is the month, since there's no day 29 of a
# month numbered 29).
if ("date" %in% colnames(master)) {
  parsed_date <- as.Date(master$date, format = "%m/%d/%Y")
  master <- master %>%
    mutate(
      Year  = as.integer(format(parsed_date, "%Y")),
      Mes   = as.integer(format(parsed_date, "%m")),
      month = Mes  # numeric duplicate: the downstream district-incidence
      # script treats 'Mes' as a Portuguese month NAME and
      # would fail to parse a numeric Mes. Having 'month'
      # present makes it use the numeric path instead and
      # never touch Mes as text.
    )
  n_year_na <- sum(is.na(master$Year))
  if (n_year_na > 0) {
    cat(sprintf("Warning: %d row(s) in master had a 'date' that could not be parsed as m/d/Y (Year/Mes/month set to NA).\n", n_year_na))
  }
  cat(sprintf("Derived 'Year', 'Mes' and 'month' from 'date': %d of %d rows.\n", sum(!is.na(master$Year)), nrow(master)))
} else {
  warning("No 'date' column found in GenMoz_Master_ANC.csv -- cannot derive Year/Mes/month; per-year summary will be skipped, and downstream scripts expecting these will fail.")
}

# =============================================================================
# NEW: RDT prevalence by district x Year (prevalence_tdr)
# -----------------------------------------------------------------------------
# Computed HERE, right after Year is derived and BEFORE any filtering (no
# empty-nida drop, no Luminex/parasitemia filter), so it uses ALL samples
# in the master. prevalence_tdr = n RDT-positive / n with a valid RDT
# result (positive or negative), per district and Year. It is joined onto
# the final merged data near the end of the script.
# =============================================================================
rdt_col      <- intersect(rdt_col_candidates, colnames(master))[1]
district_col <- intersect(district_col_candidates, colnames(master))[1]

if (is.na(rdt_col)) {
  stop("No RDT result column found in GenMoz_Master_ANC.csv (looked for: ",
       paste(rdt_col_candidates, collapse = ", "),
       "). Add the right name to 'rdt_col_candidates'.\n  Available columns: ",
       paste(colnames(master), collapse = ", "))
}
if (is.na(district_col)) {
  stop("No district column found in GenMoz_Master_ANC.csv (looked for: ",
       paste(district_col_candidates, collapse = ", "),
       "). Add the right name to 'district_col_candidates'.\n  Available columns: ",
       paste(colnames(master), collapse = ", "))
}
if (!"Year" %in% colnames(master)) {
  stop("No 'Year' in master (needs a 'date' column) -- cannot compute prevalence by district and year.")
}
cat(sprintf("Computing RDT prevalence by district x Year from ALL master rows (RDT column: '%s', district column: '%s') ...\n",
            rdt_col, district_col))

# Show the raw RDT values so you can check the coding is read correctly.
cat("Raw RDT values in master (before recoding):\n")
print(table(master[[rdt_col]], useNA = "ifany"))

rdt_chr <- tolower(trimws(as.character(master[[rdt_col]])))
master_rdt <- master %>%
  mutate(
    .rdt_pos = case_when(
      rdt_chr %in% rdt_positive_values ~ 1L,
      rdt_chr %in% rdt_negative_values ~ 0L,
      TRUE ~ NA_integer_
    )
  )
n_rdt_unrecognised <- sum(is.na(master_rdt$.rdt_pos) & !is.na(rdt_chr) & rdt_chr != "")
if (n_rdt_unrecognised > 0) {
  cat(sprintf("  NOTE: %d row(s) had an RDT value not recognised as positive/negative (treated as not tested): %s\n",
              n_rdt_unrecognised,
              paste(head(unique(rdt_chr[is.na(master_rdt$.rdt_pos) & !is.na(rdt_chr) & rdt_chr != ""]), 10), collapse = ", ")))
}

prevalence_tdr_tbl <- master_rdt %>%
  filter(!is.na(.rdt_pos), !is.na(Year), !is.na(.data[[district_col]])) %>%
  group_by(across(all_of(c(district_col, "Year")))) %>%
  summarise(
    n_tdr_tested   = n(),
    n_tdr_positive = sum(.rdt_pos),
    prevalence_tdr = n_tdr_positive / n_tdr_tested,
    .groups = "drop"
  )

cat("\n--- RDT prevalence by district x Year (all master samples) ---\n")
print(as.data.frame(prevalence_tdr_tbl))
rm(master_rdt, rdt_chr)

cat("Reading ANC_Luminex_parasitemia.csv (primary parasitemia source) ...\n")
parasitemia_main_raw <- read_csv(parasitemia_main_f, show_col_types = FALSE)

cat("Reading ANC24.csv (parasitemia data) ...\n")
parasitemia_24_raw <- read_csv(parasitemia_24_f, show_col_types = FALSE)

# --- Rename Sample -> nida, translate antigen column names ------------------
rename_antigen_columns <- function(df, name_map) {
  old_names <- names(name_map)
  new_names <- unname(name_map)
  idx <- match(old_names, colnames(df))
  found <- !is.na(idx)
  colnames(df)[idx[found]] <- new_names[found]
  if (any(!found)) {
    warning("These expected pipeline columns were not found (skipped): ",
            paste(old_names[!found], collapse = ", "))
  }
  df
}

luminex_raw <- luminex_raw %>% rename(nida = Sample)
luminex_raw <- rename_antigen_columns(luminex_raw, antigen_name_map)

# --- Sanity check: ANC_luminex.csv should already have controls/background
# excluded by the QC pipeline. This only warns -- it does not filter --
# so you notice if something slipped through.
control_like_pattern <- "Pf_COVID|NC|OSP|10/198|Background"
n_control_like <- sum(str_detect(as.character(luminex_raw$nida),
                                 regex(control_like_pattern, ignore_case = TRUE)),
                      na.rm = TRUE)
if (n_control_like > 0) {
  warning(sprintf(
    "%d row(s) in ANC_luminex.csv still look like controls/background (nida matches '%s'). Expected these to already be excluded by the QC pipeline -- check the export step.",
    n_control_like, control_like_pattern))
}

# --- Columns to pull from ANC_luminex.csv: nida, Plate, antigens -----------
luminex_cols <- c("nida", "Plate", "PlatePosition", unname(antigen_name_map))

# --- Validate columns --------------------------------------------------------
missing_cols <- setdiff(luminex_cols, colnames(luminex_raw))
if (length(missing_cols) > 0) {
  warning("The following requested columns were NOT found in ANC_luminex.csv and will be skipped:\n  ",
          paste(missing_cols, collapse = ", "))
  luminex_cols <- intersect(luminex_cols, colnames(luminex_raw))
}

para_main_cols_needed <- c("nida", "parasitemia")
missing_para_main <- setdiff(para_main_cols_needed, colnames(parasitemia_main_raw))
if (length(missing_para_main) > 0) {
  stop("ANC_Luminex_parasitemia.csv is missing required column(s): ", paste(missing_para_main, collapse = ", "),
       "\n  Available columns: ", paste(colnames(parasitemia_main_raw), collapse = ", "))
}

para24_cols_needed <- c("nida", "parasitemia")
missing_para24 <- setdiff(para24_cols_needed, colnames(parasitemia_24_raw))
if (length(missing_para24) > 0) {
  stop("ANC24.csv is missing required column(s): ", paste(missing_para24, collapse = ", "),
       "\n  Available columns: ", paste(colnames(parasitemia_24_raw), collapse = ", "))
}

# --- Drop rows with an empty/missing 'nida' (can't be matched or merged) ----
drop_empty_nida <- function(df, label) {
  is_blank <- is.na(df$nida) | trimws(as.character(df$nida)) == ""
  n_dropped <- sum(is_blank)
  if (n_dropped > 0) {
    cat(sprintf("  Dropping %d row(s) from %s with an empty 'nida'.\n", n_dropped, label))
  }
  df[!is_blank, , drop = FALSE]
}

cat("Removing rows with empty 'nida' ...\n")
master                <- drop_empty_nida(master, "master")
luminex_raw           <- drop_empty_nida(luminex_raw, "luminex_raw")
parasitemia_main_raw  <- drop_empty_nida(parasitemia_main_raw, "parasitemia_main_raw")
parasitemia_24_raw    <- drop_empty_nida(parasitemia_24_raw, "parasitemia_24_raw")

# --- Ensure 'nida' / 'parasitemia' are numeric everywhere -------------------
# 'Plate' is left as character -- it's a plate identifier, not a value to
# convert.
to_numeric_report <- function(x, label) {
  x_chr  <- trimws(as.character(x))
  x_num  <- suppressWarnings(as.numeric(x_chr))
  failed <- unique(x_chr[is.na(x_num) & !is.na(x_chr) & x_chr != ""])
  if (length(failed) > 0) {
    cat(sprintf("  WARNING: %d value(s) in %s could not convert to numeric (became NA). Examples: %s\n",
                length(failed), label, paste(head(failed, 10), collapse = ", ")))
  }
  x_num
}

# =============================================================================
# NEW: check_numeric_collisions()
# -----------------------------------------------------------------------------
# to_numeric_report() only catches values that FAILED to convert (became NA).
# It does NOT catch values that succeeded but two different original strings
# collapsed onto the SAME number -- e.g. "0123" and "123" both becoming 123.
# For a join key like 'nida', that's a silent-merge risk: two samples that
# were meant to stay distinct would quietly become "the same sample" in the
# left_join. This function flags exactly that case, using cat/print only
# (no warning()/stop()) so it reports without halting the script.
#
# Only run this on 'nida' (a join key). It is NOT run on 'parasitemia',
# because parasitemia is a value being merged in, not something rows are
# matched on -- a collision there has no merge consequence.
# =============================================================================
check_numeric_collisions <- function(x_chr_original, x_num, label) {
  x_chr_original <- trimws(as.character(x_chr_original))
  ok <- !is.na(x_num) & x_chr_original != ""
  if (sum(ok) == 0) return(invisible(NULL))
  
  df <- data.frame(orig = x_chr_original[ok], num = x_num[ok], stringsAsFactors = FALSE)
  df_unique_pairs <- unique(df)  # distinct (orig, num) combinations only
  
  # For each numeric value, how many distinct original strings produced it?
  collisions <- df_unique_pairs %>%
    group_by(num) %>%
    filter(n_distinct(orig) > 1) %>%
    ungroup()
  
  if (nrow(collisions) > 0) {
    n_groups <- n_distinct(collisions$num)
    cat(sprintf("  WARNING: %d numeric value(s) in %s were produced by more than one distinct original string (silent merge risk):\n",
                n_groups, label))
    print(collisions %>% arrange(num) %>% as.data.frame())
  } else {
    cat(sprintf("  OK: no numeric collisions detected in %s.\n", label))
  }
}

cat("Converting 'nida' to numeric in all files ...\n")

# Capture the ORIGINAL character values before overwriting -- the collision
# check needs to compare "what the string looked like before" against "what
# number it became after", so this capture must happen before conversion.
nida_orig_master     <- master$nida
nida_orig_luminex    <- luminex_raw$nida
nida_orig_para_main  <- parasitemia_main_raw$nida
nida_orig_para24     <- parasitemia_24_raw$nida

master$nida                  <- to_numeric_report(master$nida, "master$nida (from nida_sample)")
luminex_raw$nida              <- to_numeric_report(luminex_raw$nida, "luminex_raw$nida")
parasitemia_main_raw$nida     <- to_numeric_report(parasitemia_main_raw$nida, "parasitemia_main_raw$nida")
parasitemia_24_raw$nida       <- to_numeric_report(parasitemia_24_raw$nida, "parasitemia_24_raw$nida")

cat("Checking for silent 'nida' collisions introduced by numeric conversion ...\n")
check_numeric_collisions(nida_orig_master,    master$nida,               "master$nida (from nida_sample)")
check_numeric_collisions(nida_orig_luminex,   luminex_raw$nida,          "luminex_raw$nida")
check_numeric_collisions(nida_orig_para_main, parasitemia_main_raw$nida, "parasitemia_main_raw$nida")
check_numeric_collisions(nida_orig_para24,    parasitemia_24_raw$nida,   "parasitemia_24_raw$nida")

# These originals are only needed for the check above; drop them so they
# can't accidentally be referenced later as if they were still in sync with
# post-filtering versions of the data frames.
rm(nida_orig_master, nida_orig_luminex, nida_orig_para_main, nida_orig_para24)

cat("Converting 'parasitemia' to numeric ...\n")
if ("parasitemia" %in% names(master)) {
  master$parasitemia <- to_numeric_report(master$parasitemia, "master$parasitemia")
}
parasitemia_main_raw$parasitemia <- to_numeric_report(parasitemia_main_raw$parasitemia, "parasitemia_main_raw$parasitemia")
parasitemia_24_raw$parasitemia   <- to_numeric_report(parasitemia_24_raw$parasitemia, "parasitemia_24_raw$parasitemia")

# --- Subset Luminex to nida + Plate + target antigen columns ----------------
# If a nida appears more than once (e.g. sample re-run on a later plate),
# keep the row with the most non-NA antigen values rather than blindly the
# first one that happens to sort first. Its 'Plate' value travels with it.
antigen_cols_out <- setdiff(luminex_cols, c("nida", "Plate", "PlatePosition"))

luminex_sub <- luminex_raw %>%
  select(all_of(luminex_cols)) %>%
  mutate(.n_nonNA = rowSums(!is.na(across(all_of(antigen_cols_out))))) %>%
  arrange(nida, desc(.n_nonNA)) %>%
  distinct(nida, .keep_all = TRUE) %>%
  select(-.n_nonNA)

# --- Subset ANC_Luminex_parasitemia.csv to nida + parasitemia (renamed) -----
parasitemia_main_sub <- parasitemia_main_raw %>%
  select(nida, parasitemia_main = parasitemia) %>%
  filter(!is.na(parasitemia_main)) %>%
  distinct(nida, .keep_all = TRUE)

# --- Subset ANC24 to nida + parasitemia (renamed to avoid collision) --------
parasitemia_24_sub <- parasitemia_24_raw %>%
  select(nida, parasitemia_2024 = parasitemia) %>%
  filter(!is.na(parasitemia_2024)) %>%
  distinct(nida, .keep_all = TRUE)

# --- Merge by nida (left join: keep all master rows) -------------------------
cat("Merging Luminex data (antigens + Plate + PlatePosition) by 'nida' ...\n")
merged <- master %>%
  left_join(luminex_sub, by = "nida")

# --- Add parasitemia: unified from ANC_Luminex_parasitemia.csv (primary),
# filled where missing by ANC24.csv (mainly 2024), and master's own
# 'parasitemia' (if it happens to have one) kept as a last-resort fallback.
cat("Adding unified 'parasitemia' from ANC_Luminex_parasitemia.csv + ANC24.csv ...\n")

master_had_parasitemia <- "parasitemia" %in% names(merged)
if (master_had_parasitemia) {
  n_master_para_before <- sum(!is.na(merged$parasitemia))
  cat(sprintf("Master already had its own 'parasitemia' column: %d non-NA values (used only as a last-resort fallback).\n",
              n_master_para_before))
  merged <- merged %>% rename(parasitemia_master = parasitemia)
} else {
  merged$parasitemia_master <- NA_real_
}

merged <- merged %>%
  left_join(parasitemia_main_sub, by = "nida") %>%
  left_join(parasitemia_24_sub,   by = "nida") %>%
  mutate(
    parasitemia_source = case_when(
      !is.na(parasitemia_main)   ~ "ANC_Luminex_parasitemia.csv",
      !is.na(parasitemia_2024)   ~ "ANC24.csv",
      !is.na(parasitemia_master) ~ "master (fallback)",
      TRUE ~ NA_character_
    ),
    parasitemia = coalesce(parasitemia_main, parasitemia_2024, parasitemia_master)
  ) %>%
  select(-parasitemia_main, -parasitemia_2024, -parasitemia_master)

n_para <- sum(!is.na(merged$parasitemia))
cat("\nParasitemia source breakdown:\n")
print(merged %>% filter(!is.na(parasitemia)) %>% count(parasitemia_source, name = "n") %>% arrange(desc(n)))

# --- Report ------------------------------------------------------------------
n_master   <- nrow(master)
n_matched  <- sum(!is.na(merged[[antigen_cols_out[1]]]))
n_plate    <- sum(!is.na(merged$Plate))
cat(sprintf("Master rows            : %d\n", n_master))
cat(sprintf("Luminex rows           : %d (unique nida)\n", nrow(luminex_sub)))
cat(sprintf("Rows with Luminex match: %d\n", n_matched))
cat(sprintf("Rows with Plate filled : %d\n", n_plate))
cat(sprintf("Columns added          : %d (antigens) + Plate + PlatePosition + parasitemia\n", length(antigen_cols_out)))
cat(sprintf("Parasitemia non-NA (unified): %d\n", n_para))

# --- Keep only nida with at least Luminex antigen data OR parasitemia data ---
has_luminex_data <- rowSums(!is.na(merged[, antigen_cols_out, drop = FALSE])) > 0
has_parasitemia  <- !is.na(merged$parasitemia)

n_before_filter <- nrow(merged)
merged <- merged[has_luminex_data | has_parasitemia, , drop = FALSE]
n_after_filter <- nrow(merged)

cat(sprintf("\nKeeping only rows with Luminex or parasitemia data: %d -> %d rows (dropped %d with neither)\n",
            n_before_filter, n_after_filter, n_before_filter - n_after_filter))

# --- NEW: add prevalence_tdr by district + Year ------------------------------
# prevalence_tdr_tbl was computed from ALL master rows (see above), so every
# row here gets the prevalence of its whole district x Year, not just of
# the samples that survived the filter. prevalence_tdr_tbl has one row per
# district x Year, so this join cannot duplicate rows. Rows with a missing
# district/Year, or a district x Year with no valid RDT, get NA.
cat("\nAdding 'prevalence_tdr' (RDT prevalence by district x Year) ...\n")
if ("prevalence_tdr" %in% names(merged)) {
  warning("Master already had a 'prevalence_tdr' column -- it is replaced by the newly computed one.")
  merged <- merged %>% select(-prevalence_tdr)
}
n_rows_before_prev <- nrow(merged)
merged <- merged %>%
  left_join(prevalence_tdr_tbl %>% select(all_of(c(district_col, "Year", "prevalence_tdr"))),
            by = c(district_col, "Year"))
stopifnot(nrow(merged) == n_rows_before_prev)
cat(sprintf("Rows with prevalence_tdr filled: %d of %d\n",
            sum(!is.na(merged$prevalence_tdr)), nrow(merged)))

# --- Samples with parasitemia data, per year (if Year exists in master) -----
if ("Year" %in% names(merged)) {
  cat("\n--- Samples with parasitemia data, by Year ---\n")
  parasitemia_by_year <- merged %>%
    filter(!is.na(parasitemia)) %>%
    count(Year, name = "n_with_parasitemia") %>%
    arrange(Year)
  print(parasitemia_by_year)
} else {
  cat("\nNOTE: no 'Year' column found in the merged data -- skipping per-year summary.\n")
}

# --- district -> district.factor (name used by all downstream scripts) ------
# The new master calls it 'district'. Copy it to 'district.factor' after the
# prevalence join (which still uses 'district'), so final_cols keeps it.
if (!"district.factor" %in% names(merged)) {
  if (!district_col %in% names(merged)) stop("No district column to copy into district.factor.")
  merged$district.factor <- as.character(merged[[district_col]])
  cat("Created 'district.factor' from '", district_col, "'.\n", sep = "")
}
# --- NEW: keep only the final variables (all other columns are deleted) -----
# Order of the output follows this list. Any listed column that is not in
# 'merged' is reported (not created).
final_cols <- c(
  "date", "province", "district.factor", "us", "age", "partipant_residency",
  "study_nr", "historic_fever", "hiv_test", "hiv_result", "tdr_done",
  "tdr_result", "preg_week", "travel_date", "many_nigth", "esp_district",
  "net_sleep", "fever_nr", "sleep_net_lastnight", "net_impreg_insec", "nida",
  "Year", "Mes", "month",
  unname(antigen_name_map),
  "parasitemia_source", "parasitemia", "prevalence_tdr", "many_preg",
  # ADDED (23 Nov 2026): body temperature, needed to define measured fever
  # (>= 37.5 C). It was silently dropped by this whitelist before.
  grep("temp", names(merged), ignore.case = TRUE, value = TRUE)
)
missing_final <- setdiff(final_cols, names(merged))
if (length(missing_final) > 0) {
  warning("These final columns were NOT found in the merged data (left out): ",
          paste(missing_final, collapse = ", "))
}
dropped_final <- setdiff(names(merged), final_cols)
cat(sprintf("\nKeeping %d final columns; deleting %d others: %s\n",
            length(intersect(final_cols, names(merged))), length(dropped_final),
            paste(dropped_final, collapse = ", ")))
merged <- merged %>% select(any_of(final_cols))

# --- Save --------------------------------------------------------------------
write_csv(merged, output_f)
cat(sprintf("\nDone! Saved to:\n  %s\n", output_f))
