# ============================================================
# FILTER HFS & ANC BY MINIMUM TOTAL OBSERVATIONS
#   - at least 10 observations per US (health facility)
#   - at least 30 observations per district
# ALSO:
#   - removes ANC rows where age < 30 AND many_preg >= 10
#       (biologically implausible age × gravidity combination)
#   - removes ANC rows where out_home == "Sim" (possible imported cases)
#   - converts empty cells to NA
#   - recodes sentinel missing values to real NA (section 3a):
#       * preg_week == 999 -> NA. 999 is the questionnaire's
#         "not recorded" code for gestational age. ONLY preg_week
#         is treated this way -- see the ## NOTE in section 3a for
#         why this must not be applied to any other column.
#       * the string spellings of missing ("no data" and variants)
#         -> NA in every character column
#       *** WHY THIS IS HERE AND NOT DOWNSTREAM: the regression
#       scripts already recode preg_week's 999 inside clean_common()
#       (pipeline_v10.20_prevalence.R, trajectory_sensitivity_*.R),
#       so the models were never affected. But that happens AFTER
#       this script writes its analysis-ready CSVs, so anything else
#       built from those CSVs -- in particular the ANC and HFS
#       characteristics tables -- still saw 999 and reported it as a
#       maximum gestational age. Recoding here means no consumer ever
#       sees it, and clean_common()'s own recode becomes harmless
#       belt-and-braces. ***
#   - normalises net_impreg_insec (ITN use): anything not exactly
#     "Sim" (including encoding-corrupted "Não" variants, and NA)
#     becomes "Nao"
#       *** REVERTED to blanket collapse: confirmed with field
#       workers that a non-response for this variable defaults to
#       "did not use a net" rather than representing genuine
#       uncertainty, so folding NA into "Nao" is the correct
#       behaviour here (unlike hiv_test, which keeps a real NA for
#       missing responses in the regression script). Raw value
#       counts confirm only three spellings occur in practice:
#       table(ANC$net_impreg_insec) -> Nao: 11, N\xe3o (corrupted
#       "Não"): 203, Sim: 4322. ***
#   - creates Season:
#       * Rainy = November to April
#       * Dry   = May to October
#   - preserves district-level incidence columns from
#     district_incidence_pipeline.R (annual_incidence_per_1000,
#     inc_slope, inc_slope_n_years, trajectory)
#   - REMOVED (this version): prevalence_tdr is NO LONGER computed
#     here. It is now computed in merge_luminex.R from ALL samples in
#     GenMoz_Master_ANC.csv (district.factor x Year, before any
#     filtering) and arrives in ANC already. This script carries it
#     through for ANC and assigns the same district x year value to
#     HFS (which has no TDR results of its own) -- see section 12.
#   - computes subpatent_infection in ALL ANC rows:
#       1 = parasitemia > 0 & TDR negative  (subpatent)
#       0 = parasitemia > 0 & TDR positive  (patent)
#       NA = parasitemia == 0 or TDR missing/invalid
#   - derives pregnancy_status from many_preg:
#       0         -> primigravidae
#       > 0       -> multigravidae
#       NA/invalid -> NA
#   - creates fever from temperature (section 3b3): >= 37.5 C = "Sim",
#     < 37.5 C = "Nao", temperature outside 35-45 C = NA
#   - writes analysis-ready outputs with real NA values
#
# CHANGES FROM THE US-LEVEL VERSION:
#   - Input/output files renamed to the district-incidence outputs.
#   - weighted_inc_* columns REMOVED (dropped upstream); replaced
#     in the "columns to verify" list with annual_incidence_per_1000
#     and trajectory.
#   - us_join is no longer produced upstream (the incidence pipeline
#     is district-level now), so this script creates it locally
#     instead of assuming it already exists. See section 7. Still
#     used for the US-level minimum-observations filter (section 9).
#
# ============================================================
# CHANGE (this version): HARMONISE HFS's bed-net-use COLUMN NAME
#
# ## NOTE: WHY THIS WAS NEEDED
## ANC's raw field for insecticide-treated net use is called
## "net_impreg_insec". HFS's raw field for the SAME underlying
## question is called "net_mosq_insecticide" -- a different name in
## the two source survey instruments for what is otherwise the same
## variable (confirmed: table(HFS_raw$net_mosq_insecticide) returns
## only "Nao"/"Sim", already clean binary values, same as ANC's).
##
## Because section 3b below only ever checked for a column literally
## named "net_impreg_insec", it silently printed "Column
## 'net_impreg_insec' not found in HFS — normalisation skipped." for
## HFS every time this script ran -- HFS's bed-net field was simply
## never touched by this pipeline at all, under either name, and
## never made it into the analysis-ready HFS output under the name
## downstream scripts (e.g. the main ANC/HFS regression pipeline)
## expect. This is what caused that pipeline's column-validation step
## to fail with "Missing required columns" once net_impreg_insec was
## added to its HFS covariate list.
##
## THE FIX: rename HFS's "net_mosq_insecticide" to "net_impreg_insec"
## immediately after reading HFS in, BEFORE section 3b runs -- so
## section 3b's existing normalisation logic (already correct, and
## already applied to ANC) now naturally also applies to HFS, and
## every downstream script sees one consistent column name regardless
## of source. No other logic needed to change.
# ============================================================
#
# ============================================================
# CHANGE (this version): CORRECT 2024 ANTIBODY MFI VALUES FOR
# APPARENT ASSAY DRIFT -- see section 3c below for the full rationale
# and mechanism.
# ============================================================
#
# RUN ORDER:
#   1. merge_luminex.R               (creates HFS_full_luminex, ANC_full_luminex;
#                                      ANC also gets prevalence_tdr from master)
#   2. district_incidence_pipeline.R (creates annual_incidence_per_1000,
#                                      inc_slope, inc_slope_n_years, trajectory)
#   3. THIS SCRIPT                   (filters rows, adds subpatent_infection,
#                                      corrects 2024 antibody MFI for assay drift)
#   4. antigen_script.R              (adds scores)
#   5. luminex_regression.R          (models)
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(stringi)
})

# ---------- Paths ----------
hfs_file <- "G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/HFS_Lumi_district_incidence.csv"
anc_file <- "G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/ANC_Luminex_district_incidence.csv"

hfs_out_analysis <- "G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/HFS_Lumi_district_incidence_clean_analysis_ready.csv"
anc_out_analysis <- "G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/ANC_Luminex_district_incidence_clean_analysis_ready.csv"

# ---------- Parameters ----------
min_us_n <- 10
min_district_n <- 30

# District-level incidence columns to verify and preserve, from
# district_incidence_pipeline.R. (Replaces the old weighted_inc_*
# list -- those columns were dropped when incidence moved to the
# district level.)
district_incidence_cols <- c(
  "annual_incidence_per_1000",  # district x year annual incidence
  "inc_slope",                  # linear slope of annual incidence (2017 to Y-1)
  "inc_slope_n_years",          # number of prior years used for slope
  "trajectory"                  # district transmission trajectory classification
)

# ---------- Helpers ----------
norm_us <- function(x) {
  x %>%
    as.character() %>%
    str_squish() %>%
    str_to_lower() %>%
    str_replace_all("\\.", "") %>%
    stringi::stri_trans_general("Latin-ASCII")
}

replace_empty_with_na <- function(df) {
  df %>%
    mutate(across(
      where(is.character),
      ~ {
        x <- str_squish(.x)
        x[x == ""] <- NA_character_
        x
      }
    ))
}

# The string spellings of "missing" that occur in these files. These
# are never a real value in a character column, so they are safe to
# blank everywhere. Kept separate from the numeric 999 rule below,
# which is deliberately NOT general -- see section 3a.
NA_STRINGS <- c("no data", "No data", "NO DATA", "NA", "N/A")

# Columns in which a numeric 999 means "not recorded".
#
# ## IMPORTANT: THIS LIST IS DELIBERATELY JUST ONE COLUMN.
## 999 is a sentinel in the gestational-age field, but an ordinary
## measurement elsewhere: a parasitaemia of 999 parasites/uL is
## unremarkable and an antibody MFI of 999 is common, so a blanket
## 999 -> NA rule would silently delete real data. Confirmed with
## Helena: preg_week only. If another questionnaire field is ever
## found to use the same code, add its name here -- do not widen the
## rule to all columns.
SENTINEL_999_COLS <- c("preg_week")

recode_sentinel_missing <- function(df, dataset_label) {
  
  # --- string sentinels, every character column ---------------------
  n_str <- 0L
  for (cl in names(df)[sapply(df, is.character)]) {
    x   <- str_squish(df[[cl]])
    hit <- !is.na(x) & x %in% NA_STRINGS
    if (any(hit)) {
      cat("  [", dataset_label, "] ", cl, ": ", sum(hit),
          " string sentinel(s) -> NA\n", sep = "")
      n_str <- n_str + sum(hit)
    }
    x[hit]    <- NA_character_
    df[[cl]]  <- x
  }
  
  # --- numeric 999, SENTINEL_999_COLS only --------------------------
  n_num <- 0L
  for (cl in intersect(SENTINEL_999_COLS, names(df))) {
    x   <- suppressWarnings(as.numeric(as.character(df[[cl]])))
    hit <- !is.na(x) & x == 999
    if (any(hit)) {
      cat("  [", dataset_label, "] ", cl, ": ", sum(hit),
          " value(s) of 999 -> NA\n", sep = "")
      n_num <- n_num + sum(hit)
    }
    x[hit]   <- NA_real_
    df[[cl]] <- x
  }
  
  cat("  [", dataset_label, "] recoded ", n_str, " string sentinel(s) and ",
      n_num, " value(s) of 999\n", sep = "")
  df
}

# Collapse everything that isn't exactly "Sim" (including
# encoding-corrupted "Não" variants, and true NA) into "Nao".
# REVERTED to this blanket-collapse behaviour: field workers confirmed
# a non-response here defaults to "did not use a net", so folding NA
# into "Nao" reflects the actual data-collection convention rather than
# obscuring genuine uncertainty. (Kept distinct from hiv_test in the
# regression script, where NA legitimately means "unknown" and is not
# collapsed into "Nao".)
normalise_sim_nao <- function(x) {
  x_chr <- str_squish(as.character(x))
  case_when(
    x_chr == "Sim" ~ "Sim",
    TRUE            ~ "Nao"
  )
}

month_to_season <- function(x) {
  x_chr <- as.character(x) %>%
    str_squish() %>%
    str_to_lower() %>%
    stringi::stri_trans_general("Latin-ASCII")
  
  month_num <- suppressWarnings(as.integer(x_chr))
  
  case_when(
    month_num %in% c(11, 12, 1, 2, 3, 4) ~ "Rainy",
    month_num %in% c(5, 6, 7, 8, 9, 10)  ~ "Dry",
    x_chr %in% c(
      "novembro","dezembro","janeiro",
      "fevereiro","marco","abril",
      "november","december","january",
      "february","march","april"
    ) ~ "Rainy",
    x_chr %in% c(
      "maio","junho","julho",
      "agosto","setembro","outubro",
      "may","june","july",
      "august","september","october"
    ) ~ "Dry",
    TRUE ~ NA_character_
  )
}

# ============================================================
# 1) READ DATABASES
# ============================================================

HFS <- read_csv(hfs_file, show_col_types = FALSE)
ANC <- read_csv(anc_file, show_col_types = FALSE)

cat("Rows read in HFS:", nrow(HFS), "\n")
cat("Rows read in ANC:", nrow(ANC), "\n")

# Exclude every HFS record with a documented negative RDT result.
# ANC is retained unchanged because its RDT-negative/qPCR-positive
# observations define the subpatent outcome used in the main analysis.
if (!"tdr_yes" %in% names(HFS))
  stop("Column 'tdr_yes' is required to exclude RDT-negative HFS records.")
hfs_rdt_negative <- str_to_lower(str_squish(as.character(HFS$tdr_yes))) == "negativo"
hfs_rdt_negative[is.na(hfs_rdt_negative)] <- FALSE
cat("HFS RDT-negative records removed:", sum(hfs_rdt_negative), "\n")
HFS <- HFS[!hfs_rdt_negative, , drop = FALSE]

# ============================================================
# 1b) HARMONISE HFS's bed-net-use COLUMN NAME -- see the ## NOTE in
# the header above for the full story. Must happen BEFORE section 3b
# (the Sim/Nao normalisation), since that section's existing logic
# already does the right thing for a column called "net_impreg_insec"
# -- it just needs that name to actually exist on the HFS side too.
# ============================================================

if ("net_mosq_insecticide" %in% names(HFS) && !"net_impreg_insec" %in% names(HFS)) {
  cat("\nRenaming HFS column 'net_mosq_insecticide' -> 'net_impreg_insec'",
      "(same variable, different name in the HFS vs ANC source instruments).\n")
  HFS <- HFS %>% rename(net_impreg_insec = net_mosq_insecticide)
} else if ("net_impreg_insec" %in% names(HFS)) {
  cat("\nHFS already has a 'net_impreg_insec' column -- no rename needed.\n")
} else {
  warning("Neither 'net_mosq_insecticide' nor 'net_impreg_insec' found in HFS -- ",
          "bed-net use will be unavailable for HFS models downstream. Check the raw ",
          "HFS column names if this is unexpected.")
}

cat("\nHFS net_impreg_insec raw distribution (after rename, before Sim/Nao normalisation):\n")
if ("net_impreg_insec" %in% names(HFS)) {
  print(table(HFS$net_impreg_insec, useNA = "ifany"))
} else {
  cat("  (column not present)\n")
}

# ============================================================
# 2) VERIFY DISTRICT INCIDENCE COLUMNS FROM PIPELINE
#    If missing, warn loudly — run district_incidence_pipeline.R first
# ============================================================

missing_inc_hfs <- setdiff(district_incidence_cols, names(HFS))
missing_inc_anc <- setdiff(district_incidence_cols, names(ANC))

if (length(missing_inc_hfs) > 0) {
  warning(
    "\nColumns MISSING from HFS (run district_incidence_pipeline.R first):\n",
    paste(missing_inc_hfs, collapse = ", ")
  )
} else {
  cat("\nDistrict incidence columns present in HFS:\n")
  for (wv in district_incidence_cols) {
    cat("  ", wv, "-> non-NA:", sum(!is.na(HFS[[wv]])), "/", nrow(HFS), "\n")
  }
}

if (length(missing_inc_anc) > 0) {
  warning(
    "\nColumns MISSING from ANC (run district_incidence_pipeline.R first):\n",
    paste(missing_inc_anc, collapse = ", ")
  )
} else {
  cat("\nDistrict incidence columns present in ANC:\n")
  for (wv in district_incidence_cols) {
    cat("  ", wv, "-> non-NA:", sum(!is.na(ANC[[wv]])), "/", nrow(ANC), "\n")
  }
}

# Quick slope summary if present
if ("inc_slope" %in% names(HFS)) {
  cat("\nHFS inc_slope summary:\n")
  print(summary(suppressWarnings(as.numeric(HFS$inc_slope))))
}
if ("inc_slope" %in% names(ANC)) {
  cat("\nANC inc_slope summary:\n")
  print(summary(suppressWarnings(as.numeric(ANC$inc_slope))))
}

# Quick trajectory distribution if present
if ("trajectory" %in% names(HFS)) {
  cat("\nHFS trajectory distribution:\n")
  print(table(HFS$trajectory, useNA = "ifany"))
}
if ("trajectory" %in% names(ANC)) {
  cat("\nANC trajectory distribution:\n")
  print(table(ANC$trajectory, useNA = "ifany"))
}

# ============================================================
# 3) CONVERT EMPTY CHARACTER CELLS TO NA
# ============================================================

HFS <- replace_empty_with_na(HFS)
ANC <- replace_empty_with_na(ANC)

# ============================================================
# 3a) RECODE SENTINEL MISSING VALUES TO REAL NA
#
# Runs straight after the empty-cell conversion above and before
# everything that reads these columns, so no later section and no
# downstream script ever sees a sentinel.
#
# ## NOTE: WHY preg_week AND NOTHING ELSE
## The questionnaire codes an unrecorded gestational age as 999.
## Supplementary Tables 5, 6 and 8 reported a maximum gestational age
## of 999 weeks because they are built from this script's output,
## where the code was still present. The regressions were never
## affected -- clean_common() in the modelling scripts already
## recodes it -- but the descriptive tables were.
##
## The rule is restricted to preg_week ON PURPOSE. 999 is a real,
## ordinary value in other numeric columns here: parasitaemia is
## measured in parasites/uL, where 999 is unremarkable, and the
## antigen MFI columns routinely contain values near 999. Applying
## this to every column, or to "all numeric columns", would delete
## genuine measurements with no warning and no way to tell afterwards.
## Add column names to SENTINEL_999_COLS if another field turns out
## to use the code; never widen it to a blanket rule.
##
## The string sentinels ("no data" and its spellings) are handled
## separately and ARE applied to every character column, where they
## cannot be a real value. clean_common() already collapsed these
## downstream, so doing it here changes nothing in the models -- it
## only makes the analysis-ready CSVs genuinely NA-clean. The row
## filters in sections 8 and 9b are unaffected, because they already
## test !is.na() alongside the literal "no data" string.
# ============================================================

cat("\n--- Sentinel missing-value recode (section 3a) ---\n")
HFS <- recode_sentinel_missing(HFS, "HFS")
ANC <- recode_sentinel_missing(ANC, "ANC")

# QC: gestational age after the recode. A maximum of 999 here means a
# column was missed. A minimum of 0 is a SEPARATE problem that this
# section does not address: 0 is not a sentinel, so it is left alone
# deliberately, and four cells of Supplementary Tables 5, 6 and 8
# report it. Decide what 0 weeks should mean before relying on those.
if ("preg_week" %in% names(ANC)) {
  pw <- suppressWarnings(as.numeric(as.character(ANC$preg_week)))
  cat("\npreg_week after recode (ANC, before row filtering):\n")
  cat("  median:",  stats::median(pw, na.rm = TRUE),
      " min:",      min(pw, na.rm = TRUE),
      " max:",      max(pw, na.rm = TRUE),
      " n:",        sum(!is.na(pw)),
      " missing:",  sum(is.na(pw)), "\n")
  cat("  values of exactly 0:", sum(pw == 0, na.rm = TRUE), "\n")
  cat("  values above 45 (implausible; should be 0):",
      sum(pw > 45, na.rm = TRUE), "\n")
}

# ============================================================
# 3b) NORMALISE net_impreg_insec (ITN use)
#     Anything not exactly "Sim" -> "Nao" (including NA/no response --
#     see normalise_sim_nao() above for why this is intentional here)
#
#     ## NOTE: this now correctly applies to HFS too, because of the
#     rename added in section 1b above -- previously this block's
#     "if ('net_impreg_insec' %in% names(HFS))" check was always
#     FALSE for HFS (the raw column existed under a different name),
#     so HFS's bed-net field silently skipped normalisation entirely
#     on every prior run.
# ============================================================

if ("net_impreg_insec" %in% names(HFS)) {
  cat("\nnet_impreg_insec (HFS) BEFORE normalisation:\n")
  print(table(HFS$net_impreg_insec, useNA = "ifany"))
  HFS <- HFS %>% mutate(net_impreg_insec = normalise_sim_nao(net_impreg_insec))
  cat("net_impreg_insec (HFS) AFTER normalisation:\n")
  print(table(HFS$net_impreg_insec, useNA = "ifany"))
} else {
  warning("Column 'net_impreg_insec' not found in HFS — normalisation skipped.")
}

if ("net_impreg_insec" %in% names(ANC)) {
  cat("\nnet_impreg_insec (ANC) BEFORE normalisation:\n")
  print(table(ANC$net_impreg_insec, useNA = "ifany"))
  ANC <- ANC %>% mutate(net_impreg_insec = normalise_sim_nao(net_impreg_insec))
  cat("net_impreg_insec (ANC) AFTER normalisation:\n")
  print(table(ANC$net_impreg_insec, useNA = "ifany"))
} else {
  warning("Column 'net_impreg_insec' not found in ANC — normalisation skipped.")
}

# ============================================================
# 3b2) NORMALISE hiv_result (ANC)  -- ADDED Nov 2026
#
# hiv_result (the HIV test RESULT) replaces hiv_test (whether a test
# was done) as the HIV covariate in the regression scripts. Nothing
# upstream cleaned it, so the models were factoring raw strings: any
# variant spelling became its own level and the reference level was
# whatever sorted first. It is recoded here to exactly two values:
#   "Negativo" / "Positivo"   (NA = no usable result)
# Negative is checked FIRST, so "Nao reactivo" is not read as reactive.
# Values that match neither pattern (e.g. "Indeterminado") become NA
# and are listed in a warning -- check that list after each run.
# hiv_test is left untouched.
# ============================================================

normalise_hiv_result <- function(x) {
  raw   <- str_squish(as.character(x))
  # invalid bytes (encoding-broken "Nao") -> "?", so "N?o reactivo" is
  # still caught by the "^n.{1,2}o" pattern below
  lower <- tolower(iconv(raw, from = "UTF-8", to = "UTF-8", sub = "?"))
  ascii <- suppressWarnings(stringi::stri_trans_general(lower, "Latin-ASCII"))
  is_neg <- grepl("negativ|^neg$|^nr$|^n.{1,2}o[ -]?(reac|reag)", ascii)
  is_pos <- !is_neg & grepl("positiv|^pos$|reac|reag", ascii)
  out <- case_when(
    is.na(raw) | raw == "" ~ NA_character_,
    is_neg                 ~ "Negativo",
    is_pos                 ~ "Positivo",
    TRUE                   ~ NA_character_
  )
  unmatched <- sort(unique(raw[!is.na(raw) & raw != "" & is.na(out)]))
  if (length(unmatched) > 0)
    warning("hiv_result value(s) not recognised as positive or negative, set to NA: ",
            paste(unmatched, collapse = " | "), call. = FALSE)
  out
}

if ("hiv_result" %in% names(ANC)) {
  cat("\nhiv_result (ANC) BEFORE normalisation:\n")
  print(table(ANC$hiv_result, useNA = "ifany"))
  ANC <- ANC %>% mutate(hiv_result = normalise_hiv_result(hiv_result))
  cat("hiv_result (ANC) AFTER normalisation:\n")
  print(table(ANC$hiv_result, useNA = "ifany"))
  if ("hiv_test" %in% names(ANC)) {
    cat("hiv_test x hiv_result (ANC) -- check that women with a result but\n",
        "hiv_test != 'Sim' (e.g. known positives not retested) look plausible:\n")
    print(table(hiv_test = ANC$hiv_test, hiv_result = ANC$hiv_result, useNA = "ifany"))
  }
} else {
  warning("Column 'hiv_result' not found in ANC -- the regression scripts need it.")
}

# ============================================================
# 3b3) FEVER FROM TEMPERATURE (ANC and HFS)  -- ADDED 23 Nov 2026
#
#   temperature >= 37.5 C -> fever = "Sim"
#   temperature  < 37.5 C -> fever = "Nao"
#   temperature outside 35-45 C, or missing -> temperature and fever NA
# 'temperature' comes from GenMoz_Master_ANC.csv; it only reaches this
# script if merge_ANC_luminex_prevalence.R keeps it in final_cols.
# ============================================================

FEVER_TEMP_THRESHOLD <- 37.5
TEMP_VALID_RANGE     <- c(35, 45)

derive_fever <- function(df, dataset_label) {
  if (!"temperature" %in% names(df)) {
    warning("Column 'temperature' not found in ", dataset_label,
            " -- fever not created. Check final_cols in the merge script.", call. = FALSE)
    return(df)
  }
  temp <- suppressWarnings(as.numeric(gsub(",", ".", as.character(df$temperature), fixed = TRUE)))
  out_of_range <- !is.na(temp) & (temp < TEMP_VALID_RANGE[1] | temp > TEMP_VALID_RANGE[2])
  cat("\n--- Fever from temperature (", dataset_label, ") ---\n", sep = "")
  cat("Temperature recorded:", sum(!is.na(temp)), "/", nrow(df), "\n")
  cat("Outside ", TEMP_VALID_RANGE[1], "-", TEMP_VALID_RANGE[2], " C (set to NA): ",
      sum(out_of_range), "\n", sep = "")
  if (any(out_of_range)) { cat("  values:"); print(table(temp[out_of_range])) }
  temp[out_of_range] <- NA_real_
  df$temperature <- temp
  df$fever <- ifelse(is.na(temp), NA_character_,
                     ifelse(temp >= FEVER_TEMP_THRESHOLD, "Sim", "Nao"))
  cat("Temperature summary after cleaning:\n"); print(summary(temp))
  cat("fever (>= ", FEVER_TEMP_THRESHOLD, " C):\n", sep = ""); print(table(df$fever, useNA = "ifany"))
  df
}

ANC <- derive_fever(ANC, "ANC")
HFS <- derive_fever(HFS, "HFS")

# ============================================================
# 3c) CORRECT 2024 ANTIBODY MFI VALUES FOR APPARENT ASSAY DRIFT
#
# ## NOTE: WHY THIS CORRECTION EXISTS, AND WHY IT IS DEFENSIBLE
## Tetanus toxoid (TT) is run on every plate as an internal control
## antigen. Unlike the malaria antigens below, TT antibody levels
## reflect childhood/routine vaccination coverage in this population
## -- they are NOT expected to track with malaria transmission
## intensity, and have no biological reason to shift meaningfully
## year to year. TT's own MFI values show an approximate 30% DROP in
## 2024 specifically, relative to 2022/2023. Since TT itself cannot
## plausibly have declined for a real biological reason, this points
## to an assay-wide technical drift specific to 2024 plates (e.g. a
## reader recalibration, a new reagent/bead lot, or bead degradation)
## rather than a genuine population-level change.
##
## This is corroborated by a second, independent signal:
## score_cumulative (built downstream in antigen_script.R, from
## long-term/cumulative-exposure antigens such as AMA-1 and MSP1-19)
## shows a comparable drop in 2024. Cumulative malaria exposure is, by
## definition, something that accumulates over years -- it has no
## plausible mechanism to fall by ~30% within a single year. Two
## independent signals pointing the same direction and magnitude --
## one a non-malaria control, one a slow-changing cumulative measure
## -- is what makes a technical (rather than biological) explanation
## the more defensible reading here, rather than the antigen values
## themselves in isolation.
##
## THE FIX: every raw antigen MFI value used downstream in
## antigen_script.R's scoring is multiplied by MFI_2024_BATCH_
## CORRECTION for 2024 rows ONLY, in both ANC and HFS. 2022/2023 rows
## are completely unaffected. TT itself is DELIBERATELY EXCLUDED from
## the correction -- it's the internal control that revealed the
## drift, not an analysis antigen, and leaving it uncorrected
## preserves the actual measured evidence for anyone re-examining this
## decision later (correcting the very column used to justify the
## correction would erase the evidence trail).
##
## ## THIS IS A CONSEQUENTIAL, MANUAL, MULTIPLICATIVE CORRECTION TO
## RAW ASSAY DATA. If the evidence behind the 30% factor is later
## refined (e.g. a more precise calibration derived from comparing
## standard curves across plate batches, rather than TT's raw
## year-over-year drop), update MFI_2024_BATCH_CORRECTION below --
## don't re-derive or apply a different correction elsewhere in the
## pipeline. This should also be stated explicitly in the manuscript's
## methods (what the correction is, the QC evidence behind it, and
## that it is a multiplicative adjustment applied uniformly to 2024
## antigen values only).
##
## ASSUMPTION FLAGGED: the internal control column is assumed to be
## named "TT" below, based on the standard Tetanus Toxoid abbreviation
## used in Luminex bead panels. If the actual column name in your raw
## file differs (e.g. "Tetanus", "TT.Ag1"), update tt_col_candidates
## below so the diagnostic print actually finds it -- this does not
## affect the correction itself, which never touches the control
## column, only the diagnostic printout confirming the drift pattern.
# ============================================================

MFI_2024_BATCH_CORRECTION <- 1.30

# Raw MFI columns this correction applies to -- every antigen actually
# used downstream in antigen_script.R's scoring (score_cumulative,
# score_recent, score_protection, score_pregnancy). TT is deliberately
# EXCLUDED -- see ## NOTE above.
antigen_mfi_cols <- c(
  "AMA.1","MSP1.1.19","GEXP18","ETRAMP.5.Ag1","HSP40.Ag1",
  "PfRH4","PfRh2.20.30","PfRh1","PfRh5","CSP",
  "EBA175.III.IV","EBA175.Pf2","EBA140.III.IV","Pfs48.45",
  "DBL34","DBL1x2x","DBLa","DBL5e","DBL6e","P1","PD"
)

# Diagnostic only (see ASSUMPTION FLAGGED above) -- tries a few likely
# raw column names for the tetanus toxoid control so its year-by-year
# pattern can be printed as corroborating evidence in the console log.
tt_col_candidates <- c("TT", "Tetanus", "TT.Ag1", "Tetanus.Toxoid")

print_tt_diagnostic <- function(df, dataset_label) {
  tt_col <- intersect(tt_col_candidates, names(df))
  if (length(tt_col) == 0) {
    cat("\n(No tetanus toxoid control column found under any of: ",
        paste(tt_col_candidates, collapse = ", "), " in ", dataset_label,
        " -- skipping TT diagnostic printout; update tt_col_candidates above ",
        "if the actual column name differs. This does not affect the correction itself.)\n", sep = "")
    return(invisible(NULL))
  }
  tt_col <- tt_col[1]
  cat("\n--- Tetanus toxoid (", tt_col, ") mean MFI by year, ", dataset_label,
      " (uncorrected -- this is the raw evidence for the drift) ---\n", sep = "")
  df %>%
    mutate(tt_num = suppressWarnings(as.numeric(as.character(.data[[tt_col]]))),
           year_chr = as.character(year)) %>%
    group_by(year_chr) %>%
    summarise(mean_tt = mean(tt_num, na.rm = TRUE), n = sum(!is.na(tt_num)), .groups = "drop") %>%
    print()
}

print_tt_diagnostic(HFS, "HFS")
print_tt_diagnostic(ANC, "ANC")

apply_2024_mfi_correction <- function(df, dataset_label) {
  cols_present <- intersect(antigen_mfi_cols, names(df))
  if (length(cols_present) == 0) {
    warning("No antigen MFI columns found in ", dataset_label, " -- 2024 correction skipped.")
    return(df)
  }
  
  df <- df %>% mutate(across(all_of(cols_present), ~ suppressWarnings(as.numeric(as.character(.x)))))
  
  is_2024 <- suppressWarnings(as.integer(as.character(df$year))) == 2024
  is_2024[is.na(is_2024)] <- FALSE
  
  cat("\n--- 2024 antibody MFI batch correction (", dataset_label, ") ---\n", sep = "")
  cat("Rows flagged as 2024:", sum(is_2024), "/", nrow(df), "\n")
  cat("Correction factor:", MFI_2024_BATCH_CORRECTION, "\n")
  cat("Columns corrected:", paste(cols_present, collapse = ", "), "\n")
  
  if (sum(is_2024) > 0) {
    before_mean <- sapply(df[is_2024, cols_present, drop = FALSE], mean, na.rm = TRUE)
    df[is_2024, cols_present] <- df[is_2024, cols_present] * MFI_2024_BATCH_CORRECTION
    after_mean <- sapply(df[is_2024, cols_present, drop = FALSE], mean, na.rm = TRUE)
    cat("Mean MFI across 2024 rows, BEFORE -> AFTER correction:\n")
    print(round(rbind(before = before_mean, after = after_mean), 1))
  } else {
    cat("(No 2024 rows found -- nothing corrected.)\n")
  }
  
  df
}

HFS <- apply_2024_mfi_correction(HFS, "HFS")
ANC <- apply_2024_mfi_correction(ANC, "ANC")

# ============================================================
# 4) CHECK REQUIRED COLUMNS
# ============================================================

required_hfs <- c("us", "Mes")
required_anc <- c("us", "Mes", "year")

missing_hfs <- setdiff(required_hfs, names(HFS))
missing_anc <- setdiff(required_anc, names(ANC))

if (length(missing_hfs) > 0)
  stop("Missing columns in HFS: ", paste(missing_hfs, collapse = ", "))
if (length(missing_anc) > 0)
  stop("Missing columns in ANC: ", paste(missing_anc, collapse = ", "))

# ============================================================
# 5) CREATE SEASON
# ============================================================

HFS <- HFS %>% mutate(Season = month_to_season(Mes))
ANC <- ANC %>% mutate(Season = month_to_season(Mes))

cat("\nSeason distribution in HFS:\n")
print(table(HFS$Season, useNA = "ifany"))
cat("\nSeason distribution in ANC:\n")
print(table(ANC$Season, useNA = "ifany"))

# ============================================================
# 6b) REMOVE IMPLAUSIBLE AGE × GRAVIDITY COMBINATIONS (ANC only)
# ============================================================

if (all(c("age", "many_preg") %in% names(ANC))) {
  
  ANC <- ANC %>%
    mutate(
      age_num       = suppressWarnings(as.numeric(as.character(age))),
      many_preg_num = suppressWarnings(as.numeric(as.character(many_preg)))
    )
  
  n_before_agegrav <- nrow(ANC)
  
  implausible_flag <- !is.na(ANC$age_num) &
    !is.na(ANC$many_preg_num) &
    ANC$age_num < 30 &
    ANC$many_preg_num >= 10
  
  cat("\n--- Implausible age × gravidity (ANC only) ---\n")
  cat("Rows flagged (age < 30 AND many_preg >= 10):", sum(implausible_flag), "\n")
  
  if (sum(implausible_flag) > 0) {
    cat("Age range in flagged rows: [",
        min(ANC$age_num[implausible_flag], na.rm = TRUE), ",",
        max(ANC$age_num[implausible_flag], na.rm = TRUE), "]\n")
    cat("many_preg range in flagged rows: [",
        min(ANC$many_preg_num[implausible_flag], na.rm = TRUE), ",",
        max(ANC$many_preg_num[implausible_flag], na.rm = TRUE), "]\n")
  }
  
  ANC <- ANC %>%
    filter(!(age_num < 30 & many_preg_num >= 10) | is.na(age_num) | is.na(many_preg_num)) %>%
    select(-age_num, -many_preg_num)
  
  cat("ANC rows removed:", n_before_agegrav - nrow(ANC), "\n")
  cat("ANC rows remaining:", nrow(ANC), "\n")
  
} else {
  missing_cols <- setdiff(c("age", "many_preg"), names(ANC))
  warning("Could not apply age × gravidity filter — column(s) missing from ANC: ",
          paste(missing_cols, collapse = ", "))
}

# ============================================================
# 6c) REMOVE POSSIBLE IMPORTED CASES (ANC only)
#
# Removes rows where out_home == "Sim" (slept outside home
# area), as these may represent imported infections that
# do not reflect local transmission intensity.
# ============================================================

if ("out_home" %in% names(ANC)) {
  n_before_import <- nrow(ANC)
  cat("\n--- Imported case filter (ANC only) ---\n")
  cat("out_home distribution before filter:\n")
  print(table(ANC$out_home, useNA = "ifany"))
  
  ANC <- ANC %>%
    filter(is.na(out_home) | str_squish(as.character(out_home)) != "Sim")
  
  cat("Rows removed (out_home == Sim):", n_before_import - nrow(ANC), "\n")
  cat("ANC rows remaining:", nrow(ANC), "\n")
} else {
  warning("Column 'out_home' not found in ANC — imported case filter skipped.")
}

# ============================================================
# 6d) DERIVE pregnancy_status FROM many_preg (ANC only)
#
#   many_preg == 0  -> "primigravidae"
#   many_preg  > 0  -> "multigravidae"
#   NA / non-numeric -> NA
# ============================================================

if ("many_preg" %in% names(ANC)) {
  
  ANC <- ANC %>%
    mutate(
      many_preg_num    = suppressWarnings(as.numeric(as.character(many_preg))),
      pregnancy_status = case_when(
        many_preg_num == 0 ~ "primigravidae",
        many_preg_num  > 0 ~ "multigravidae",
        TRUE               ~ NA_character_
      ),
      pregnancy_status = factor(pregnancy_status,
                                levels = c("primigravidae", "multigravidae"))
    ) %>%
    select(-many_preg_num)
  
  cat("\n--- pregnancy_status derived from many_preg (ANC only) ---\n")
  print(table(ANC$pregnancy_status, useNA = "ifany"))
  cat("NA (many_preg missing or non-numeric):",
      sum(is.na(ANC$pregnancy_status)), "\n")
  
} else {
  warning("Column 'many_preg' not found in ANC — pregnancy_status not created.")
}

# ============================================================
# 7) STANDARDISE US FOR COUNTING (creates us_join)
#
# us_join used to be created upstream by the incidence pipeline.
# That pipeline is district-level now and no longer produces it,
# so it's created here instead -- kept after row filtering because
# section 9 needs it to apply the minimum-observations-per-facility
# filter.
# ============================================================

HFS <- HFS %>% mutate(us_join = norm_us(us))
ANC <- ANC %>% mutate(us_join = norm_us(us))

# ============================================================
# 8) COUNT TOTAL OBSERVATIONS PER US
# ============================================================

hfs_us_counts <- HFS %>%
  filter(!is.na(us_join), us_join != "", us_join != "no data") %>%
  count(us_join, name = "n_us_total") %>%
  arrange(desc(n_us_total))

anc_us_counts <- ANC %>%
  filter(!is.na(us_join), us_join != "", us_join != "no data") %>%
  count(us_join, name = "n_us_total") %>%
  arrange(desc(n_us_total))

cat("\nUnique US in HFS before filtering:", nrow(hfs_us_counts), "\n")
cat("Unique US in ANC before filtering:", nrow(anc_us_counts), "\n")

# ============================================================
# 9) KEEP ONLY US WITH AT LEAST min_us_n OBSERVATIONS
# ============================================================

hfs_us_keep <- hfs_us_counts %>%
  filter(n_us_total >= min_us_n) %>%
  pull(us_join)

anc_us_keep <- anc_us_counts %>%
  filter(n_us_total >= min_us_n) %>%
  pull(us_join)

HFS_filtered <- HFS %>%
  filter(us_join %in% hfs_us_keep)

ANC_filtered <- ANC %>%
  filter(us_join %in% anc_us_keep)

# ============================================================
# 9b) KEEP ONLY DISTRICTS WITH AT LEAST min_district_n OBSERVATIONS
#
# Applied AFTER the US-level filter above, separately to HFS and
# to ANC (a district can pass in one dataset and fail in the other).
# Uses dist_join, which comes from district_incidence_pipeline.R.
#
# ASSUMPTION: "total observations" means total rows in that
# dataset (HFS counted separately from ANC), not HFS+ANC combined.
# Flag if you actually want the combined count instead.
# ============================================================

if (!"dist_join" %in% names(HFS_filtered))
  stop("Column 'dist_join' not found in HFS. Run district_incidence_pipeline.R first.")
if (!"dist_join" %in% names(ANC_filtered))
  stop("Column 'dist_join' not found in ANC. Run district_incidence_pipeline.R first.")

hfs_district_counts <- HFS_filtered %>%
  filter(!is.na(dist_join), dist_join != "", dist_join != "no data") %>%
  count(dist_join, name = "n_district_total") %>%
  arrange(desc(n_district_total))

anc_district_counts <- ANC_filtered %>%
  filter(!is.na(dist_join), dist_join != "", dist_join != "no data") %>%
  count(dist_join, name = "n_district_total") %>%
  arrange(desc(n_district_total))

hfs_district_keep <- hfs_district_counts %>%
  filter(n_district_total >= min_district_n) %>%
  pull(dist_join)

anc_district_keep <- anc_district_counts %>%
  filter(n_district_total >= min_district_n) %>%
  pull(dist_join)

n_before_district_filter_hfs <- nrow(HFS_filtered)
n_before_district_filter_anc <- nrow(ANC_filtered)

HFS_filtered <- HFS_filtered %>%
  filter(dist_join %in% hfs_district_keep)

ANC_filtered <- ANC_filtered %>%
  filter(dist_join %in% anc_district_keep)

hfs_removed_district <- hfs_district_counts %>% filter(n_district_total < min_district_n)
anc_removed_district <- anc_district_counts %>% filter(n_district_total < min_district_n)

cat("\n--- District-level filter (< ", min_district_n, " observations) ---\n", sep = "")
cat("HFS rows removed:", n_before_district_filter_hfs - nrow(HFS_filtered), "\n")
cat("ANC rows removed:", n_before_district_filter_anc - nrow(ANC_filtered), "\n")
cat("HFS districts removed:", nrow(hfs_removed_district), "\n")
print(hfs_removed_district)
cat("ANC districts removed:", nrow(anc_removed_district), "\n")
print(anc_removed_district)

# ============================================================
# 10) QC — FILTERING SUMMARY
# ============================================================

hfs_removed_us <- hfs_us_counts %>% filter(n_us_total < min_us_n)
anc_removed_us <- anc_us_counts %>% filter(n_us_total < min_us_n)

cat("\nHFS rows after US + district filtering:", nrow(HFS_filtered), "\n")
cat("ANC rows after US + district filtering:", nrow(ANC_filtered), "\n")
cat("\nUS removed from HFS (< ", min_us_n, " observations): ",
    nrow(hfs_removed_us), "\n", sep = "")
cat("\nUS removed from ANC (< ", min_us_n, " observations): ",
    nrow(anc_removed_us), "\n", sep = "")

cat("\nSeason distribution in filtered HFS:\n")
print(table(HFS_filtered$Season, useNA = "ifany"))
cat("\nSeason distribution in filtered ANC:\n")
print(table(ANC_filtered$Season, useNA = "ifany"))

cat("\npregnancy_status distribution after US filtering (ANC):\n")
print(table(ANC_filtered$pregnancy_status, useNA = "ifany"))

cat("\nnet_impreg_insec distribution after US filtering (HFS):\n")
print(table(HFS_filtered$net_impreg_insec, useNA = "ifany"))
cat("\nnet_impreg_insec distribution after US filtering (ANC):\n")
print(table(ANC_filtered$net_impreg_insec, useNA = "ifany"))

cat("\nHFS US removed:\n")
print(hfs_removed_us)
cat("\nANC US removed:\n")
print(anc_removed_us)

# ============================================================
# 11) VERIFY DISTRICT INCIDENCE COLUMNS STILL PRESENT AFTER FILTERING
# ============================================================

cat("\n--- District incidence coverage after row filtering ---\n")
for (wv in intersect(district_incidence_cols, names(HFS_filtered))) {
  cat("  HFS", wv, "-> non-NA:", sum(!is.na(HFS_filtered[[wv]])),
      "/", nrow(HFS_filtered), "\n")
}
for (wv in intersect(district_incidence_cols, names(ANC_filtered))) {
  cat("  ANC", wv, "-> non-NA:", sum(!is.na(ANC_filtered[[wv]])),
      "/", nrow(ANC_filtered), "\n")
}

# Slope distribution after filtering
if ("inc_slope" %in% names(HFS_filtered)) {
  cat("\nHFS inc_slope after filtering:\n")
  print(summary(suppressWarnings(as.numeric(HFS_filtered$inc_slope))))
  cat("  Negative (declining):",
      sum(suppressWarnings(as.numeric(HFS_filtered$inc_slope)) < 0, na.rm = TRUE), "\n")
  cat("  Positive (rising):   ",
      sum(suppressWarnings(as.numeric(HFS_filtered$inc_slope)) > 0, na.rm = TRUE), "\n")
}
if ("inc_slope" %in% names(ANC_filtered)) {
  cat("\nANC inc_slope after filtering:\n")
  print(summary(suppressWarnings(as.numeric(ANC_filtered$inc_slope))))
  cat("  Negative (declining):",
      sum(suppressWarnings(as.numeric(ANC_filtered$inc_slope)) < 0, na.rm = TRUE), "\n")
  cat("  Positive (rising):   ",
      sum(suppressWarnings(as.numeric(ANC_filtered$inc_slope)) > 0, na.rm = TRUE), "\n")
}

# Trajectory distribution after filtering
if ("trajectory" %in% names(HFS_filtered)) {
  cat("\nHFS trajectory after filtering:\n")
  print(table(HFS_filtered$trajectory, useNA = "ifany"))
}
if ("trajectory" %in% names(ANC_filtered)) {
  cat("\nANC trajectory after filtering:\n")
  print(table(ANC_filtered$trajectory, useNA = "ifany"))
}

# ============================================================
# 12) prevalence_tdr -- NO LONGER COMPUTED HERE; ASSIGNED TO HFS FROM ANC
#
# prevalence_tdr now comes from merge_luminex.R, computed from ALL
# samples in GenMoz_Master_ANC.csv (district.factor x Year, before any
# filtering). It is carried through ANC unchanged.
# HFS has no TDR results of its own, so it inherits ANC's value for
# the same district x year: a lookup (dist_join x year ->
# prevalence_tdr) is taken from the full ANC data (ANC, not
# ANC_filtered, so an HFS district is not left NA just because it
# failed ANC's US/district minimum-observations filters) and joined
# onto HFS_filtered.
# ============================================================

if (!"prevalence_tdr" %in% names(ANC_filtered))
  stop("Column 'prevalence_tdr' not found in ANC -- it should come from merge_luminex.R.")

cat("\nANC prevalence_tdr (from merge_luminex.R) non-NA:",
    sum(!is.na(ANC_filtered$prevalence_tdr)), "/", nrow(ANC_filtered), "\n")

prevalence_lookup <- ANC %>%
  mutate(year_int = suppressWarnings(as.integer(as.character(year)))) %>%
  filter(!is.na(dist_join), !is.na(year_int), !is.na(prevalence_tdr)) %>%
  distinct(dist_join, year_int, prevalence_tdr)

# One value per dist_join x year expected. If dist_join groups more
# than one district.factor, there would be several -- flag and keep the
# first so the join can't duplicate HFS rows.
dup_cells <- prevalence_lookup %>% count(dist_join, year_int) %>% filter(n > 1)
if (nrow(dup_cells) > 0) {
  warning(nrow(dup_cells), " dist_join x year cell(s) have more than one prevalence_tdr value ",
          "in ANC (dist_join vs district.factor mismatch?) -- keeping the first. Check:\n",
          paste(dup_cells$dist_join, dup_cells$year_int, sep = " ", collapse = "; "))
  prevalence_lookup <- prevalence_lookup %>% distinct(dist_join, year_int, .keep_all = TRUE)
}

cat("\n--- prevalence_tdr lookup for HFS (from ANC, district x year) ---\n")
cat("dist_join x year combinations:", nrow(prevalence_lookup), "\n")

if ("prevalence_tdr" %in% names(HFS_filtered))
  HFS_filtered <- HFS_filtered %>% select(-prevalence_tdr)

HFS_filtered <- HFS_filtered %>%
  mutate(year_int = suppressWarnings(as.integer(as.character(year)))) %>%
  left_join(prevalence_lookup, by = c("dist_join", "year_int")) %>%
  select(-year_int)

cat("HFS prevalence_tdr non-NA:",
    sum(!is.na(HFS_filtered$prevalence_tdr)), "/", nrow(HFS_filtered), "\n")

# ============================================================
# 13) COMPUTE subpatent_infection (ANC and HFS)
#
#   1 = parasitemia > 0 & TDR negative  (subpatent)
#   0 = parasitemia > 0 & TDR positive  (patent)
#   NA = parasitemia == 0 or TDR missing/invalid
# ============================================================

compute_subpatent <- function(df, dataset_label) {
  if (!"tdr_result" %in% names(df))
    stop("Column 'tdr_result' not found in ", dataset_label)
  if (!"parasitemia" %in% names(df))
    stop("Column 'parasitemia' not found in ", dataset_label)
  
  df <- df %>%
    mutate(
      parasitemia_num     = suppressWarnings(as.numeric(as.character(parasitemia))),
      subpatent_infection = case_when(
        parasitemia_num > 0 & tdr_result == "Negativo" ~ 1L,
        parasitemia_num > 0 & tdr_result == "Positivo" ~ 0L,
        parasitemia_num > 0                             ~ NA_integer_,
        TRUE                                            ~ NA_integer_
      )
    ) %>%
    select(-parasitemia_num)
  
  cat("\n--- subpatent_infection (", dataset_label,
      ", parasitemia > 0 rows only) ---\n")
  cat("Subpatent (1):", sum(df$subpatent_infection == 1L, na.rm = TRUE), "\n")
  cat("Patent    (0):", sum(df$subpatent_infection == 0L, na.rm = TRUE), "\n")
  cat("NA within parasitemia > 0 (TDR missing):",
      sum(is.na(df$subpatent_infection) &
            suppressWarnings(as.numeric(as.character(df$parasitemia))) > 0,
          na.rm = TRUE), "\n")
  cat("NA due to parasitemia == 0:",
      sum(suppressWarnings(as.numeric(as.character(df$parasitemia))) == 0,
          na.rm = TRUE), "\n")
  df
}

ANC_filtered <- compute_subpatent(ANC_filtered, "ANC")

# HFS does not have RDT results so subpatent_infection is not computed
# for HFS — the column is set to NA throughout.
if (!"subpatent_infection" %in% names(HFS_filtered))
  HFS_filtered$subpatent_infection <- NA_integer_

# ============================================================
# 14) WRITE ANALYSIS-READY OUTPUTS
# ============================================================

write_csv(HFS_filtered, hfs_out_analysis, na = "")
write_csv(ANC_filtered, anc_out_analysis, na = "")

# ============================================================
# 15) DONE
# ============================================================

cat(
  "\n Done.\n",
  "\nColumns preserved/added:\n",
  "  annual_incidence_per_1000 - district x year annual incidence\n",
  "  inc_slope                 - linear slope of annual incidence (2017 to Y-1), district level\n",
  "  inc_slope_n_years         - number of prior years used for slope\n",
  "  trajectory                - district transmission trajectory classification\n",
  "  us_join                   - normalised US id, created in THIS script (section 7); used only for the facility-level minimum-observations filter\n",
  "  prevalence_tdr             - from merge_luminex.R (proportion TDR+ per district x Year, all master samples); HFS gets ANC's value for the same dist_join x year\n",
  "  preg_week                  - 999 (the questionnaire's 'not recorded' code) converted to NA in section 3a; the same is NOT done for any other column -- see the ## NOTE there\n",
  "  hiv_result                 - ANC HIV test result normalised to 'Negativo' / 'Positivo' / NA (section 3b2)\n",
  "  temperature / fever        - temperature outside 35-45 C set to NA; fever = 'Sim' if >= 37.5 C, 'Nao' if < 37.5 C, NA if no valid temperature (section 3b3)\n",
  "  subpatent_infection        - 1=subpatent, 0=patent, NA=uninfected/missing (ANC only; NA throughout HFS)\n",
  "  pregnancy_status            - primigravidae (many_preg==0) / multigravidae (many_preg>0) / NA (ANC only)\n",
  "  net_impreg_insec            - normalised to 'Sim' / 'Nao' only (non-'Sim', incl. no response, collapses to 'Nao' -- confirmed with field workers). HFS's raw 'net_mosq_insecticide' column is renamed to this same name before normalisation (see section 1b) so both datasets carry one consistent column name.\n",
  "  [antigen MFI columns]      - 2024 rows multiplied by ", MFI_2024_BATCH_CORRECTION, " to correct for apparent assay drift (see section 3c) -- TT internal control left uncorrected by design.\n",
  "\nAnalysis-ready files:\n",
  "  HFS:", hfs_out_analysis, "\n",
  "  ANC:", anc_out_analysis, "\n"
)

