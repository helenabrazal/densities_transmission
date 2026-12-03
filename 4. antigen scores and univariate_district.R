# ============================================================
# BUILD SCORES — with pre-score diagnostics
#
# PIPELINE:
#   A) READ data
#   B) DIAGNOSTIC antigen groups — ALL antibodies, used for
#      VIF and univariate regressions only. Do not edit these
#      unless you add/remove antibodies from the panel.
#   C) VIF between antibodies within each group
#   D) Univariate regressions:
#        D1) incidence metrics -> antibody outcomes
#            (ANC parasitemia=0 + HFS, separately)
#        D2) antibodies -> log_parasitemia outcome
#            (ANC parasitemia>0 + HFS, separately)
#   *** PAUSE: review CSVs, then edit section E before re-running ***
#   E) SCORE antigen groups — edit these based on diagnostics.
#      Remove redundant/collinear/non-associated antibodies here.
#   F) BUILD SCORES (log1p -> z-score -> row mean)
#      *** UPDATED: z-scores are now standardised on the POOLED
#      ANC+HFS distribution per antigen, not separately within
#      each dataset. See the note above build_scores_pooled()
#      in section F for why this matters. ***
#   G) WRITE outputs (overwrite analysis-ready files)
#
# CHANGE FROM THE US-LEVEL VERSION:
#   - Input/output files now point to the district-level
#     analysis-ready outputs from filter_and_derive_variables.R
#     (no more "_us_" in the name, and no separate "_export_no_data"
#     file since that output was dropped).
#   - inc_vars_diag column names (annual/trimester/monthly
#     incidence) are UNCHANGED -- they're computed at the district
#     level upstream now, but the column names in the merged file
#     are the same, so nothing else in this script needs to change.
#
# All diagnostic results saved to CSVs and printed to console.
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(car)
  library(broom)
})

# ============================================================
# FILES
# ============================================================

anc_file <- "ANC_Luminex_district_incidence_clean_analysis_ready.csv"
hfs_file <- "HFS_Lumi_district_incidence_clean_analysis_ready.csv"

# ============================================================
# A) READ
# ============================================================

cat("Reading...\n")
ANC_raw <- read_csv(anc_file, show_col_types = FALSE)
HFS_raw <- read_csv(hfs_file, show_col_types = FALSE)

cat("  ANC:", nrow(ANC_raw), "rows x", ncol(ANC_raw), "cols\n")
cat("  HFS:", nrow(HFS_raw), "rows x", ncol(HFS_raw), "cols\n")

# ============================================================
# B) DIAGNOSTIC ANTIGEN GROUPS
#
# These include ALL antibodies in the panel, grouped by
# biological category. Used ONLY for VIF and univariate
# regressions (sections C and D).
#
# Do NOT edit these to refine scores — edit section E instead.
# ============================================================

diag_cumulative  <- c("AMA.1", "MSP1.1.19")

diag_recent      <- c("GEXP18", "ETRAMP.5.Ag1", "HSP40.Ag1")

diag_protection  <- c(
  "PfRH4", "PfRh2.20.30", "PfRh1", "PfRh5", "CSP",
  "EBA175.III.IV", "EBA175.Pf2", "EBA140.III.IV", "Pfs48.45"
)

diag_pregnancy   <- c(
  "DBL34", "DBL1x2x", "DBLa", "DBL5e", "DBL6e", "P1", "PD"
)

diag_groups <- list(
  cumulative  = diag_cumulative,
  recent      = diag_recent,
  protection  = diag_protection,
  pregnancy   = diag_pregnancy
)

all_diag_antigens <- unique(unlist(diag_groups))

# Incidence metrics used in diagnostics (district-level now,
# same column names as before)
inc_vars_diag <- c(
  "annual_incidence_per_1000",
  "trimester_incidence_per_1000",
  "monthly_incidence_per_1000"
)

# ============================================================
# HELPERS
# ============================================================

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

prepare_numeric <- function(df, antigens) {
  ab_present  <- intersect(antigens, names(df))
  inc_present <- intersect(inc_vars_diag, names(df))
  
  for (ab in ab_present)
    df[[paste0("log1p_", ab)]] <- log1p(safe_num(df[[ab]]))
  
  for (iv in inc_present)
    df[[iv]] <- safe_num(df[[iv]])
  
  if ("parasitemia" %in% names(df)) {
    p <- safe_num(df[["parasitemia"]])
    df[["log_parasitemia"]] <- ifelse(!is.na(p) & p > 0, log(p), NA_real_)
  }
  
  df
}

# ============================================================
# C) VIF BETWEEN ANTIBODIES WITHIN EACH DIAGNOSTIC GROUP
# ============================================================

run_vif_within_group <- function(df, group_name, antigens, dataset_label) {
  
  ab_present <- intersect(antigens, names(df))
  lp_cols    <- paste0("log1p_", ab_present)
  lp_present <- intersect(lp_cols, names(df))
  
  if (length(lp_present) < 3) {
    cat("  [", dataset_label, "-", group_name, "] <3 antigens present, VIF skipped.\n")
    return(NULL)
  }
  
  df_cc <- df %>% select(all_of(lp_present)) %>% drop_na()
  
  if (nrow(df_cc) < 20) {
    cat("  [", dataset_label, "-", group_name, "] <20 complete rows, VIF skipped.\n")
    return(NULL)
  }
  
  vif_rows <- map_dfr(lp_present, function(outcome_col) {
    predictors <- setdiff(lp_present, outcome_col)
    if (length(predictors) < 2) return(NULL)
    
    f     <- as.formula(paste(outcome_col, "~", paste(predictors, collapse = " + ")))
    model <- tryCatch(lm(f, data = df_cc), error = function(e) NULL)
    if (is.null(model)) return(NULL)
    
    vif_raw <- tryCatch(car::vif(model), error = function(e) NULL)
    if (is.null(vif_raw)) return(NULL)
    
    tibble(
      dataset    = dataset_label,
      group      = group_name,
      outcome_ab = str_remove(outcome_col, "^log1p_"),
      term_ab    = str_remove(names(vif_raw), "^log1p_"),
      VIF        = as.numeric(vif_raw),
      n          = nrow(df_cc)
    )
  })
  
  vif_rows
}

run_all_vif <- function(anc_neg, hfs, diag_groups) {
  
  cat("\n", strrep("=", 60), "\n")
  cat("C) VIF BETWEEN ANTIBODIES WITHIN DIAGNOSTIC GROUPS\n")
  cat(strrep("=", 60), "\n")
  
  all_rows <- map_dfr(names(diag_groups), function(gname) {
    bind_rows(
      run_vif_within_group(anc_neg, gname, diag_groups[[gname]], "ANC_neg"),
      run_vif_within_group(hfs,     gname, diag_groups[[gname]], "HFS")
    )
  })
  
  if (is.null(all_rows) || nrow(all_rows) == 0) {
    cat("No VIF results produced.\n")
    return(invisible(NULL))
  }
  
  out <- all_rows %>%
    mutate(flag = if_else(!is.na(VIF) & VIF > 5, "***", "")) %>%
    arrange(dataset, group, outcome_ab, desc(VIF))
  
  cat("\nVIF summary (*** = VIF > 5, collinear):\n")
  out %>% mutate(VIF = round(VIF, 3)) %>%
    as.data.frame() %>% print(row.names = FALSE)
  
  write_csv(out, "diagnostics_VIF_within_groups.csv")
  cat("\nSaved: diagnostics_VIF_within_groups.csv\n")
  invisible(out)
}

# ============================================================
# D1) UNIVARIATE: incidence -> antibody outcomes
# ============================================================

run_incidence_to_ab <- function(df, dataset_label, diag_groups, inc_vars) {
  
  all_ags    <- unique(unlist(diag_groups))
  ab_present <- intersect(all_ags, names(df))
  lp_cols    <- paste0("log1p_", ab_present)
  
  ab_group_map <- tibble(
    ab    = unlist(diag_groups),
    group = rep(names(diag_groups), lengths(diag_groups))
  ) %>% filter(ab %in% ab_present)
  
  map_dfr(inc_vars, function(iv) {
    if (!iv %in% names(df)) return(NULL)
    map_dfr(lp_cols, function(lp_ab) {
      ab_name <- str_remove(lp_ab, "^log1p_")
      df_cc <- df %>%
        select(all_of(c(lp_ab, iv))) %>%
        filter(!is.na(.data[[lp_ab]]), !is.na(.data[[iv]]), is.finite(.data[[iv]]))
      if (nrow(df_cc) < 20) return(NULL)
      
      model <- tryCatch(
        lm(as.formula(paste(lp_ab, "~", iv)), data = df_cc),
        error = function(e) NULL
      )
      if (is.null(model)) return(NULL)
      
      tid <- broom::tidy(model, conf.int = TRUE) %>% filter(term == iv)
      if (nrow(tid) == 0) return(NULL)
      
      group_name <- ab_group_map %>% filter(ab == ab_name) %>%
        pull(group) %>% { if (length(.) == 0) NA_character_ else .[1] }
      
      tibble(
        dataset            = dataset_label,
        incidence_variable = iv,
        antibody           = ab_name,
        score_group        = group_name,
        n                  = nrow(df_cc),
        estimate           = tid$estimate,
        std.error          = tid$std.error,
        statistic          = tid$statistic,
        p.value            = tid$p.value,
        conf.low           = tid$conf.low,
        conf.high          = tid$conf.high,
        r_squared          = summary(model)$r.squared
      )
    })
  })
}

run_all_incidence_to_ab <- function(anc_neg, hfs, diag_groups, inc_vars) {
  
  cat("\n", strrep("=", 60), "\n")
  cat("D1) UNIVARIATE: incidence -> antibody outcomes\n")
  cat("    Datasets: ANC (parasitemia=0) + HFS (all)\n")
  cat(strrep("=", 60), "\n")
  
  results <- bind_rows(
    run_incidence_to_ab(anc_neg, "ANC_neg", diag_groups, inc_vars),
    run_incidence_to_ab(hfs,     "HFS",     diag_groups, inc_vars)
  )
  
  if (is.null(results) || nrow(results) == 0) {
    cat("No results produced.\n"); return(invisible(NULL))
  }
  
  out <- results %>%
    mutate(
      sig = case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**",
                      p.value < 0.05  ~ "*",   TRUE            ~ ""),
      across(c(estimate, std.error, statistic, conf.low, conf.high), ~ round(.x, 4)),
      p.value   = round(p.value, 4),
      r_squared = round(r_squared, 4)
    ) %>%
    arrange(dataset, incidence_variable, score_group, antibody)
  
  cat("\nResults (significant at p<0.05 flagged with *):\n")
  out %>%
    select(dataset, incidence_variable, score_group, antibody,
           n, estimate, std.error, p.value, r_squared, sig) %>%
    as.data.frame() %>% print(row.names = FALSE)
  
  write_csv(out, "diagnostics_incidence_to_antibodies.csv")
  cat("\nSaved: diagnostics_incidence_to_antibodies.csv\n")
  invisible(out)
}

# ============================================================
# D2) UNIVARIATE: antibodies -> log_parasitemia
# ============================================================

run_ab_to_parasitemia <- function(df, dataset_label, diag_groups) {
  
  if (!"log_parasitemia" %in% names(df)) {
    cat("  [", dataset_label, "] log_parasitemia not found, skipping D2.\n")
    return(NULL)
  }
  
  all_ags    <- unique(unlist(diag_groups))
  ab_present <- intersect(all_ags, names(df))
  lp_cols    <- paste0("log1p_", ab_present)
  
  ab_group_map <- tibble(
    ab    = unlist(diag_groups),
    group = rep(names(diag_groups), lengths(diag_groups))
  ) %>% filter(ab %in% ab_present)
  
  map_dfr(lp_cols, function(lp_ab) {
    ab_name <- str_remove(lp_ab, "^log1p_")
    df_cc <- df %>%
      select(all_of(c("log_parasitemia", lp_ab))) %>%
      filter(!is.na(log_parasitemia), is.finite(log_parasitemia),
             !is.na(.data[[lp_ab]]))
    if (nrow(df_cc) < 20) return(NULL)
    
    model <- tryCatch(
      lm(as.formula(paste("log_parasitemia ~", lp_ab)), data = df_cc),
      error = function(e) NULL
    )
    if (is.null(model)) return(NULL)
    
    tid <- broom::tidy(model, conf.int = TRUE) %>% filter(term == lp_ab)
    if (nrow(tid) == 0) return(NULL)
    
    group_name <- ab_group_map %>% filter(ab == ab_name) %>%
      pull(group) %>% { if (length(.) == 0) NA_character_ else .[1] }
    
    tibble(
      dataset     = dataset_label,
      antibody    = ab_name,
      score_group = group_name,
      n           = nrow(df_cc),
      estimate    = tid$estimate,
      std.error   = tid$std.error,
      statistic   = tid$statistic,
      p.value     = tid$p.value,
      conf.low    = tid$conf.low,
      conf.high   = tid$conf.high,
      r_squared   = summary(model)$r.squared
    )
  })
}

run_all_ab_to_parasitemia <- function(anc_pos, hfs, diag_groups) {
  
  cat("\n", strrep("=", 60), "\n")
  cat("D2) UNIVARIATE: antibodies -> log_parasitemia outcome\n")
  cat("    Datasets: ANC (parasitemia>0) + HFS (parasitemia>0)\n")
  cat(strrep("=", 60), "\n")
  
  results <- bind_rows(
    run_ab_to_parasitemia(anc_pos, "ANC_pos", diag_groups),
    run_ab_to_parasitemia(hfs,     "HFS",     diag_groups)
  )
  
  if (is.null(results) || nrow(results) == 0) {
    cat("No results produced.\n"); return(invisible(NULL))
  }
  
  out <- results %>%
    mutate(
      sig = case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**",
                      p.value < 0.05  ~ "*",   TRUE            ~ ""),
      across(c(estimate, std.error, statistic, conf.low, conf.high), ~ round(.x, 4)),
      p.value   = round(p.value, 4),
      r_squared = round(r_squared, 4)
    ) %>%
    arrange(dataset, score_group, antibody)
  
  cat("\nResults (significant at p<0.05 flagged with *):\n")
  out %>%
    select(dataset, score_group, antibody,
           n, estimate, std.error, p.value, r_squared, sig) %>%
    as.data.frame() %>% print(row.names = FALSE)
  
  write_csv(out, "diagnostics_antibodies_to_parasitemia.csv")
  cat("\nSaved: diagnostics_antibodies_to_parasitemia.csv\n")
  invisible(out)
}

# ============================================================
# RUN DIAGNOSTICS
# ============================================================

ANC_num <- prepare_numeric(ANC_raw, all_diag_antigens)
HFS_num <- prepare_numeric(HFS_raw, all_diag_antigens)

para_anc     <- safe_num(ANC_num$parasitemia)
ANC_neg_diag <- ANC_num %>% filter(is.na(para_anc) | para_anc == 0)
ANC_pos_diag <- ANC_num %>% filter(!is.na(para_anc) & para_anc > 0)

para_hfs     <- safe_num(HFS_num$parasitemia)
HFS_pos_diag <- HFS_num %>% filter(!is.na(para_hfs) & para_hfs > 0)

cat("\n--- Diagnostic dataset sizes ---\n")
cat("ANC_neg (parasitemia=0):", nrow(ANC_neg_diag), "\n")
cat("ANC_pos (parasitemia>0):", nrow(ANC_pos_diag), "\n")
cat("HFS all:", nrow(HFS_num), "\n")
cat("HFS parasitemia>0:", nrow(HFS_pos_diag), "\n")

run_all_vif(ANC_neg_diag, HFS_num, diag_groups)
run_all_incidence_to_ab(ANC_neg_diag, HFS_num, diag_groups, inc_vars_diag)
run_all_ab_to_parasitemia(ANC_pos_diag, HFS_pos_diag, diag_groups)

# ============================================================
# PAUSE — review diagnostics before proceeding
# ============================================================

cat("\n", strrep("=", 60), "\n")
cat("DIAGNOSTICS COMPLETE.\n")
cat("Review the three CSV files:\n")
cat("  diagnostics_VIF_within_groups.csv\n")
cat("  diagnostics_incidence_to_antibodies.csv\n")
cat("  diagnostics_antibodies_to_parasitemia.csv\n")
cat("\nThen edit section E below to refine each score,\n")
cat("removing redundant or non-associated antibodies.\n")
cat(strrep("=", 60), "\n\n")

# ============================================================
# E) SCORE ANTIGEN GROUPS
#
# Reviewed against diagnostics (VIF + univariate D1/D2) and
# biological plausibility. Reduced from the full diagnostic
# panels in section B.
#
# Each score is built independently: log1p -> z-score -> row mean.
# ============================================================

score_cumulative_abs <- c(
  "AMA.1",
  "MSP1.1.19"
)

score_recent_abs <- c(
  "GEXP18",
  "ETRAMP.5.Ag1",
  "HSP40.Ag1"
)

score_protection_abs <- c(
  "PfRh2.20.30",
  "PfRh5",
  "CSP",
  "EBA175.Pf2"
)

score_pregnancy_abs <- c(
  "DBL1x2x",
  "DBL5e",
  "DBL6e",
  "P1"
)

score_definitions <- list(
  score_cumulative  = score_cumulative_abs,
  score_recent      = score_recent_abs,
  score_protection  = score_protection_abs,
  score_pregnancy   = score_pregnancy_abs
)

cat("Score composition after editing:\n")
for (sc in names(score_definitions))
  cat(" ", sc, ":", paste(score_definitions[[sc]], collapse=", "), "\n")
cat("\n")

# ============================================================
# F) BUILD SCORES
#    log1p -> z-score -> row mean
#
# ============================================================
# UPDATED: z-scores standardised on the POOLED ANC+HFS distribution
# -----------------------------------------------------------------------------
# Previously, build_scores() computed each antigen's mean/SD
# separately WITHIN ANC and WITHIN HFS, then z-scored each dataset
# against its own mean/SD. That means a z-score of, say, 1.0 in ANC
# and a z-score of 1.0 in HFS were NOT comparable -- they were each
# "1 SD above THAT dataset's own mean", not a shared reference point.
# Any score comparison or combined regression across ANC and HFS
# would have been silently comparing two different scales.
#
# Now: for each antigen, log1p values from ANC and HFS are POOLED
# first, and the mean/SD used for z-scoring is computed on that
# pooled distribution. Both datasets are then z-scored using this
# single shared mean/SD per antigen, so a z-score of 1.0 means the
# same thing (1 SD above the combined ANC+HFS mean for that antigen)
# regardless of which dataset the row came from. The row-mean step
# (combining z-scores into each composite score) still happens
# separately per dataset, since that's just averaging already-
# comparable z-scores row by row.
# ============================================================

build_scores_pooled <- function(df_list, score_defs) {
  # df_list: named list of data frames, e.g. list(ANC = ANC_raw, HFS = HFS_raw)
  # Returns a named list of data frames in the same shape/order, with
  # score columns added.
  
  dataset_names <- names(df_list)
  
  for (score_name in names(score_defs)) {
    antigens <- score_defs[[score_name]]
    
    # Antigens actually present in ALL datasets being pooled -- an
    # antigen present in only one dataset can't be pooled/compared,
    # so it's excluded from this score's pooling (and reported).
    present_per_dataset <- lapply(df_list, function(df) intersect(antigens, names(df)))
    present_common       <- Reduce(intersect, present_per_dataset)
    
    dropped_partial <- setdiff(unique(unlist(present_per_dataset)), present_common)
    if (length(dropped_partial) > 0) {
      cat("  NOTE [", score_name, "]: antigen(s) present in only some datasets, excluded from pooled scoring: ",
          paste(dropped_partial, collapse = ", "), "\n", sep = "")
    }
    
    if (length(present_common) == 0) {
      for (nm in dataset_names) df_list[[nm]][[score_name]] <- NA_real_
      next
    }
    
    # --- log1p, computed per dataset (same transform, just applied separately) ---
    for (nm in dataset_names) {
      for (ab in present_common) {
        df_list[[nm]][[paste0(".lp_tmp_", ab)]] <-
          log1p(suppressWarnings(as.numeric(df_list[[nm]][[ab]])))
      }
    }
    
    # --- pooled mean/SD per antigen, computed ACROSS all datasets together ---
    pooled_stats <- list()
    for (ab in present_common) {
      lp_col      <- paste0(".lp_tmp_", ab)
      pooled_vals <- unlist(lapply(df_list, function(df) df[[lp_col]]))
      m <- mean(pooled_vals, na.rm = TRUE)
      s <- sd(pooled_vals,   na.rm = TRUE)
      pooled_stats[[ab]] <- c(mean = m, sd = s)
    }
    
    # --- z-score each dataset using the shared pooled mean/SD ---
    for (nm in dataset_names) {
      for (ab in present_common) {
        lp_col <- paste0(".lp_tmp_", ab)
        z_col  <- paste0(".z_tmp_", ab)
        m <- pooled_stats[[ab]]["mean"]
        s <- pooled_stats[[ab]]["sd"]
        v <- df_list[[nm]][[lp_col]]
        df_list[[nm]][[z_col]] <- if (is.na(s) || s == 0) NA_real_ else (v - m) / s
      }
    }
    
    # --- row mean of z-scores, per dataset (each dataset's own rows) ---
    z_cols <- paste0(".z_tmp_", present_common)
    for (nm in dataset_names) {
      z_mat     <- as.matrix(df_list[[nm]][, z_cols, drop = FALSE])
      row_means <- rowMeans(z_mat, na.rm = TRUE)
      df_list[[nm]][[score_name]] <- ifelse(is.nan(row_means), NA_real_, row_means)
    }
    
    # --- clean up temp columns ---
    lp_cols <- paste0(".lp_tmp_", present_common)
    for (nm in dataset_names) {
      df_list[[nm]] <- df_list[[nm]][, !names(df_list[[nm]]) %in% c(lp_cols, z_cols), drop = FALSE]
    }
  }
  
  df_list
}

cat("Building scores (pooled ANC+HFS standardisation)...\n")
scored <- build_scores_pooled(list(ANC = ANC_raw, HFS = HFS_raw), score_definitions)
ANC_out <- scored$ANC
HFS_out <- scored$HFS

stopifnot(
  "ANC row count changed." = nrow(ANC_out) == nrow(ANC_raw),
  "HFS row count changed." = nrow(HFS_out) == nrow(HFS_raw),
  "ANC columns lost."      = length(setdiff(names(ANC_raw), names(ANC_out))) == 0,
  "HFS columns lost."      = length(setdiff(names(HFS_raw), names(HFS_out))) == 0
)

cat("\n--- Score non-NA counts ---\n")
for (sc in names(score_definitions))
  cat(" ", sc, "-> ANC:", sum(!is.na(ANC_out[[sc]])),
      "/ HFS:", sum(!is.na(HFS_out[[sc]])), "\n")

# ============================================================
# G) WRITE OUTPUTS
# ============================================================

write_csv(ANC_out, anc_file, na = "")
write_csv(HFS_out, hfs_file, na = "")

cat("\n Done. Saved to:\n  ", anc_file, "\n  ", hfs_file, "\n")
cat("\nDiagnostic files written:\n")
cat("  diagnostics_VIF_within_groups.csv\n")
cat("  diagnostics_incidence_to_antibodies.csv\n")
cat("  diagnostics_antibodies_to_parasitemia.csv\n")
