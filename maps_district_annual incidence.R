# ============================================================
# Map: Annual incidence per DISTRICT (choropleth)
# Years: 2022, 2023, and 2024
#
# CHANGE FROM PREVIOUS VERSION (2022+2023 only):
#   - Added 2024 as a third panel. 2024 has ANC data only (no HFS
#     sampling that year), so the facility overlay is now built
#     SEPARATELY PER YEAR (filtering ANC_raw/HFS_raw by their own
#     'year' column) instead of one static "ever sampled" overlay
#     shared across all panels. This means the 2024 panel correctly
#     shows only ANC facility points -- not because of a hardcoded
#     exception, but because there are genuinely no 2024 HFS rows to
#     match against. A self-check after building the 2024 overlay
#     confirms this rather than assuming it (see section 3).
#   - Incidence is a DISTRICT-level value (matches the district
#     incidence pipeline), so the map is a CHOROPLETH -- district
#     polygons filled by colour -- instead of coloured points.
#     District polygons come from the public boundary file
#     (kontur_boundaries_MZ_20230628.gpkg); there's no need for
#     per-district GPS since the district IS the polygon.
#   - District polygons filled using the magma palette (dark purple/
#     black -> orange -> pale yellow).
#   - District name matching reuses the SAME correction crosswalk
#     built for the main pipeline (Mandlakazi/Lalaua/Nlhamankulu/
#     Kamaxakene/Angonia/Pemba), so district polygon names line up
#     with the incidence data and with ANC/HFS.
#
# *** ACTION NEEDED BEFORE RUNNING ***
#   DISTRICT_NAME_FIELD below is a GUESS at which column in the
#   boundary polygon layer holds the district name. Section 4 prints
#   all column names in `districts` -- run that part first, find the
#   right column, and set DISTRICT_NAME_FIELD accordingly before
#   continuing.
# ============================================================

setwd("G:/My Drive/codigos/Objective 1/Luminex/Luminex/Objective-1/")

if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(
  dplyr, readr, readxl, sf, ggplot2, tibble, tidyr,
  stringr, stringi, scales, patchwork, ggrepel,
  ggspatial, rnaturalearth, rnaturalearthdata,
  viridis, ggnewscale
)

# ---- District name field in the boundary polygon layer -- CONFIRM in section 4 ----
DISTRICT_NAME_FIELD <- "name"   # <-- likely candidates: "name", "name_en", "NAME_2", "district"

# ---- Years shown, in order ----
MAP_YEARS <- c(2022, 2023, 2024)

# ============================================================
# 1. DISTRICT NAME NORMALISATION + CORRECTIONS
# (same crosswalk as district_incidence_pipeline.R, so district
# polygons / incidence / ANC / HFS all agree on district names)
# ============================================================

norm_district <- function(x) {
  x %>%
    as.character() %>%
    str_squish() %>%
    str_to_lower() %>%
    stringi::stri_trans_general("Latin-ASCII")
}

district_name_corrections <- c(
  "mandlakazi"    = "Manjacaze",
  "lalaua"        = "Lalalua",
  "nlhamankulu"   = "Nhlamakulu",
  "kamaxakene"    = "Kamaxakeni",
  "pemba"         = "Cidade de Pemba"
)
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

# ---- MAP-SPECIFIC overrides on top of the pipeline crosswalk above ----
# These reconcile ANC/HFS district names (already corrected to match the
# INCIDENCE file's spelling) with the BOUNDARY POLYGON's own spelling,
# which sometimes disagrees with the incidence file:
#   - "Lalalua" (incidence file spelling) -> polygon spells it "Lalaua"
#   - Maputo City's municipal districts -> polygon uses the full
#     "Distrito Municipal de Ka..." form, not the short name
# Confirmed via print_district_names_both_sources.R /
# QC_fuzzy_district_name_matches.csv.
boundary_name_overrides <- c(
  "lalalua"    = "Lalaua",
  "kamavota"   = "Distrito Municipal de KaMavota",
  "kamaxakeni" = "Distrito Municipal de KaMaxaquene",
  "nhlamakulu" = "Distrito Municipal de Nlhamankulu"
)

apply_boundary_overrides <- function(x) {
  key <- norm_district(x)
  override <- unname(boundary_name_overrides[key])
  dplyr::if_else(!is.na(override), override, x)
}

# ============================================================
# 2. READ DISTRICT-LEVEL INCIDENCE (annual, 2022-2024)
# Same source/logic as district_incidence_pipeline.R.
# ============================================================

pt_months <- c(
  "janeiro","fevereiro","marco","abril","maio","junho",
  "julho","agosto","setembro","outubro","novembro","dezembro"
)
month_pt_to_num <- function(x) {
  x %>% as.character() %>% str_squish() %>% str_to_lower() %>%
    stringi::stri_trans_general("Latin-ASCII") %>% match(pt_months)
}

inc_dist_raw <- readxl::read_excel("df_incidencia_distrito_2017-2025.xlsx")

inc_dist_clean <- inc_dist_raw %>%
  mutate(
    district.factor = apply_district_corrections(str_squish(as.character(Distrito))),
    province.factor = str_squish(as.character(Provincia)),
    Ano       = suppressWarnings(as.integer(Ano)),
    Mes_char  = str_squish(as.character(Mes)),
    month_num = suppressWarnings(as.integer(Mes_char)),
    Mes_clean = Mes_char %>% str_to_lower() %>%
      stringi::stri_trans_general("Latin-ASCII") %>% str_squish(),
    Mes_clean = if_else(Mes_clean == "mar", "marco", Mes_clean),
    month_num = if_else(is.na(month_num), match(Mes_clean, pt_months), month_num),
    month     = as.integer(month_num),
    Population = suppressWarnings(as.numeric(Population)),
    Adjusted_Monthly_Cases = suppressWarnings(as.numeric(Adjusted_Monthly_Cases))
  ) %>%
  filter(!is.na(Ano), !is.na(month), Ano %in% MAP_YEARS) %>%
  transmute(district.factor, province.factor, Ano, month, Population, Adjusted_Monthly_Cases)

pop_dist_year <- inc_dist_clean %>%
  group_by(district.factor, Ano) %>%
  summarise(population = suppressWarnings(max(Population, na.rm = TRUE)), .groups = "drop")

annual_inc_district <- inc_dist_clean %>%
  group_by(district.factor, Ano) %>%
  summarise(annual_cases = sum(Adjusted_Monthly_Cases, na.rm = TRUE),
            n_months = n(), .groups = "drop") %>%
  left_join(pop_dist_year, by = c("district.factor", "Ano")) %>%
  mutate(
    annual_incidence_per_1000 = if_else(population > 0, (annual_cases / population) * 1000, NA_real_),
    Year = factor(Ano, levels = MAP_YEARS, labels = as.character(MAP_YEARS)),
    # dist_join is the POLYGON-matching key: district.factor stays as the
    # pipeline's display name, but the join key also goes through
    # apply_boundary_overrides() so it lines up with the boundary
    # polygon's own spelling (e.g. "Lalalua" -> "Lalaua").
    dist_join = norm_district(apply_boundary_overrides(district.factor))
  ) %>%
  filter(!is.na(annual_incidence_per_1000))

cat("Annual district incidence computed:\n")
for (yr in MAP_YEARS) {
  cat(sprintf("  %d: %d districts\n", yr, sum(annual_inc_district$Ano == yr)))
}
cat("  Incidence range:",
    round(min(annual_inc_district$annual_incidence_per_1000), 1), "to",
    round(max(annual_inc_district$annual_incidence_per_1000), 1), "\n\n")

# ============================================================
# 3. READ ANC/HFS FACILITY LOCATIONS (for the point overlay only --
# NOT used for incidence colour).
#
# UPDATED: built PER YEAR now, not once for all panels. ANC_raw and
# HFS_raw are each filtered to the year in question before deriving
# which facility codes ("us") appear that year, so a facility only
# shows as "HFS" or "ANC + HFS" on a given year's panel if HFS was
# actually sampled there THAT year. This is what makes the 2024 panel
# correctly ANC-only: HFS_raw has no 2024 rows, so no facility can
# match in_hfs = TRUE for 2024, without any special-case code.
# ============================================================

inc_us_raw <- readr::read_csv(
  "df_incidencia_mensual_us_GPS_adjust.csv",
  show_col_types = FALSE,
  locale = readr::locale(encoding = "latin1")
) %>%
  mutate(
    US        = str_trim(str_squish(US)),
    Distrito  = apply_district_corrections(str_trim(str_squish(Distrito))),
    Latitude  = suppressWarnings(as.numeric(Latitude)),
    Longitude = suppressWarnings(as.numeric(Longitude))
  ) %>%
  filter(!is.na(Latitude), !is.na(Longitude), Latitude != 0, Longitude != 0) %>%
  distinct(US, Distrito, Latitude, Longitude)

ANC_raw <- readr::read_csv("ANC_Luminex_district_incidence_clean_analysis_ready.csv", show_col_types = FALSE)
HFS_raw <- readr::read_csv("HFS_Lumi_district_incidence_clean_analysis_ready.csv",    show_col_types = FALSE)

norm_us <- function(x) {
  x %>%
    as.character() %>%
    str_squish() %>%
    str_to_lower() %>%
    str_replace_all("\\.", "") %>%
    stringi::stri_trans_general("Latin-ASCII")
}

# Builds the facility-point overlay for a single year. Returns an sf
# object with one row per (deduplicated) facility location and a
# 'source' factor: "ANC only" / "HFS only" / "ANC + HFS", based on
# what was actually sampled THAT YEAR.
build_facility_points_for_year <- function(yr) {
  us_anc_yr <- if ("us" %in% names(ANC_raw) && "year" %in% names(ANC_raw)) {
    norm_us(unique(ANC_raw$us[as.character(ANC_raw$year) == as.character(yr)]))
  } else character(0)
  us_hfs_yr <- if ("us" %in% names(HFS_raw) && "year" %in% names(HFS_raw)) {
    norm_us(unique(HFS_raw$us[as.character(HFS_raw$year) == as.character(yr)]))
  } else character(0)
  
  pts <- inc_us_raw %>%
    mutate(
      us_norm = norm_us(US),
      in_anc  = us_norm %in% us_anc_yr,
      in_hfs  = us_norm %in% us_hfs_yr
    ) %>%
    filter(in_anc | in_hfs) %>%
    # Collapse near-duplicate points at (almost) the same location -- this
    # happens when the same physical facility is spelled slightly
    # differently in the GPS file for its ANC row vs its HFS row, which
    # would otherwise match only ONE dataset per row and show up as an
    # overlapping circle + triangle instead of a single "ANC + HFS"
    # diamond. Rounding to 4 decimal degrees (~11m) groups those
    # together; combine their in_anc/in_hfs flags with any() so the
    # combined point gets the correct source category.
    mutate(lat_round = round(Latitude, 4), lon_round = round(Longitude, 4)) %>%
    group_by(lat_round, lon_round) %>%
    summarise(
      US        = dplyr::first(US),
      Distrito  = dplyr::first(Distrito),
      Latitude  = dplyr::first(Latitude),
      Longitude = dplyr::first(Longitude),
      in_anc    = any(in_anc),
      in_hfs    = any(in_hfs),
      n_names_merged = dplyr::n(),
      .groups = "drop"
    ) %>%
    mutate(
      source = case_when(
        in_anc & in_hfs ~ "ANC + HFS",
        in_anc          ~ "ANC only",
        in_hfs          ~ "HFS only",
        TRUE            ~ NA_character_
      ),
      source = factor(source, levels = c("ANC only", "HFS only", "ANC + HFS"))
    ) %>%
    filter(!is.na(source)) %>%
    select(-lat_round, -lon_round)
  
  n_merged <- sum(pts$n_names_merged > 1)
  if (n_merged > 0) {
    cat("  [", yr, "] Collapsed ", n_merged,
        " location(s) where 2+ differently-spelled names pointed to the same (rounded) GPS coordinate.\n", sep = "")
  }
  
  cat("  [", yr, "] Facility points for overlay: ", nrow(pts), "\n", sep = "")
  source_counts <- pts %>% dplyr::count(source, name = "n")
  print(as.data.frame(source_counts))
  
  sf::st_as_sf(pts, coords = c("Longitude", "Latitude"), crs = 4326)
}

cat("--- Building per-year facility overlays ---\n")
facility_points_by_year <- setNames(lapply(MAP_YEARS, build_facility_points_for_year), as.character(MAP_YEARS))

# ---- self-check: confirm 2024 really has no HFS-associated points, per
# the stated data limitation, rather than assuming it silently ----
if ("2024" %in% names(facility_points_by_year)) {
  pts_2024 <- facility_points_by_year[["2024"]] %>% sf::st_drop_geometry()
  n_hfs_2024 <- sum(pts_2024$source %in% c("HFS only", "ANC + HFS"))
  if (n_hfs_2024 == 0) {
    cat("\nConfirmed: 0 HFS-associated facility points in 2024 (expected -- ANC data only this year).\n\n")
  } else {
    cat("\n*** WARNING: found", n_hfs_2024, "HFS-associated facility point(s) in 2024 -- ",
        "this contradicts the assumption that 2024 has ANC data only. Check HFS_raw for ",
        "unexpected 2024 rows before trusting the 2024 map panel. ***\n\n")
  }
}

# ---- QC: any ANC facility with no GPS match at all (checked once,
# across all years combined, since this is a data-completeness check
# rather than a year-specific one) ----
gps_names_norm <- unique(norm_us(inc_us_raw$US))
anc_us_raw     <- if ("us" %in% names(ANC_raw)) unique(as.character(ANC_raw$us)) else character(0)
anc_unmatched  <- anc_us_raw[!norm_us(anc_us_raw) %in% gps_names_norm]

if (length(anc_unmatched) > 0 && length(gps_names_norm) > 0) {
  cat("*** Some ANC facility names have no GPS match at all (any year) -- closest-name suggestions:\n")
  dist_mat  <- utils::adist(norm_us(anc_unmatched), gps_names_norm)
  best_idx  <- apply(dist_mat, 1, which.min)
  best_dist <- apply(dist_mat, 1, min)
  suggestion_df <- tibble::tibble(
    anc_us_name = anc_unmatched,
    closest_gps_name = inc_us_raw$US[match(gps_names_norm[best_idx], norm_us(inc_us_raw$US))],
    edit_distance = best_dist
  ) %>% dplyr::arrange(edit_distance)
  print(as.data.frame(suggestion_df))
  readr::write_csv(suggestion_df, "QC_fuzzy_facility_name_matches.csv")
  cat("Saved: QC_fuzzy_facility_name_matches.csv\n")
}

# ============================================================
# 4. MOZAMBIQUE BOUNDARY + DISTRICT POLYGONS
# ============================================================

moz <- sf::st_read("kontur_boundaries_MZ_20230628.gpkg", quiet = TRUE)
if (is.na(sf::st_crs(moz)) || sf::st_crs(moz)$epsg != 4326)
  moz <- sf::st_transform(moz, 4326)

if ("admin_level" %in% names(moz)) {
  # Confirmed: admin_level 5 = district (161 polygons, matches Mozambique's
  # ~160 districts). admin_level 4 = province (11 polygons). Other levels
  # (7, 9, 11) are smaller subdivisions (postos administrativos, etc.) --
  # not needed here.
  districts <- moz %>% filter(admin_level == 5)
  if (nrow(districts) == 0) districts <- moz %>% filter(admin_level == "5")
  if (nrow(districts) == 0) districts <- moz
} else {
  districts <- moz
}

if ("admin_level" %in% names(moz)) {
  provinces <- moz %>% filter(admin_level == "4")
  if (nrow(provinces) == 0) provinces <- NULL
} else {
  provinces <- NULL
}

cat("\n*** CONFIRM DISTRICT_NAME_FIELD before continuing ***\n")
cat("Columns available in `districts`:\n")
print(names(districts))
if (DISTRICT_NAME_FIELD %in% names(districts)) {
  cat("\nSample values from DISTRICT_NAME_FIELD ('", DISTRICT_NAME_FIELD, "'):\n", sep = "")
  print(head(unique(districts[[DISTRICT_NAME_FIELD]]), 15))
} else {
  stop("DISTRICT_NAME_FIELD = '", DISTRICT_NAME_FIELD, "' not found in `districts`. ",
       "Check the column list printed above and update DISTRICT_NAME_FIELD.")
}

districts <- districts %>%
  mutate(district.factor = apply_district_corrections(str_squish(as.character(.data[[DISTRICT_NAME_FIELD]]))),
         dist_join = norm_district(district.factor))

bbox      <- sf::st_bbox(moz)
moz_union <- sf::st_union(moz)

# ---- Neighbouring countries, for geographic context (so Mozambique isn't
# floating on blank ocean/background) ----
neighbors <- tryCatch({
  rnaturalearth::ne_countries(scale = 50, continent = "Africa", returnclass = "sf") %>%
    dplyr::filter(!name %in% c("Mozambique")) %>%
    dplyr::mutate(name = dplyr::if_else(str_to_lower(name) == "eswatini", "Eswatini", name)) %>%
    sf::st_transform(4326)
}, error = function(e) {
  message("Neighbouring countries layer could not be downloaded: ", e$message)
  NULL
})

# ---- Expanded bounding box so neighbouring countries are actually visible
# at the edges, instead of cropping tight to Mozambique's own outline ----
MAP_MARGIN_DEG <- 2.2
bbox_expand <- bbox
bbox_expand["xmin"] <- bbox["xmin"] - MAP_MARGIN_DEG
bbox_expand["xmax"] <- bbox["xmax"] + MAP_MARGIN_DEG
bbox_expand["ymin"] <- bbox["ymin"] - MAP_MARGIN_DEG
bbox_expand["ymax"] <- bbox["ymax"] + MAP_MARGIN_DEG

# ---- QC: districts with no incidence match, and vice versa ----
missing_inc_for_poly <- districts %>% sf::st_drop_geometry() %>% distinct(dist_join, district.factor) %>%
  filter(!dist_join %in% annual_inc_district$dist_join)
missing_poly_for_inc <- annual_inc_district %>% distinct(dist_join, district.factor) %>%
  filter(!dist_join %in% districts$dist_join)

cat("\n--- District name matching QC ---\n")
cat("Polygons with NO incidence match (", nrow(missing_inc_for_poly), "):\n", sep = "")
print(missing_inc_for_poly$district.factor)
cat("Incidence districts with NO polygon match (", nrow(missing_poly_for_inc), "):\n", sep = "")
print(missing_poly_for_inc$district.factor)
cat("If either list is non-empty, add entries to district_name_corrections above and re-run.\n\n")

# ============================================================
# 4b. RIVERS — clipped strictly to land
# ============================================================

rivers <- tryCatch({
  riv <- rnaturalearth::ne_download(
    scale = 10, type = "rivers_lake_centerlines", category = "physical", returnclass = "sf"
  )
  land_context <- if (!is.null(neighbors)) sf::st_union(moz_union, sf::st_union(neighbors)) else moz_union
  sf::st_intersection(riv, land_context)
}, error = function(e) {
  message("Rivers layer could not be downloaded: ", e$message)
  NULL
})

# ============================================================
# 5. JOIN INCIDENCE ONTO DISTRICT POLYGONS, PER YEAR
# ============================================================

districts_with_inc <- districts %>%
  left_join(
    annual_inc_district %>% sf::st_drop_geometry() %>%
      select(dist_join, Ano, Year, annual_incidence_per_1000),
    by = "dist_join"
  )

cat("District polygons:", nrow(districts), "| after year join (long):", nrow(districts_with_inc), "\n")

# ============================================================
# 6. COLOUR SCALE — cap at 99th percentile (computed across all years
# shown, so the scale is shared/comparable across 2022-2024 panels)
# ============================================================

cap_val <- quantile(annual_inc_district$annual_incidence_per_1000, 0.99, na.rm = TRUE)

districts_with_inc <- districts_with_inc %>%
  mutate(inc_capped = pmin(annual_incidence_per_1000, cap_val))

cat(sprintf(
  "\nColour scale: 0 to %.0f (99th pct = %.0f, max = %.0f)\n",
  cap_val, cap_val, max(annual_inc_district$annual_incidence_per_1000, na.rm = TRUE)
))

# ============================================================
# 7. SHAPE SCALE (facility overlay)
# ============================================================

source_shapes <- c("ANC only" = 21, "HFS only" = 24, "ANC + HFS" = 23)
source_labels <- c("ANC only" = "ANC facility", "HFS only" = "HFS facility", "ANC + HFS" = "ANC + HFS facility")

# ============================================================
# 8. BUILD MAP FUNCTION (choropleth + facility point overlay)
# ============================================================

make_year_map <- function(yr, districts_year_data, provinces_sf, rivers_sf,
                          cap, facility_pts_sf, bbox_in, neighbors_sf = NULL) {
  
  poly_yr <- districts_year_data %>% filter(is.na(Ano) | Ano == yr)
  poly_yr_data    <- poly_yr %>% filter(!is.na(inc_capped))
  poly_yr_nodata  <- poly_yr %>% filter(is.na(inc_capped))
  pts_yr  <- facility_pts_sf   # this year's own facility overlay (see section 3)
  
  # Label points for neighbouring countries -- st_point_on_surface (not
  # centroid) guarantees the point falls INSIDE the polygon even for
  # oddly-shaped countries, then keep only those whose label point falls
  # within the visible map extent so we don't compute/clutter labels for
  # countries far outside the frame.
  neighbor_label_pts <- NULL
  if (!is.null(neighbors_sf) && nrow(neighbors_sf) > 0) {
    neighbor_cent   <- suppressWarnings(sf::st_point_on_surface(neighbors_sf))
    neighbor_coords <- sf::st_coordinates(neighbor_cent)
    neighbor_label_pts <- neighbors_sf %>%
      sf::st_drop_geometry() %>%
      dplyr::select(name) %>%
      dplyr::mutate(x = neighbor_coords[, 1], y = neighbor_coords[, 2]) %>%
      dplyr::filter(x >= bbox_in["xmin"], x <= bbox_in["xmax"],
                    y >= bbox_in["ymin"], y <= bbox_in["ymax"])
  }
  
  p <- ggplot() +
    # Neighbouring countries — background context layer, drawn FIRST so it
    # sits behind Mozambique's own districts. Muted fill/border so
    # Mozambique still stands out visually.
    {
      if (!is.null(neighbors_sf) && nrow(neighbors_sf) > 0)
        geom_sf(data = neighbors_sf, fill = "#e7e2d6", color = "grey45", linewidth = 0.55)
      else NULL
    } +
    # District polygons with NO incidence data -- own discrete legend entry
    {
      if (nrow(poly_yr_nodata) > 0)
        geom_sf(data = poly_yr_nodata, aes(fill = "No data"),
                color = "grey78", linewidth = 0.25)
      else NULL
    } +
    scale_fill_manual(values = c("No data" = "grey85"), name = NULL) +
    ggnewscale::new_scale_fill() +
    # District polygons filled by incidence
    geom_sf(
      data      = poly_yr_data,
      aes(fill  = inc_capped),
      color     = "grey78",
      linewidth = 0.25
    ) +
    # Province borders — bold dark outlines
    {
      if (!is.null(provinces_sf) && nrow(provinces_sf) > 0)
        geom_sf(data = provinces_sf, fill = NA, color = "grey25", linewidth = 0.85)
      else NULL
    } +
    # Rivers — land-only
    {
      if (!is.null(rivers_sf) && nrow(rivers_sf) > 0)
        geom_sf(data = rivers_sf, color = "#5b9abf", linewidth = 0.45, alpha = 0.8)
      else NULL
    } +
    # Facility points — reference overlay only, NOT coloured by incidence.
    # Year-specific (see section 3) -- e.g. 2024 will only ever show
    # "ANC facility" points, since no HFS facility can match that year.
    geom_sf(
      data   = pts_yr,
      aes(shape = source),
      fill   = "white",
      colour = "grey15",
      size   = 3.6,
      stroke = 1.0,
      alpha  = 0.9
    ) +
    # Neighbouring country name labels
    {
      if (!is.null(neighbor_label_pts) && nrow(neighbor_label_pts) > 0)
        geom_text(
          data = neighbor_label_pts,
          aes(x = x, y = y, label = name),
          inherit.aes = FALSE,
          size = 3.6, fontface = "italic", colour = "grey30"
        )
      else NULL
    } +
    scale_fill_viridis_c(
      option    = "magma",       # magma: dark purple/black -> orange -> pale yellow
      direction = -1,            # reversed: HIGH incidence = dark, LOW incidence = pale
      limits  = c(0, cap),
      labels  = scales::comma_format(suffix = ""),
      name    = "Annual incidence\n(per 1,000)",
      oob     = scales::squish,
      guide   = guide_colorbar(
        barwidth = 12, barheight = 0.8,
        title.position = "top", title.hjust = 0.5, direction = "horizontal"
      )
    ) +
    scale_shape_manual(values = source_shapes, labels = source_labels, name = "Sample source") +
    ggspatial::annotation_scale(location = "br", width_hint = 0.25, text_cex = 1.1, line_width = 1) +
    ggspatial::annotation_north_arrow(
      location = "tl", which_north = "true",
      height = unit(2.8, "cm"), width = unit(2.5, "cm"),
      style = north_arrow_fancy_orienteering(
        fill = c("grey30", "white"), line_col = "grey20", text_col = "grey20", text_size = 15
      )
    ) +
    coord_sf(xlim = c(bbox_in["xmin"], bbox_in["xmax"]),
             ylim = c(bbox_in["ymin"], bbox_in["ymax"]), expand = FALSE) +
    labs(title = as.character(yr)) +
    theme_void(base_size = 14) +
    theme(
      plot.title       = element_text(face = "bold", size = 22, hjust = 0.5, margin = margin(b = 5)),
      legend.title     = element_text(size = 20, face = "bold", lineheight = 1.2),
      legend.text      = element_text(size = 20),
      legend.key.size  = unit(2.1, "lines"),
      legend.spacing.y = unit(0.5, "cm"),
      legend.position  = "bottom",
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "#b8d4e8", color = NA),
      plot.margin      = margin(6, 6, 6, 6)
    )
  
  p
}

# ============================================================
# 9. BUILD MAPS -- one per year, each using ITS OWN facility overlay
# ============================================================

year_maps <- lapply(MAP_YEARS, function(yr) {
  make_year_map(
    yr, districts_with_inc, provinces, rivers, cap_val,
    facility_points_by_year[[as.character(yr)]], bbox_expand, neighbors
  )
})
names(year_maps) <- as.character(MAP_YEARS)

# ============================================================
# 10. COMBINED PANEL
# ============================================================

combined <- Reduce(`+`, year_maps) +
  plot_layout(ncol = length(MAP_YEARS), guides = "collect") +
  plot_annotation(
    title    = "Annual malaria incidence by district",
    subtitle = paste0(
      "Mozambique, ", MAP_YEARS[1], "\u2013", MAP_YEARS[length(MAP_YEARS)], "  |  ",
      "Fill = annual incidence per 1,000 population. Points = ANC/HFS sample sites (reference only, year-specific).\n"
    ),
    theme = theme(
      plot.title      = element_text(face = "bold", size = 26, hjust = 0.5),
      plot.subtitle   = element_text(size = 24, hjust = 0.5, color = "black", lineheight = 1.3),
      plot.background = element_rect(fill = "white", color = NA)
    )
  ) &
  theme(legend.position = "bottom")

print(combined)

ggsave(
  "map_annual_incidence_per_district_2022_2024.png",
  combined, width = 27, height = 13, dpi = 600, bg = "white"
)

cat("\nSaved: map_annual_incidence_per_district_2022_2024.png\n")

# ============================================================
# OPTIONAL: save aggregated annual district data
# ============================================================

annual_inc_district %>%
  sf::st_drop_geometry() %>%
  select(district.factor, Ano, annual_cases, population, n_months, annual_incidence_per_1000) %>%
  readr::write_csv("annual_incidence_per_district_2022_2024.csv")

cat("Saved: annual_incidence_per_district_2022_2024.csv\n")