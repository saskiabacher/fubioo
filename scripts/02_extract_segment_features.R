# ==============================================================================
# Step 02: Extract 69 Features for All Image Segments (from QGIS i.segment)
# ==============================================================================
# Authors: Lennart Eichfuss, Saskia Bacher (Julius Kühn Institute)
#
# Converts each buffer's GRASS i.segment label raster into polygons, aligns CRS,
# and extracts the same 69 geometric, spectral, and height features used during
# model training.
# ==============================================================================

source("config.R")
source(file.path("R", "utils.R"))

library(terra)
library(dplyr)
library(stringr)
library(moments)

cat("Libraries loaded.\n")

dir.create(dirname(FILE_SEGMENT_FEATURES_BASE), recursive = TRUE, showWarnings = FALSE)

# --- 1. Locate Input Files ----------------------------------------------------
all_tiffs <- list.files(DIR_STACK, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
if (length(all_tiffs) == 0L) stop("No stack TIFF files found in: ", DIR_STACK)
cat("Found", length(all_tiffs), "TIFF files in", DIR_STACK, "\n")

all_seg_rasters <- list.files(DIR_SEGMENTS, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
if (length(all_seg_rasters) == 0L) stop("No segment label rasters found in: ", DIR_SEGMENTS)
cat("Found", length(all_seg_rasters), "segment label rasters in", DIR_SEGMENTS, "\n")

# --- 2. Extract Features per Buffer Identifier --------------------------------
all_segment_data <- list()
cat("\nStarting pairing, polygonization, geometry, and pixel statistics extraction...\n")

for (id in BUFFER_IDS) {
  cat("------------------------------------\n")
  cat("Processing identifier:", id, "\n")

  current_tiff_path       <- match_single_file(all_tiffs, id, "stack TIFF")
  current_seg_raster_path <- match_single_file(all_seg_rasters, id, "segment label raster")
  if (is.null(current_tiff_path) || is.null(current_seg_raster_path)) next

  cat("  Found pair:\n")
  cat("    TIFF:   ", basename(current_tiff_path), "\n")
  cat("    Segment:", basename(current_seg_raster_path), "\n")

  tryCatch({
    current_raster <- terra::rast(current_tiff_path)
    current_raster <- standardize_stack_bands(current_raster, EXPECTED_BANDS)
    band_names_used <- names(current_raster)

    segment_label_raster <- terra::rast(current_seg_raster_path)

    cat("    Converting segment label raster to polygons...\n")
    t_poly <- Sys.time()
    current_segments <- terra::as.polygons(segment_label_raster, dissolve = TRUE, na.rm = TRUE)
    cat("      Created", nrow(current_segments), "polygons in", format(Sys.time() - t_poly), "\n")

    seg_id_col_name <- names(current_segments)[1]
    current_segments <- align_vector_crs(current_segments, current_raster, id = id)
    geom_data <- compute_geometry_metrics(current_segments, id = id)

    cat("    Extracting pixel statistics per segment...\n")
    t_extract <- Sys.time()
    extracted_stats_matrix <- terra::extract(
      current_raster,
      current_segments,
      fun = calculate_polygon_stats,
      ID = TRUE,
      na.rm = TRUE,
      bind = FALSE
    )
    cat("      Extraction took:", format(Sys.time() - t_extract), "\n")

    if (!is.matrix(extracted_stats_matrix) || nrow(extracted_stats_matrix) == 0L) {
      warning("Empty or invalid extraction matrix for identifier '", id, "'. Skipping.")
      next
    }

    expected_cols <- 1L + length(band_names_used) * length(STAT_NAMES)
    if (ncol(extracted_stats_matrix) != expected_cols) {
      warning(
        "Extraction matrix has ", ncol(extracted_stats_matrix),
        " columns, expected ", expected_cols, ". Skipping '", id, "'."
      )
      next
    }

    extracted_stats_df <- as.data.frame(extracted_stats_matrix)
    correct_colnames <- c("PolygonID")
    for (band in band_names_used) {
      correct_colnames <- c(correct_colnames, paste(band, STAT_NAMES, sep = "_"))
    }
    names(extracted_stats_df) <- correct_colnames

    combined_data <- merge(geom_data, extracted_stats_df, by = "PolygonID", all.x = TRUE, all.y = FALSE)

    segment_attrs <- terra::values(current_segments[, seg_id_col_name, drop = FALSE])
    segment_attrs$PolygonID <- seq_len(nrow(segment_attrs))
    names(segment_attrs)[names(segment_attrs) == seg_id_col_name] <- "SegmentID"

    combined_data <- merge(combined_data, segment_attrs, by = "PolygonID", all.x = TRUE)
    combined_data$SourceID <- id

    combined_data <- filter_all_na_stats(
      combined_data,
      band_names    = band_names_used,
      non_stat_cols = c("PolygonID", "SegmentID", "Area", "Perimeter", "Compactness", "SourceID")
    )

    all_segment_data[[id]] <- combined_data
    cat("    Processing complete for identifier:", id, "\n")
  }, error = function(e) {
    warning("Error processing identifier '", id, "': ", conditionMessage(e), ". Skipping.")
  })
}

cat("------------------------------------\n")

# --- 3. Combine & Save Segment Feature Table ----------------------------------
if (length(all_segment_data) > 0L) {
  final_segment_table <- dplyr::bind_rows(all_segment_data)
  cat(
    "Final segment feature table:", nrow(final_segment_table), "rows and",
    ncol(final_segment_table), "columns.\n"
  )

  summary_cols <- intersect(
    c("SegmentID", "Area", "Compactness",
      grep("NDVI_mean$|Z_mad$|NDVI_skewness$|Z_p80$", names(final_segment_table), value = TRUE)),
    names(final_segment_table)
  )
  if (length(summary_cols) > 0L) {
    print(summary(final_segment_table[, summary_cols, drop = FALSE]))
  }

  rds_out <- paste0(FILE_SEGMENT_FEATURES_BASE, ".rds")
  csv_out <- paste0(FILE_SEGMENT_FEATURES_BASE, ".csv")

  saveRDS(final_segment_table, file = rds_out)
  write.csv(final_segment_table, file = csv_out, row.names = FALSE)
  cat("\nSaved segment features to:\n  ", rds_out, "\n  ", csv_out, "\n")
} else {
  cat("No segment data extracted. Output files were not created.\n")
}
