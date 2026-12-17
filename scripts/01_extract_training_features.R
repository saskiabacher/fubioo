# ==============================================================================
# Step 01: Extract 69 Features for Labeled Training Segments
# ==============================================================================
# Authors: Lennart Eichfuss, Saskia Bacher (Julius Kühn Institute)
#
# Extracts 3 geometric features (Area, Perimeter, Compactness) and 66 pixel
# statistics (11 metrics across 6 bands: R, G, B, I, NDVI, Z) for each manually
# labeled training polygon across all Altes Land study buffers.
# ==============================================================================

source("config.R")
source(file.path("R", "utils.R"))

library(terra)
library(dplyr)
library(stringr)
library(moments)

cat("Libraries loaded.\n")

dir.create(dirname(FILE_TRAINING_FEATURES_BASE), recursive = TRUE, showWarnings = FALSE)

# --- 1. Locate Input Files ----------------------------------------------------
all_tiffs <- list.files(DIR_STACK, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
if (length(all_tiffs) == 0L) stop("No stack TIFF files found in: ", DIR_STACK)
cat("Found", length(all_tiffs), "TIFF files in", DIR_STACK, "\n")

all_shps <- list.files(DIR_TRAIN, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE)
if (length(all_shps) == 0L) stop("No training Shapefiles found in: ", DIR_TRAIN)
cat("Found", length(all_shps), "Shapefiles in", DIR_TRAIN, "\n")

# --- 2. Extract Features per Buffer Identifier --------------------------------
all_object_data <- list()
cat("\nStarting pairing, CRS alignment, geometry, and pixel statistics extraction...\n")

for (id in BUFFER_IDS) {
  cat("------------------------------------\n")
  cat("Processing identifier:", id, "\n")

  current_tiff_path <- match_single_file(all_tiffs, id, "stack TIFF")
  current_shp_path  <- match_single_file(all_shps, id, "training Shapefile")
  if (is.null(current_tiff_path) || is.null(current_shp_path)) next

  cat("  Found pair:\n")
  cat("    TIFF:", basename(current_tiff_path), "\n")
  cat("    SHP: ", basename(current_shp_path), "\n")

  tryCatch({
    current_raster <- terra::rast(current_tiff_path)
    current_raster <- standardize_stack_bands(current_raster, EXPECTED_BANDS)
    band_names_used <- names(current_raster)

    current_vector <- terra::vect(current_shp_path)
    if (!(CLASS_FIELD %in% names(current_vector))) {
      stop("Class field '", CLASS_FIELD, "' not found in ", basename(current_shp_path))
    }

    current_vector <- align_vector_crs(current_vector, current_raster, id = id)
    geom_data <- compute_geometry_metrics(current_vector, id = id)

    cat("    Extracting pixel statistics per training polygon...\n")
    t_start <- Sys.time()
    extracted_stats_matrix <- terra::extract(
      current_raster,
      current_vector,
      fun = calculate_polygon_stats,
      ID = TRUE,
      na.rm = TRUE,
      bind = FALSE
    )
    cat("      Extraction took:", format(Sys.time() - t_start), "\n")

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

    vector_attrs <- terra::values(current_vector)
    class_labels <- data.frame(
      PolygonID = seq_len(nrow(current_vector)),
      Class     = factor(vector_attrs[[CLASS_FIELD]])
    )

    combined_data <- merge(class_labels, geom_data, by = "PolygonID", all.x = TRUE)
    combined_data <- merge(combined_data, extracted_stats_df, by = "PolygonID", all.x = TRUE, all.y = FALSE)
    combined_data$SourceID <- id

    combined_data <- filter_all_na_stats(
      combined_data,
      band_names    = band_names_used,
      non_stat_cols = c("PolygonID", "Class", "Area", "Perimeter", "Compactness", "SourceID")
    )

    all_object_data[[id]] <- combined_data
    cat("    Processing complete for identifier:", id, "\n")
  }, error = function(e) {
    warning("Error processing identifier '", id, "': ", conditionMessage(e), ". Skipping.")
  })
}

cat("------------------------------------\n")

# --- 3. Combine & Save Training Feature Table ---------------------------------
if (length(all_object_data) > 0L) {
  final_object_table <- dplyr::bind_rows(all_object_data)
  cat(
    "Final training table:", nrow(final_object_table), "rows and",
    ncol(final_object_table), "columns.\n"
  )

  summary_cols <- intersect(
    c("Class", "Area", "Compactness",
      grep("NDVI_mean$|Z_mad$|NDVI_skewness$|Z_p80$", names(final_object_table), value = TRUE)),
    names(final_object_table)
  )
  if (length(summary_cols) > 0L) {
    print(summary(final_object_table[, summary_cols, drop = FALSE]))
  }

  cat("\nClass distribution in training table:\n")
  print(table(final_object_table[["Class"]]))

  rds_out <- paste0(FILE_TRAINING_FEATURES_BASE, ".rds")
  csv_out <- paste0(FILE_TRAINING_FEATURES_BASE, ".csv")

  saveRDS(final_object_table, file = rds_out)
  write.csv(final_object_table, file = csv_out, row.names = FALSE)
  cat("\nSaved training features to:\n  ", rds_out, "\n  ", csv_out, "\n")
} else {
  cat("No training data extracted. Output files were not created.\n")
}
