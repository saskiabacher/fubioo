# ==============================================================================
# Step 03: Random Forest Training, Prediction & Classified GeoTIFF Export
# ==============================================================================
# Authors: Lennart Eichfuss, Saskia Bacher (Julius Kühn Institute)
#
# Trains a 1000-tree Random Forest classifier on the 69 segment features
# (Altes Land: 3 classes — Permanent crops, Trees, Shrub/Hedge), predicts
# classes for all segmented objects, and maps predictions back onto the
# segment label rasters as LZW-compressed GeoTIFFs.
# ==============================================================================

source("config.R")

library(terra)
library(randomForest)
library(dplyr)
library(stringr)
library(RColorBrewer)

dir.create(DIR_CLASSIFIED, recursive = TRUE, showWarnings = FALSE)

training_features_file <- paste0(FILE_TRAINING_FEATURES_BASE, ".rds")
segment_features_file  <- paste0(FILE_SEGMENT_FEATURES_BASE, ".rds")

if (!file.exists(training_features_file)) stop("Missing training features file: ", training_features_file)
if (!file.exists(segment_features_file)) stop("Missing segment features file: ", segment_features_file)

# --- 1. Load Data -------------------------------------------------------------
training_data <- readRDS(training_features_file)
segment_data  <- readRDS(segment_features_file)

# --- 2. Prepare Training Data -------------------------------------------------
response_var <- "Class"
predictor_vars <- intersect(
  setdiff(names(training_data), c("PolygonID", "Class", "SourceID", "SegmentID")),
  names(segment_data)
)

if (length(predictor_vars) == 0L) {
  stop("No common predictor columns found between training and segment tables.")
}
if (length(predictor_vars) != 69L) {
  warning("Expected 69 predictor features, found ", length(predictor_vars), ".")
}
cat("Using", length(predictor_vars), "predictor features.\n")

training_data_rf <- na.omit(training_data[, c(response_var, predictor_vars), drop = FALSE])
training_data_rf[[response_var]] <- factor(training_data_rf[[response_var]])
class_levels <- levels(training_data_rf[[response_var]])

cat("\nTraining class distribution:\n")
print(table(training_data_rf[[response_var]]))

# --- 3. Train Random Forest Model (ntree = 1000) ------------------------------
set.seed(RF_SEED)
rf_formula <- as.formula(paste(response_var, "~", paste(predictor_vars, collapse = " + ")))

rf_model <- randomForest::randomForest(
  formula    = rf_formula,
  data       = training_data_rf,
  ntree      = RF_NTREE,
  importance = TRUE,
  na.action  = na.omit
)
print(rf_model)

# Save trained model and variable importance for reproducibility
saveRDS(rf_model, file.path(DIR_CLASSIFIED, "rf_model.rds"))
imp_df <- as.data.frame(randomForest::importance(rf_model))
imp_df$Feature <- rownames(imp_df)
write.csv(imp_df, file.path(DIR_CLASSIFIED, "variable_importance.csv"), row.names = FALSE)

# --- 4. Clean & Impute Segment Predictors, then Predict -----------------------
cat("\nPreparing segment data and handling NA/NaN/Inf values...\n")
segment_data_predict <- segment_data[, c("SegmentID", predictor_vars), drop = FALSE]

for (col in predictor_vars) {
  bad_rows <- is.infinite(segment_data_predict[[col]]) | is.nan(segment_data_predict[[col]])
  if (any(bad_rows, na.rm = TRUE)) {
    segment_data_predict[[col]][bad_rows] <- NA
  }
}

for (col in predictor_vars) {
  if (any(is.na(segment_data_predict[[col]]))) {
    train_vals   <- training_data_rf[[col]][!is.infinite(training_data_rf[[col]])]
    train_median <- median(train_vals, na.rm = TRUE)
    if (is.na(train_median)) train_median <- 0
    segment_data_predict[[col]][is.na(segment_data_predict[[col]])] <- train_median
  }
}

if (any(sapply(segment_data_predict[, predictor_vars, drop = FALSE], function(x) any(is.na(x) | is.infinite(x))))) {
  stop("CRITICAL: Predictor data still contains NA/NaN/Inf after cleaning.")
}

cat("Predicting classes...\n")
predicted_classes <- predict(rf_model, newdata = segment_data_predict[, predictor_vars, drop = FALSE])
segment_data$Predicted_Class     <- predicted_classes
segment_data$Predicted_Class_Num <- as.numeric(factor(segment_data$Predicted_Class, levels = class_levels))

# --- 5. Transfer Predictions Back to Classified GeoTIFFs ----------------------
all_seg_rasters <- list.files(DIR_SEGMENTS, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
num_classes <- length(class_levels)
palette_colors <- RColorBrewer::brewer.pal(max(3L, min(num_classes, 9L)), "Set1")[seq_len(num_classes)]
class_color_table <- data.frame(value = seq_len(num_classes), color = palette_colors)

unique_source_ids <- unique(segment_data$SourceID[!is.na(segment_data$SourceID)])

for (id in unique_source_ids) {
  matched_seg_rasters <- all_seg_rasters[stringr::str_detect(basename(all_seg_rasters), stringr::fixed(id))]
  if (length(matched_seg_rasters) == 0L) {
    warning("No segment raster found for SourceID '", id, "'. Skipping.")
    next
  }

  segment_label_raster <- terra::rast(matched_seg_rasters[1])

  tile_reclass <- segment_data %>%
    dplyr::filter(SourceID == id, !is.na(SegmentID), !is.na(Predicted_Class_Num)) %>%
    dplyr::select(SegmentID, Predicted_Class_Num) %>%
    dplyr::distinct()

  classified_raster <- terra::classify(segment_label_raster, rcl = as.matrix(tile_reclass), others = NA)
  classified_raster_layer <- as.factor(classified_raster)
  levels(classified_raster_layer) <- data.frame(ID = seq_len(num_classes), ClassName = class_levels)
  terra::coltab(classified_raster_layer) <- class_color_table

  out_tif <- file.path(DIR_CLASSIFIED, paste0("classified_raster_", id, ".tif"))
  terra::writeRaster(
    classified_raster_layer,
    filename  = out_tif,
    overwrite = TRUE,
    datatype  = "INT1U",
    gdal      = c("COMPRESS=LZW", "TILED=YES")
  )
  cat("Wrote classified raster:", out_tif, "\n")
}

cat("\nClassification complete.\n")
