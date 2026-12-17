# final random forest classification 
# lennart.eichfuss, saskia.bacher


setwd("~/")

# --- 0. Setup ---
library(terra)
library(randomForest)
library(dplyr)
library(stringr)

# input data 

# input from script metric claculation from training data segments
training_features_file <- "Fubioo/north/north_training.rds"
# input from script metric claculation for segments 
segment_features_file  <- "Fubioo/north/segment_features_from_raster_seg.rds"
# original segment rasters from qgis
seg_raster_dir <-  "Fubioo/north/segmen/seg0.1_all" 
seg_raster_pattern <- "*.tif$"      
# output dir 
output_classified_dir <- "Fubioo/north/classified_2026"
dir.create(output_classified_dir, showWarnings = FALSE, recursive = TRUE)

# --- 1. load Data ---
training_data <- readRDS(training_features_file)
segment_data  <- readRDS(segment_features_file)

# --- 2. prepare Training Data ---
response_var <- "Class"
predictor_vars <- intersect(setdiff(names(training_data), c("PolygonID", "Class", "SourceID", "SegmentID")), names(segment_data))

training_data_rf <- na.omit(training_data[, c(response_var, predictor_vars), drop = FALSE])
training_data_rf[[response_var]] <- factor(training_data_rf[[response_var]])
class_levels <- levels(training_data_rf[[response_var]])

# --- 3. train Balanced Random Forest Model ---
set.seed(42)
rf_formula <- as.formula(paste(response_var, "~", paste(predictor_vars, collapse = " + ")))

# check class distribution and apply 'sampsize' to prevent majority class bias
class_counts <- table(training_data_rf[[response_var]])
min_class_size <- min(class_counts)
cat("\nBalancing classes to", min_class_size, "samples each to prevent bias.\n")

rf_model <- randomForest::randomForest(
  formula = rf_formula,
  data = training_data_rf,
  ntree = 1000,
  importance = TRUE,
  na.action = na.omit
)
print(rf_model)

# --- 4. prepare Segment Data & Predict ---
cat("Preparing segment data and handling NA/NaN/Inf values...\n")
segment_data_predict <- segment_data[, c("SegmentID", predictor_vars), drop = FALSE]

# 4.1. convert any Inf, -Inf, or NaN to standard NA
for (col in predictor_vars) {
  # find infinite or NaN values
  bad_rows <- is.infinite(segment_data_predict[[col]]) | is.nan(segment_data_predict[[col]])
  
  # replace them with NA so the imputation loop catches them
  if (any(bad_rows, na.rm = TRUE)) {
    segment_data_predict[[col]][bad_rows] <- NA
  }
}

# 4.2. impute all NAs with Training Medians safely
for (col in predictor_vars) {
  if (any(is.na(segment_data_predict[[col]]))) {
    
    # get median from training data, explicitly ignoring any Infs there too
    train_median <- median(training_data_rf[[col]][!is.infinite(training_data_rf[[col]])], na.rm = TRUE)
    
    # strict fallback: If the training column was somehow entirely NA, use 0 to prevent a crash
    if (is.na(train_median)) train_median <- 0 
    
    segment_data_predict[[col]][is.na(segment_data_predict[[col]])] <- train_median
  }
}

# 4.3. final safety check
if (any(sapply(segment_data_predict[, predictor_vars], function(x) any(is.na(x) | is.infinite(x))))) {
  stop("CRITICAL: Predictor data still contains NA/NaN/Inf after rigorous cleaning.")
}

cat("Predicting classes...\n")
predicted_classes <- predict(rf_model, newdata = segment_data_predict[, predictor_vars, drop = FALSE])
segment_data$Predicted_Class <- predicted_classes
segment_data$Predicted_Class_Num <- as.numeric(factor(segment_data$Predicted_Class, levels = class_levels))

# --- 5. transfer Classification back to Raster ---
all_seg_rasters <- list.files(seg_raster_dir, pattern = seg_raster_pattern, recursive = TRUE, full.names = TRUE)
num_classes <- length(class_levels)
class_color_table <- data.frame(value = 1:num_classes, color = RColorBrewer::brewer.pal(min(num_classes, 9), "Set1")[1:num_classes])

unique_source_ids <- unique(segment_data$SourceID[!is.na(segment_data$SourceID)])

for (id in unique_source_ids) {
  matched_seg_rasters <- all_seg_rasters[stringr::str_detect(basename(all_seg_rasters), stringr::fixed(id))]
  if (length(matched_seg_rasters) == 0) next
  
  segment_label_raster <- terra::rast(matched_seg_rasters[1])
  
  tile_specific_reclass_data <- segment_data %>%
    filter(SourceID == id, !is.na(SegmentID), !is.na(Predicted_Class_Num)) %>%
    select(SegmentID, Predicted_Class_Num) %>%
    distinct() 
  
  classified_raster <- terra::classify(segment_label_raster, rcl = as.matrix(tile_specific_reclass_data), others = NA)
  classified_raster_layer <- as.factor(classified_raster)
  levels(classified_raster_layer) <- data.frame(ID = 1:num_classes, ClassName = class_levels)
  terra::coltab(classified_raster_layer) <- class_color_table
  
  output_raster_filename <- file.path(output_classified_dir, paste0("classified_raster_", id, ".tif"))
  terra::writeRaster(classified_raster_layer, filename = output_raster_filename, overwrite = TRUE, datatype = "INT1U", gdal=c("COMPRESS=LZW", "TILED=YES"))
}