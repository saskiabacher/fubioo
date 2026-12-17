# calculate metrics for segments before classification 
# lennart.eichfuss, saskia.bacher

# --- 0. configuration 
# define the unique identifiers for demo and control buffer areas, that link data stacks and segment rasters
identifiers <- c("1d", "2d", "2k", "3d", "3k", "4d", "4k", "5d", "5k") 

# input data 
# data stack from pre-processing script with raster on rgbi + ndvi + height
tiff_dir <- "Fubioo/north/stack"  
# segments as raster per buffer from qgis         
seg_raster_dir <- "Fubioo/north/segmen/seg0.1_all" 
# define a pattern to find the segmentation label rasters
seg_raster_pattern <- "*.tif$"       

# output file
output_base_filename <- "Fubioo/north/segment_features_from_raster_seg" 

# Define expected band names 
expected_band_names <- c("R", "G", "B", "I", "NDVI", "Z")

# --- 1. load libraries
library(terra)
library(dplyr)
library(stringr)
library(moments)

cat("Libraries loaded.\n")

# --- 2. find files 
# list raster stacks
all_tiffs <- list.files(tiff_dir, pattern = "*tif.tif$", recursive = TRUE, full.names = TRUE)
if (length(all_tiffs) == 0) stop("No TIFF files found in: ", tiff_dir)
cat("Found", length(all_tiffs), "TIFF files in", tiff_dir, "\n")

# list segmentation rasters
all_seg_rasters <- list.files(seg_raster_dir, pattern = seg_raster_pattern, recursive = TRUE, full.names = TRUE)
if (length(all_seg_rasters) == 0) stop("No Segment label raster files found in: ", seg_raster_dir, " with pattern: ", seg_raster_pattern)
cat("Found", length(all_seg_rasters), "Segment label raster files in", seg_raster_dir, "\n")


# --- 3. define custom statistics function
calculate_polygon_stats <- function(x, na.rm = TRUE) {
  if (na.rm) { x <- x[!is.na(x)] }
  n <- length(x)
  if (n == 0) {
    return(c(mean=NA_real_, sd=NA_real_, min=NA_real_, max=NA_real_, median=NA_real_,
             p20=NA_real_, p80=NA_real_, cov=NA_real_, mad=NA_real_,
             skewness=NA_real_, kurtosis=NA_real_))
  }
  mean_val <- mean(x); sd_val <- if (n > 1) stats::sd(x) else NA_real_
  min_val <- min(x); max_val <- max(x); median_val <- stats::median(x)
  q_probs <- c(0.20, 0.80); q_names <- c("p20", "p80")
  quantiles_val <- stats::quantile(x, probs = q_probs, type = 7, names = FALSE)
  names(quantiles_val) <- q_names; p20_val <- quantiles_val["p20"]; p80_val <- quantiles_val["p80"]
  cov_val <- if (!is.na(mean_val) && mean_val != 0 && !is.na(sd_val)) sd_val/mean_val else NA_real_
  mad_val <- stats::mad(x, center = median_val, constant = 1.4826, na.rm = FALSE)
  skewness_val <- if (n >= 3 && !is.na(sd_val) && sd_val > 1e-8) tryCatch(moments::skewness(x, na.rm = FALSE), error = function(e) NA_real_) else NA_real_
  kurtosis_val <- if (n > 3 && !is.na(sd_val) && sd_val > 1e-8) tryCatch(moments::kurtosis(x, na.rm = FALSE), error = function(e) NA_real_) else NA_real_
  return(c(mean=mean_val, sd=sd_val, min=min_val, max=max_val, median=median_val,
           p20=p20_val, p80=p80_val, cov=cov_val, mad=mad_val,
           skewness=skewness_val, kurtosis=kurtosis_val))
}


# --- 4. identify pairs, convert segments, extract stats, calculate geometry
all_segment_data <- list()

cat("\nStarting pairing, segment conversion, statistics extraction, and geometry calculation...\n")

for (id in identifiers) {
  cat("------------------------------------\n")
  cat("Processing identifier:", id, "\n")
  
  # Find the ORIGINAL TIFF file
  matched_tiffs <- all_tiffs[stringr::str_detect(basename(all_tiffs), fixed(id))]
  # Find the corresponding SEGMENT Label Raster file
  matched_seg_rasters <- all_seg_rasters[stringr::str_detect(basename(all_seg_rasters), fixed(id))]
  
  # --- validation 
  if (length(matched_tiffs) != 1 || length(matched_seg_rasters) != 1) {
    warning("Could not find exactly one TIFF and one Segment Label Raster for identifier: ", id, ". Skipping. ",
            "(Tiffs found: ", length(matched_tiffs), ", Seg Rasters found: ", length(matched_seg_rasters), ")")
    next
  }
  
  current_tiff_path <- matched_tiffs[1]
  current_seg_raster_path <- matched_seg_rasters[1]
  cat("  Found pair:\n")
  cat("    TIFF:", basename(current_tiff_path), "\n")
  cat("    Segment Raster: ", basename(current_seg_raster_path), "\n")
  
  # --- load data & process
  tryCatch({
    cat("    Loading original raster...\n")
    current_raster <- terra::rast(current_tiff_path)
    
    # assign expected band names
    if (nlyr(current_raster) == length(expected_band_names)) {
      names(current_raster) <- expected_band_names
      cat("      Assigned band names:", paste(names(current_raster), collapse=", "), "\n")
    } else {
      warning("Raster ", basename(current_tiff_path), " has ", nlyr(current_raster), " bands, but expected ", length(expected_band_names), ". Using default names.")
    }
    band_names_used <- names(current_raster)
    
    cat("    Loading segment label raster...\n")
    segment_label_raster <- terra::rast(current_seg_raster_path)
    
    # --- convert label raster to polygons
    cat("    Converting segment label raster to polygons...\n")
    start_time_poly <- Sys.time()
    # dissolve=TRUE merges pixels with same ID. na.rm=TRUE ignores NA areas.
    current_segments <- terra::as.polygons(segment_label_raster, dissolve = TRUE, na.rm = TRUE, keep_NA=FALSE)
    end_time_poly <- Sys.time()
    cat("      Created ", nrow(current_segments), " polygons (segments) in ", format(end_time_poly - start_time_poly) ,".\n", sep="")
    
    # get Segment ID column name (usually the layer name from segment_label_raster)
    seg_id_col_name <- names(current_segments)[1] # assume first attribute column holds the ID
    cat("      Using column '", seg_id_col_name, "' as Segment ID source.\n")
    
    
    # --- check and align CRS ---
    cat("    Checking CRS (Raster vs Segment Polygons)...\n")
    raster_crs <- terra::crs(current_raster)
    vector_crs <- terra::crs(current_segments)
  
    if(vector_crs == "" && raster_crs != ""){
      warning("Segment polygons lack CRS, assigning CRS from source raster.")
      terra::crs(current_segments) <- raster_crs
      vector_crs <- terra::crs(current_segments) # Update variable
    }
    
    if (raster_crs != vector_crs) {
      cat("      CRS mismatch. Projecting segments to raster CRS...\n")
      if (raster_crs == "" || vector_crs == "") {
        stop("CRS is undefined for raster or generated segments for identifier '", id,"'. Cannot reproject.")
      }
      current_segments <- terra::project(current_segments, raster_crs)
      cat("      Segments reprojected.\n")
    } else {
      cat("      CRS match.\n")
    }
    
    # --- calculate geometric features for segments 
    cat("    Calculating geometric features for segments...\n")
    if (terra::is.lonlat(current_segments)) {
      warning("Segments' CRS for '", id, "' seems geographic. Area/perimeter calculations might be inaccurate.")
    }
    # use 1:nrow as the primary key for merging internal results
    geom_data <- data.frame(PolygonID = 1:nrow(current_segments))
    geom_data$Area <- terra::expanse(current_segments)
    geom_data$Perimeter <- terra::perim(current_segments)
    geom_data$Compactness <- ifelse(geom_data$Perimeter > 0 & geom_data$Area > 0,
                                    (4 * pi * geom_data$Area) / (geom_data$Perimeter^2), NA)
    cat("      Calculated Area, Perimeter, Compactness.\n")
    
    
    # --- extract pixel statistics per segment
    cat("    Extracting pixel statistics per segment...\n")
    start_time_extract <- Sys.time()
    
    extracted_stats_matrix <- terra::extract(current_raster,
                                             current_segments, # Use polygons generated from raster
                                             fun = calculate_polygon_stats,
                                             ID = TRUE, 
                                             na.rm = TRUE,
                                             bind = FALSE)
    
    end_time_extract <- Sys.time()
    cat("      Extraction took:", format(end_time_extract - start_time_extract), "\n")
    
    if (!is.matrix(extracted_stats_matrix) || nrow(extracted_stats_matrix) == 0) {
      warning("Extraction result is not a valid matrix or is empty for identifier '", id, "'. Skipping.")
      next
    }
    stat_names_ordered <- c("mean", "sd", "min", "max", "median", "p20", "p80", "cov", "mad", "skewness", "kurtosis")
    num_stats <- length(stat_names_ordered); num_bands <- length(band_names_used)
    expected_cols <- 1 + num_bands * num_stats
    if (ncol(extracted_stats_matrix) != expected_cols) {
      warning("Extraction matrix has ", ncol(extracted_stats_matrix), " columns, but expected ", expected_cols, ". Skipping for '", id, "'.")
      next
    }
    extracted_stats_df <- as.data.frame(extracted_stats_matrix)
    correct_colnames <- c("ID"); for (band in band_names_used) { correct_colnames <- c(correct_colnames, paste(band, stat_names_ordered, sep = "_")) }
    names(extracted_stats_df) <- correct_colnames
    cat("      Converted matrix output and assigned column names.\n")
      
    
    # --- combine data for this segment set
    cat("    Combining geometry, stats, and Segment ID...\n")
    # rename 'ID' from extraction (row number) to 'PolygonID' for merging
    names(extracted_stats_df)[names(extracted_stats_df) == "ID"] <- "PolygonID"
    
    # merge geometry features (indexed by PolygonID) with statistical features 
    combined_data <- merge(geom_data, extracted_stats_df, by = "PolygonID", all.x = TRUE, all.y = FALSE)
    
    # merge the actual segment ID from the polygon vector attributes
    segment_attrs <- terra::values(current_segments[, seg_id_col_name, drop = FALSE]) # Get the column with segment IDs
    segment_attrs$PolygonID <- 1:nrow(segment_attrs) # Add row number to merge by
    # rename the actual segment ID column before merge to avoid name clashes
    names(segment_attrs)[names(segment_attrs) == seg_id_col_name] <- "SegmentID"
    # merge SegmentID into the combined data table
    combined_data <- merge(combined_data, segment_attrs, by = "PolygonID", all.x = TRUE)
    cat("      Merged SegmentID attribute.\n")
    
    
    # add source identifier
    combined_data$SourceID <- id
    
    # check for and optionally remove segments where all statistics are NA
    known_non_stat_cols <- c("PolygonID", "SegmentID", "Area", "Perimeter", "Compactness", "SourceID") # Updated list
    potential_stat_cols <- setdiff(names(combined_data), known_non_stat_cols)
    stat_cols <- potential_stat_cols[grepl(paste0("^(", paste(band_names_used, collapse="|"), ")_"), potential_stat_cols)]
    if (length(stat_cols) > 0) {
      rows_with_any_stat <- apply(combined_data[, stat_cols, drop = FALSE], 1, function(row) !all(is.na(row)))
      original_row_count <- nrow(combined_data)
      combined_data <- combined_data[rows_with_any_stat, ]
      if(nrow(combined_data) < original_row_count) { cat("      Removed ", original_row_count - nrow(combined_data), " segments with no valid pixel statistics (all NA).\n") }
    } else {
      # fallback check
      stat_cols_fallback <- potential_stat_cols[grepl("_", potential_stat_cols)]
      if(length(stat_cols_fallback) > 0){
        cat("      Warning: Could not identify statistic columns using band prefix pattern. Using fallback check.\n")
        rows_with_any_stat <- apply(combined_data[, stat_cols_fallback, drop = FALSE], 1, function(row) !all(is.na(row)))
        original_row_count <- nrow(combined_data)
        combined_data <- combined_data[rows_with_any_stat, ]
        if(nrow(combined_data) < original_row_count) { cat("      Removed ", original_row_count - nrow(combined_data), " segments with no valid pixel statistics (all NA) using fallback.\n") }
      } else { cat("      Warning: Could not identify any statistic columns for NA check. Skipping NA removal.\n") }
    }
    
    
    # add the combined data for this segment set to our main list
    all_segment_data[[id]] <- combined_data
    
    cat("    Processing complete for identifier:", id, "\n")
    
  }, error = function(e) {
    warning("Error processing pair for identifier '", id, "': ", conditionMessage(e), ". Skipping.")
  }) # end tryCatch
  
} # end loop through identifiers

cat("------------------------------------\n")
cat("Finished processing all identifiers.\n")

# --- 5. combine into final table 
if (length(all_segment_data) > 0) {
  cat("Combining extracted segment data into a single table...\n")
  final_segment_table <- dplyr::bind_rows(all_segment_data)
  
  cat("Final segment feature table created with", nrow(final_segment_table), "rows (segments) and", ncol(final_segment_table), "columns.\n")
  cols_to_show <- min(ncol(final_segment_table), 15)
  cat("First", cols_to_show, "Columns:", paste(names(final_segment_table)[1:cols_to_show], collapse=", "), "...\n")
  
  cat("\nFirst few rows of the combined table (subset of columns):\n")
  print(head(final_segment_table[, 1:cols_to_show]))
  cat("\nSummary of the combined table (selected columns):\n")
  summary_cols <- c("SegmentID", "Area", "Compactness", # Use SegmentID
                    grep("NDVI_mean$|height_mad$|NDVI_skewness$|height_p80$", names(final_segment_table), value = TRUE))
  summary_cols <- intersect(summary_cols, names(final_segment_table))
  if(length(summary_cols) > 0) {
    print(summary(final_segment_table[, summary_cols, drop=FALSE]))
  } else {
    cat("Could not find typical columns for summary.\n")
    print(summary(final_segment_table[, 1:min(ncol(final_segment_table), 5)]))
  }
  
  # --- 6. save the final table ---
  rds_output_file <- paste0(output_base_filename, ".rds")
  csv_output_file <- paste0(output_base_filename, ".csv")
  
  cat("\nSaving the combined segment feature table to RDS:", rds_output_file, "\n")
  saveRDS(final_segment_table, file = rds_output_file)
  cat("RDS table saved successfully.\n")
  
  cat("\nSaving the combined segment feature table to CSV:", csv_output_file, "\n")
  write.csv(final_segment_table, file = csv_output_file, row.names = FALSE)
  cat("CSV table saved successfully.\n")
  
} else {
  cat("No segment data was successfully extracted from any pairs. Final table not created.\n")
}

cat("\nScript finished.\n")

