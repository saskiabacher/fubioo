# calculate metrics for training segments before classification 
# lennart.eichfuss, saskia.bacher

# --- 0. Configuration 
# define the unique identifiers for demo and control buffer areas, that link data stacks and training shapes
identifiers <- c("1d", "2d", "2k", "3d", "3k", "4d", "4k", "5d", "5k") 

# input data

# input from pre-processing script inlcuding rgbi + ndvi + height raster values
tiff_dir <- "Fubioo/north/stack" 

# training segments as shapefile
shp_dir  <- "Fubioo/north/train"  

# output dir 
output_base_filename <- "Fubioo/north/north_training"

# Define the name of the column in your training shapefiles that contains the class label (1-3)
class_field_name <- "class_id"

# Define expected band names for the TIFF files 
expected_band_names <- c("R", "G", "B", "I", "NDVI", "Z")

# --- 1. Load Libraries 

library(terra)
library(dplyr)
library(stringr)
library(moments) # Needed for skewness, kurtosis

cat("Libraries loaded.\n")

# --- 2. find files 
# list TIFFs
all_tiffs <- list.files(tiff_dir, pattern = "*tif.tif$", recursive = TRUE, full.names = TRUE)
if (length(all_tiffs) == 0) stop("No TIFF files found in: ", tiff_dir)
cat("Found", length(all_tiffs), "TIFF files in", tiff_dir, "\n")

# list shapefiles
all_shps <- list.files(shp_dir, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE)
if (length(all_shps) == 0) stop("No Shapefiles found in: ", shp_dir)
cat("Found", length(all_shps), "Shapefiles in", shp_dir, "\n")


# --- 3. define custom statistics function 
#' calculate custom statistics for terra::extract
#'
#' calculates mean, sd, min, max, median, p20, p80, CoV, MAD, Skewness,
#' and Kurtosis for a vector of pixel values.

calculate_polygon_stats <- function(x, na.rm = TRUE) {
  # remove NAs if requested
  if (na.rm) {
    x <- x[!is.na(x)]
  }
  
  # get the number of non-NA values
  n <- length(x)
  
  # if no valid data points remain, return NAs for all stats
  if (n == 0) {
    return(c(mean = NA_real_, sd = NA_real_, min = NA_real_, max = NA_real_,
             median = NA_real_, p20 = NA_real_, p80 = NA_real_,
             cov = NA_real_, mad = NA_real_,
             skewness = NA_real_, kurtosis = NA_real_)) # Final set of metrics
  }
  
  # calculate basic stats
  mean_val <- mean(x)
  sd_val   <- if (n > 1) stats::sd(x) else NA_real_
  min_val  <- min(x)
  max_val  <- max(x)
  median_val <- stats::median(x)
  
  # calculate p20 and p80 percentiles
  q_probs <- c(0.20, 0.80)
  q_names <- c("p20", "p80")

  # quantile needs at least one value
  quantiles_val <- stats::quantile(x, probs = q_probs, type = 7, names = FALSE)
  names(quantiles_val) <- q_names
  p20_val <- quantiles_val["p20"]
  p80_val <- quantiles_val["p80"]
  
  # calculate Coefficient of Variation (CoV)
  cov_val <- if (!is.na(mean_val) && mean_val != 0 && !is.na(sd_val)) {
    sd_val / mean_val
  } else {
    NA_real_
  }
  
  # calculate median absolute deviation (MAD)
  # mad() needs at least one value
  mad_val <- stats::mad(x, center = median_val, constant = 1.4826, na.rm = FALSE) # na.rm=F as we already removed NAs
  
  # calculate skewness (needs >= 3 non-equal values usually)
  skewness_val <- if (n >= 3 && !is.na(sd_val) && sd_val > 1e-8) { # Check sufficient points & variance
    tryCatch(moments::skewness(x, na.rm = FALSE), error = function(e) NA_real_)
  } else {
    NA_real_
  }
  
  # calculate kurtosis (needs > 3 non-equal values usually)
  kurtosis_val <- if (n > 3 && !is.na(sd_val) && sd_val > 1e-8) { # Check sufficient points & variance
    tryCatch(moments::kurtosis(x, na.rm = FALSE), error = function(e) NA_real_)
  } else {
    NA_real_
  }
  
  # return named vector of the FINAL selected statistics
  return(c(mean = mean_val, sd = sd_val, min = min_val, max = max_val,
           median = median_val, p20 = p20_val, p80 = p80_val,
           cov = cov_val, mad = mad_val,
           skewness = skewness_val, kurtosis = kurtosis_val)) # Final set
}


# --- 4. identify pairs, extract stats, calculate geometry 
# initialize an empty list to store the extracted data from each pair
all_object_data <- list()

cat("\nStarting pairing, statistics extraction, and geometry calculation...\n")

# now iterates over the updated list of identifiers
for (id in identifiers) {
  cat("------------------------------------\n")
  cat("Processing identifier:", id, "\n")
  
  # find the TIFF file
  matched_tiffs <- all_tiffs[stringr::str_detect(basename(all_tiffs), fixed(id))]
  # find the Shapefile
  matched_shps <- all_shps[stringr::str_detect(basename(all_shps), fixed(id))]
  
  # --- validation ---
  if (length(matched_tiffs) != 1 || length(matched_shps) != 1) {
    warning("Could not find exactly one TIFF and one SHP for identifier: ", id, ". Skipping. ",
            "(Tiffs found: ", length(matched_tiffs), ", Shps found: ", length(matched_shps), ")")
    next
  }
  
  current_tiff_path <- matched_tiffs[1]
  current_shp_path <- matched_shps[1]
  cat("  Found pair:\n")
  cat("    TIFF:", basename(current_tiff_path), "\n")
  cat("    SHP: ", basename(current_shp_path), "\n")
  
  # --- load data & process ---
  tryCatch({
    # ... (loading raster, vector, CRS checks, geometry calculation) ...
    
    # --- extract pixel statistics per polygon ---
    cat("    Extracting pixel statistics (final set) per polygon...\n")
    start_time_extract <- Sys.time()
    
    #changed /part missing
    cat("    Loading original raster...\n")
    current_raster <- terra::rast(current_tiff_path)
    current_vector <- terra::vect(current_shp_path)
    
    # geometry
    geom_data <- data.frame(PolygonID = 1:nrow(current_vector))
    geom_data$Area <- terra::expanse(current_vector)
    geom_data$Perimeter <- terra::perim(current_vector)
    geom_data$Compactness <- ifelse(geom_data$Perimeter > 0 & geom_data$Area > 0,
                                    (4 * pi * geom_data$Area) / (geom_data$Perimeter^2), NA)
    
    # return a matrix
    extracted_stats_matrix <- terra::extract(current_raster,
                                             current_vector,
                                             fun = calculate_polygon_stats,
                                             ID = TRUE,
                                             na.rm = TRUE,
                                             bind = FALSE)
    
    end_time_extract <- Sys.time()
    cat("      Extraction took:", format(end_time_extract - start_time_extract), "\n")
    
    
    # check if the output is a matrix and has at least one row
    if (!is.matrix(extracted_stats_matrix) || nrow(extracted_stats_matrix) == 0) {
      warning("Extraction result is not a valid matrix or is empty for identifier '", id, "'. Skipping stats merging.")
      cat("      DEBUG: Class was:", paste(class(extracted_stats_matrix), collapse=", "), "\n")
      next # Skip to the next identifier
    }
    
    # define expected dimensions and names based on inputs
    # use the band names actually assigned to the raster, defaulting to expected if needed
    band_names_used <- names(current_raster)
    if(is.null(band_names_used) || length(band_names_used) == 0) {
      warning("Could not get band names from raster object, using 'expected_band_names'.")
      band_names_used <- expected_band_names
    }
    num_bands <- length(band_names_used)
    # define the order of statistics RETURNED BY the custom function
    stat_names_ordered <- c("mean", "sd", "min", "max", "median", "p20", "p80", "cov", "mad", "skewness", "kurtosis")
    num_stats <- length(stat_names_ordered)
    expected_cols <- 1 + num_bands * num_stats # 1 for ID column
    
    # check if the matrix has the expected number of columns
    if (ncol(extracted_stats_matrix) != expected_cols) {
      warning("Extraction matrix has ", ncol(extracted_stats_matrix), " columns, but expected ", expected_cols,
              " (1 ID + ", num_bands, " bands * ", num_stats, " stats). Skipping for identifier '", id, "'.")
      next # Skip identifier
    }
    
    # convert matrix to data frame
    extracted_stats_df <- as.data.frame(extracted_stats_matrix)
    cat("      Converted matrix output to data frame.\n")
    
    # generate the correct column names
    correct_colnames <- c("ID") # First column is ID
    for (band in band_names_used) {
      correct_colnames <- c(correct_colnames, paste(band, stat_names_ordered, sep = "_"))
    }
    
    # assign the correct names to the data frame
    names(extracted_stats_df) <- correct_colnames
    cat("      Assigned reconstructed column names (e.g., ", head(correct_colnames, 2)[2], ", ", tail(correct_colnames, 1) ,").\n")
    
    
    # now use the 'extracted_stats_df'
    num_unique_polygons <- length(unique(extracted_stats_df$ID)) # Access ID column (now safe)
    cat("      Extracted statistics for ", num_unique_polygons, " polygons (out of ", nrow(current_vector), ").\n")
    
    
    # --- combine Data for this Pair ---
    cat("    Combining geometry, stats, and class labels...\n")
    vector_attributes <- terra::values(current_vector)
    class_labels <- data.frame(PolygonID = 1:nrow(current_vector),
                               Class = factor(vector_attributes[[class_field_name]]))
    
    combined_data <- merge(class_labels, geom_data, by = "PolygonID", all.x = TRUE)
    
    # rename 'ID' to 'PolygonID' in the corrected data frame
    names(extracted_stats_df)[names(extracted_stats_df) == "ID"] <- "PolygonID"
    
    # merge with extracted statistics using the corrected data frame
    combined_data <- merge(combined_data, extracted_stats_df, by = "PolygonID", all.x = TRUE, all.y = FALSE) # <<< Use extracted_stats_df
    
    combined_data$SourceID <- id
    
    # check for and optionally remove polygons where all statistics are NA
    known_non_stat_cols <- c("PolygonID", "Class", "Area", "Perimeter", "Compactness", "SourceID", "ConvexHullArea", "Solidity") # Update if geom changes
    # use the combined_data frame to find stat columns (names are now correct)
    potential_stat_cols <- setdiff(names(combined_data), known_non_stat_cols)
    # a more specific pattern now that names should be correct: band_stat
    stat_cols <- potential_stat_cols[grepl(paste0("^(", paste(band_names_used, collapse="|"), ")_"), potential_stat_cols)]
    
    if (length(stat_cols) > 0) {
      rows_with_any_stat <- apply(combined_data[, stat_cols, drop = FALSE], 1, function(row) !all(is.na(row)))
      original_row_count <- nrow(combined_data)
      combined_data <- combined_data[rows_with_any_stat, ]
      if(nrow(combined_data) < original_row_count) {
        cat("      Removed ", original_row_count - nrow(combined_data), " polygons with no valid pixel statistics (all NA).\n")
      }
    } else {
      
      # fallback to simpler check or just warn.
      stat_cols_fallback <- potential_stat_cols[grepl("_", potential_stat_cols)]
      if(length(stat_cols_fallback) > 0){
        cat("      Warning: Could not identify statistic columns using band prefix pattern. Using fallback check.\n")
        rows_with_any_stat <- apply(combined_data[, stat_cols_fallback, drop = FALSE], 1, function(row) !all(is.na(row)))
        original_row_count <- nrow(combined_data)
        combined_data <- combined_data[rows_with_any_stat, ]
        if(nrow(combined_data) < original_row_count) {
          cat("      Removed ", original_row_count - nrow(combined_data), " polygons with no valid pixel statistics (all NA) using fallback.\n")
        }
      } else {
        cat("      Warning: Could not identify any statistic columns for NA check. Skipping NA removal.\n")
      }
    }
    
    
    # add the combined data for this pair to our main list
    all_object_data[[id]] <- combined_data
    
    cat("    Processing complete for identifier:", id, "\n")
    
  }, error = function(e) {
    # catch errors during the main processing block for a pair
    warning("Error processing pair for identifier '", id, "': ", conditionMessage(e), ". Skipping.")
  }) # end tryCatch
  
} # end loop through identifiers

cat("------------------------------------\n")
cat("Finished processing all identifiers.\n")

# --- 5. combine into final table ---
if (length(all_object_data) > 0) {
  cat("Combining extracted object data into a single table...\n")
  final_object_table <- dplyr::bind_rows(all_object_data)
  
  cat("Final object training table created with", nrow(final_object_table), "rows (objects) and", ncol(final_object_table), "columns.\n")
  cols_to_show <- min(ncol(final_object_table), 15)
  cat("First", cols_to_show, "Columns:", paste(names(final_object_table)[1:cols_to_show], collapse=", "), "...\n")
  
  cat("\nFirst few rows of the combined table (subset of columns):\n")
  print(head(final_object_table[, 1:cols_to_show]))
  cat("\nSummary of the combined table (selected columns):\n")
  # Select key columns for summary
  summary_cols <- c("Class", "Area", "Compactness",
                    grep("NDVI_mean$|height_mad$|NDVI_skewness$|height_p80$", names(final_object_table), value = TRUE))
  summary_cols <- intersect(summary_cols, names(final_object_table))
  if(length(summary_cols) > 0) {
    print(summary(final_object_table[, summary_cols, drop=FALSE]))
  } else {
    cat("Could not find typical columns for summary.\n")
    print(summary(final_object_table[, 1:min(ncol(final_object_table), 5)])) 
  }
  
  cat("\nClass distribution in the final table:\n")
  print(table(final_object_table[["Class"]]))
  
  
  # --- 6. save the final table ---
  rds_output_file <- paste0(output_base_filename, ".rds")
  csv_output_file <- paste0(output_base_filename, ".csv")
  
  cat("\nSaving the combined object table to RDS:", rds_output_file, "\n")
  saveRDS(final_object_table, file = rds_output_file)
  cat("RDS table saved successfully.\n")
  
  cat("\nSaving the combined object table to CSV:", csv_output_file, "\n")
  write.csv(final_object_table, file = csv_output_file, row.names = FALSE)
  cat("CSV table saved successfully.\n")
  
} else {
  cat("No object data was successfully extracted from any pairs. Final table not created.\n")
}

cat("\nScript finished.\n")

