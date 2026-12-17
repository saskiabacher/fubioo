# ==============================================================================
# Step 00: Airborne Laser Scanning (ALS) & RGBI TrueDOP Pre-processing & Fusion
# ==============================================================================
# Authors: Lennart Eichfuss, Saskia Bacher (Julius Kühn Institute)
#
# Workflow:
#   1. Load pre-classified ALS (.laz), assign EPSG:25832 BEFORE filtering
#      vegetation/ground classes, normalize heights (kNN-IDW), rasterize to
#      0.2 m CHM, mask heights < 0.5 m, and fill small gaps with a 3x3 focal
#      mean.
#   2. Mosaic RGBI TrueDOP tiles, clip to each buffer polygon, and compute NDVI.
#   3. Pair each buffer's RGBI and CHM rasters by buffer stem, resample RGBI
#      to the CHM grid, stack to 6 standardized bands (R, G, B, I, NDVI, Z),
#      and mask out missing CHM or NDVI < 0 pixels.
#
# Next step after running this script:
#   Segment the output stacks in QGIS 3.38.3 using GRASS i.segment
#   (see docs/workflow_qgis_segmentation.md).
# ==============================================================================

source("config.R")
source(file.path("R", "utils.R"))

library(lidR)
library(sf)
library(terra)

# Ensure output directories exist
dir.create(DIR_CHM, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_RGBI_CLIP, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_STACK, recursive = TRUE, showWarnings = FALSE)

# Validate required inputs
files_las <- list.files(DIR_LAS, pattern = "\\.laz$", recursive = TRUE, full.names = TRUE)
if (length(files_las) == 0L) stop("No .laz files found in: ", DIR_LAS)

buf_files <- list.files(DIR_BUFFERS, pattern = "\\.shp$", full.names = TRUE)
if (length(buf_files) == 0L) stop("No buffer shapefiles found in: ", DIR_BUFFERS)

rgbi_files <- list.files(DIR_RGBI, pattern = "\\.tif$", full.names = TRUE)
if (length(rgbi_files) == 0L) stop("No RGBI .tif files found in: ", DIR_RGBI)

# --- 1. Canopy Height Model (CHM) from ALS ------------------------------------
cat("Reading", length(files_las), "LAZ files...\n")
las <- readLAS(files_las, select = "ianrcp")
lidR::st_crs(las) <- CRS_EPSG

# Select ground and vegetation classes (Altes Land: 2, 3, 4, 5)
veg <- filter_poi(las, Classification %in% VEG_CLASSES)

focal_window <- matrix(1, nrow = 3L, ncol = 3L)

for (buffer_path in buf_files) {
  buffer_stem <- tools::file_path_sans_ext(basename(buffer_path))
  cat("Computing CHM for buffer:", buffer_stem, "\n")

  buf <- terra::vect(buffer_path)
  las_roi <- clip_roi(veg, sf::st_as_sf(buf))

  lasnorm <- normalize_height(las_roi, knnidw(), na.rm = TRUE)
  chm_raw <- rasterize_canopy(lasnorm, res = CHM_RES, algorithm = p2r())

  # Exclude residual vegetation below minimum height threshold (0.5 m)
  chm_raw[chm_raw < MIN_HEIGHT_M] <- NA

  # Fill small canopy gaps and re-crop/mask to exact buffer boundary
  chm_filled <- terra::focal(chm_raw, focal_window, fun = fill_chm_na)
  chm_crop <- terra::mask(terra::crop(chm_filled, terra::ext(buf)), buf)
  names(chm_crop) <- "Z"

  out_chm <- file.path(DIR_CHM, paste0(buffer_stem, "_chm0.5_fil_clip.tif"))
  terra::writeRaster(chm_crop, out_chm, overwrite = TRUE)
}

# --- 2. Clip RGBI TrueDOPs & Calculate NDVI -----------------------------------
cat("Mosaicking", length(rgbi_files), "RGBI tiles...\n")
rgbi_mosaic <- terra::mosaic(terra::sprc(lapply(rgbi_files, terra::rast)))

for (buffer_path in buf_files) {
  buffer_stem <- tools::file_path_sans_ext(basename(buffer_path))
  cat("Clipping RGBI + computing NDVI for buffer:", buffer_stem, "\n")

  buf <- terra::vect(buffer_path)
  rgbi_clip <- terra::mask(terra::crop(rgbi_mosaic, terra::ext(buf)), buf)

  names(rgbi_clip) <- c("R", "G", "B", "I")
  rgbi_clip$NDVI <- (rgbi_clip$I - rgbi_clip$R) / (rgbi_clip$I + rgbi_clip$R)

  out_rgbi <- file.path(DIR_RGBI_CLIP, paste0(buffer_stem, "_rgbi.tif"))
  terra::writeRaster(rgbi_clip, out_rgbi, overwrite = TRUE)
}

# --- 3. Pair RGBI & CHM by Buffer, Stack, and Mask Non-Vegetation -------------
cropped_files <- list.files(DIR_RGBI_CLIP, pattern = "_rgbi\\.tif$", full.names = TRUE)
chm_files     <- list.files(DIR_CHM, pattern = "_chm0\\.5_fil_clip\\.tif$", full.names = TRUE)

for (cropped_file in cropped_files) {
  buffer_stem <- sub("_rgbi\\.tif$", "", basename(cropped_file))
  expected_chm <- file.path(DIR_CHM, paste0(buffer_stem, "_chm0.5_fil_clip.tif"))

  if (!file.exists(expected_chm)) {
    warning("No matching CHM file found for buffer '", buffer_stem, "': ", expected_chm, ". Skipping.")
    next
  }

  cat("Stacking and masking buffer:", buffer_stem, "\n")
  rgbi_img   <- terra::rast(cropped_file)
  chm_raster <- terra::rast(expected_chm)

  rgbi_resampled <- terra::resample(rgbi_img, chm_raster, method = "cubic")
  stacked_raster <- c(rgbi_resampled, chm_raster)
  stacked_raster <- standardize_stack_bands(stacked_raster, EXPECTED_BANDS)

  # Mask out pixels without CHM height or with NDVI < 0
  stacked_raster[is.na(stacked_raster$Z)] <- NA
  stacked_raster[stacked_raster$NDVI < NDVI_THRESHOLD] <- NA

  out_stack <- file.path(DIR_STACK, paste0(buffer_stem, "_stack_ndvi0_chm0.5.tif"))
  terra::writeRaster(stacked_raster, out_stack, overwrite = TRUE)
}

cat("\nPre-processing complete.\n")
cat("Next step: Segment stacks in QGIS 3.38.3 using GRASS i.segment (see docs/workflow_qgis_segmentation.md).\n")
