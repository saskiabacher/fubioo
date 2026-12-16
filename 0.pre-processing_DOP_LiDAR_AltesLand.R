# lidar + dop data pre-processing and fusion 
# lennart eichfuss, saskia bacher 

# libraries
library(rgl)
library(raster)
library(lidR)
library(sf)
library(terra)

# --- calculate canopy height model raster and clip to buffer zones
# read las files 
inpath_las <- "Fubioo/north/data"
files_las <- list.files(inpath_las, "*.laz$", recursive = T, full.names = T)
files_las
las <- readLAS(files_las, select ="ianrcp")

# select point with pre classification as low medium high vegetation
veg <- filter_poi(las, Classification == 2|Classification == 3|Classification == 4|Classification == 5)

# define lidar files
lidR::st_crs(las) <- 25832

# fill data later with:
fill.na <- function(x, i=5) { if (is.na(x)[i]) { return(mean(x, na.rm = TRUE)) } else { return(x[i]) }}
w <- matrix(1, 3, 3)

# read area of interest
inpath_buf <- "Fubioo/north/buffer"
# output dir
output_dir <- "Fubioo/north/chm"

# get a list of all buffer area files
buf_files <- list.files(inpath_buf, pattern = "\\.shp$", full.names = TRUE)

# loop through each buffer area and crop the ALS data
# calculate canopy height
for (buffer in buf_files) {
  # Read buffer
  buf <- vect(buffer)
  las_roi <- clip_roi(veg, sf::st_as_sf(buf))
  # calculate canopy height model
  lasnorm <- normalize_height(las_roi, knnidw(), na.rm = TRUE)
  chm1 <- rasterize_canopy(lasnorm, res = 0.2, algorithm = p2r())

  # remove points below 0.5m 
  chm1[chm1 < 0.5 ] <- NA
  
  # fill canopy height model gaps and clip to buffer
  filled <- terra::focal(chm1, w, fun = fill.na)
  # crop again as after fill the raster might be bigger than the buffer
  y <- crop(filled, ext(buf))
  filled_crop <- mask(y, buf)
  
  # generate the output filename (include CHM filename for uniqueness)
  output_filename <- paste0(tools::file_path_sans_ext(basename(buffer)), 
                            "_chm0.5_fil_clip") 
  output_path <- file.path(output_dir, output_filename)
  
  # write the stacked raster to the output directory
  writeRaster(filled_crop, paste0(filename = output_path, ".tif"), overwrite = TRUE)
}

# --- clip rgbi true dops to buffer areas and calculate ndvi
# define path
inpath_rgbi <- "Fubioo/north/rgbi"
inpath_buf <- "Fubioo/north/buffer"
output_dir <- "Fubioo/north/rgbi_clip"

# get a list of all image files
rgbi_files <- list.files(inpath_rgbi, pattern = "\\.tif$", full.names = TRUE)

# get a list of all buffer files
buf_files <- list.files(inpath_buf, pattern = "\\.shp$", full.names = TRUE)

# read all rgbi files
ab <- sprc(lapply(rgbi_files, rast))
rgbi <- mosaic(ab)
#crs(rgbi) <- "epsg:25832"

# Loop through each rgbi image file and crop it
for (buffer in buf_files) {
  # read buffer and clip
  buf <- vect(buffer)
  y <- crop(rgbi, ext(buf))
  rgbi_clip <- mask(y, buf)

  # calculate NDVI
  names(rgbi_clip) <- c("Red", "Green", "Blue", "NIR")
  rgbi_clip$NDVI <- (rgbi_clip$NIR - rgbi_clip$Red) / (rgbi_clip$NIR + rgbi_clip$Red)
  
  # generate the output filename (include CHM filename for uniqueness)
  output_filename <- paste0(tools::file_path_sans_ext(basename(buffer)), 
                            "_rgbi") 
  output_path <- file.path(output_dir, output_filename)
  
  # write the stacked raster to the output directory
  writeRaster(rgbi_clip, paste0(filename = output_path, ".tif"), overwrite = TRUE)
}

# --- stack chm and rgbi + ndvi and delete areas with low ndvi and no lidar data 
# define the directories
cropped_dir <- "Fubioo/north/rgbi_clip"
chm_dir <- "Fubioo/north/chm"
output_dir <- "Fubioo/north/stack"

# get a list of all cropped rgbi image files
cropped_files <- list.files(cropped_dir, pattern = "\\.tif$", full.names = TRUE)

# get a list of all CHM files
chm_files <- list.files(chm_dir, pattern = "\\.tif$", full.names = TRUE)

# loop through each cropped image file
for (cropped_file in cropped_files) {
  # read the cropped image
  cropped_img <- rast(cropped_file)
  for (chm_file in chm_files) {
    # read the CHM raster
    chm_raster <- rast(chm_file)
    
    # resample the RGBI image to match the CHM's extent and resolution
    cropped_img_resampled <- resample(cropped_img, chm_raster, method = "cubic") 
    stacked_raster <- c(cropped_img_resampled, chm_raster) 

    # filter areas where no chm data is available
    stacked_raster[is.na(stacked_raster$Z)] <- NA

    # filter areas with NDVI below 0
    stacked_raster[stacked_raster$NDVI < 0 ] <- NA
    
    # generate the output filename (include CHM filename for uniqueness)
    output_filename <- paste0(tools::file_path_sans_ext(basename(cropped_file)),"_na_ndvi0_", basename(chm_file)) 
    output_path <- file.path(output_dir, output_filename)
    
    # write the stacked raster to the output directory
    writeRaster(stacked_raster, paste0(filename = output_path, ".tif"), overwrite = TRUE)
        
  }}

## next step the pre-processed raster stack will be segmented in qgis with the tool i.sgegment.
## segements will be used for training data collection 


