# ==============================================================================
# Shared Geospatial & Feature-Extraction Utilities
# ==============================================================================

#' Fill NA center cell in a 3x3 focal window using valid neighbor mean
#'
#' Returns \code{NA_real_} (instead of \code{NaN}) when all cells in the window
#' are \code{NA}.
#'
#' @param x Numeric vector of focal window values.
#' @param i Index of the center cell (default 5 for a 3x3 window).
#' @return Numeric scalar.
fill_chm_na <- function(x, i = 5L) {
  if (is.na(x[i])) {
    if (all(is.na(x))) {
      return(NA_real_)
    }
    return(mean(x, na.rm = TRUE))
  }
  x[i]
}

#' Standardize layer names on a 6-band RGBI + NDVI + CHM stack
#'
#' @param r A \code{terra::SpatRaster} object.
#' @param expected_bands Character vector of expected layer names.
#' @return The input \code{SpatRaster} with standardized names if layer counts match.
standardize_stack_bands <- function(r, expected_bands = EXPECTED_BANDS) {
  if (terra::nlyr(r) == length(expected_bands)) {
    names(r) <- expected_bands
  } else {
    warning(
      "Raster has ", terra::nlyr(r), " layers, expected ",
      length(expected_bands), ". Keeping existing band names."
    )
  }
  r
}

#' Align a SpatVector's CRS to match a reference SpatRaster
#'
#' @param vec A \code{terra::SpatVector} object.
#' @param ras A reference \code{terra::SpatRaster} object.
#' @param id Optional identifier string for logging.
#' @return A \code{SpatVector} in the raster's CRS.
align_vector_crs <- function(vec, ras, id = "") {
  raster_crs <- terra::crs(ras)
  vector_crs <- terra::crs(vec)

  if (raster_crs == "") {
    stop("Raster CRS is undefined for identifier '", id, "'.")
  }

  if (vector_crs == "") {
    warning("Vector CRS is undefined for '", id, "'; assigning raster CRS.")
    terra::crs(vec) <- raster_crs
    return(vec)
  }

  if (raster_crs != vector_crs) {
    message("    CRS mismatch for '", id, "'. Reprojecting vector to raster CRS...")
    vec <- terra::project(vec, raster_crs)
  }
  vec
}

#' Compute geometric metrics (Area, Perimeter, Compactness) for polygons
#'
#' Uses Polsby-Popper compactness: (4 * pi * Area) / Perimeter^2.
#'
#' @param vec A \code{terra::SpatVector} of polygons.
#' @param id Optional identifier string for warnings.
#' @return A \code{data.frame} with \code{PolygonID}, \code{Area},
#'   \code{Perimeter}, and \code{Compactness}.
compute_geometry_metrics <- function(vec, id = "") {
  if (terra::is.lonlat(vec)) {
    warning("Vector CRS for '", id, "' is geographic (lon/lat); area/perimeter may be inaccurate.")
  }

  area_m2 <- terra::expanse(vec)
  perim_m <- terra::perim(vec)
  compactness <- ifelse(
    perim_m > 0 & area_m2 > 0,
    (4 * pi * area_m2) / (perim_m^2),
    NA_real_
  )

  data.frame(
    PolygonID   = seq_len(nrow(vec)),
    Area        = area_m2,
    Perimeter   = perim_m,
    Compactness = compactness
  )
}

#' Calculate 11 pixel-value summary statistics per polygon/segment
#'
#' Computes mean, sd, min, max, median, p20, p80, coefficient of variation (cov),
#' median absolute deviation (mad), skewness, and kurtosis.
#'
#' @param x Numeric vector of extracted pixel values.
#' @param na.rm Logical; remove \code{NA} values before calculation.
#' @return Named numeric vector of length 11.
calculate_polygon_stats <- function(x, na.rm = TRUE) {
  if (na.rm) {
    x <- x[!is.na(x)]
  }

  n <- length(x)
  if (n == 0L) {
    return(c(
      mean = NA_real_, sd = NA_real_, min = NA_real_, max = NA_real_,
      median = NA_real_, p20 = NA_real_, p80 = NA_real_,
      cov = NA_real_, mad = NA_real_,
      skewness = NA_real_, kurtosis = NA_real_
    ))
  }

  mean_val   <- mean(x)
  sd_val     <- if (n > 1L) stats::sd(x) else NA_real_
  min_val    <- min(x)
  max_val    <- max(x)
  median_val <- stats::median(x)

  quantiles_val <- stats::quantile(x, probs = c(0.20, 0.80), type = 7, names = FALSE)
  p20_val <- quantiles_val[1]
  p80_val <- quantiles_val[2]

  cov_val <- if (!is.na(mean_val) && mean_val != 0 && !is.na(sd_val)) {
    sd_val / mean_val
  } else {
    NA_real_
  }

  mad_val <- stats::mad(x, center = median_val, constant = 1.4826, na.rm = FALSE)

  skewness_val <- if (n >= 3L && !is.na(sd_val) && sd_val > 1e-8) {
    tryCatch(moments::skewness(x, na.rm = FALSE), error = function(e) NA_real_)
  } else {
    NA_real_
  }

  kurtosis_val <- if (n > 3L && !is.na(sd_val) && sd_val > 1e-8) {
    tryCatch(moments::kurtosis(x, na.rm = FALSE), error = function(e) NA_real_)
  } else {
    NA_real_
  }

  c(
    mean = mean_val, sd = sd_val, min = min_val, max = max_val,
    median = median_val, p20 = p20_val, p80 = p80_val,
    cov = cov_val, mad = mad_val,
    skewness = skewness_val, kurtosis = kurtosis_val
  )
}

#' Remove rows where all extracted statistic columns are NA
#'
#' @param df Combined feature \code{data.frame}.
#' @param band_names Character vector of raster band prefixes.
#' @param non_stat_cols Character vector of non-statistic metadata/geometry columns.
#' @return Filtered \code{data.frame}.
filter_all_na_stats <- function(df, band_names, non_stat_cols) {
  potential_stat_cols <- setdiff(names(df), non_stat_cols)
  band_pattern <- paste0("^(", paste(band_names, collapse = "|"), ")_")
  stat_cols <- potential_stat_cols[grepl(band_pattern, potential_stat_cols)]

  if (length(stat_cols) == 0L) {
    stat_cols <- potential_stat_cols[grepl("_", potential_stat_cols)]
    if (length(stat_cols) > 0L) {
      message("      Note: Using '_' fallback pattern to identify statistic columns.")
    }
  }

  if (length(stat_cols) == 0L) {
    warning("Could not identify any statistic columns for NA filtering.")
    return(df)
  }

  keep <- apply(df[, stat_cols, drop = FALSE], 1, function(row) !all(is.na(row)))
  n_removed <- sum(!keep)
  if (n_removed > 0L) {
    cat("      Removed", n_removed, "objects with no valid pixel statistics (all NA).\n")
  }
  df[keep, , drop = FALSE]
}

#' Match exactly one file in a vector of paths by fixed identifier substring
#'
#' @param files Character vector of file paths.
#' @param id Buffer identifier string.
#' @param label Human-readable file type label for warnings.
#' @return Single matched file path, or \code{NULL} if 0 or >1 matches found.
match_single_file <- function(files, id, label = "file") {
  matches <- files[stringr::str_detect(basename(files), stringr::fixed(id))]
  if (length(matches) != 1L) {
    warning(
      "Expected 1 ", label, " for identifier '", id, "', found ",
      length(matches), ". Skipping."
    )
    return(NULL)
  }
  matches[1]
}
