# ==============================================================================
# Centralized Configuration — FUBIOO Altes Land Example Pipeline
# ==============================================================================
# Base data directory can be overridden via the FUBIOO_DATA_DIR environment
# variable without editing this file, e.g.:
#   Sys.setenv(FUBIOO_DATA_DIR = "D:/Fubioo/north")
# ==============================================================================

DATA_DIR <- Sys.getenv("FUBIOO_DATA_DIR", unset = file.path("data", "altes_land"))

# --- Input / Output Directories ---
DIR_LAS        <- file.path(DATA_DIR, "las")
DIR_BUFFERS    <- file.path(DATA_DIR, "buffer")
DIR_RGBI       <- file.path(DATA_DIR, "rgbi")
DIR_CHM        <- file.path(DATA_DIR, "chm")
DIR_RGBI_CLIP  <- file.path(DATA_DIR, "rgbi_clip")
DIR_STACK      <- file.path(DATA_DIR, "stack")
DIR_SEGMENTS   <- file.path(DATA_DIR, "segments")
DIR_TRAIN      <- file.path(DATA_DIR, "train")
DIR_FEATURES   <- file.path(DATA_DIR, "features")
DIR_CLASSIFIED <- file.path(DATA_DIR, "classified")

# Feature table output base paths (.rds and .csv are appended)
FILE_TRAINING_FEATURES_BASE <- file.path(DIR_FEATURES, "altes_land_training_features")
FILE_SEGMENT_FEATURES_BASE  <- file.path(DIR_FEATURES, "altes_land_segment_features")

# --- Spatial & LiDAR Preprocessing Parameters ---
CRS_EPSG       <- 25832L             # ETRS89 / UTM zone 32N
VEG_CLASSES    <- c(2L, 3L, 4L, 5L)  # Ground + low/medium/high vegetation (Altes Land)
CHM_RES        <- 0.2                # 20 cm raster resolution matching TrueDOP
MIN_HEIGHT_M   <- 0.5                # Exclude residual vegetation < 0.5 m
NDVI_THRESHOLD <- 0                  # Pragmatic leaf-off/on compromise threshold

# --- Standardized Raster Stack & Feature Schema ---
EXPECTED_BANDS <- c("R", "G", "B", "I", "NDVI", "Z")
STAT_NAMES <- c(
  "mean", "sd", "min", "max", "median",
  "p20", "p80", "cov", "mad", "skewness", "kurtosis"
)

# --- Study Buffer Identifiers (Altes Land: 5 demo/control orchard pairs) ---
BUFFER_IDS  <- c("1d", "2d", "2k", "3d", "3k", "4d", "4k", "5d", "5k")
CLASS_FIELD <- "class_id"

# --- Random Forest Parameters ---
RF_NTREE <- 1000L
RF_SEED  <- 42L
