# Install required CRAN packages for the FUBIOO Altes Land OBIA + Random Forest pipeline
# Reference environment from the manuscript:
#   - R 4.5.1
#   - lidR 4.2.1
#   - QGIS 3.38.3-Grenoble (for i.segment region-growing segmentation)

required_packages <- c(
  "lidR",
  "terra",
  "sf",
  "dplyr",
  "stringr",
  "moments",
  "randomForest",
  "RColorBrewer"
)

installed <- rownames(installed.packages())
missing_packages <- setdiff(required_packages, installed)

if (length(missing_packages) > 0) {
  message("Installing missing CRAN packages: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, dependencies = TRUE)
} else {
  message("All required CRAN packages are already installed.")
}

cat("\n--- R Environment Summary ---\n")
cat("R version:", R.version.string, "\n\n")
cat("Installed package versions:\n")
for (pkg in required_packages) {
  ver <- tryCatch(as.character(packageVersion(pkg)), error = function(e) "NOT INSTALLED")
  cat(sprintf("  %-14s %s\n", pkg, ver))
}
