# QGIS Segmentation, Training Annotation & Regional Adaptation Guide

This document describes the manual and QGIS-based steps that sit between the R scripts in [`scripts/`](../scripts/) and explains how to adapt the Altes Land example pipeline to other German fruit-growing regions.

---

## 1. Region-Growing Segmentation in QGIS (`3.38.3-Grenoble`)

Between [`scripts/00_preprocess_als_dop.R`](../scripts/00_preprocess_als_dop.R) and [`scripts/01_extract_training_features.R`](../scripts/01_extract_training_features.R) / [`scripts/02_extract_segment_features.R`](../scripts/02_extract_segment_features.R), the 6-band standing-vegetation raster stacks (`R, G, B, I, NDVI, Z` at 0.2 m resolution) are segmented into individual vegetation objects:

1. Open **QGIS 3.38.3-Grenoble** with GRASS GIS processing enabled.
2. Load each 6-band stack GeoTIFF from `data/altes_land/stack/` (CRS: `EPSG:25832`).
3. Run the GRASS **region-growing segmentation** algorithm (`i.segment`) on each stack to delineate permanent crop rows, trees, and shrubs/hedges as distinct segments.
   * **User-tunable parameters:** Similarity threshold, minimum segment size (`minsize`), and band weighting are user-tunable and should be adjusted to your region's ALS point density and orthophoto contrast/season.
4. Export each resulting integer segment-ID label raster as a `.tif` file into `data/altes_land/segments/`, ensuring the filename contains the corresponding buffer identifier (`1d`, `2d`, `2k`, `3d`, `3k`, `4d`, `4k`, `5d`, `5k`).

---

## 2. Training Polygon Sampling Protocol

Training polygons were sampled per buffer zone using ALS height information (`Z`), 20 cm RGBI TrueDOPs, and Google Satellite imagery as visual references. Save one shapefile per buffer identifier in `data/altes_land/train/` containing an integer/numeric class column named `class_id` (matching `CLASS_FIELD` in [`config.R`](../config.R)).

### Class Definitions (Manuscript Section *Training Data*)

| Class | Scope & Annotation Rules |
| :--- | :--- |
| **Permanent crops** | Apple and pear orchard rows (plus vineyards and hops where present), including hail-net-covered rows. |
| **Trees** | Single trees, tree groups, forest stands, and urban trees with a mean height **> 5 m**, as well as sparse orchard meadows > 5 m. |
| **Shrub / Hedge** | Low-growing boundary hedgerows, isolated shrub patches, vegetated ditches, and transitional field-margin vegetation with a mean height **< 5 m**. |
| **Residuals** *(other regions only)* | Non-vegetation objects (cable lines, cars, garages, building remnants, swimming pools). Not needed in Altes Land due to clean ALS pre-classification. |

* **Mixed-segment tie-breaker:** If segmentation merges objects from multiple classes into one polygon, assign the segment to the class covering the **largest proportion of its area**.
* **Iterative refinement:** In the study, equal sample counts per class were targeted initially, followed by targeted sampling in high-error areas.

---

## 3. Post-Processing & Accuracy Assessment

* **Minimum Mapping Unit (MMU):** For final map visualization, polygons smaller than **1 m²** were removed. This filter was applied **only for visualization** and **not** before validation.
* **Area-Adjusted Validation:** Accuracy metrics in the paper were computed using stratified random sampling and the area-weighted ratio estimator of Olofsson et al. (2013, 2014) and Stehman (2014) to account for variable segment sizes in Geographic OBIA.

---

## 4. Adapting to Other Regions (Saxony, Lake Constance, Rhineland)

To apply this workflow outside Altes Land:

1. **CRS Reprojection:** Ensure all ALS and RGBI inputs are projected to `EPSG:25832` (e.g., Saxony data are originally delivered in `EPSG:25833`).
2. **ALS Pre-classification & OSM Building Masking:**
   * Update `VEG_CLASSES` in [`config.R`](../config.R) to match the state's ALS classification schema (e.g., `c(1, 2, 20)` in NRW, `c(2, 20)` in Baden-Württemberg, or all classes in Saxony/Rhineland-Palatinate).
   * Where buildings are not separately pre-classified in ALS (Saxony, Rhineland), download OpenStreetMap building footprints in QGIS using **QuickOSM (`2.5.1`)** and mask them out of the raster stack prior to `i.segment`.
3. **4th Class (`Residuals`):** Include a `Residuals` class in `class_id` when non-vegetation returns (cars, cable lines, solar panels, poles) remain in the stack.
4. **Region-Specific Model Training:** Train a dedicated Random Forest model per region rather than transferring a trained model across regions with different orthophoto dates or phenological states.
