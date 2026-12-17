# FUBIOO — Automated Extraction of Woody Vegetation Surrounding Orchards

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-4.5.1-276DC3.svg?logo=r&logoColor=white)](install_packages.R)
[![QGIS](https://img.shields.io/badge/QGIS-3.38.3--Grenoble-589632.svg?logo=qgis&logoColor=white)](docs/workflow_qgis_segmentation.md)
[![Project](https://img.shields.io/badge/Project-FUBIOO-green.svg)](https://wissen.julius-kuehn.de/FUBIOO/)

**Companion code repository for the research paper:**
> **Automated extraction of woody vegetation surrounding orchards from LiDAR and multispectral images**
> Saskia Bacher¹, Lennart Eichfuss¹, Burkhard Golla¹
> ¹ *Institute for Strategies and Technology Assessment, Julius Kühn Institute – Federal Research Centre for Cultivated Plants, Stahnsdorfer Damm 81, 14532 Kleinmachnow, Germany*
> Correspondence: `saskia.bacher@julius-kuehn.de`

---

## Overview

Integrated Pest Management (IPM) relies on functional biodiversity supported by semi-natural woody vegetation (trees, shrubs, and hedgerows) surrounding orchards. This repository implements the **object-based image analysis (OBIA) + Random Forest** workflow developed in the **FUBIOO** project to separate permanent crop rows (apple and pear orchards) from semi-natural woody vegetation at **20 cm spatial resolution** by fusing airborne laser scanning (ALS) point clouds with RGBI true orthophotos.

In accordance with the manuscript's **Code Availability** statement, this repository provides the complete, reproducible **Altes Land** example pipeline (`EPSG:25832`, 9 study buffers across 5 orchard pairs). While the **workflow is transferable** across regions, **trained Random Forest models are region-specific** due to seasonal and sensor differences in orthophoto acquisition.

---

## Workflow Architecture

```mermaid
flowchart LR
    A["ALS Point Clouds (.laz)<br/>Leaf-off, pre-classified"] --> B["00_preprocess_als_dop.R<br/>Normalize (kNN-IDW), 0.2 m CHM,<br/>height >= 0.5 m, 3x3 gap-fill"]
    C["TrueDOPs (.tif, RGBI)<br/>20 cm resolution"] --> B
    B --> D["00_preprocess_als_dop.R<br/>NDVI >= 0 mask & 6-band stack<br/>(R, G, B, I, NDVI, Z)"]
    D --> E["QGIS 3.38.3 + GRASS i.segment<br/>Region-growing segmentation<br/>+ Training polygon sampling"]
    E --> F["01_extract_training_features.R<br/>69 features for labeled segments"]
    E --> G["02_extract_segment_features.R<br/>69 features for all segments"]
    F --> H["03_train_predict_rf.R<br/>Random Forest (1000 trees)<br/>+ Classified 20 cm GeoTIFFs"]
    G --> H
    H --> I["Post-processing & Validation<br/>MMU >= 1 m² (visualization)<br/>Olofsson/Stehman area-adjusted accuracy"]
```

---

## Repository Structure

```text
fubioo/
├── README.md                              # Project overview, results, and usage guide
├── CITATION.cff                           # Machine-readable citation metadata
├── LICENSE                                # MIT License
├── .gitignore                             # Ignores R artifacts and large geospatial data
├── config.R                               # Centralized paths, CRS, thresholds & RF parameters
├── install_packages.R                     # CRAN dependency installer & version report
├── R/
│   └── utils.R                            # Shared CRS, geometry & 11-stat extraction helpers
├── scripts/
│   ├── 00_preprocess_als_dop.R            # ALS CHM + RGBI NDVI + 20 cm raster stack
│   ├── 01_extract_training_features.R     # 69-feature extraction for training polygons
│   ├── 02_extract_segment_features.R      # 69-feature extraction for segmented rasters
│   └── 03_train_predict_rf.R              # Random Forest training, prediction & GeoTIFF export
├── docs/
│   └── workflow_qgis_segmentation.md      # QGIS i.segment, annotation & regional adaptation guide
└── data/
    └── README.md                          # Expected directory layout & open-data portal links
```

---

## Study-Wide Classification Performance

Across 42 orchards (500 m buffers) in four German fruit-growing regions, the workflow achieved the following **area-adjusted** accuracies (Olofsson et al. 2013, 2014; Stehman 2014). **Altes Land** (bundled in this repository) had the highest ALS point density (>40 pts/m²), pre-classified vegetation/ground returns, single-date May 2024 orthophotos, and required no `Residuals` class:

| Region | Training Segments | Area-Adjusted OA (Unadjusted) | Permanent Crops F1 | Trees F1 | Shrub/Hedge F1 | Residuals F1 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Altes Land (North)** *(this repo)* | **2,286** (3 classes) | **0.96** (0.88) | **0.97** | **0.99** | **0.90** | *n/a* |
| Saxony (East) | 3,125 (4 classes) | 0.89 (0.81) | 0.95 | 0.92 | 0.62 | 0.34 |
| Lake Constance (South) | 1,770 (4 classes) | 0.95 (0.71) | 0.96 | 0.97 | 0.84 | 0.57 |
| Rhineland (West) | 4,072 (4 classes) | 0.89 (0.73) | 0.94 | 0.94 | 0.72 | 0.71 |

---

## Feature Set (69 Segment Predictors)

Each segment is described by 69 predictors (manuscript Table 5):

| Group | Metrics | Count |
| :--- | :--- | :---: |
| **Geometry** | `Area`, `Perimeter`, Polsby–Popper `Compactness` | 3 |
| **Spectral (R, G, B, I, NDVI)** | `mean`, `sd`, `min`, `max`, `median`, `p20`, `p80`, `cov`, `mad`, `skewness`, `kurtosis` (11 × 5 bands) | 55 |
| **Height (Z)** | Same 11 summary statistics computed on the 0.2 m CHM (`Z`) | 11 |
| **Total** | | **69** |

---

## Software & Environment

* **R** (developed/tested with R `4.5.1`; verified with R `4.5.0+`)
  * `lidR` (`4.2.1` in manuscript), `terra`, `sf`, `dplyr`, `stringr`, `moments`, `randomForest`, `RColorBrewer`
* **QGIS** (`3.38.3-Grenoble`) with GRASS `i.segment` for region-growing segmentation
* **QuickOSM** (`2.5.1`) — only required when adapting to regions without pre-classified ALS buildings (e.g., Saxony, Rhineland)

Install R dependencies:

```r
source("install_packages.R")
```

---

## Quickstart (Altes Land Example)

1. **Clone the repository**
   ```bash
   git clone https://github.com/saskiabacher/fubioo.git
   cd fubioo
   ```
2. **Install R packages**
   ```bash
   Rscript install_packages.R
   ```
3. **Prepare input data**
   Place your ALS `.laz` tiles, 500 m buffer `.shp` files (`1d`, `2d`, `2k`, `3d`, `3k`, `4d`, `4k`, `5d`, `5k`), and RGBI TrueDOP `.tif` files following [`data/README.md`](data/README.md). Optionally set `FUBIOO_DATA_DIR` or edit [`config.R`](config.R).
4. **Run Step 00 — ALS & RGBI Pre-processing**
   ```bash
   Rscript scripts/00_preprocess_als_dop.R
   ```
5. **Run Segmentation & Training Sampling in QGIS**
   Segment the 6-band stacks in `data/altes_land/stack/` using GRASS `i.segment` in QGIS `3.38.3-Grenoble`, and sample training polygons (`class_id`) following [`docs/workflow_qgis_segmentation.md`](docs/workflow_qgis_segmentation.md).
6. **Run Steps 01–03 — Feature Extraction & Random Forest Classification**
   ```bash
   Rscript scripts/01_extract_training_features.R
   Rscript scripts/02_extract_segment_features.R
   Rscript scripts/03_train_predict_rf.R
   ```
   Outputs are written to `data/altes_land/classified/` (`classified_raster_<id>.tif`, `rf_model.rds`, and `variable_importance.csv`).

> **Note on Post-processing & Validation:** In the manuscript, a minimum mapping unit (MMU) of **1 m²** was applied to the final classified maps for visualization only (not for accuracy assessment). Area-adjusted accuracies and confidence intervals were computed separately following Olofsson et al. (2013, 2014) and Stehman (2014).

---

## Data Sources & Attribution

Input ALS point clouds and True Orthophotos are publicly available from the German federal and state surveying authorities (manuscript Tables 1–3):

| Region | Data Type | Provider & License |
| :--- | :--- | :--- |
| Altes Land (Hamburg) | ALS (40+ pts/m²) / TrueDOP (20 cm) | [BKG Digital Twin Germany](https://www.bkg.bund.de/DE/Forschung/Projekte/Digitaler-Zwilling/Digitaler-Zwilling_cont.html) / [© GeoBasis-DE / LGV](https://geoportal-hamburg.de/#) (`dl-de/by-2-0`) |
| Altes Land (Lower Saxony) | ALS (40+ pts/m²) / TrueDOP (20 cm) | BKG / [© GeoBasis-DE / LGLN](https://ni-lgln-opengeodata.hub.arcgis.com/) (`dl-de/by-2-0`) |
| Saxony | ALS (4+ pts/m²) / TrueDOP (20 cm) | [GeoSN](https://www.geodaten.sachsen.de/downloadbereich-digitale-hoehenmodelle-4851.html) (`dl-de/by-2-0`) |
| Lake Constance (BW) | ALS (8 pts/m²) / TrueDOP (20 cm) | [LGL Baden-Württemberg](https://www.lgl-bw.de/Produkte/3D-Produkte/Laserscandaten/ALS_3/index.html) (`dl-de/by-2-0`) |
| Rhineland (NRW) | ALS (4–10 pts/m²) / TrueDOP (10→20 cm) | [© GeoBasis-DE / NRW](https://www.opengeodata.nrw.de/produkte/geobasis/hm/3dm_l_las/3dm_l_las/) (`dl-de/by-2-0`) |
| Rhineland (RP) | ALS (4+ pts/m²) / TrueDOP (20 cm) | [© GeoBasis-DE / LVermGeoRP](https://geoshop.rlp.de/opendata-laserpunkte.html) (`dl-de/by-2-0`) |
| Saxony & Rhineland masks | Building footprints | [OpenStreetMap contributors](https://planet.openstreetmap.org) (via QuickOSM 2.5.1) |

---

## Citation

If you use this code or workflow, please cite the accompanying manuscript and software repository (see [`CITATION.cff`](CITATION.cff)):

```bibtex
@article{bacher2026woody,
  author  = {Bacher, Saskia and Eichfuss, Lennart and Golla, Burkhard},
  title   = {Automated extraction of woody vegetation surrounding orchards from LiDAR and multispectral images},
  year    = {2026},
  note    = {Manuscript in preparation / submitted; code available at https://github.com/saskiabacher/fubioo}
}
```

---

## Data & Code Availability

* **Code:** Available in this repository (`https://github.com/saskiabacher/fubioo`) as an example workflow for the Altes Land fruit-growing region.
* **Data:** Training/validation datasets and final classification rasters are available from the corresponding author (`saskia.bacher@julius-kuehn.de`) upon reasonable request.

## Funding

This work was created as part of the project **FUBIOO** (*Modell- und Demonstrationsvorhaben zur Stärkung der funktionellen Biodiversität für eine nachhaltige Produktion im Obstanbau*), supported by funds of the Federal Ministry of Food and Agriculture (**BMEL**) based on a decision of the Parliament of the Federal Republic of Germany via the Federal Office for Agriculture and Food (**BLE**), **grant number 2822MD100**.

## AI-Assisted Tools Disclosure

Consistent with the manuscript declaration, AI-assisted tools were used for limited language support and to assist with coding. All scientific content, methodological workflow, data analysis, interpretation, and verification were conducted by the authors, who take full responsibility for the repository.

## License

This project is licensed under the [MIT License](LICENSE).
