# fubioo

Object-Based Classification of Woody Vegetation & Permanent Crops — Altes Land Example (20 cm RGBI + ALS)

Single-region demonstration for Altes Land using winter ALS (2021/22) and May 2024 orthophotos. The repository showcases the full transferable pipeline—segmentation, feature extraction (69 segment metrics: geometry, RGBI/NDVI spectral indices, height statistics), and random forest classification—applied to one region with clean, pre-classified vegetation data .

Why Altes Land?

    Best preconditions in the study: ALS already pre-classified for ground/vegetation; very high point density (>40 pts/m²); orthophotos from a single date (May 2024) .
    No residual/non-vegetation class required, simplifying the example .

Classes & Performance (area-adjusted F1)

    Permanent crops: 0.97
    Trees: 0.99
    Shrub/Hedge: 0.90 

Data aspects

    20 cm resolution true-orthophotos (RGBI) + ALS point clouds
    Leaf-off acquisition; 69 segment features (3 geometric + 55 spectral + 11 height)
    Random forest: 1000 trees; 2286 training segments (762 per class) 


Notes

    The workflow is transferable between regions, but the trained model is region-specific due to seasonal spectral differences .
    This repo contains only the Altes Land processing scripts.
