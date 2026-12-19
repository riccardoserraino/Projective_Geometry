# Camera Calibration and Plane Localization from Symmetric Planar Drawings

MATLAB pipeline that recovers the geometry of a ground plane and the camera that observes it, using only pairs of symmetric points (Image Analysis and Computer Vision, Politecnico di Milano).

**Scene.** Two planar drawings (a painting and a house) lie on a ground plane π. Each drawing is symmetric about an axis, but the axes and the outer borders of the drawings are not visible. The scene is photographed twice (`img1`, `img2`) by the same uncalibrated *natural* camera (zero skew, unit aspect ratio). The only usable features are **pairs of symmetric points** (P, P').

## Pipeline

| Point | Goal | Script |
|---|---|---|
| 1 | Find the vanishing line of the ground plane π in Image 1 | `point1.m` (clicked pairs), `point1_auto.m` (automatic pairs) |
| 2 | Find the image of the symmetry axis of each drawing in Image 1 | `point2.m` |
| 3 | Rectify the ground plane (Euclidean), then measure the angle between the two axes and the coordinates of some pairs | `point3.m` |
| 4 | Estimate the calibration matrix K of the camera, using both images | `point4.m` |
| 5 | Localize the ground plane with respect to the camera, for both images, and plot the camera positions in 3D | `point5.m` |

Each point uses the results of the previous ones. Run the scripts in order: 1 → 2 → 3 → 4 → 5, setting `imgName` to `img1` and then `img2` where needed (points 1–3).

## How to run
1. Open MATLAB in `scripts/`. You need the Image Processing Toolbox, the Computer Vision Toolbox (SIFT, `matchFeatures`) and the Statistics and Machine Learning Toolbox (`pdist` in RANSAC).
2. Run `point1.m` (or `point1_auto.m`). The first time it asks you to click the symmetric pairs (or to select the region of interest for each painting), and saves them in `data/pairs_<img>.mat`. Later runs reload them.
3. Run `point2.m`, `point3.m`, `point4.m`, `point5.m`.
4. Figures (`.png`) and numerical results (`.mat`, `.txt` for the report) are saved in `results/<point>/<img>/`.

## Repository structure
```
ws/
├── README.md            this file
├── labs.txt             which lab code (../labs) each point uses
├── docs/                assignment and delivery instructions (PDF)
├── data/
│   ├── img1.jpg, img2.jpg        the two images
│   ├── pairs_<img>.mat           clicked symmetric pairs (point1.m)
│   ├── pairs_auto_<img>.mat      SIFT + RANSAC pairs (point1_auto.m)
│   └── roi_<img>.mat             polygons around the drawings (point1_auto.m)
├── scripts/             one script per point + utils/ (see scripts/README.md)
└── results/             figures and numerical results, one folder per point
    ├── point1/, point1_auto/, point2/, point3/   (one subfolder per image)
    └── point4/, point5/
```

Details on the scripts and on the techniques used: [scripts/README.md](scripts/README.md).
