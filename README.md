# Lattice Cluster-Growth Model and Fractal Analysis of Melanoma Lesion Boundaries

MATLAB code for simulating cluster growth on a two dimensional lattice and for estimating growth parameters from the boundary geometry of melanoma lesion images.


## Overview

Clusters grow from a single active cell on a 500 x 500 square lattice with four nearest neighbours. An active cell divides into a randomly chosen empty neighbouring site at rate

```
r = beta * exp(alpha * N_empty^2 / 4)
```

| Symbol | Meaning |
|---|---|
| `N_empty` | number of empty nearest neighbours of the cell |
| `alpha` | crowding sensitivity |
| `beta` | effective population-averaged proliferation rate |

Division events and waiting times are drawn with a Gillespie-type algorithm. Cells with no empty neighbours become inactive.

Lattice values: `0` = empty, `1` = active cell, `2` = inactive cell.

The fractal dimension `D` of the active boundary is measured by box counting. It is then used to infer `alpha` and the growth exponent `gamma` from relations fitted to the simulations:

```
D     = 1.0229 * exp(0.1482 * alpha)
gamma = -0.021 * alpha + 0.481
```

## Requirements

- MATLAB R2017a or later 
- Image Processing Toolbox (image analysis)
- Statistics and Machine Learning Toolbox (`confusionmat`, used in `Simulated_Image_analysis_CM.m`)

## Files

### Simulations

| File | Purpose | Output |
|---|---|---|
| `Growth_parameters.m` | Ensemble averages of time to grow a certain sized cluster | `.mat` file |
| `Fractal_dimension_cluster_area.m` | Mean and standard deviation of `D` as a function of cluster area | `.mat` file, plot |
| `Cluster_growth_boundary_mask_saving_simulation.m` | Generates simulated clusters and saves cropped masks of the active boundary | `.png` images |
| `Real_image_age_prediction.m` | Grows a cluster to a real lesion's area, using its inferred `alpha`, to estimate the growth time | `.mat` file |

### Image analysis

| File | Purpose | Output |
|---|---|---|
| `Image_boundary_draw_df_alpha_gamma_infer.m` | Extracts a lesion boundary and estimates `D`, `alpha` and `gamma`, with errors for `alpha` and `gamma` | Figures, printed values |
| `Simulated_Image_analysis_CM.m` | Infers `alpha` and `gamma` from the simulated masks and compares inferred with true `alpha` | `.mat` file, confusion matrix, RMSE |

### Data

| File | Contents |
|---|---|
| `Thresholds_saturation_value.csv` | ISIC identifiers of the 80 lesion images used, with the manually chosen saturation and value thresholds for each |

The images themselves are not included. They can be downloaded from the ISIC Archive using the identifiers in this file (see [Image source](#image-source)).

## Usage

Each script runs on its own. Set the parameters at the top of the script, then run it.

### Analyse a lesion image

1. Choose an image from `Thresholds_saturation_value.csv`, download it from the ISIC Archive, and save it next to the script.
2. In `Image_boundary_draw_df_alpha_gamma_infer.m`, set the image file name and its two thresholds:

   ```matlab
   img = imread('ISIC_0009883.jpg');
   mask = (S > 0.38) & (V < 0.9);   % S > S_thr, V < V_thr
   ```

3. Run the script. It keeps the largest connected region, extracts its boundary, and prints `D`, `alpha` and `gamma`.

### Estimate the growth time of a lesion

In `Real_image_age_prediction.m`, set `alpha` to the inferred value, `Area_max` to the lesion area in pixels, and `Beta` to the division rate. The estimated time is saved as `t`. Its unit is set by `Beta` (for example, days if `Beta` is per day) [We used days].

### Validate the method on simulated clusters

1. Run `Cluster_growth_boundary_mask_saving_simulation.m` for each `alpha` from 0.1 to 3.0 in steps of 0.1, with 100 runs each. Before each run, update both `alpha` and the output `folder`.
2. Set `folderPath` in `Simulated_Image_analysis_CM.m` and run it.

The true `alpha` values are assigned by file order, so the script expects exactly 3000 images, ordered by increasing `alpha`.

alpha classes affects growth: low (`alpha` < 1), Moderate (1 <= `alpha` < 2), high (`alpha` >= 2).

## Threshold selection

A pixel belongs to the lesion mask if its HSV saturation is above `S_thr` and its value (brightness) is below `V_thr`. Both were chosen manually for each image so that the mask covers the active dark region of the lesion.

Columns of `Thresholds_saturation_value.csv`:

| Column | Meaning |
|---|---|
| `ImageName` | ISIC identifier of the image |
| `S_thr` | saturation threshold |
| `V_thr` | value threshold |

HSV value ranges from 0 to 1. `V_thr = 1` therefore excludes only pixels at full brightness, and `V_thr > 1` applies no brightness limit (It effectively turns the brightness filter off).

## Notes

- Simulations use random numbers, so results vary slightly between runs. 
- Runs with large clusters and many repetitions can take a long time. Reduce `NumRuns` or `Area_max` for a quick test.

## Image source

The images are from the ISIC Archive (https://www.isic-archive.com) and are not redistributed here. Search the archive for an identifier, such as `ISIC_0009883`, to download the image. [Images analyzed in this work were obtained from the ISIC challenge datasets released between 2016 and 2019, which include contributions from sources such as HAM10000, MSK, and BCN20000]

## Disclaimer

For research use only. Not intended for clinical diagnosis.

## Citation

If you use this code, please cite: [Saha et al., Inferring Tumor Expansion Kinetics from Spatial Geometry via Stochastic on-Lattice Eden-C Growth Model]

## Contact

Dr. Dipa Saha, Center for Complex Systems, Queen Mary University of London, UK.
[email: dipa.phy91@gmail.com]

