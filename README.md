# Wisconsin Atrazine Prohibition Area — Difference-in-Differences Analysis

This repository contains the data, code, and results for a Difference-in-Differences (DiD) study estimating the causal effect of Wisconsin's atrazine prohibition areas (PAs) on atrazine and related metabolite concentrations in water samples.

## Background

Wisconsin established atrazine prohibition areas to reduce herbicide contamination in groundwater. This analysis uses a DiD design that compares water quality measurements inside versus outside PA boundaries, before versus after each PA was established, for four compounds:

| Storet Code | Compound |
|---|---|
| 39033 | Atrazine |
| 46373 | De-ethyl atrazine |
| 46374 | Deisopropyl atrazine |
| 4442 | Diamino atrazine |

Mean DiD and quantile DiD (25th–98th percentiles) are estimated statewide (Wisconsin) and for Dane County as a sub-region.

## Repository Structure

```
├── code/
│   ├── functions.r                 # DiD estimators and plotting utilities
│   ├── DiD_analysis.r              # Main analysis: runs DiD and writes results/
│   ├── atrazine_summary_figure.r   # Data summary figure (detection counts + PA area)
│   ├── mean_did_figure.r           # Four-panel mean DiD figure
│   ├── quantile_did_figure.r       # Quantile DiD figure (90th/95th/98th)
│   └── TOC_figures.r               # TOC figures (PA map + DiD summary trend)
│
├── data/
│   ├── cleaned_Atrizine_data_all.csv       # Water quality samples with PA metadata
│   └── prohibition_shp/                    # Shapefile of prohibition area boundaries
│
├── results/                        # CSV outputs from DiD_analysis.r
│   ├── mean_DiD_CI.csv             # Mean DiD estimates — Wisconsin
│   ├── mean_DiD_CI_dane.csv        # Mean DiD estimates — Dane County
│   ├── quantile_DiD_CI.csv         # Quantile DiD estimates — Wisconsin
│   └── quantile_DiD_CI_dane.csv    # Quantile DiD estimates — Dane County
│
└── figures/                        # PNG outputs from figure scripts
    ├── atrazine_prohibition_area.png
    ├── dataset_statistics2.png
    ├── did_summary.png
    ├── mean_DiD_trends.png
    └── quantile_DiD.png
```

## How to Run

All scripts assume the working directory is the repository root. Run in the following order:

```r
source("code/DiD_analysis.r")           # 1. Estimate DiD → writes results/
source("code/atrazine_summary_figure.r") # 2. Data summary figure
source("code/mean_did_figure.r")         # 3. Mean DiD figure
source("code/quantile_did_figure.r")     # 4. Quantile DiD figure
source("code/TOC_figures.r")             # 5. TOC figures
```

`DiD_analysis.r` must be run first as the figure scripts read from `results/`.

## R Dependencies

```r
install.packages(c(
  "dplyr", "tidyr", "ggplot2", "patchwork", "scico",
  "zoo", "quantreg", "sf", "tigris"
))
```

## Methods

### Treatment Definition

- **Treated at time *t*:** sample taken within 1 km of a PA boundary after the PA was established (or after 1993 for pre-1993 PAs)
- **Control at time *t*:** sample taken more than 1 km from any PA boundary
- **Pre-treatment baseline:** all observations from the same location group strictly before year *t*

### DiD Estimator

The DiD estimate for year *t* is:

$$\text{DiD}_t = (\bar{Y}^{\text{treated}}_t - \bar{Y}^{\text{treated}}_{\text{pre}}) - (\bar{Y}^{\text{control}}_t - \bar{Y}^{\text{control}}_{\text{pre}})$$

Standard errors are computed as the square root of the sum of the four group variances. DiD is only reported for years where all four subgroups have ≥ 10 observations; remaining years are linearly interpolated and flagged in the `Interpolated` column.

Quantile DiD uses the same design with Maritz–Jarrett standard errors.

## Results

Results CSVs contain the following columns:

| Column | Description |
|---|---|
| `Year` | Calendar year (1994–2025) |
| `Did` | DiD point estimate (μg/L) |
| `SE` | Standard error |
| `lower` / `upper` | 95% confidence interval bounds |
| `Interpolated` | `TRUE` if the estimate was linearly interpolated |
| `Chemical` / `Quantile` | Grouping variable |
