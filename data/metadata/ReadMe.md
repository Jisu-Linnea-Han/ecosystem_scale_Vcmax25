# Metadata

This folder contains metadata files used for multi-site **Vcmax25** retrieval.

## 1. `metadata.csv`

`metadata.csv` contains information for all eddy covariance (EC) tower sites investigated in this study, including sites that were excluded from the final analysis. It contains four categories of metadata:

- **Site information** (e.g., location, measurement height, canopy height, plant functional type (PFT), and C3/C4 classification)
- **Data quality assessment** (e.g., years to exclude because of poor data quality, and sites excluded because of insufficient data or poor data quality)
- **Growing season (GS) detection** (e.g., the method used to define the growing season, and the day of year (DOY) used as the start of each phenological year)
- **Soil water content (SWC) products** (e.g., data availability and data coverage throughout the growing season)

Below are the column names and their descriptions. For all flag columns, a value of **1** indicates that the corresponding variable or dataset is available.

- **site**: site code.
- **network**: source flux tower network.
- **Latitude, Longitude**: site coordinates.
- **Year_start, Year_end**: first and last years of EC measurements.
- **Measure_h, Canopy_h**: measurement height and canopy height (m).
- **Cover_type**: plant functional type (PFT).
- **sitecode**: site code.
- **flag_SWC**: indicates whether in situ TDR soil water content (SWC) measurements are available.
- **effective_TDR_ratio**: fraction of growing-season days with available TDR measurements.
- **flag_RH**: indicates whether relative humidity data are available.
- **flag_SW**: indicates whether incoming shortwave radiation data are available.
- **flag_Ca**: indicates whether atmospheric CO₂ concentration data are available.
- **model_SWC**: bucket-type model used to simulate SWC. Available models include **ET_bucket**, **SPLASH**, and **SWBM**. Model SWC is normalized by the maximum bucket capacity.
- **flag_model_SWC**: indicates whether model SWC is available.
- **effective_model_SWC_ratio**: fraction of growing-season days with available model SWC.
- **flag_CRNS**: indicates whether SWC derived from Cosmic-Ray Neutron Sensing (CRNS) is available. CRNS data are used only for validation.
- **effective_CRNS_ratio**: fraction of growing-season days with available CRNS data.
- **keep_TDR, keep_model_SWC, keep_CRNS**: intermediate filtering flags for each SWC product, where `keep_X = (flag_RH == 1) & (flag_SW == 1) & (flag_Ca == 1) & (flag_X == 1)`.
- **run_TDR, run_model_SWC, run_CRNS**: indicates whether each SWC product is retained for analysis. `run_X = (keep_X == 1) & (effective_X_ratio >= 0.8)`.
- **C3/C4**: indicates whether the site is dominated by C3 or C4 vegetation.
- **References for C3/C4**: references describing the dominant vegetation at the site.
- **drop_site**: indicates whether a site is excluded from the analysis. Possible reasons include:
  - **C4**: site is dominated by C4 vegetation.
  - **not enough data**: neither TDR nor model SWC satisfies the quality criteria.
  - **poor data quality**: daily GPP time series is excessively noisy.
  - **not enough bins**: fewer than three SWC quantile bins can be defined, indicating poor SWC quality.
- **drop_year**: phenological years (defined using the specified start-of-year DOY) excluded because of poor GPP data quality.
- **start of year (DOY)**: DOY defining the start of each phenological year, determined from the multi-year daily GPP time series.
- **GS method**: method used to define the growing season and its subseasons (pre-peak, peak, and post-peak). Available methods include **logistic**, **GPP_threshold**, and **prescribed season**.
- **peak_GPP_threshold**: if `GS method = GPP_threshold`, this threshold of annually normalized GPP is used to define the peak growing season, which is the continuous period during which normalized GPP exceeds the threshold.
- **semi-arid**: indicates whether the site is classified as semi-arid.
- **tropical/wet forest**: indicates whether the site is classified as a tropical or wet forest.
- **no_prepost_peak**: equals **1** if the site has only wet and dry seasons rather than distinct pre-peak and post-peak growing-season phases.
- **season_remark**: remarks describing site-specific seasonal characteristics.
- **flag_Rnet_effective**: equals **1** if net radiation (Rnet) contains valid (non-NaN) observations during the growing season.
- **flag_G_effective**: equals **1** if ground heat flux (G) contains valid (non-NaN) observations during the growing season. Equals **0** if the column exists but contains only NaN values.
- **rainyGSday_ratio**: fraction of growing-season days removed by the rainy-day filtering criteria.

---

## 2. `EF-SWC_summarized.csv`

`EF-SWC_summarized.csv` summarizes the detection of the critical soil moisture threshold (**θ<sub>crit</sub>**) following Fu et al. (2022), which distinguishes water-limited (**θ \leq θ<sub>crit</sub>**) from energy-limited (**θ > θ<sub>crit</sub>**) ecosystem conditions.

The threshold θ<sub>crit</sub> is estimated by fitting a piecewise linear function, consisting of a linearly increasing segment followed by a plateau, to daytime evaporative fraction

```text
EF = LE / (LE + H)
```

and soil water content (SWC) during SWC dry-down periods in the peak growing season.

The file contains the fitted θ<sub>crit</sub> (column **a**) together with the fitting statistics (**R²** and **RMSE**). Note that **R²** can be substantially negative because the fitted function is piecewise rather than globally linear.

The EF–SWC relationship is classified into three types:

- **Type 1 (increase–plateau):** `min(SWC) < θ_crit < max(SWC)`. The site experiences both water-limited and energy-limited conditions.
- **Type 2 (linear):** `θ_crit = max(SWC)`. The site is always water-limited over the observed SWC range.
- **Type 0 (flat):** no detectable θ<sub>crit</sub> from the EF–SWC relationship.

θ<sub>crit</sub> is not fitted when fewer than 30 observations are available. These cases are also assigned **Type 0** and are labeled **"too few points"** in the `fit_remarks` column. For the analysis, water-limited condition is defined as observations in the first two SWC quantile bins when **θ<sub>crit</sub>** cannot be defined, while all remaining observations are classified as energy-limited.

The table records selection flags and exclusion reasons separately for the 'New_Phyto' and 'Nat_Eco' analyses. The 'New_Phyto' selection uses `use_NewPhyto` and `drop_site_NewPhyto`.

---

## 3. `index_filtered.csv`

This file lists the complete 135-record study index used by the Amax, LAI, and processing notebooks. Each row identifies a `sitecode`, `network`, and `swc_type`; all 135 site/network pairs are distinct, originally derived from `EF-SWC_summarized.csv` with `use_NewPhyto == 1` and no `drop_site_NewPhyto` entry.
