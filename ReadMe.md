# Ecosystem-scale Vcmax25 from eddy covariance fluxes

This repository contains the code and data used to estimate daily leaf- and ecosystem-scale Vcmax25 (maximum carboxylation rate at 25 °C) using the one-point method. It includes the code to generate 1,328 site-years of Vcmax25 estimates across 135 sites, the scripts and notebooks for the figures in Han et al., and the data needed to run the US-MMS example. Additional data needed to reproduce the figures are available on [Zenodo](https://doi.org/10.5281/zenodo.24730059).

| Location | Contents |
| --- | --- |
| GitHub repository | Analysis notebooks and scripts, finished figures, site metadata, and US-MMS inputs (tower measurements, soil water content, and MODIS data) |
| Zenodo | Daily estimates for all 135 sites, compiled analysis tables, intermediate US-MMS products, and additional figure inputs, including raw and processed SAPFLUXNET data, SAPFLUXNET metadata, and the TRY Vcmax25 trait summary for Figure 2 |

Jisu Han, Weiwei Zhan, Jiangong Liu, Youngryel Ryu, Francesco Giardina, and Pierre Gentine. *From Fluxes to Traits: Uncertainty-aware one-point estimation of ecosystem-scale maximum carboxylation rate*. Preprint (DOI pending).

## Pipeline overview

[![Figure 1. Leaf-to-ecosystem scaling, conductance partitioning, one-point Vcmax25 retrieval, and ensemble averaging.](figures/maintext/schematic.png)](figures/maintext/schematic.pdf)

Above figure (Figure 1 from Han et al. *preprint*) illustrates the pipeline for retrieving daily ecosystem-scale Vcmax25 from eddy covariance (EC) measurements. After quality control and preprocessing (`codes/preprocessing`), we first estimate ecosystem conductance (`codes/processing/2_compute_Gs_using_MOST.ipynb`) and partition it into vegetation and soil conductance, accounting for the possible effects of soil water stress (`codes/processing/3_Gveg_partitioning.ipynb`). The one-point method uses vegetation conductance and flux measurements to retrieve half-hourly Vcmax25 (`codes/processing/4_Vcmax25_one_point_retrieval.ipynb`). Finally, we aggregate half-hourly Vcmax25 estimates into daily values using a dynamic moving window.

We use a factorial design to combine modeling options for surface energy balance closure, NEE partitioning, Gveg partitioning, and canopy temperature estimation into an ensemble of configurations. Each configuration yields daily Vcmax25 estimates and an evaluation score. We normalize the scores across the available configurations and use them to calculate the weighted ensemble mean Vcmax25.

For details on the methodology, see the Han et al. preprint cited above.

## Daily Vcmax25 estimates

Daily Vcmax25 time series for all 135 EC sites are available on [Zenodo](https://doi.org/10.5281/zenodo.24730059).

The archive `site_level_Vcmax25_timeseries.zip` contains one CSV per site. Each row gives the date, leaf area index divided by fractional vegetation cover (`LAI_true`), leaf- and ecosystem-scale estimates (`Vcmax25_leaf` and `Vcmax25_eco`), and the ensemble standard deviation of the leaf-scale estimate (`std_Vcmax25_leaf`).

The [study index](data/metadata/index_filtered.csv) lists the flux network and soil water content (SWC) product for each retained site. The [metadata guide](data/metadata/ReadMe.md) explains the quality flags and site exclusion reasons recorded in [EF-SWC_summarized.csv](data/metadata/EF-SWC_summarized.csv).

## View or reproduce the figures

Browse the [main-text figures](figures/maintext/) and [supplementary figures](figures/SI/). To regenerate the plots, unpack the Zenodo figure inputs at the repository root, preserving their `data/` and `outputs/` directories. For details, see the [visualization guide](codes/visualization/README.md).

## Run the US-MMS example

1. Start Jupyter with the repository root (the directory containing `codes/` and `data/`) as the kernel’s working directory. The repository includes all inputs for this example.
2. Use a writable copy of the tower data. Run [preprocessing notebooks 0_1–0_5](codes/preprocessing/README.md) in order. They add flags, identify drydowns, characterize the relationship between evaporative fraction (EF) and SWC, fit light-response parameters, and prepare leaf area index. Several steps update the tower CSV in place. The supplied `US-MMS.csv` already includes these updates.
3. Run [processing notebooks 1–5](codes/processing/README.md) in order. The default example uses US-MMS (AmeriFlux FLUXNET) with in situ SWC measurements. For the Han et al. analysis, use the `New_Phyto` configuration, which partitions conductance using SWC quantiles without imposing the fitted EF–SWC threshold.

## Run the full study

Supply the complete inputs for the 135 sites in the study index. Set `WATER_STRESS_FULL_STUDY=1` in the environment before starting Jupyter, then follow the same notebook sequence. The expected tower and MODIS input paths are listed below. Licensing restrictions limit redistribution of the full tower and MODIS inputs through Zenodo. These files are available upon request.

```text
data/metadata/metadata.csv
data/metadata/index_filtered.csv
data/fluxtower/AmeriFlux/meteo_flux/{BASE,FLUXNET}/<site>.csv
data/fluxtower/FLUXNET2015/hourly/<site>.csv
data/fluxtower/ICOS/meteo/<site>.csv
data/fluxtower/OzFlux/meteo_flux/<site>.csv
data/MODIS/MCD15A3H/LAI_<site>_<network>.csv
data/MODIS/MOD44B/fplant_<site>_<network>.csv
data/MODIS/MOD21C2/Emis31_Day_<network>_<site>.csv
```
