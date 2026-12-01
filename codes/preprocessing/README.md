# Preprocessing notebooks

## Mainstream codes
Run the numbered notebooks in order before running `processing` folder. Notebook and its output are summarized below.

| Notebook | Purpose | Main output |
| --- | --- | --- |
| `0_1_identify_flags.ipynb` | Add daytime, growing-season (GS), rain, and daily EF fields to flux files | Updated flux files and metadata file |
| `0_2_identify_drydowns.ipynb` | Identify drydown events for TDR, modeled SWC, and CRNS | `outputs/drydown/{timeseries,summary}/` |
| `0_3_EF_SWC_relationship.ipynb` | Fit the increasing-plateau EF–SWC relationship for peak-season drydowns | `data/metadata/EF-SWC_fit_statistics.csv` but we only provide `data/metadata/EF-SWC_summarized.csv` which includes evaluation columns, explaining reasons for dropping out a site |
| `0_4_Amax_fitting.ipynb` | Fit light-response parameters and identify light-saturated observations | `outputs/Amax/` |
| `0_5_preprocess_LAI.ipynb` | Gap-fill MODIS LAI, estimate vegetation fraction, and derive true LAI | Updated flux files metadata file |

Run from the repository root. The default run uses the US-MMS tower and MODIS seed files included on GitHub.
For a full run of 135 study sites (saved under `data/metadata/index_filtered.csv`), supply the complete inputs and set `WATER_STRESS_FULL_STUDY=1`. 
Tower files are read from `data/fluxtower/`. See the package README for input paths.

*important* The notebooks write to flux CSVs and derived-data directories. Run them on a
writable copy of the input data.

The `legacy/` folder retains earlier drydown explorations that use a different
metadata and filesystem layout. Here, we tried out different combinations of available SWC products and flux network sources for a single site. They are outside the numbered workflow.

## Supplementary SAPFLUXNET analysis

[0_6_process_sapfluxnet.py](0_6_process_sapfluxnet.py) scales plant-level sap flow measurements to daily stand-level transpiration for six tower sites following Poyatos et al. (2021).
It writes daytime and whole-day estimates to `data/SAPFLUXNET/processed_daily_sap/` for Section S1.12 of the Supplementary Information.
The companion Zenodo package supplies the raw and processed data and the site metadata file, `data/SAPFLUXNET/meta_file.csv`. To rerun the script with its default settings, place the raw CSVs directly in `data/SAPFLUXNET/raw_file/`. Files from the archive’s `raw_file/plant/` folder belong at this level.

