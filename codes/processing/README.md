# Processing notebooks

## Mainstream codes
Run the numbered notebooks in order after preprocessing froom the repository root. The default run uses US-MMS and writes its derived products under `outputs/`. In full-study mode, every production loop traverses the complete index from `data/metadata/index_filtered.csv`, which includes 135 site/flux tower network/SWC records. Supply the complete inputs and set `WATER_STRESS_FULL_STUDY=1` to process all 135 study records. The companion Zenodo archive supplies precomputed outputs for figure reproduction. Tower files are read from `data/fluxtower/`.

From 3-5, the user needs to select either 'New_Phyto' or 'Nat_eco' for `Rveg_name`. This specifies whether six SWC quantile bins accounts for the EF-SWC threshold defined in `preprocessing/0_3_EF_SWC_relationship.ipynb` or not, and the associated output files: 'Nat_eco' names the run with the threshold, and 'New_Phyto' without.

| Notebook | Purpose | Main output |
| --- | --- | --- |
| `1_energy_balance_closure.ipynb` | Correct H and LE to close surface energy balance | `outputs/EBC/{network}/{site}.csv` |
| `2_compute_Gs_using_MOST.ipynb` | Estimate ecosystem conductance (Gs) and surface temperature | `outputs/conductance_and_VPD_l/{network}/Ra_MOST/H_LE_{EBC option}/{site}.csv`; `outputs/T_leaf/{network}/Ra_MOST/H_LE_{EBC option}/{site}.csv` |
| `3_Gveg_partitioning.ipynb` | Partition Gs into Gveg and Gsoil per SWC bin | `outputs/{Rveg_name}/veg_conductance/{SWC type}/{network}/Ra_MOST/H_LE_{EBC option}/{NEE partitioning option}/{site}.csv` |
| `4_Vcmax25_one_point_retrieval.ipynb` | Estimate half-hourly Vcmax25 from one-point method | `outputs/{Rveg_name}/Vcmax25/{SWC type}/{network}/Ra_MOST/H_LE_{EBC option}/{NEE partitioning option}/{Tc modeling option}/{site}_{network}_{SWC option}_{EBC option}_{NEE partitioning option}_{Gveg option}_{Tc option}.csv` |
| `5_postprocessing.ipynb` | Aggregate into daily Vcmax25 and perform weighted ensemble averaging | `outputs/{Rveg_name}/postprocessed/{site}/{network}/{SWC option}` |

## Daily site-level Vcmax25 data
`export_final_Vcmax25_timeseries.py` exports the daily LAI_true (LAI/f_plant), leaf- and ecosystem-level Vcmax25, and its leaf-level standard deviation. Daily Vcmax25 estimates for 135 sites are available in the
[Zenodo data release](https://doi.org/10.5281/zenodo.24730059). Download
`site_level_Vcmax25_timeseries.zip` and extract it at the root of this
repository.