# Figure notebooks

The finished figures are available under `figures/maintext/` and `figures/SI/`. The figure notebooks read prepared inputs from `data/` and `outputs/`. In particular, the compiled data and analysis tables are stored under `outputs/New_Phyto/compiled_data/` and `outputs/New_Phyto/analysis/`.
To regenerate figures, run from the repository root after unpacking the
companion Zenodo data and outputs into the clone. For Figure 2, extract the TRY summary to `data/TRY_database/Vcmax25_TRY_PFT_descriptions.csv`.

Figure 1 illustrates the retrieval pipeline and is provided as a [standalone schematic](../../figures/maintext/schematic.pdf).

| Notebook | Figures |
| --- | --- |
| `figures_for_main_text.ipynb` | Main-text Vcmax figures (Fig. 2-7)|
| `figure_for_model_evaluation.ipynb` | Configuration examples and sensitivity analysis (Fig. 8)|
| `figures_for_SI.ipynb` | Supplementary Vcmax, conductance, temperature, and ci/ca comparisons |
| `figure_for_SHAP.ipynb` | Model evaluation and SHAP plots in SI (S1.11) |
| `figures_for_TET_validation.ipynb` | Supplementary T:ET validation in SI (S1.12) |

`filtering_sites_for_final_analysis.py` evaluates the quality of retreived Gveg and Vcmax25 products, where its results are summarized in `data/metadata/EF-SWC_summarized.csv`. To be specific, we only use partitioned Gveg (vegetation conductance) when R2 of the fit per SWC bin is greater or equal to 0.3. We excluded sites when more than three SWC bins fail to meet the criteria and marked 'poor Gveg'. Even with sucessful Gveg retreival, one-point method could fail when the inverted Ci/Ca lies outside of realistic regime (0.4-0.99). Such case was marked as 'no Vcmax25'. Finally, we did not use site if preprocessed LAI timeseries (`codes/preprocessing/0_5_preprocess_LAI.ipynb`) is noisy to ensure the quality of leaf-level Vcmax25; marked 'noisy LAI'.

`metrics_calculation.ipynb` generates table of input features for the XGBoost model used in `figure_for_SHAP.ipynb`, saved in `data/metadata/New_Phyto_inputs_for_XGBoost.csv`.


