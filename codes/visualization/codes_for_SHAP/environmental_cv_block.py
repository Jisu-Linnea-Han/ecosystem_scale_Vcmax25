"""Run with `%run -i <path>/environmental_cv_block.py` after Test 2's four fits.

Uses the existing df, df_model, X_by_target, Y_raw_by_target, model_by_target.
Reuses current model settings; stores all five CV models per target separately.
Sites in original clusters with >=5 members supply validation folds. Sites in
clusters with <5 members stay in training for every fold. Missing labels are
removed per target. Only validation-eligible sites enter pooled CV metrics.
"""

import sys
from pathlib import Path
from importlib import reload

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import mean_absolute_error, r2_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
import site_cv_splits
reload(site_cv_splits)
from site_cv_splits import SPLIT_COLUMNS, environmental_folds, splits_for_sites


site_metadata = df.loc[df_model.index, SPLIT_COLUMNS]
environmental_assignment = environmental_folds(
    site_metadata, n_splits=5, max_pool_size=10, min_pool_size=5, random_state=4147
)
environmental_fold_by_site = environmental_assignment["fold"]
environmental_training_only_sites = site_metadata.index.difference(environmental_assignment.index)

environmental_models_by_target = {}
environmental_oof_by_target = {}
environmental_baseline_by_target = {}
environmental_fold_records = []
environmental_summary_records = []

for target in target_cols:
    sites = df_model.index[df_model[target].notna()]
    X_target = X_by_target[target]
    y_target = Y_raw_by_target[target]
    if len(sites) != len(X_target) or len(sites) != len(y_target):
        raise ValueError(f"Rebuild per-target arrays: {target} has inconsistent sizes.")
    np.testing.assert_allclose(
        y_target, df_model.loc[sites, target].to_numpy(dtype=float)
    )
    np.testing.assert_allclose(
        np.asarray(X_target, dtype=float),
        df_model.loc[sites, feature_cols].to_numpy(dtype=float), equal_nan=True
    )
    # Keep all labeled sites for fitting; only eligible sites receive OOF scores.
    eligible = sites.isin(environmental_assignment.index)
    predictions = np.full(len(sites), np.nan)
    baseline = np.full(len(sites), np.nan)
    environmental_models_by_target[target] = []

    for fold, (tr, te) in enumerate(
        splits_for_sites(environmental_fold_by_site, sites,
                         always_train_sites=environmental_training_only_sites), start=1
    ):
        estimator = clone(model_by_target[target])
        estimator.fit(X_target[tr], y_target[tr], verbose=False)
        predictions[te] = estimator.predict(X_target[te])
        baseline[te] = y_target[tr].mean()
        environmental_models_by_target[target].append(estimator)
        environmental_fold_records.append({
            "target": target, "fold": fold, "n_train": len(tr), "n_test": len(te),
            "train_r2": r2_score(y_target[tr], estimator.predict(X_target[tr])),
            "test_r2": r2_score(y_target[te], predictions[te]),
        })

    assert np.isfinite(predictions[eligible]).all()
    assert np.isnan(predictions[~eligible]).all()
    environmental_oof_by_target[target] = pd.Series(predictions[eligible], index=sites[eligible])
    environmental_baseline_by_target[target] = pd.Series(baseline[eligible], index=sites[eligible])
    environmental_summary_records.append({
        "target": target, "n_evaluated": int(eligible.sum()),
        "n_always_train": int((~eligible).sum()), "n_total_labeled": len(sites),
        "pooled_cv_r2": r2_score(y_target[eligible], predictions[eligible]),
        "baseline_r2": r2_score(y_target[eligible], baseline[eligible]),
        "mae": mean_absolute_error(y_target[eligible], predictions[eligible]),
    })

environmental_cv_summary = pd.DataFrame(environmental_summary_records).set_index("target")
environmental_cv_folds = pd.DataFrame(environmental_fold_records)
print("Environmental stratification: clusters >=5 supply validation; clusters <5 always train")
print(f"{len(environmental_assignment)} validation-eligible sites in "
      f"{environmental_assignment.pool.nunique()} clusters; "
      f"{len(environmental_training_only_sites)} additional sites always train (where labeled).")
print("Sites per fold:", environmental_fold_by_site.value_counts().sort_index().to_dict())
print(environmental_cv_summary.round(3).to_string())

fig, axes = plt.subplots(2, 2, figsize=(8, 8))
for ax, target in zip(axes.flat, target_cols):
    prediction = environmental_oof_by_target[target]
    observed = df_model.loc[prediction.index, target]
    ax.scatter(observed, prediction, s=25, alpha=0.75)
    ax.plot([0, 1], [0, 1], "k--", linewidth=1)
    ax.set(
        xlabel="Observed sensitivity", ylabel="Out-of-fold prediction",
        title=f"{target}: CV R²={environmental_cv_summary.loc[target, 'pooled_cv_r2']:.3f}",
        xlim=(0, 1), ylim=(0, 1),
    )
fig.tight_layout()
plt.show()
