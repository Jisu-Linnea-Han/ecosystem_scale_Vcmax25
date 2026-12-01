"""Run with %run -i after Test 2 to plot random five-fold OOF predictions.

Uses all labeled sites for each target and the current model_by_target settings.
No cluster restriction or permanently included training sites. Seed is 4147.
"""

from pathlib import Path
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold


random_cv_seed = 4147
random_cv_models_by_target = {}
random_cv_oof_by_target = {}
random_cv_fold_records = []
random_cv_summary_records = []
random_cv_prediction_records = []

for target in target_cols:
    sites = df_model.index[df_model[target].notna()]
    X_target = X_by_target[target]
    y_target = Y_raw_by_target[target]
    np.testing.assert_allclose(y_target, df_model.loc[sites, target].to_numpy(dtype=float))
    np.testing.assert_allclose(
        np.asarray(X_target, dtype=float),
        df_model.loc[sites, feature_cols].to_numpy(dtype=float), equal_nan=True
    )
    oof = np.full(len(sites), np.nan)
    baseline = np.full(len(sites), np.nan)
    fold_id = np.zeros(len(sites), dtype=int)
    random_cv_models_by_target[target] = []
    for fold, (tr, te) in enumerate(
        KFold(5, shuffle=True, random_state=random_cv_seed).split(X_target), start=1
    ):
        estimator = clone(model_by_target[target])
        estimator.fit(X_target[tr], y_target[tr], verbose=False)
        oof[te] = estimator.predict(X_target[te])
        baseline[te] = y_target[tr].mean()
        fold_id[te] = fold
        random_cv_models_by_target[target].append(estimator)
        random_cv_fold_records.append(dict(target=target, fold=fold,
            n_train=len(tr), n_test=len(te),
            train_r2=r2_score(y_target[tr], estimator.predict(X_target[tr])),
            test_r2=r2_score(y_target[te], oof[te])))
    assert np.isfinite(oof).all() and (fold_id > 0).all()
    random_cv_oof_by_target[target] = pd.Series(oof, index=sites)
    random_cv_summary_records.append(dict(target=target, n=len(sites),
        pooled_cv_r2=r2_score(y_target, oof), baseline_r2=r2_score(y_target, baseline),
        mae=mean_absolute_error(y_target, oof),
        rmse=np.sqrt(mean_squared_error(y_target, oof))))
    for site, obs, pred, base, fold in zip(sites, y_target, oof, baseline, fold_id):
        random_cv_prediction_records.append(dict(target=target, sitecode=site,
            observed=obs, predicted=pred, baseline=base, fold=fold))

random_cv_summary = pd.DataFrame(random_cv_summary_records).set_index("target")
random_cv_predictions = pd.DataFrame(random_cv_prediction_records)
random_cv_fold_metrics = pd.DataFrame(random_cv_fold_records)
random_cv_output_dir = Path(globals().get(
    "random_cv_output_dir", Path(meta_path) / "random_cv_oof_figures"
))
random_cv_output_dir.mkdir(parents=True, exist_ok=True)
random_cv_summary.to_csv(random_cv_output_dir / "cv_summary.csv")
random_cv_predictions.to_csv(random_cv_output_dir / "oof_predictions.csv", index=False)
random_cv_fold_metrics.to_csv(random_cv_output_dir / "fold_metrics.csv", index=False)
setting_keys = ["objective", "n_estimators", "max_depth", "learning_rate",
                "subsample", "colsample_bytree", "reg_lambda", "reg_alpha",
                "min_child_weight", "random_state", "tree_method", "n_jobs"]
(random_cv_output_dir / "model_parameters.json").write_text(json.dumps({
    target: {k: model_by_target[target].get_params()[k] for k in setting_keys}
    for target in target_cols
}, indent=2) + "\n")

fig, axes = plt.subplots(2, 2, figsize=(8, 8))
minimum = min(0, random_cv_predictions.predicted.min())
maximum = max(1, random_cv_predictions.predicted.max())
for ax, target in zip(axes.flat, target_cols):
    prediction = random_cv_oof_by_target[target]
    observed = df_model.loc[prediction.index, target]
    ax.scatter(observed, prediction, s=25, alpha=.75)
    ax.plot([0, 1], [0, 1], "k--", linewidth=1)
    ax.set(xlabel="Observed sensitivity", ylabel="Out-of-fold prediction",
        title=f"{target}: CV R²={random_cv_summary.loc[target, 'pooled_cv_r2']:.3f}",
        xlim=(minimum, maximum), ylim=(minimum, maximum))
fig.suptitle(f"Random five-fold CV — seed {random_cv_seed}", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, .97))
fig.savefig(random_cv_output_dir / "random_oof_predictions.png", dpi=170, bbox_inches="tight")
fig.savefig(random_cv_output_dir / "random_oof_predictions.pdf", bbox_inches="tight")
print(random_cv_summary.round(3).to_string())
print("Saved pooled OOF plots to", random_cv_output_dir)
plt.show()
