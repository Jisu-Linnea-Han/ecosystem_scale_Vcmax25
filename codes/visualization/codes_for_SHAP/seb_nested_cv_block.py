# SEB: tune within training folds; evaluate on untouched outer test folds.
# Run after creating X_by_target and Y_raw_by_target.
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.metrics import r2_score, mean_absolute_error, mean_squared_error
from xgboost import XGBRegressor
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

rgn = 4147  # Fix this before evaluating; do not choose it by the CV score.
target_name = 'SEB_total'
seb_X = np.asarray(X_by_target[target_name], dtype=float)
seb_y = np.asarray(Y_raw_by_target[target_name], dtype=float).reshape(-1)
assert len(seb_X) == len(seb_y) and np.isfinite(seb_y).all()
assert not np.isinf(seb_X).any()  # XGBoost allows NaN predictors, not infinity.

seb_oof = np.full(len(seb_y), np.nan)
seb_fixed_oof = np.full(len(seb_y), np.nan)
seb_baseline = np.full(len(seb_y), np.nan)
seb_folds = np.zeros(len(seb_y), dtype=int)
seb_fold_rows, seb_cv_models = [], []

# Includes your current configuration among 12 candidates.
seb_grid = {
    'n_estimators': [50, 100, 200],
    'max_depth': [2, 3],
    'min_child_weight': [5, 10],
}
seb_base_params = dict(
    objective='reg:squarederror', n_estimators=100, max_depth=3,
    learning_rate=0.05, subsample=1.0, colsample_bytree=1.0,
    reg_lambda=10.0, reg_alpha=0.0, min_child_weight=5,
    random_state=rgn, tree_method='hist', n_jobs=-1,
)

for fold, (tr, te) in enumerate(
    KFold(n_splits=5, shuffle=True, random_state=rgn).split(seb_X), 1
):
    search = GridSearchCV(
        XGBRegressor(**seb_base_params), param_grid=seb_grid,
        scoring='neg_mean_squared_error',
        cv=KFold(n_splits=3, shuffle=True, random_state=rgn + fold),
        refit=True, n_jobs=1, error_score='raise',
    )
    # Only outer-training data enter tuning. Refit uses all outer-training rows.
    search.fit(seb_X[tr], seb_y[tr])
    fold_model = search.best_estimator_
    seb_cv_models.append(fold_model)
    seb_oof[te] = fold_model.predict(seb_X[te])
    seb_baseline[te] = seb_y[tr].mean()
    seb_folds[te] = fold

    # Your fixed settings, evaluated on exactly the same outer folds/sites.
    fixed_model = XGBRegressor(**seb_base_params)
    fixed_model.fit(seb_X[tr], seb_y[tr])
    seb_fixed_oof[te] = fixed_model.predict(seb_X[te])

    row = dict(
        fold=fold, n_train=len(tr), n_test=len(te),
        train_r2=r2_score(seb_y[tr], fold_model.predict(seb_X[tr])),
        test_r2=r2_score(seb_y[te], seb_oof[te]),
        fixed_test_r2=r2_score(seb_y[te], seb_fixed_oof[te]),
        baseline_test_r2=r2_score(seb_y[te], seb_baseline[te]),
        inner_cv_rmse=np.sqrt(-search.best_score_),
        **search.best_params_,
    )
    seb_fold_rows.append(row)
    print(f"Fold {fold}: train R²={row['train_r2']:.3f}, "
          f"test R²={row['test_r2']:.3f}, fixed test R²={row['fixed_test_r2']:.3f}; "
          f"selected {search.best_params_}", flush=True)

assert np.isfinite(seb_oof).all() and (seb_folds > 0).all()
seb_cv_results = pd.DataFrame(seb_fold_rows)
seb_summary = pd.DataFrame([
    dict(model=name, pooled_cv_r2=r2_score(seb_y, pred),
         mean_fold_r2=np.mean([
             r2_score(seb_y[seb_folds == f], pred[seb_folds == f])
             for f in range(1, 6)
         ]),
         mae=mean_absolute_error(seb_y, pred),
         rmse=np.sqrt(mean_squared_error(seb_y, pred)))
    for name, pred in [('Tuned', seb_oof), ('Fixed', seb_fixed_oof),
                       ('Mean baseline', seb_baseline)]
]).set_index('model')
print('\n', seb_summary.round(3).to_string())

# Every point is a held-out prediction; no in-sample predictions in this plot.
fig, axes = plt.subplots(1, 2, figsize=(8, 3.5), sharex=True, sharey=True)
for ax, name, pred in zip(axes, ['Fixed', 'Tuned'], [seb_fixed_oof, seb_oof]):
    ax.scatter(seb_y, pred, alpha=0.75, s=25, edgecolors='k', linewidths=0.2)
    ax.plot([0, 1], [0, 1], 'k--', linewidth=1)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel='Observed SEB sensitivity',
           title=f'{name}: pooled CV R²={r2_score(seb_y, pred):.3f}')
axes[0].set_ylabel('Out-of-fold prediction')
plt.tight_layout()
plt.show()

# seb_cv_models contain fold models, not a final model trained on every site.
# No early-stopping argument: tree count is selected by inner CV.
