"""Plot fitted environmental CV models: run with %run -i after the CV block."""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from sklearn.metrics import r2_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from site_cv_splits import splits_for_sites


def plot_cv_folds(df_model, feature_cols, models_by_target, fold_by_site,
                  always_train_sites, target_cols, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    panels = {}
    point_records = []
    metric_records = []
    for target in target_cols:
        sites = df_model.index[df_model[target].notna()]
        X = df_model.loc[sites, feature_cols].to_numpy()
        y = df_model.loc[sites, target].to_numpy()
        splits = list(splits_for_sites(fold_by_site, sites, always_train_sites))
        if len(splits) != len(models_by_target[target]):
            raise ValueError(f"Model count does not match folds for {target}.")
        for fold, ((tr, te), estimator) in enumerate(
            zip(splits, models_by_target[target]), start=1
        ):
            train_pred, test_pred = estimator.predict(X[tr]), estimator.predict(X[te])
            train_r2, test_r2 = r2_score(y[tr], train_pred), r2_score(y[te], test_pred)
            panels[fold, target] = (y[tr], train_pred, y[te], test_pred, train_r2, test_r2)
            metric_records.append(dict(target=target, fold=fold, n_train=len(tr),
                                       n_test=len(te), train_r2=train_r2, test_r2=test_r2))
            for role, positions, predictions in [("Train", tr, train_pred), ("Test", te, test_pred)]:
                for pos, pred in zip(positions, predictions):
                    point_records.append(dict(target=target, fold=fold, role=role,
                        sitecode=sites[pos], observed=float(y[pos]), predicted=float(pred),
                        always_train=sites[pos] in always_train_sites))

    points = pd.DataFrame(point_records)
    metrics = pd.DataFrame(metric_records)
    values = points[["observed", "predicted"]].to_numpy()
    lower = min(0.0, float(values.min()) - .01) if values.min() < 0 else 0.0
    upper = max(1.0, float(values.max()) + .01) if values.max() > 1 else 1.0

    def draw(ax, fold, target, compact=False):
        obs_tr, pred_tr, obs_te, pred_te, score_tr, score_te = panels[fold, target]
        ax.scatter(obs_tr, pred_tr, c="tab:blue", s=23 if compact else 30,
                   alpha=.5, edgecolors="white", linewidths=.25, label="Train")
        ax.scatter(obs_te, pred_te, c="tab:orange", s=32 if compact else 44,
                   alpha=.95, edgecolors="#593312", linewidths=.35, label="Test", zorder=3)
        ax.plot([lower, upper], [lower, upper], "k--", lw=1, zorder=1)
        ax.set(xlim=(lower, upper), ylim=(lower, upper),
               xlabel="Observed sensitivity", ylabel="Predicted sensitivity")
        ax.set_aspect("equal", adjustable="box")
        title = f"{target}\nTrain R²={score_tr:.3f}; Test R²={score_te:.3f}"
        ax.set_title(title, fontsize=9 if compact else 11)
        ax.text(.03, .97, f"n(train)={len(obs_tr)}, n(test)={len(obs_te)}",
                transform=ax.transAxes, va="top", fontsize=7 if compact else 8,
                bbox=dict(facecolor="white", alpha=.8, edgecolor="none", pad=1))
        ax.tick_params(labelsize=8 if compact else 9)

    n_folds = len(fold_by_site.unique())
    with PdfPages(output_dir / "train_test_all_folds.pdf") as pdf:
        for fold in range(1, n_folds + 1):
            fig, axes = plt.subplots(2, 2, figsize=(9, 9))
            for ax, target in zip(axes.flat, target_cols):
                draw(ax, fold, target)
            handles, labels = axes.flat[0].get_legend_handles_labels()
            fig.suptitle(f"Environmental CV — fold {fold}", fontsize=15, y=.99)
            fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, .965),
                       ncol=2, frameon=False)
            fig.tight_layout(rect=(0, .035, 1, .935))
            fig.text(.5, .015, "Clusters with <5 sites stay in training in every fold.",
                     ha="center", fontsize=9)
            fig.savefig(output_dir / f"fold_{fold}_train_test.png", dpi=150)
            pdf.savefig(fig)
            plt.show()
            plt.close(fig)

    fig, axes = plt.subplots(n_folds, len(target_cols), figsize=(16, 19))
    for fold in range(1, n_folds + 1):
        for j, target in enumerate(target_cols):
            draw(axes[fold - 1, j], fold, target, compact=True)
            if j == 0:
                axes[fold - 1, j].set_ylabel(f"Fold {fold}\nPredicted sensitivity")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.suptitle("Environmental CV — train/test predictions for all folds", y=.995, fontsize=16)
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, .981),
               ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .965))
    fig.savefig(output_dir / "all_folds_train_test.png", dpi=170)
    plt.close(fig)
    points.to_csv(output_dir / "train_test_predictions.csv", index=False)
    metrics.to_csv(output_dir / "train_test_metrics.csv", index=False)
    print("Saved fold figures and five-page PDF to", output_dir)
    return points, metrics


if __name__ == "__main__":
    environmental_fold_plot_dir = globals().get(
        "environmental_fold_plot_dir", Path(meta_path) / "environmental_cv_figures"
    )
    environmental_plot_points, environmental_plot_metrics = plot_cv_folds(
        df_model, feature_cols, environmental_models_by_target,
        environmental_fold_by_site, environmental_training_only_sites,
        target_cols, environmental_fold_plot_dir,
    )
