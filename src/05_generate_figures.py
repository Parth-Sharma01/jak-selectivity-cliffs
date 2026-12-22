"""Generate publication-grade 300-DPI figures for the JCAMD manuscript."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
FIG_DIR = Path(r"C:\ResearchPaper_JCAMD\figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Clean journal-grade styling
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    }
)

PALETTE = {
    "Random": "#2E86AB",
    "Scaffold": "#D95F02",
    "ButinaCluster": "#7570B3",
    "JAK1_JAK2": "#1B6B93",
    "TYK2_JAK2": "#C0392B",
    "Cliff": "#D64541",
    "NonCliff": "#2C7A7B",
}


def fig2_dataset_overview() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
    j_df = pd.read_csv(DATA_DIR / "paired_jak1_jak2_ic50.csv")
    t_df = pd.read_csv(DATA_DIR / "paired_tyk2_jak2_ic50.csv") if (DATA_DIR / "paired_tyk2_jak2_ic50.csv").exists() else pd.DataFrame()

    # Panel A: Selectivity distribution
    ax = axes[0]
    sns.histplot(j_df["delta_pActivity"], bins=45, kde=True, color=PALETTE["JAK1_JAK2"], alpha=0.55, label=f"JAK1−JAK2 (n={len(j_df):,})", ax=ax)
    if not t_df.empty:
        sns.histplot(t_df["delta_pActivity"], bins=45, kde=True, color=PALETTE["TYK2_JAK2"], alpha=0.45, label=f"TYK2−JAK2 (n={len(t_df):,})", ax=ax)
    ax.axvline(-1.0, color="#444", ls="--", lw=0.9)
    ax.axvline(1.0, color="#444", ls="--", lw=0.9)
    ax.set_xlabel("Paired Selectivity (ΔpIC50)")
    ax.set_ylabel("Compound Count")
    ax.set_title("A. Paired Selectivity Distributions")
    ax.legend(fontsize=8)

    # Panel B: JAK1 vs JAK2 potency parity colored by selectivity
    ax = axes[1]
    sc = ax.scatter(
        j_df["pActivity_JAK2"], j_df["pActivity_JAK1"],
        c=j_df["delta_pActivity"], cmap="RdBu_r", vmin=-2.5, vmax=2.5,
        s=11, alpha=0.65, edgecolors="none", rasterized=True
    )
    lims = [min(j_df["pActivity_JAK2"].min(), j_df["pActivity_JAK1"].min()) - 0.2,
            max(j_df["pActivity_JAK2"].max(), j_df["pActivity_JAK1"].max()) + 0.2]
    ax.plot(lims, lims, "k--", lw=0.9, label="Iso-potent")
    ax.plot(lims, [x + 1 for x in lims], ":", color="#666", lw=0.8)
    ax.plot(lims, [x - 1 for x in lims], ":", color="#666", lw=0.8)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("JAK2 pIC50")
    ax.set_ylabel("JAK1 pIC50")
    ax.set_title("B. JAK1 vs. JAK2 Potency Space")
    cb = plt.colorbar(sc, ax=ax, shrink=0.82)
    cb.set_label("ΔpIC50 (JAK1−JAK2)", fontsize=8.5)

    # Panel C: Chemical space physicochemical comparison (selective vs pan-JAK)
    ax = axes[2]
    sel_flag = np.where(j_df["delta_pActivity"].abs() >= 1.0, "Selective (|Δ|≥1)", "Non-selective (|Δ|<1)")
    plot_df = j_df[["MW", "cLogP", "TPSA"]].copy()
    plot_df["Group"] = sel_flag
    sns.boxplot(data=plot_df, x="Group", y="TPSA", palette=[PALETTE["NonCliff"], PALETTE["Cliff"]], ax=ax, width=0.52, fliersize=1.5)
    ax.set_xlabel("")
    ax.set_ylabel("TPSA (Å²)")
    ax.set_title("C. Polar Surface Area vs. Selectivity")
    ax.tick_params(axis="x", labelsize=8.5)

    plt.tight_layout(w_pad=2.2)
    fig.savefig(FIG_DIR / "fig2_dataset_overview.png")
    fig.savefig(FIG_DIR / "fig2_dataset_overview.svg")
    plt.close(fig)


def fig3_benchmark_splits() -> None:
    datasets = []
    for key, title in [("JAK1_JAK2_IC50", "JAK1−JAK2 ΔpIC50"), ("TYK2_JAK2_IC50", "TYK2−JAK2 ΔpIC50")]:
        p = RESULTS_DIR / f"summary_metrics_{key.lower()}.csv"
        if p.exists():
            datasets.append((key, title, pd.read_csv(p)))
    if not datasets:
        return

    fig, axes = plt.subplots(1, len(datasets), figsize=(6.8 * len(datasets), 4.6), sharey=True)
    if len(datasets) == 1:
        axes = [axes]

    model_order = ["Ridge", "ElasticNet", "SVR", "RandomForest", "LightGBM", "XGBoost"]
    split_order = ["Random", "Scaffold", "ButinaCluster"]
    for ax, (key, title, sdf) in zip(axes, datasets):
        sub = sdf[sdf["features"] == "Hybrid"].copy()
        sub["model"] = pd.Categorical(sub["model"], categories=model_order, ordered=True)
        sub["split"] = pd.Categorical(sub["split"], categories=split_order, ordered=True)
        sub = sub.sort_values(["model", "split"])
        x = np.arange(len(model_order))
        w = 0.25
        for i, sp in enumerate(split_order):
            ss = sub[sub["split"] == sp].set_index("model").reindex(model_order)
            ax.bar(
                x + (i - 1) * w,
                ss["OOF_RMSE"].values,
                width=w,
                yerr=ss["Fold_RMSE_std"].values,
                capsize=2.5,
                color=PALETTE[sp],
                label=sp.replace("ButinaCluster", "Butina Cluster"),
                edgecolor="white",
                lw=0.6,
            )
        ax.set_xticks(x)
        ax.set_xticklabels(model_order, rotation=22, ha="right", fontsize=8.8)
        ax.set_title(f"{title} (Hybrid ECFP4 + RDKit2D)")
        ax.set_ylabel("5-Fold OOF RMSE (log units)")
        ax.grid(axis="y", ls=":", alpha=0.45)
        ax.legend(title="Split Strategy", fontsize=8.2, title_fontsize=8.4)

    plt.tight_layout(w_pad=2.0)
    fig.savefig(FIG_DIR / "fig3_benchmark_splits.png")
    fig.savefig(FIG_DIR / "fig3_benchmark_splits.svg")
    plt.close(fig)


def fig4_cliffs_and_ad() -> None:
    key = "jak1_jak2_ic50"
    sum_df = pd.read_csv(RESULTS_DIR / f"summary_metrics_{key}.csv")
    ad_df = pd.read_csv(RESULTS_DIR / f"ad_bins_{key}.csv")
    conf_df = pd.read_csv(RESULTS_DIR / f"conformal_{key}.csv")

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.2))

    # Panel A: Cliff vs Non-cliff RMSE on Scaffold Hybrid
    ax = axes[0]
    sub = sum_df[(sum_df["split"] == "Scaffold") & (sum_df["features"] == "Hybrid")].copy()
    model_order = ["Ridge", "ElasticNet", "SVR", "RandomForest", "LightGBM", "XGBoost"]
    sub = sub.set_index("model").reindex(model_order).dropna(subset=["Cliff_RMSE"])
    x = np.arange(len(sub))
    w = 0.36
    ax.bar(x - w / 2, sub["NonCliff_RMSE"], width=w, color=PALETTE["NonCliff"], label="Non-cliff compounds")
    ax.bar(x + w / 2, sub["Cliff_RMSE"], width=w, color=PALETTE["Cliff"], label="Activity-cliff compounds")
    ax.set_xticks(x)
    ax.set_xticklabels(sub.index, rotation=24, ha="right", fontsize=8.5)
    ax.set_ylabel("RMSE (ΔpIC50 log units)")
    ax.set_title("A. Cliff vs. Non-Cliff Error (Scaffold)")
    ax.legend(fontsize=8)
    ax.grid(axis="y", ls=":", alpha=0.45)

    # Panel B: Applicability Domain similarity bins
    ax = axes[1]
    bin_order = ["<0.40", "0.40-0.60", "0.60-0.80", ">=0.80"]
    for sp in ["Random", "Scaffold", "ButinaCluster"]:
        ss = ad_df[ad_df["split"] == sp].copy()
        ss["sim_bin"] = pd.Categorical(ss["sim_bin"], categories=bin_order, ordered=True)
        ss = ss.sort_values("sim_bin")
        if ss.empty:
            continue
        ax.plot(ss["sim_bin"].astype(str), ss["RMSE"], marker="o", lw=1.9, markersize=5.5, color=PALETTE[sp], label=sp.replace("ButinaCluster", "Butina Cluster"))
    ax.set_xlabel("Max ECFP4 Tanimoto Similarity to Train")
    ax.set_ylabel("RMSE (ΔpIC50 log units)")
    ax.set_title("B. Applicability Domain Degradation")
    ax.legend(fontsize=8)
    ax.grid(axis="y", ls=":", alpha=0.45)

    # Panel C: Conformal Calibration (Empirical vs Target coverage)
    ax = axes[2]
    ax.plot([0.75, 1.0], [0.75, 1.0], "k--", lw=1.0, label="Ideal calibration")
    for sp in ["Random", "Scaffold", "ButinaCluster"]:
        ss = conf_df[conf_df["split"] == sp].sort_values("target_coverage")
        ax.plot(ss["target_coverage"], ss["empirical_coverage"], marker="s", lw=1.8, color=PALETTE[sp], label=sp.replace("ButinaCluster", "Butina Cluster"))
        ax.plot(ss["target_coverage"], ss["cliff_coverage"], marker="^", ls=":", lw=1.3, color=PALETTE[sp], alpha=0.8)
    ax.set_xlim(0.77, 0.98)
    ax.set_ylim(0.55, 1.0)
    ax.set_xlabel("Target Coverage (1 − α)")
    ax.set_ylabel("Empirical Coverage")
    ax.set_title("C. Conformal Coverage (solid=all, dotted=cliffs)")
    ax.legend(fontsize=7.6, loc="lower right")
    ax.grid(ls=":", alpha=0.45)

    plt.tight_layout(w_pad=2.1)
    fig.savefig(FIG_DIR / "fig4_cliffs_ad_conformal.png")
    fig.savefig(FIG_DIR / "fig4_cliffs_ad_conformal.svg")
    plt.close(fig)


def fig5_shap_and_parity() -> None:
    key = "jak1_jak2_ic50"
    pred_df = pd.read_csv(RESULTS_DIR / f"oof_predictions_{key}.csv")
    shap_df = pd.read_csv(RESULTS_DIR / f"shap_rdkit2d_{key}.csv") if (RESULTS_DIR / f"shap_rdkit2d_{key}.csv").exists() else pd.DataFrame()

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))

    # Panel A: Observed vs Predicted on Scaffold split (cliff vs non-cliff)
    ax = axes[0]
    non = pred_df[~pred_df["is_cliff"]]
    clf = pred_df[pred_df["is_cliff"]]
    ax.scatter(non["delta_pActivity"], non["pred_Scaffold"], s=11, alpha=0.48, color=PALETTE["NonCliff"], edgecolors="none", label=f"Non-cliff (n={len(non):,})", rasterized=True)
    ax.scatter(clf["delta_pActivity"], clf["pred_Scaffold"], s=14, alpha=0.72, color=PALETTE["Cliff"], edgecolors="none", label=f"Activity-cliff (n={len(clf):,})", rasterized=True)
    lo = min(pred_df["delta_pActivity"].min(), pred_df["pred_Scaffold"].min()) - 0.3
    hi = max(pred_df["delta_pActivity"].max(), pred_df["pred_Scaffold"].max()) + 0.3
    ax.plot([lo, hi], [lo, hi], "k--", lw=1.0)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Observed ΔpIC50 (JAK1−JAK2)")
    ax.set_ylabel("Predicted ΔpIC50 (Scaffold OOF)")
    ax.set_title("A. Scaffold OOF Parity Plot")
    ax.legend(fontsize=8.2)

    # Panel B: Top 15 SHAP physicochemical descriptors
    ax = axes[1]
    if not shap_df.empty:
        top = shap_df.head(15).iloc[::-1]
        colors = [PALETTE["JAK1_JAK2"] if c >= 0 else PALETTE["TYK2_JAK2"] for c in top["direction_spearman"]]
        ax.barh(top["descriptor"], top["mean_abs_shap"], color=colors, edgecolor="white", lw=0.5)
        ax.set_xlabel("Mean |SHAP Value| (ΔpIC50 log units)")
        ax.set_title("B. Top 15 RDKit2D Drivers (Blue=+JAK1, Red=+JAK2)")
        ax.tick_params(axis="y", labelsize=8.2)
        ax.grid(axis="x", ls=":", alpha=0.45)

    plt.tight_layout(w_pad=2.4)
    fig.savefig(FIG_DIR / "fig5_parity_and_shap.png")
    fig.savefig(FIG_DIR / "fig5_parity_and_shap.svg")
    plt.close(fig)


def main() -> None:
    fig2_dataset_overview()
    fig3_benchmark_splits()
    fig4_cliffs_and_ad()
    fig5_shap_and_parity()
    print("All quantitative figures generated in", FIG_DIR)


if __name__ == "__main__":
    main()
