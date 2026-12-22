"""Generate Figure 8: Direct vs. Indirect Selectivity Modeling & Locally Adaptive Conformal Recovery."""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
FIG_DIR = Path(r"C:\ResearchPaper_JCAMD\figures")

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


def main() -> None:
    dvi = pd.read_csv(RESULTS_DIR / "direct_vs_indirect_and_docsplit.csv")
    adp = pd.read_csv(RESULTS_DIR / "adaptive_conformal_comparison.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.7))

    # Panel A: Direct vs Indirect RMSE across 3 cohorts x 2 splits
    ax = axes[0]
    order_ds = [("JAK1_JAK2_IC50", "JAK1−JAK2\nScaf"), ("JAK1_JAK2_IC50", "JAK1−JAK2\nDoc"),
                ("TYK2_JAK2_IC50", "TYK2−JAK2\nScaf"), ("TYK2_JAK2_IC50", "TYK2−JAK2\nDoc"),
                ("JAK1_TYK2_IC50", "JAK1−TYK2\nScaf"), ("JAK1_TYK2_IC50", "JAK1−TYK2\nDoc")]
    splits = ["Scaffold", "DocumentDisjoint", "Scaffold", "DocumentDisjoint", "Scaffold", "DocumentDisjoint"]
    x = np.arange(len(order_ds))
    w = 0.36
    dir_vals, ind_vals, labels = [], [], []
    for (ds, lbl), sp in zip(order_ds, splits):
        sub = dvi[(dvi["dataset"] == ds) & (dvi["split"] == sp)]
        dir_vals.append(sub[sub["strategy"].str.startswith("Direct")]["RMSE"].values[0])
        ind_vals.append(sub[sub["strategy"].str.startswith("Indirect")]["RMSE"].values[0])
        labels.append(lbl)

    ax.bar(x - w / 2, dir_vals, width=w, color="#1B6B93", label="Direct (ΔpIC₅₀)")
    ax.bar(x + w / 2, ind_vals, width=w, color="#C0392B", label="Indirect (p̂A − p̂B)")
    for xi, dv, iv in zip(x, dir_vals, ind_vals):
        ax.text(xi - w / 2, dv + 0.012, f"{dv:.2f}", ha="center", va="bottom", fontsize=7.0, rotation=0)
        ax.text(xi + w / 2, iv + 0.012, f"{iv:.2f}", ha="center", va="bottom", fontsize=7.0, rotation=0)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.2)
    ax.set_ylabel("5-Fold OOF RMSE (log units)")
    ax.set_title("A. Direct vs. Indirect Selectivity Modeling (All p ≤ 2.4×10⁻⁴)")
    ax.set_ylim(0, max(ind_vals) + 0.16)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(fontsize=8.2, loc="upper left", ncol=2)

    # Panel B: Standard vs RF-Std Normalized Conformal Coverage at 90% Target (Document-Disjoint)
    ax = axes[1]
    ds_order = ["JAK1_JAK2_IC50", "TYK2_JAK2_IC50", "JAK1_TYK2_IC50"]
    ds_labels = ["JAK1−JAK2\n(Doc-Disjoint)", "TYK2−JAK2\n(Doc-Disjoint)", "JAK1−TYK2\n(Doc-Disjoint)"]
    x2 = np.arange(len(ds_order))
    w2 = 0.20
    std_all, adp_all, std_clf, adp_clf = [], [], [], []
    for ds in ds_order:
        ss = adp[(adp["dataset"] == ds) & (adp["split"] == "DocumentDisjoint")]
        s_row = ss[ss["method"] == "Standard"].iloc[0]
        a_row = ss[ss["method"] == "RF-Std Normalized"].iloc[0]
        std_all.append(s_row["cov_all"] * 100)
        adp_all.append(a_row["cov_all"] * 100)
        std_clf.append(s_row["cov_cliff"] * 100)
        adp_clf.append(a_row["cov_cliff"] * 100)

    ax.axhline(90.0, color="#111111", ls="--", lw=1.1, label="Nominal 90% target")
    ax.bar(x2 - 1.5 * w2, std_all, width=w2, color="#8AA8B8", label="Standard (All)")
    ax.bar(x2 - 0.5 * w2, adp_all, width=w2, color="#1B6B93", label="Normalized (All)")
    ax.bar(x2 + 0.5 * w2, std_clf, width=w2, color="#E09A94", label="Standard (Cliffs)")
    ax.bar(x2 + 1.5 * w2, adp_clf, width=w2, color="#C0392B", label="Normalized (Cliffs)")
    ax.set_xticks(x2)
    ax.set_xticklabels(ds_labels, fontsize=8.8)
    ax.set_ylabel("Empirical Coverage at 90% Target (%)")
    ax.set_title("B. Adaptive Conformal Recovery Under Literature Shift")
    ax.set_ylim(45, 112)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(fontsize=7.6, ncol=3, loc="upper center", frameon=True, facecolor="white", edgecolor="#DDDDDD")

    plt.tight_layout(w_pad=2.5)
    fig.savefig(FIG_DIR / "fig8_direct_vs_indirect_and_adaptive_conformal.png")
    fig.savefig(FIG_DIR / "fig8_direct_vs_indirect_and_adaptive_conformal.svg")
    plt.close(fig)
    print("Saved Figure 8.")


if __name__ == "__main__":
    main()
