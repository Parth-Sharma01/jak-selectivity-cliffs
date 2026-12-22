"""Generate Figure 9: PyTorch ResMLP vs XGBoost out-of-distribution crossover
and 3D ETKDGv3/MMFF94 mechanistic map of flagship selectivity cliffs.
"""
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
        "font.size": 9.3,
        "axes.titlesize": 10.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    }
)


def main() -> None:
    dl = pd.read_csv(RESULTS_DIR / "resmlp_dl_baseline.csv")
    j_sum = pd.read_csv(RESULTS_DIR / "summary_metrics_jak1_jak2_ic50.csv")
    t_sum = pd.read_csv(RESULTS_DIR / "summary_metrics_tyk2_jak2_ic50.csv")
    dvi = pd.read_csv(RESULTS_DIR / "direct_vs_indirect_and_docsplit.csv")
    c3d = pd.read_csv(RESULTS_DIR / "cliff_3d_conformers.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.7))

    # Panel A: XGBoost vs PyTorch ResMLP R2 across escalating domain shift (JAK1-JAK2 & JAK1-TYK2)
    ax = axes[0]
    splits = ["Random", "Scaffold", "ButinaCluster", "DocumentDisjoint"]
    sp_labels = ["Random", "Scaffold", "Butina\nCluster", "Document\nDisjoint"]
    x = np.arange(len(splits))

    # Build XGBoost JAK1-JAK2 R2
    xgb_jj = [
        j_sum[(j_sum["split"] == "Random") & (j_sum["features"] == "Hybrid") & (j_sum["model"] == "XGBoost")]["OOF_R2"].values[0],
        j_sum[(j_sum["split"] == "Scaffold") & (j_sum["features"] == "Hybrid") & (j_sum["model"] == "XGBoost")]["OOF_R2"].values[0],
        j_sum[(j_sum["split"] == "ButinaCluster") & (j_sum["features"] == "Hybrid") & (j_sum["model"] == "XGBoost")]["OOF_R2"].values[0],
        dvi[(dvi["dataset"] == "JAK1_JAK2_IC50") & (dvi["split"] == "DocumentDisjoint") & (dvi["strategy"].str.startswith("Direct"))]["R2"].values[0],
    ]
    res_jj = [
        dl[(dl["dataset"] == "JAK1_JAK2_IC50") & (dl["split"] == s)]["OOF_R2"].values[0] for s in splits
    ]

    xgb_tj = [
        t_sum[(t_sum["split"] == "Random") & (t_sum["features"] == "Hybrid") & (t_sum["model"] == "XGBoost")]["OOF_R2"].values[0],
        t_sum[(t_sum["split"] == "Scaffold") & (t_sum["features"] == "Hybrid") & (t_sum["model"] == "XGBoost")]["OOF_R2"].values[0],
        t_sum[(t_sum["split"] == "ButinaCluster") & (t_sum["features"] == "Hybrid") & (t_sum["model"] == "XGBoost")]["OOF_R2"].values[0],
        dvi[(dvi["dataset"] == "TYK2_JAK2_IC50") & (dvi["split"] == "DocumentDisjoint") & (dvi["strategy"].str.startswith("Direct"))]["R2"].values[0],
    ]
    res_tj = [
        dl[(dl["dataset"] == "TYK2_JAK2_IC50") & (dl["split"] == s)]["OOF_R2"].values[0] for s in splits
    ]

    ax.plot(x, xgb_jj, "o--", color="#1B6B93", lw=1.8, markersize=6, label="JAK1−JAK2: XGBoost (n=3,296)")
    ax.plot(x, res_jj, "s-", color="#1B6B93", lw=2.2, markersize=6.5, label="JAK1−JAK2: ResMLP (PyTorch)")
    ax.plot(x, xgb_tj, "o--", color="#C0392B", lw=1.8, markersize=6, label="TYK2−JAK2: XGBoost (n=1,188)")
    ax.plot(x, res_tj, "s-", color="#C0392B", lw=2.2, markersize=6.5, label="TYK2−JAK2: ResMLP (PyTorch)")

    # Annotate Doc-Disjoint gap on JAK1-JAK2
    ax.annotate(
        "+0.108 R²",
        xy=(3, res_jj[3]),
        xytext=(2.48, res_jj[3] + 0.085),
        fontsize=8.2,
        fontweight="bold",
        color="#144D69",
        arrowprops=dict(arrowstyle="->", color="#144D69", lw=1.1),
    )

    ax.set_xticks(x)
    ax.set_xticklabels(sp_labels, fontsize=8.8)
    ax.set_ylabel("5-Fold Out-of-Fold R²")
    ax.set_title("A. Deep Learning (ResMLP) vs. XGBoost Under Domain Shift")
    ax.set_ylim(0.10, 0.85)
    ax.grid(axis="y", ls=":", alpha=0.45)
    ax.legend(fontsize=7.8, loc="lower left")

    # Panel B: 3D ETKDGv3/MMFF94 |ΔVolume| vs |ΔDipole| colored by cohort, size=ΔΔpIC50
    ax = axes[1]
    ax.scatter([], [], s=55, color="#1B6B93", marker="o", edgecolors="#222222", lw=0.7, label="JAK1−JAK2")
    ax.scatter([], [], s=55, color="#C0392B", marker="D", edgecolors="#222222", lw=0.7, label="TYK2−JAK2")
    for ds, color, marker in [("JAK1-JAK2", "#1B6B93", "o"), ("TYK2-JAK2", "#C0392B", "D")]:
        sub = c3d[c3d["dataset"] == ds]
        ax.scatter(
            sub["dVol_A3"].abs(),
            sub["dDipole_D"].abs(),
            s=sub["dd_pIC50"] * 70,
            color=color,
            marker=marker,
            alpha=0.84,
            edgecolors="#222222",
            lw=0.7,
        )
    # Non-overlapping annotated callouts with leader arrows
    callouts = {
        "p-Cl -> p-CN": (9.0, 0.36, "left"),
        "3-pyrazolyl -> 4-pyrazolyl": (4.5, -0.18, "left"),
        "cyanopropyl -> m-cyanobenzyl": (57.0, 1.15, "right"),
        "5-Br-pyr -> MeSO2NH-py": (54.0, 2.02, "right"),
        "hexafluoro-iPr -> p-CF3-Bn": (41.0, 2.79, "center"),
        "sultam -> 3-OH-azetidine": (21.0, 2.08, "center"),
        "N-Et-pyr -> NH-pyr": (36.5, 0.62, "left"),
    }
    for _, r in c3d.iterrows():
        px, py = abs(r["dVol_A3"]), abs(r["dDipole_D"])
        tx, ty, ha = callouts.get(r["swap_label"], (px + 2, py + 0.12, "left"))
        ax.annotate(
            f"{r['swap_label']} (ΔΔ={r['dd_pIC50']:+.2f})",
            xy=(px, py),
            xytext=(tx, ty),
            ha=ha,
            va="center",
            fontsize=6.9,
            color="#1C2E3D",
            arrowprops=dict(arrowstyle="-", color="#888888", lw=0.7, shrinkA=1, shrinkB=5),
        )

    ax.axvline(10.0, color="#777777", ls=":", lw=1.0)
    ax.text(10.8, 1.48, "Isosteric\n(<10 Å³)", fontsize=7.0, color="#555555", va="center")
    ax.set_xlabel("Absolute 3D Volume Change |ΔV| (Å³, MMFF94)")
    ax.set_ylabel("Absolute Dipole Shift |Δμ| (Debye, Gasteiger)")
    ax.set_title("B. 3D Conformer Perturbation of Flagship MMPA Cliffs")
    ax.set_xlim(-3, 66)
    ax.set_ylim(-0.34, 3.05)
    ax.grid(ls=":", alpha=0.45)
    ax.legend(fontsize=8.2, loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD")

    plt.tight_layout(w_pad=2.4)
    fig.savefig(FIG_DIR / "fig9_dl_vs_xgb_and_3d_cliffs.png")
    fig.savefig(FIG_DIR / "fig9_dl_vs_xgb_and_3d_cliffs.svg")
    plt.close(fig)
    print("Saved Figure 9.")


if __name__ == "__main__":
    main()
