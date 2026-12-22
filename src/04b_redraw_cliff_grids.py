"""Redraw MMPA selectivity cliff pair grids using Matplotlib + DejaVu Sans for crisp Unicode Δ labels."""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw

RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
FIG_DIR = Path(r"C:\ResearchPaper_JCAMD\figures")

mpl.rcParams.update({"font.family": "DejaVu Sans", "figure.dpi": 300, "savefig.dpi": 300})


def draw_grid(mmp_csv: Path, out_png: Path, out_svg: Path, title: str, pair_label: str, n_pairs: int = 4) -> None:
    df = pd.read_csv(mmp_csv)
    chosen = []
    used_cores = set()
    used_mols = set()
    for _, row in df.iterrows():
        if row["core_smiles"] in used_cores or row["lhs_chembl_id"] in used_mols or row["rhs_chembl_id"] in used_mols:
            continue
        if row["tanimoto_ecfp4"] < 0.60:
            continue
        used_cores.add(row["core_smiles"])
        used_mols.add(row["lhs_chembl_id"])
        used_mols.add(row["rhs_chembl_id"])
        chosen.append(row)
        if len(chosen) >= n_pairs:
            break
    if len(chosen) < n_pairs:
        for _, row in df.iterrows():
            if (row["lhs_chembl_id"], row["rhs_chembl_id"]) in {(c["lhs_chembl_id"], c["rhs_chembl_id"]) for c in chosen}:
                continue
            if row["tanimoto_ecfp4"] < 0.55:
                continue
            chosen.append(row)
            if len(chosen) >= n_pairs:
                break

    fig, axes = plt.subplots(n_pairs, 2, figsize=(9.4, 3.1 * n_pairs))
    fig.suptitle(title, fontsize=12.5, fontweight="bold", y=0.995)

    for i, r in enumerate(chosen):
        m1 = Chem.MolFromSmiles(r["lhs_smiles"])
        m2 = Chem.MolFromSmiles(r["rhs_smiles"])
        img1 = Draw.MolToImage(m1, size=(600, 380))
        img2 = Draw.MolToImage(m2, size=(600, 380))

        ax1, ax2 = axes[i, 0], axes[i, 1]
        ax1.imshow(img1)
        ax1.axis("off")
        ax1.set_title(
            f"Pair {i+1}A: {r['lhs_chembl_id']}   |   {pair_label} ΔpIC₅₀ = {r['lhs_delta_pAct']:+.2f}",
            fontsize=9.2, fontweight="bold", color="#8C261B", pad=4
        )
        ax2.imshow(img2)
        ax2.axis("off")
        ax2.set_title(
            f"Pair {i+1}B: {r['rhs_chembl_id']}   |   ΔpIC₅₀ = {r['rhs_delta_pAct']:+.2f}   (ΔΔ = {r['delta_delta_pAct']:+.2f}, Tc = {r['tanimoto_ecfp4']:.2f})",
            fontsize=9.2, fontweight="bold", color="#144D69", pad=4
        )
        # Subtle divider arrow between A and B
        fig.text(
            0.50,
            1.0 - (i + 0.52) / n_pairs * 0.96,
            "→",
            ha="center",
            va="center",
            fontsize=20,
            fontweight="bold",
            color="#3B5B6E",
        )

    plt.tight_layout(rect=[0, 0, 1, 0.975], h_pad=1.6, w_pad=2.8)
    fig.savefig(out_png, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved crisp cliff grid: {out_png}")


def main() -> None:
    draw_grid(
        RESULTS_DIR / "mmp_cliffs_jak1_jak2_ic50.csv",
        FIG_DIR / "fig6_mmp_cliffs_jak1_jak2.png",
        FIG_DIR / "fig6_mmp_cliffs_jak1_jak2.svg",
        "Representative Matched Molecular Pair Selectivity Cliffs (JAK1−JAK2 IC₅₀)",
        "JAK1−JAK2",
        n_pairs=4,
    )
    draw_grid(
        RESULTS_DIR / "mmp_cliffs_tyk2_jak2_ic50.csv",
        FIG_DIR / "fig7_mmp_cliffs_tyk2_jak2.png",
        FIG_DIR / "fig7_mmp_cliffs_tyk2_jak2.svg",
        "Representative Matched Molecular Pair Selectivity Cliffs (TYK2−JAK2 IC₅₀)",
        "TYK2−JAK2",
        n_pairs=3,
    )


if __name__ == "__main__":
    main()
