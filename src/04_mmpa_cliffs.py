"""Matched Molecular Pair Analysis (MMPA) for selectivity activity cliffs in JAK1/JAK2 and TYK2/JAK2."""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Draw, rdFingerprintGenerator, rdMMPA

RDLogger.DisableLog("rdApp.*")

DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
FIG_DIR = Path(r"C:\ResearchPaper_JCAMD\figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def find_single_cut_mmps(df: pd.DataFrame, max_heavy_var: int = 13, min_abs_delta: float = 1.0) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Identify single-cut MMPs using RDKit rdMMPA.FragmentMol and rank selectivity cliffs."""
    # Map (core_smiles) -> list of (idx, var_smiles, mol_smi, delta_pAct, mol_id)
    core_map: dict[str, list[tuple[int, str, str, float, str, int]]] = defaultdict(list)

    for idx, row in df.iterrows():
        smi = row["canonical_smiles"]
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            frags = rdMMPA.FragmentMol(mol, maxCuts=1, resultsAsMols=False, maxCutBonds=25)
        except Exception:
            continue
        seen_pairs = set()
        for core_str, chains in frags:
            if not chains or "." in chains:
                continue
            parts = chains.split(".")
            if len(parts) == 1:
                continue
            # FragmentMol returns (core_empty, "side1.side2") when maxCuts=1
            pass
        # Use standard FragmentMol parsing: for maxCuts=1, returns ('', 'fragA.fragB')
        for empty, frag_pair in frags:
            if not frag_pair or frag_pair.count(".") != 1:
                continue
            f1, f2 = frag_pair.split(".")
            m1 = Chem.MolFromSmiles(f1)
            m2 = Chem.MolFromSmiles(f2)
            if m1 is None or m2 is None:
                continue
            h1, h2 = m1.GetNumHeavyAtoms(), m2.GetNumHeavyAtoms()
            # Larger part = core, smaller part = R-group (variable)
            for core_s, var_s, h_core, h_var in [(f1, f2, h1, h2), (f2, f1, h2, h1)]:
                if h_var <= max_heavy_var and h_core >= max(10, h_var):
                    key = (core_s, var_s)
                    if key in seen_pairs:
                        continue
                    seen_pairs.add(key)
                    core_map[core_s].append(
                        (int(idx), var_s, smi, float(row["delta_pActivity"]), str(row["molecule_chembl_id"]), h_var)
                    )

    mmp_rows = []
    transform_map: dict[str, list[float]] = defaultdict(list)
    seen_mol_pairs = set()

    for core_s, entries in core_map.items():
        if len(entries) < 2 or len(entries) > 80:
            continue
        for i in range(len(entries)):
            idx1, v1, s1, y1, id1, hv1 = entries[i]
            for j in range(i + 1, len(entries)):
                idx2, v2, s2, y2, id2, hv2 = entries[j]
                if idx1 == idx2 or v1 == v2:
                    continue
                pair_id = (min(id1, id2), max(id1, id2))
                if pair_id in seen_mol_pairs:
                    continue
                # Canonical direction: y2 - y1 >= 0
                if y1 <= y2:
                    lhs_v, rhs_v, lhs_id, rhs_id, lhs_s, rhs_s, lhs_y, rhs_y = v1, v2, id1, id2, s1, s2, y1, y2
                else:
                    lhs_v, rhs_v, lhs_id, rhs_id, lhs_s, rhs_s, lhs_y, rhs_y = v2, v1, id2, id1, s2, s1, y2, y1
                dd = rhs_y - lhs_y
                tx = f"{lhs_v}>>{rhs_v}"
                transform_map[tx].append(dd)
                seen_mol_pairs.add(pair_id)
                if dd >= min_abs_delta:
                    fp1 = MORGAN_GEN.GetFingerprint(Chem.MolFromSmiles(lhs_s))
                    fp2 = MORGAN_GEN.GetFingerprint(Chem.MolFromSmiles(rhs_s))
                    sim = float(DataStructs.TanimotoSimilarity(fp1, fp2))
                    sali = dd / max(1.0 - sim, 0.01)
                    mmp_rows.append(
                        {
                            "core_smiles": core_s,
                            "lhs_chembl_id": lhs_id,
                            "rhs_chembl_id": rhs_id,
                            "lhs_smiles": lhs_s,
                            "rhs_smiles": rhs_s,
                            "lhs_rgroup": lhs_v,
                            "rhs_rgroup": rhs_v,
                            "transform": tx,
                            "lhs_delta_pAct": round(lhs_y, 3),
                            "rhs_delta_pAct": round(rhs_y, 3),
                            "delta_delta_pAct": round(dd, 3),
                            "tanimoto_ecfp4": round(sim, 3),
                            "SALI": round(sali, 2),
                        }
                    )

    mmp_df = pd.DataFrame(mmp_rows).sort_values("delta_delta_pAct", ascending=False).reset_index(drop=True) if mmp_rows else pd.DataFrame()

    # Aggregate recurrent transformations (>=3 occurrences)
    tx_rows = []
    for tx, vals in transform_map.items():
        if len(vals) >= 3:
            arr = np.array(vals)
            tx_rows.append(
                {
                    "transform": tx,
                    "n_pairs": int(len(arr)),
                    "mean_dd_pAct": round(float(np.mean(arr)), 3),
                    "median_dd_pAct": round(float(np.median(arr)), 3),
                    "std_dd_pAct": round(float(np.std(arr, ddof=1)), 3),
                    "pct_gt_05": round(float((arr >= 0.5).mean() * 100.0), 1),
                    "pct_gt_10": round(float((arr >= 1.0).mean() * 100.0), 1),
                }
            )
    tx_df = pd.DataFrame(tx_rows).sort_values(["n_pairs", "median_dd_pAct"], ascending=[False, False]).reset_index(drop=True) if tx_rows else pd.DataFrame()
    return mmp_df, tx_df


def draw_top_cliffs_grid(mmp_df: pd.DataFrame, out_png: Path, title_prefix: str, n_pairs: int = 4) -> None:
    if mmp_df.empty:
        return
    # Select diverse cores (one pair per core)
    chosen = []
    used_cores = set()
    for _, row in mmp_df.iterrows():
        if row["core_smiles"] in used_cores:
            continue
        if row["tanimoto_ecfp4"] < 0.60:
            continue
        used_cores.add(row["core_smiles"])
        chosen.append(row)
        if len(chosen) >= n_pairs:
            break
    if not chosen:
        chosen = [r for _, r in mmp_df.head(n_pairs).iterrows()]

    mols = []
    legends = []
    for i, r in enumerate(chosen, 1):
        m1 = Chem.MolFromSmiles(r["lhs_smiles"])
        m2 = Chem.MolFromSmiles(r["rhs_smiles"])
        mols.extend([m1, m2])
        legends.append(f"Pair {i}A: {r['lhs_chembl_id']}\nΔpIC50 = {r['lhs_delta_pAct']:+.2f}")
        legends.append(f"Pair {i}B: {r['rhs_chembl_id']} (ΔΔ={r['delta_delta_pAct']:+.2f})\nΔpIC50 = {r['rhs_delta_pAct']:+.2f} | Tc={r['tanimoto_ecfp4']:.2f}")

    img = Draw.MolsToGridImage(
        mols,
        molsPerRow=2,
        subImgSize=(420, 290),
        legends=legends,
        useSVG=False,
    )
    img.save(str(out_png))
    print(f"  Saved cliff grid image: {out_png}")


def main() -> None:
    summary = {}
    for pair_key, fname, label in [
        ("JAK1_JAK2_IC50", "paired_jak1_jak2_ic50.csv", "JAK1−JAK2"),
        ("TYK2_JAK2_IC50", "paired_tyk2_jak2_ic50.csv", "TYK2−JAK2"),
    ]:
        p = DATA_DIR / fname
        if not p.exists():
            continue
        df = pd.read_csv(p)
        if len(df) < 100:
            continue
        print(f"\nRunning MMPA for {pair_key} (n={len(df)})...")
        mmp_df, tx_df = find_single_cut_mmps(df, max_heavy_var=13, min_abs_delta=1.0)
        mmp_df.to_csv(RESULTS_DIR / f"mmp_cliffs_{pair_key.lower()}.csv", index=False)
        tx_df.to_csv(RESULTS_DIR / f"mmp_transforms_{pair_key.lower()}.csv", index=False)
        summary[pair_key] = {
            "n_cliff_mmps_ge_1": int(len(mmp_df)),
            "n_cliff_mmps_ge_2": int((mmp_df["delta_delta_pAct"] >= 2.0).sum()) if not mmp_df.empty else 0,
            "n_recurrent_transforms": int(len(tx_df)),
            "max_dd_pAct": float(mmp_df["delta_delta_pAct"].max()) if not mmp_df.empty else 0.0,
            "max_sali": float(mmp_df["SALI"].max()) if not mmp_df.empty else 0.0,
        }
        print(f"  Found {summary[pair_key]['n_cliff_mmps_ge_1']} cliff MMPs (|ΔΔ|>=1.0), {summary[pair_key]['n_cliff_mmps_ge_2']} severe (|ΔΔ|>=2.0), {summary[pair_key]['n_recurrent_transforms']} recurrent transforms")
        if not mmp_df.empty:
            draw_top_cliffs_grid(mmp_df, FIG_DIR / f"fig_mmp_cliffs_{pair_key.lower()}.png", label, n_pairs=4)

    with open(RESULTS_DIR / "mmpa_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print("Saved mmpa_summary.json")


if __name__ == "__main__":
    main()
