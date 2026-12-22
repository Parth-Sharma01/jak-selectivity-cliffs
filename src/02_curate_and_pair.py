"""Curate ChEMBL JAK1, JAK2, and TYK2 bioactivities and build paired selectivity datasets."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, QED, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

UNIT_TO_NM = {
    "nM": 1.0,
    "uM": 1e3,
    "µM": 1e3,
    "mM": 1e6,
    "M": 1e9,
    "pM": 1e-3,
    "fM": 1e-6,
}


def standardize_smiles(raw_smi: str) -> tuple[str | None, str | None, str | None]:
    """Return (canonical_smiles, inchi_key, murcko_scaffold) after salt stripping & neutralization."""
    if not isinstance(raw_smi, str) or not raw_smi.strip():
        return None, None, None
    mol = Chem.MolFromSmiles(raw_smi)
    if mol is None:
        return None, None, None
    try:
        largest = rdMolStandardize.LargestFragmentChooser().choose(mol)
        uncharged = rdMolStandardize.Uncharger().uncharge(largest)
        can_smi = Chem.MolToSmiles(uncharged, canonical=True, isomericSmiles=True)
        mol_clean = Chem.MolFromSmiles(can_smi)
        if mol_clean is None:
            return None, None, None
        # Filter extreme molecular weights / tiny fragments / organometallics
        mw = Descriptors.MolWt(mol_clean)
        if mw < 120 or mw > 1000:
            return None, None, None
        allowed_atoms = {"H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I", "B", "Si"}
        if any(a.GetSymbol() not in allowed_atoms for a in mol_clean.GetAtoms()):
            return None, None, None
        ik = Chem.MolToInchiKey(mol_clean)
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol_clean, includeChirality=False)
        if not scaf:
            scaf = can_smi
        return can_smi, ik, scaf
    except Exception:
        return None, None, None


def load_activities(json_path: Path, target_label: str) -> tuple[pd.DataFrame, dict[str, Any]]:
    with open(json_path, "r", encoding="utf-8") as fh:
        payload = json.load(fh)
    records = payload.get("activities", [])
    rows = []
    stats = {"target": target_label, "raw_records": len(records)}

    for r in records:
        if r.get("standard_relation") != "=":
            continue
        stype = r.get("standard_type")
        if stype not in {"IC50", "Ki"}:
            continue
        val = r.get("standard_value")
        units = r.get("standard_units")
        if val is None or units not in UNIT_TO_NM:
            continue
        try:
            val_nm = float(val) * UNIT_TO_NM[units]
        except Exception:
            continue
        if not math.isfinite(val_nm) or val_nm <= 0:
            continue
        # Remove obviously spurious concentrations (<1 pM or >1 mM)
        if val_nm < 1e-3 or val_nm > 1e6:
            continue
        p_act = -math.log10(val_nm * 1e-9)
        raw_smi = r.get("canonical_smiles")
        if not raw_smi:
            continue
        # Optional: filter out non-binding assays (assay_type 'B' = binding)
        rows.append(
            {
                "target": target_label,
                "molecule_chembl_id": r.get("molecule_chembl_id"),
                "assay_chembl_id": r.get("assay_chembl_id"),
                "assay_type": r.get("assay_type"),
                "document_chembl_id": r.get("document_chembl_id"),
                "standard_type": stype,
                "value_nM": val_nm,
                "pActivity": p_act,
                "raw_smiles": raw_smi,
                "data_validity_comment": r.get("data_validity_comment"),
            }
        )

    df = pd.DataFrame(rows)
    stats["after_numeric_filter"] = len(df)
    if df.empty:
        return df, stats

    # Exclude flagged data validity issues
    df = df[df["data_validity_comment"].isna()].copy()
    stats["after_validity_filter"] = len(df)

    # Prefer binding assays ('B') when available, keep record of counts
    stats["assay_type_counts"] = df["assay_type"].value_counts(dropna=False).to_dict()
    df = df[df["assay_type"].isin(["B", "F"])].copy()

    # Standardize structures
    uniq_smi = {s: standardize_smiles(s) for s in df["raw_smiles"].unique()}
    df["canonical_smiles"] = df["raw_smiles"].map(lambda s: uniq_smi[s][0])
    df["inchi_key"] = df["raw_smiles"].map(lambda s: uniq_smi[s][1])
    df["murcko_scaffold"] = df["raw_smiles"].map(lambda s: uniq_smi[s][2])
    df = df.dropna(subset=["canonical_smiles", "inchi_key"]).copy()
    stats["after_struct_std"] = len(df)

    # Aggregate duplicates per (inchi_key, standard_type) using median, removing high-spread conflicts (>1.0 log unit)
    agg_rows = []
    removed_spread = 0
    for (ik, stype), grp in df.groupby(["inchi_key", "standard_type"]):
        vals = grp["pActivity"].values
        if len(vals) > 1 and (np.max(vals) - np.min(vals)) > 1.5:
            # If IQR is still reasonable, check std; else drop conflicting assay values
            if np.std(vals, ddof=1) > 0.75:
                removed_spread += 1
                continue
        agg_rows.append(
            {
                "target": target_label,
                "inchi_key": ik,
                "canonical_smiles": grp["canonical_smiles"].iloc[0],
                "murcko_scaffold": grp["murcko_scaffold"].iloc[0],
                "molecule_chembl_id": grp["molecule_chembl_id"].iloc[0],
                "standard_type": stype,
                "pActivity": float(np.median(vals)),
                "pActivity_std": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
                "n_measurements": int(len(vals)),
                "n_assays": int(grp["assay_chembl_id"].nunique()),
                "n_documents": int(grp["document_chembl_id"].nunique()),
                "assay_ids": ";".join(sorted(set(str(x) for x in grp["assay_chembl_id"].dropna()))),
                "document_ids": ";".join(sorted(set(str(x) for x in grp["document_chembl_id"].dropna()))),
            }
        )
    out = pd.DataFrame(agg_rows)
    stats["removed_high_spread_groups"] = removed_spread
    stats["unique_ik_type_pairs"] = len(out)
    stats["type_counts"] = out["standard_type"].value_counts().to_dict() if not out.empty else {}
    return out, stats


def build_paired_selectivity(
    df_a: pd.DataFrame, df_b: pd.DataFrame, name_a: str, name_b: str, stype: str
) -> pd.DataFrame:
    a = df_a[df_a["standard_type"] == stype].copy()
    b = df_b[df_b["standard_type"] == stype].copy()
    merged = a.merge(b, on="inchi_key", suffixes=(f"_{name_a}", f"_{name_b}"))
    if merged.empty:
        return merged

    # Check whether any document is shared (stronger paired assay comparability)
    def has_shared_doc(row: pd.Series) -> bool:
        da = set(str(row[f"document_ids_{name_a}"]).split(";")) - {""}
        db = set(str(row[f"document_ids_{name_b}"]).split(";")) - {""}
        return len(da & db) > 0

    merged["shared_document"] = merged.apply(has_shared_doc, axis=1)
    merged["delta_pActivity"] = merged[f"pActivity_{name_a}"] - merged[f"pActivity_{name_b}"]
    merged["canonical_smiles"] = merged[f"canonical_smiles_{name_a}"]
    merged["murcko_scaffold"] = merged[f"murcko_scaffold_{name_a}"]
    merged["molecule_chembl_id"] = merged[f"molecule_chembl_id_{name_a}"]
    merged["standard_type"] = stype

    # Compute key physicochemical properties once
    props = []
    for smi in merged["canonical_smiles"]:
        m = Chem.MolFromSmiles(smi)
        props.append(
            {
                "MW": Descriptors.MolWt(m),
                "cLogP": Descriptors.MolLogP(m),
                "TPSA": Descriptors.TPSA(m),
                "HBD": rdMolDescriptors.CalcNumHBD(m),
                "HBA": rdMolDescriptors.CalcNumHBA(m),
                "RotBonds": rdMolDescriptors.CalcNumRotatableBonds(m),
                "NumRings": rdMolDescriptors.CalcNumRings(m),
                "Fsp3": rdMolDescriptors.CalcFractionCSP3(m),
                "QED": QED.qed(m),
            }
        )
    prop_df = pd.DataFrame(props)
    merged = pd.concat([merged.reset_index(drop=True), prop_df], axis=1)
    return merged


def main() -> None:
    targets = {
        "JAK1": DATA_DIR / "activities_jak1.json",
        "JAK2": DATA_DIR / "activities_jak2.json",
        "TYK2": DATA_DIR / "activities_tyk2.json",
    }
    curated = {}
    all_stats = {}
    for label, path in targets.items():
        if not path.exists():
            raise FileNotFoundError(f"Missing {path}")
        df_c, st = load_activities(path, label)
        curated[label] = df_c
        all_stats[label] = st
        df_c.to_csv(DATA_DIR / f"curated_{label.lower()}.csv", index=False)
        print(f"[{label}] raw={st['raw_records']} -> std={st['after_struct_std']} -> uniq={st['unique_ik_type_pairs']} types={st['type_counts']}")

    # Build paired selectivity tables (prefer IC50 as primary endpoint; also report Ki)
    pair_specs = [
        ("JAK1", "JAK2", "IC50"),
        ("TYK2", "JAK2", "IC50"),
        ("JAK1", "TYK2", "IC50"),
        ("JAK1", "JAK2", "Ki"),
        ("TYK2", "JAK2", "Ki"),
    ]
    pair_summary = {}
    for a, b, stype in pair_specs:
        pdf = build_paired_selectivity(curated[a], curated[b], a, b, stype)
        key = f"{a}_{b}_{stype}"
        out_path = DATA_DIR / f"paired_{key.lower()}.csv"
        pdf.to_csv(out_path, index=False)
        if not pdf.empty:
            pair_summary[key] = {
                "n_compounds": int(len(pdf)),
                "n_shared_document": int(pdf["shared_document"].sum()),
                "n_scaffolds": int(pdf["murcko_scaffold"].nunique()),
                "delta_mean": float(pdf["delta_pActivity"].mean()),
                "delta_std": float(pdf["delta_pActivity"].std()),
                "delta_min": float(pdf["delta_pActivity"].min()),
                "delta_max": float(pdf["delta_pActivity"].max()),
                "pct_selective_gt1": float((pdf["delta_pActivity"].abs() >= 1.0).mean() * 100.0),
                "pct_selective_gt2": float((pdf["delta_pActivity"].abs() >= 2.0).mean() * 100.0),
            }
            print(
                f"  PAIR {key}: n={len(pdf)}, shared_doc={int(pdf['shared_document'].sum())}, "
                f"scaffolds={pdf['murcko_scaffold'].nunique()}, "
                f"delta={pdf['delta_pActivity'].mean():.2f}±{pdf['delta_pActivity'].std():.2f}, "
                f"|Δ|>=1: {pair_summary[key]['pct_selective_gt1']:.1f}%"
            )

    with open(RESULTS_DIR / "curation_summary.json", "w", encoding="utf-8") as fh:
        json.dump({"targets": all_stats, "pairs": pair_summary}, fh, indent=2)
    print("Saved curation_summary.json")


if __name__ == "__main__":
    main()
