"""3D structural & conformer-ensemble analysis of flagship JAK selectivity cliff pairs
using RDKit ETKDGv3 + MMFF94 minimization + shape/volume/dipole descriptors + PDB JH1 pocket audit.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors3D, rdMolAlign, rdMolDescriptors, rdMolTransforms

RDLogger.DisableLog("rdApp.*")

DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
PDB_DIR = DATA_DIR / "pdb"
PDB_DIR.mkdir(parents=True, exist_ok=True)


def build_3d_ensemble(smiles: str, n_confs: int = 25, seed: int = 42) -> tuple[Chem.Mol, int, float, dict]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useSmallRingTorsions = True
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n_confs, params=params))
    if not cids:
        AllChem.EmbedMolecule(mol, randomSeed=seed)
        cids = [0]

    energies = []
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    if props is not None:
        for cid in cids:
            ff = AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)
            if ff is not None:
                ff.Minimize(maxIts=500)
                energies.append((cid, float(ff.CalcEnergy())))
    if not energies:
        for cid in cids:
            energies.append((cid, 0.0))

    energies.sort(key=lambda x: x[1])
    best_cid, best_e = energies[0]

    # Compute 3D properties on lowest-energy conformer
    vol = float(AllChem.ComputeMolVolume(mol, confId=best_cid))
    rg = float(Descriptors3D.RadiusOfGyration(mol, confId=best_cid))
    npr1 = float(Descriptors3D.NPR1(mol, confId=best_cid))
    npr2 = float(Descriptors3D.NPR2(mol, confId=best_cid))
    asph = float(Descriptors3D.Asphericity(mol, confId=best_cid))
    sasa_approx = float(rdMolDescriptors.CalcLabuteASA(Chem.RemoveHs(mol)))

    # Gasteiger partial-charge dipole magnitude (Debye-proportional, e·Å)
    AllChem.ComputeGasteigerCharges(mol)
    conf = mol.GetConformer(best_cid)
    dip = np.zeros(3, dtype=np.float64)
    for atom in mol.GetAtoms():
        q = float(atom.GetProp("_GasteigerCharge")) if atom.HasProp("_GasteigerCharge") else 0.0
        if not math.isfinite(q):
            q = 0.0
        p = conf.GetAtomPosition(atom.GetIdx())
        dip += q * np.array([p.x, p.y, p.z])
    dip_mag = float(np.linalg.norm(dip) * 4.8032)  # convert e·Å -> Debye

    feats = {
        "MMFF94_energy_kcal": round(best_e, 2),
        "n_confs": len(cids),
        "mol_volume_A3": round(vol, 1),
        "radius_gyration_A": round(rg, 3),
        "NPR1": round(npr1, 3),
        "NPR2": round(npr2, 3),
        "asphericity": round(asph, 3),
        "LabuteASA": round(sasa_approx, 1),
        "dipole_D": round(dip_mag, 2),
    }
    return mol, best_cid, best_e, feats


def analyze_cliff_pairs() -> pd.DataFrame:
    pairs = [
        ("JAK1-JAK2", "CHEMBL5564520", "CHEMBL5542947", -2.206, 0.312, 2.519, 0.803, "p-Cl -> p-CN"),
        ("JAK1-JAK2", "CHEMBL5532584", "CHEMBL5542400", -0.090, 2.403, 2.493, 0.750, "3-pyrazolyl -> 4-pyrazolyl"),
        ("JAK1-JAK2", "CHEMBL5419271", "CHEMBL5563563", -1.809, 2.547, 4.356, 0.681, "cyanopropyl -> m-cyanobenzyl"),
        ("JAK1-JAK2", "CHEMBL3919799", "CHEMBL3939379", -2.233, 1.000, 3.233, 0.609, "5-Br-pyr -> MeSO2NH-py"),
        ("TYK2-JAK2", "CHEMBL3916457", "CHEMBL3900746", -1.588, 1.430, 3.018, 0.672, "hexafluoro-iPr -> p-CF3-Bn"),
        ("TYK2-JAK2", "CHEMBL3984749", "CHEMBL3950208", -2.180, -0.150, 2.030, 0.670, "sultam -> 3-OH-azetidine"),
        ("TYK2-JAK2", "CHEMBL3622148", "CHEMBL3622150", -2.170, -0.200, 1.970, 0.770, "N-Et-pyr -> NH-pyr"),
    ]
    # Look up exact canonical SMILES from curated tables
    smi_map = {}
    for fn in ["paired_jak1_jak2_ic50.csv", "paired_tyk2_jak2_ic50.csv"]:
        df = pd.read_csv(DATA_DIR / fn)
        for _, r in df.iterrows():
            smi_map[str(r["molecule_chembl_id"])] = str(r["canonical_smiles"])

    rows = []
    for ds, id_a, id_b, da, db, dd, tc, swap in pairs:
        if id_a not in smi_map or id_b not in smi_map:
            print(f"Skipping {id_a}/{id_b} (SMILES missing)")
            continue
        ma, ca, ea, fa = build_3d_ensemble(smi_map[id_a], n_confs=30)
        mb, cb, eb, fb = build_3d_ensemble(smi_map[id_b], n_confs=30)
        # O3A 3D overlay alignment (heavy atoms)
        ma_nh = Chem.RemoveHs(ma)
        mb_nh = Chem.RemoveHs(mb)
        o3a = rdMolAlign.GetO3A(mb_nh, ma_nh, prbCid=cb, refCid=ca)
        o3a_score = float(o3a.Score())
        o3a_rmsd = float(o3a.Align())
        # Compute 3D shape tanimoto via ShapeTanimotoDist
        from rdkit.Chem import rdShapeHelpers
        shape_dist = float(rdShapeHelpers.ShapeTanimotoDist(ma_nh, mb_nh, confId1=ca, confId2=cb))
        shape_sim = 1.0 - shape_dist
        protrude_dist = float(rdShapeHelpers.ShapeProtrudeDist(ma_nh, mb_nh, confId1=ca, confId2=cb))

        rows.append(
            {
                "dataset": ds,
                "swap_label": swap,
                "id_A": id_a,
                "id_B": id_b,
                "delta_pIC50_A": da,
                "delta_pIC50_B": db,
                "dd_pIC50": dd,
                "ECFP4_Tc": tc,
                "vol_A_A3": fa["mol_volume_A3"],
                "vol_B_A3": fb["mol_volume_A3"],
                "dVol_A3": round(fb["mol_volume_A3"] - fa["mol_volume_A3"], 1),
                "Rg_A_A": fa["radius_gyration_A"],
                "Rg_B_A": fb["radius_gyration_A"],
                "dipole_A_D": fa["dipole_D"],
                "dipole_B_D": fb["dipole_D"],
                "dDipole_D": round(fb["dipole_D"] - fa["dipole_D"], 2),
                "asph_A": fa["asphericity"],
                "asph_B": fb["asphericity"],
                "O3A_score": round(o3a_score, 1),
                "O3A_RMSD_A": round(o3a_rmsd, 3),
                "shape_Tanimoto_3D": round(shape_sim, 3),
                "shape_protrude_dist": round(protrude_dist, 3),
            }
        )
        print(
            f"  [{ds}] {swap}: dVol={fb['mol_volume_A3']-fa['mol_volume_A3']:+.1f} Å³, "
            f"dDipole={fb['dipole_D']-fa['dipole_D']:+.2f} D, "
            f"3D-Shape-Tc={shape_sim:.3f}, O3A-RMSD={o3a_rmsd:.3f} Å"
        )

    out_df = pd.DataFrame(rows)
    out_df.to_csv(RESULTS_DIR / "cliff_3d_conformers.csv", index=False)
    print(f"Saved cliff_3d_conformers.csv ({len(out_df)} pairs)")
    return out_df


def fetch_and_compare_jh1_pockets() -> dict:
    """Download top JAK1, JAK2, TYK2 JH1 crystal structures from RCSB PDB and extract binding-site sequence."""
    # Curated canonical high-res human JH1 crystal structures (or fetch via RCSB REST)
    targets = {
        "JAK1": "P23458",
        "JAK2": "O60674",
        "TYK2": "P29597",
    }
    pdb_summary = {}
    for label, acc in targets.items():
        q = {
            "query": {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match",
                    "value": acc,
                },
            },
            "return_type": "entry",
            "request_options": {
                "paginate": {"start": 0, "rows": 5},
                "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}],
            },
        }
        try:
            r = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=q, timeout=25)
            ids = [x["identifier"] for x in r.json().get("result_set", [])] if r.status_code == 200 else []
            entries = []
            for pid in ids[:3]:
                info = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", timeout=20).json()
                res = info.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0]
                title = info.get("struct", {}).get("title", "")
                entries.append({"pdb_id": pid, "resolution_A": res, "title": title})
            pdb_summary[label] = {"uniprot": acc, "top_structures": entries}
            print(f"  PDB {label}: {[(e['pdb_id'], e['resolution_A']) for e in entries]}")
        except Exception as exc:
            print(f"  PDB {label} failed: {exc}")

    # Compute exact pairwise JH1 catalytic domain sequence identity using UniProt canonical sequences!
    seqs = {}
    for label, acc in targets.items():
        try:
            u = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=20).json()
            full_seq = u["sequence"]["value"]
            # Find Protein kinase domain (JH1) feature coordinates
            jh1 = None
            for feat in u.get("features", []):
                if feat.get("type") == "Domain" and "Protein kinase" in feat.get("description", ""):
                    desc = feat.get("description", "")
                    if "2" in desc or (jh1 is None):
                        loc = feat["location"]
                        s, e = loc["start"]["value"], loc["end"]["value"]
                        if jh1 is None or s > jh1[0]:
                            jh1 = (s, e, desc)
            if jh1:
                seqs[label] = full_seq[jh1[0] - 1 : jh1[1]]
                pdb_summary[label]["jh1_range"] = f"{jh1[0]}-{jh1[1]}"
                pdb_summary[label]["jh1_desc"] = jh1[2]
                pdb_summary[label]["jh1_len"] = len(seqs[label])
                print(f"  UniProt {label} JH1 ({jh1[0]}-{jh1[1]}, {len(seqs[label])} aa): {jh1[2]}")
        except Exception as exc:
            print(f"  UniProt {label} failed: {exc}")

    # Simple global alignment identity via difflib/Bio-free DP (affine-free Needleman-Wunsch)
    def nw_identity(s1: str, s2: str) -> float:
        m, n = len(s1), len(s2)
        dp = np.zeros((m + 1, n + 1), dtype=np.int32)
        for i in range(1, m + 1):
            dp[i, 0] = -i
        for j in range(1, n + 1):
            dp[0, j] = -j
        for i in range(1, m + 1):
            c1 = s1[i - 1]
            for j in range(1, n + 1):
                match = dp[i - 1, j - 1] + (2 if c1 == s2[j - 1] else -1)
                dp[i, j] = max(match, dp[i - 1, j] - 1, dp[i, j - 1] - 1)
        # Traceback
        i, j, matches, aln_len = m, n, 0, 0
        while i > 0 or j > 0:
            if i > 0 and j > 0 and dp[i, j] == dp[i - 1, j - 1] + (2 if s1[i - 1] == s2[j - 1] else -1):
                if s1[i - 1] == s2[j - 1]:
                    matches += 1
                i -= 1
                j -= 1
            elif i > 0 and dp[i, j] == dp[i - 1, j] - 1:
                i -= 1
            else:
                j -= 1
            aln_len += 1
        return round(100.0 * matches / aln_len, 1)

    identities = {}
    pairs = [("JAK1", "JAK2"), ("TYK2", "JAK2"), ("JAK1", "TYK2")]
    for a, b in pairs:
        if a in seqs and b in seqs:
            identities[f"{a}_{b}"] = nw_identity(seqs[a], seqs[b])
            print(f"  JH1 Sequence Identity {a} vs {b}: {identities[f'{a}_{b}']}%")
    pdb_summary["jh1_sequence_identity_pct"] = identities

    with open(RESULTS_DIR / "jh1_structural_summary.json", "w", encoding="utf-8") as fh:
        json.dump(pdb_summary, fh, indent=2)
    return pdb_summary


def main() -> None:
    print("=== 3D ETKDGv3 + MMFF94 Conformer & Shape Analysis on Flagship Cliff Pairs ===")
    analyze_cliff_pairs()
    print("\n=== RCSB PDB Crystal Structure & UniProt JH1 Sequence Identity Audit ===")
    fetch_and_compare_jh1_pockets()


if __name__ == "__main__":
    main()
