"""Additional high-impact JCAMD analyses:
1. Direct vs. Indirect selectivity modeling (ΔpIC50 vs. pIC50_A - pIC50_B)
2. Document-disjoint (leave-literature-out) 5-fold cross-validation
3. Locally adaptive (RF-std normalized) vs. standard split-conformal prediction
4. Full JAK1-TYK2 IC50 third cohort benchmark (n=2,029)
"""
from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import xgboost as xgb
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy import stats
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
SEED = 42
MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
DESC_FUNCS = [(n, fn) for n, fn in Descriptors._descList if n not in {"Ipc"}]


def compute_features(smiles_list: list[str]) -> tuple[np.ndarray, np.ndarray, list]:
    fps, rd_fps, descs = [], [], []
    for smi in smiles_list:
        m = Chem.MolFromSmiles(smi)
        fp = MORGAN_GEN.GetFingerprint(m)
        rd_fps.append(fp)
        arr = np.zeros((2048,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fp, arr)
        fps.append(arr)
        row = []
        for _, fn in DESC_FUNCS:
            try:
                v = float(fn(m))
                row.append(v if math.isfinite(v) and abs(v) < 1e12 else np.nan)
            except Exception:
                row.append(np.nan)
        descs.append(row)
    X_fp = np.vstack(fps)
    X_d = np.array(descs, dtype=np.float64)
    keep = []
    for j in range(X_d.shape[1]):
        col = X_d[:, j]
        if np.isnan(col).mean() > 0.10:
            continue
        col = np.where(np.isnan(col), np.nanmedian(col), col)
        if np.std(col) < 1e-8:
            continue
        X_d[:, j] = col
        keep.append(j)
    return X_fp, X_d[:, keep].astype(np.float32), rd_fps


def greedy_group_folds(groups: list[str], n_splits: int = 5) -> list[tuple[np.ndarray, np.ndarray]]:
    gmap: dict[str, list[int]] = {}
    for i, g in enumerate(groups):
        gmap.setdefault(str(g), []).append(i)
    ordered = sorted(gmap.values(), key=len, reverse=True)
    bins: list[list[int]] = [[] for _ in range(n_splits)]
    for grp in ordered:
        bins[int(np.argmin([len(b) for b in bins]))].extend(grp)
    all_idx = np.arange(len(groups))
    return [(np.setdiff1d(all_idx, np.array(b), assume_unique=True), np.array(sorted(b))) for b in bins]


def metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    return {
        "RMSE": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "MAE": float(mean_absolute_error(y_true, y_pred)),
        "R2": float(r2_score(y_true, y_pred)),
        "Spearman_rho": float(stats.spearmanr(y_true, y_pred)[0]),
    }


def make_xgb(seed: int = SEED):
    return xgb.XGBRegressor(
        n_estimators=400, learning_rate=0.05, max_depth=6,
        subsample=0.8, colsample_bytree=0.7, reg_lambda=2.0,
        random_state=seed, n_jobs=-1, verbosity=0,
    )


def cliff_flags(y: np.ndarray, rd_fps: list, sim_t: float = 0.65, dy_t: float = 1.0) -> np.ndarray:
    n = len(y)
    flag = np.zeros(n, dtype=bool)
    for i in range(n - 1):
        sims = DataStructs.BulkTanimotoSimilarity(rd_fps[i], rd_fps[i + 1 :])
        for off, s in enumerate(sims):
            if s >= sim_t and abs(y[i] - y[i + 1 + off]) >= dy_t:
                flag[i] = True
                flag[i + 1 + off] = True
    return flag


def run_pair_advanced(pair_key: str, csv_name: str, col_a: str, col_b: str) -> dict:
    df = pd.read_csv(DATA_DIR / csv_name)
    print(f"\n=== Advanced Analyses: {pair_key} (n={len(df)}) ===")
    y_delta = df["delta_pActivity"].values.astype(np.float64)
    y_a = df[col_a].values.astype(np.float64)
    y_b = df[col_b].values.astype(np.float64)
    X_fp, X_d, rd_fps = compute_features(df["canonical_smiles"].tolist())
    X_hyb = np.hstack([X_fp, X_d])
    is_cliff = cliff_flags(y_delta, rd_fps)

    # Primary doc ID for leave-literature-out split
    doc_col = [c for c in df.columns if c.startswith("document_ids_")][0]
    primary_docs = [str(v).split(";")[0] if pd.notna(v) else f"doc_{i}" for i, v in enumerate(df[doc_col])]
    n_docs = len(set(primary_docs))

    scaf_folds = greedy_group_folds(df["murcko_scaffold"].tolist(), 5)
    doc_folds = greedy_group_folds(primary_docs, 5)

    # 1. Direct vs. Indirect Selectivity Modeling (Scaffold & Document-Disjoint)
    dvi_rows = []
    for sp_name, folds in [("Scaffold", scaf_folds), ("DocumentDisjoint", doc_folds)]:
        oof_direct = np.zeros(len(df))
        oof_indirect = np.zeros(len(df))
        for fi, (trn, val) in enumerate(folds):
            scaler = StandardScaler()
            X_tr = X_hyb[trn].copy()
            X_va = X_hyb[val].copy()
            X_tr[:, 2048:] = scaler.fit_transform(X_tr[:, 2048:])
            X_va[:, 2048:] = scaler.transform(X_va[:, 2048:])

            m_dir = make_xgb(SEED + fi)
            m_dir.fit(X_tr, y_delta[trn])
            oof_direct[val] = m_dir.predict(X_va)

            m_a = make_xgb(SEED + 100 + fi)
            m_b = make_xgb(SEED + 200 + fi)
            m_a.fit(X_tr, y_a[trn])
            m_b.fit(X_tr, y_b[trn])
            oof_indirect[val] = m_a.predict(X_va) - m_b.predict(X_va)

        md = metrics(y_delta, oof_direct)
        mi = metrics(y_delta, oof_indirect)
        # Paired error comparison
        ae_d = np.abs(y_delta - oof_direct)
        ae_i = np.abs(y_delta - oof_indirect)
        w_stat, p_val = stats.wilcoxon(ae_i, ae_d)
        print(f"  [{sp_name:16s}] Direct  RMSE={md['RMSE']:.3f} R2={md['R2']:.3f} | Indirect RMSE={mi['RMSE']:.3f} R2={mi['R2']:.3f} | Wilcoxon p={p_val:.4g}")
        dvi_rows.append({"dataset": pair_key, "split": sp_name, "strategy": "Direct (ΔpIC50)", **md, "cliff_RMSE": metrics(y_delta[is_cliff], oof_direct[is_cliff])["RMSE"], "noncliff_RMSE": metrics(y_delta[~is_cliff], oof_direct[~is_cliff])["RMSE"], "wilcoxon_p_vs_other": float(p_val)})
        dvi_rows.append({"dataset": pair_key, "split": sp_name, "strategy": "Indirect (pA − pB)", **mi, "cliff_RMSE": metrics(y_delta[is_cliff], oof_indirect[is_cliff])["RMSE"], "noncliff_RMSE": metrics(y_delta[~is_cliff], oof_indirect[~is_cliff])["RMSE"], "wilcoxon_p_vs_other": float(p_val)})

    # 2. Locally Adaptive (Normalized) Split-Conformal vs. Standard Split-Conformal (Scaffold & DocumentDisjoint)
    norm_rows = []
    for sp_name, folds in [("Scaffold", scaf_folds), ("DocumentDisjoint", doc_folds)]:
        all_y, all_pred, all_c = [], [], []
        std_lo90, std_hi90, adp_lo90, adp_hi90 = [], [], [], []
        for fi, (trn, val) in enumerate(folds):
            rng = np.random.default_rng(SEED + fi)
            perm = rng.permutation(trn)
            n_cal = max(50, int(0.20 * len(perm)))
            cal_idx, fit_idx = perm[:n_cal], perm[n_cal:]

            scaler = StandardScaler()
            X_fit = X_hyb[fit_idx].copy()
            X_cal = X_hyb[cal_idx].copy()
            X_va = X_hyb[val].copy()
            X_fit[:, 2048:] = scaler.fit_transform(X_fit[:, 2048:])
            X_cal[:, 2048:] = scaler.transform(X_cal[:, 2048:])
            X_va[:, 2048:] = scaler.transform(X_va[:, 2048:])

            # Base XGBoost point predictor
            mdl = make_xgb(SEED + fi)
            mdl.fit(X_fit, y_delta[fit_idx])
            cal_pred = mdl.predict(X_cal)
            va_pred = mdl.predict(X_va)

            # Difficulty estimator: RF tree-ensemble disagreement std (strictly fit on fit_idx!)
            rf = RandomForestRegressor(n_estimators=120, min_samples_leaf=2, n_jobs=-1, random_state=SEED + fi)
            rf.fit(X_fit, y_delta[fit_idx])
            cal_std = np.std(np.array([t.predict(X_cal) for t in rf.estimators_]), axis=0) + 0.05
            va_std = np.std(np.array([t.predict(X_va) for t in rf.estimators_]), axis=0) + 0.05

            res_cal = np.abs(y_delta[cal_idx] - cal_pred)
            lvl = min(1.0, math.ceil((n_cal + 1) * 0.90) / n_cal)
            q_std = float(np.quantile(res_cal, lvl))
            q_adp = float(np.quantile(res_cal / cal_std, lvl))

            std_lo90.extend((va_pred - q_std).tolist())
            std_hi90.extend((va_pred + q_std).tolist())
            adp_lo90.extend((va_pred - q_adp * va_std).tolist())
            adp_hi90.extend((va_pred + q_adp * va_std).tolist())
            all_y.extend(y_delta[val].tolist())
            all_pred.extend(va_pred.tolist())
            all_c.extend(is_cliff[val].tolist())

        all_y = np.array(all_y)
        all_c = np.array(all_c, dtype=bool)
        for label, lo, hi in [("Standard", np.array(std_lo90), np.array(std_hi90)), ("RF-Std Normalized", np.array(adp_lo90), np.array(adp_hi90))]:
            cov = (all_y >= lo) & (all_y <= hi)
            w = hi - lo
            print(f"  [{sp_name:16s} | {label:17s} @90%] all={cov.mean():.3f}, cliff={cov[all_c].mean():.3f}, noncliff={cov[~all_c].mean():.3f}, width={w.mean():.3f}")
            norm_rows.append(
                {
                    "dataset": pair_key,
                    "split": sp_name,
                    "method": label,
                    "target_coverage": 0.90,
                    "cov_all": float(cov.mean()),
                    "cov_cliff": float(cov[all_c].mean()),
                    "cov_noncliff": float(cov[~all_c].mean()),
                    "mean_width": float(w.mean()),
                    "width_cliff": float(w[all_c].mean()),
                    "width_noncliff": float(w[~all_c].mean()),
                }
            )

    return {"pair_key": pair_key, "n": int(len(df)), "n_docs": int(n_docs), "n_cliff": int(is_cliff.sum()), "dvi": dvi_rows, "norm_conformal": norm_rows}


def main() -> None:
    specs = [
        ("JAK1_JAK2_IC50", "paired_jak1_jak2_ic50.csv", "pActivity_JAK1", "pActivity_JAK2"),
        ("TYK2_JAK2_IC50", "paired_tyk2_jak2_ic50.csv", "pActivity_TYK2", "pActivity_JAK2"),
        ("JAK1_TYK2_IC50", "paired_jak1_tyk2_ic50.csv", "pActivity_JAK1", "pActivity_TYK2"),
    ]
    all_dvi, all_norm, meta = [], [], {}
    for key, fname, ca, cb in specs:
        res = run_pair_advanced(key, fname, ca, cb)
        all_dvi.extend(res["dvi"])
        all_norm.extend(res["norm_conformal"])
        meta[key] = {"n": res["n"], "n_docs": res["n_docs"], "n_cliff": res["n_cliff"]}

    pd.DataFrame(all_dvi).to_csv(RESULTS_DIR / "direct_vs_indirect_and_docsplit.csv", index=False)
    pd.DataFrame(all_norm).to_csv(RESULTS_DIR / "adaptive_conformal_comparison.csv", index=False)
    with open(RESULTS_DIR / "advanced_analyses_meta.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)
    print("\nSaved advanced analysis CSVs & JSON.")


if __name__ == "__main__":
    main()
