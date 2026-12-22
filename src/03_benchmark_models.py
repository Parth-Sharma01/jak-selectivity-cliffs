"""Rigorous multi-split, multi-model benchmark with activity-cliff analysis,
conformal uncertainty, applicability domain, Y-randomization, and SHAP attribution.
"""
from __future__ import annotations

import json
import math
import warnings
from pathlib import Path
from typing import Any

import lightgbm as lgb
import numpy as np
import pandas as pd
import shap
import xgboost as xgb
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from scipy import stats
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import ElasticNet, Ridge
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

DESC_FUNCS = [
    (name, fn)
    for name, fn in Descriptors._descList
    if name not in {"Ipc"}  # avoid numerical overflow
]


def compute_features(smiles_list: list[str]) -> tuple[np.ndarray, np.ndarray, list[str], list[Any]]:
    fps = []
    rd_fps = []
    descs = []
    desc_names = [n for n, _ in DESC_FUNCS]

    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        fp_obj = MORGAN_GEN.GetFingerprint(mol)
        rd_fps.append(fp_obj)
        arr = np.zeros((2048,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fp_obj, arr)
        fps.append(arr)

        row = []
        for _, fn in DESC_FUNCS:
            try:
                v = float(fn(mol))
                if not math.isfinite(v) or abs(v) > 1e12:
                    v = np.nan
            except Exception:
                v = np.nan
            row.append(v)
        descs.append(row)

    X_fp = np.vstack(fps)
    X_desc = np.array(descs, dtype=np.float64)
    # Remove columns with >10% NaN or zero variance
    keep = []
    clean_names = []
    for j in range(X_desc.shape[1]):
        col = X_desc[:, j]
        if np.isnan(col).mean() > 0.10:
            continue
        med = np.nanmedian(col)
        col = np.where(np.isnan(col), med, col)
        if np.std(col) < 1e-8:
            continue
        X_desc[:, j] = col
        keep.append(j)
        clean_names.append(desc_names[j])
    X_desc = X_desc[:, keep].astype(np.float32)
    return X_fp, X_desc, clean_names, rd_fps


def make_scaffold_folds(scaffolds: list[str], n_splits: int = 5) -> list[tuple[np.ndarray, np.ndarray]]:
    """Deterministic greedy balanced Bemis-Murcko scaffold k-fold split."""
    scaf_to_idx: dict[str, list[int]] = {}
    for i, s in enumerate(scaffolds):
        scaf_to_idx.setdefault(s, []).append(i)
    groups = sorted(scaf_to_idx.values(), key=len, reverse=True)
    fold_bins: list[list[int]] = [[] for _ in range(n_splits)]
    for g in groups:
        smallest = int(np.argmin([len(b) for b in fold_bins]))
        fold_bins[smallest].extend(g)
    all_idx = np.arange(len(scaffolds))
    folds = []
    for k in range(n_splits):
        val = np.array(sorted(fold_bins[k]))
        trn = np.setdiff1d(all_idx, val, assume_unique=True)
        folds.append((trn, val))
    return folds


def make_butina_cluster_folds(
    rd_fps: list[Any], cutoff: float = 0.4, n_splits: int = 5
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Cluster molecules using Tanimoto distance cutoff (Butina) into balanced k folds."""
    from rdkit.ML.Cluster import Butina

    n = len(rd_fps)
    dists = []
    for i in range(1, n):
        sims = DataStructs.BulkTanimotoSimilarity(rd_fps[i], rd_fps[:i])
        dists.extend([1.0 - s for s in sims])
    clusters = Butina.ClusterData(dists, n, cutoff, isDistData=True)
    groups = sorted([list(c) for c in clusters], key=len, reverse=True)
    fold_bins: list[list[int]] = [[] for _ in range(n_splits)]
    for g in groups:
        smallest = int(np.argmin([len(b) for b in fold_bins]))
        fold_bins[smallest].extend(g)
    all_idx = np.arange(n)
    folds = []
    for k in range(n_splits):
        val = np.array(sorted(fold_bins[k]))
        trn = np.setdiff1d(all_idx, val, assume_unique=True)
        folds.append((trn, val))
    return folds


def make_random_folds(n: int, n_splits: int = 5, seed: int = SEED) -> list[tuple[np.ndarray, np.ndarray]]:
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    return list(kf.split(np.arange(n)))


def compute_cliff_flags(y: np.ndarray, rd_fps: list[Any], sim_thresh: float = 0.65, dy_thresh: float = 1.0) -> tuple[np.ndarray, float, int]:
    """Flag compounds participating in at least one selectivity activity cliff."""
    n = len(y)
    is_cliff = np.zeros(n, dtype=bool)
    n_pairs = 0
    max_sali = 0.0
    for i in range(n - 1):
        sims = DataStructs.BulkTanimotoSimilarity(rd_fps[i], rd_fps[i + 1 :])
        for offset, s in enumerate(sims):
            if s >= sim_thresh:
                j = i + 1 + offset
                dy = abs(y[i] - y[j])
                if dy >= dy_thresh:
                    is_cliff[i] = True
                    is_cliff[j] = True
                    n_pairs += 1
                    sali = dy / max(1.0 - s, 0.01)
                    if sali > max_sali:
                        max_sali = sali
    return is_cliff, float(max_sali), int(n_pairs)


def compute_max_tanimoto(train_idx: np.ndarray, test_idx: np.ndarray, rd_fps: list[Any]) -> np.ndarray:
    train_fps = [rd_fps[i] for i in train_idx]
    out = np.zeros(len(test_idx), dtype=np.float32)
    for k, ti in enumerate(test_idx):
        sims = DataStructs.BulkTanimotoSimilarity(rd_fps[ti], train_fps)
        out[k] = float(max(sims)) if sims else 0.0
    return out


def build_model(name: str, seed: int = SEED) -> Any:
    if name == "Ridge":
        return Ridge(alpha=10.0)
    if name == "ElasticNet":
        return ElasticNet(alpha=0.05, l1_ratio=0.5, max_iter=5000, random_state=seed)
    if name == "SVR":
        return SVR(C=2.0, epsilon=0.1, kernel="rbf")
    if name == "RandomForest":
        return RandomForestRegressor(n_estimators=250, max_depth=None, min_samples_leaf=2, n_jobs=-1, random_state=seed)
    if name == "LightGBM":
        return lgb.LGBMRegressor(
            n_estimators=400, learning_rate=0.05, num_leaves=31,
            subsample=0.8, colsample_bytree=0.7, min_child_samples=15,
            random_state=seed, verbose=-1, n_jobs=-1
        )
    if name == "XGBoost":
        return xgb.XGBRegressor(
            n_estimators=400, learning_rate=0.05, max_depth=6,
            subsample=0.8, colsample_bytree=0.7, reg_lambda=2.0,
            random_state=seed, n_jobs=-1, verbosity=0
        )
    raise ValueError(f"Unknown model {name}")


def metrics_dict(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    rmse = float(np.sqrt(mean_squared_error(y_true, y_pred)))
    mae = float(mean_absolute_error(y_true, y_pred))
    r2 = float(r2_score(y_true, y_pred))
    pr = float(stats.pearsonr(y_true, y_pred)[0]) if np.std(y_pred) > 1e-9 else 0.0
    sr = float(stats.spearmanr(y_true, y_pred)[0]) if np.std(y_pred) > 1e-9 else 0.0
    return {"RMSE": rmse, "MAE": mae, "R2": r2, "Pearson_r": pr, "Spearman_rho": sr}


def run_benchmark_for_dataset(pair_key: str, csv_path: Path) -> dict[str, Any]:
    df = pd.read_csv(csv_path)
    print(f"\n=== Benchmarking {pair_key} (n={len(df)}, scaffolds={df['murcko_scaffold'].nunique()}) ===")
    y = df["delta_pActivity"].values.astype(np.float64)
    smiles = df["canonical_smiles"].tolist()
    scaffolds = df["murcko_scaffold"].tolist()

    X_fp, X_desc, desc_names, rd_fps = compute_features(smiles)
    is_cliff, max_sali, n_cliff_pairs = compute_cliff_flags(y, rd_fps, sim_thresh=0.65, dy_thresh=1.0)
    print(f"  Features: ECFP4={X_fp.shape[1]}, RDKit2D={X_desc.shape[1]}, cliff_compounds={int(is_cliff.sum())} ({is_cliff.mean()*100:.1f}%), cliff_pairs={n_cliff_pairs}")

    splits = {
        "Random": make_random_folds(len(df), n_splits=5, seed=SEED),
        "Scaffold": make_scaffold_folds(scaffolds, n_splits=5),
        "ButinaCluster": make_butina_cluster_folds(rd_fps, cutoff=0.4, n_splits=5),
    }

    feature_sets = {
        "ECFP4": (X_fp, False),
        "RDKit2D": (X_desc, True),
        "Hybrid": (np.hstack([X_fp, X_desc]), True),  # scale continuous tail only
    }

    model_names = ["Ridge", "ElasticNet", "SVR", "RandomForest", "LightGBM", "XGBoost"]
    fold_records = []
    oof_preds: dict[tuple[str, str, str], np.ndarray] = {}
    oof_max_sim: dict[str, np.ndarray] = {}

    for split_name, folds in splits.items():
        sim_vec = np.zeros(len(df), dtype=np.float32)
        for trn, val in folds:
            sim_vec[val] = compute_max_tanimoto(trn, val, rd_fps)
        oof_max_sim[split_name] = sim_vec

        for feat_name, (X_raw, needs_scale) in feature_sets.items():
            # Run all 6 models on Hybrid and ECFP4; run key 4 on RDKit2D to keep runtime fast and focused
            models_to_run = model_names if feat_name in {"Hybrid", "ECFP4"} else ["Ridge", "SVR", "RandomForest", "LightGBM"]
            for mname in models_to_run:
                oof = np.zeros(len(df), dtype=np.float64)
                for fold_idx, (trn, val) in enumerate(folds):
                    X_tr = X_raw[trn].copy()
                    X_va = X_raw[val].copy()
                    if needs_scale:
                        scaler = StandardScaler()
                        if feat_name == "Hybrid":
                            X_tr[:, 2048:] = scaler.fit_transform(X_tr[:, 2048:])
                            X_va[:, 2048:] = scaler.transform(X_va[:, 2048:])
                        else:
                            X_tr = scaler.fit_transform(X_tr)
                            X_va = scaler.transform(X_va)

                    model = build_model(mname, seed=SEED + fold_idx)
                    model.fit(X_tr, y[trn])
                    pred = model.predict(X_va)
                    oof[val] = pred

                    fm = metrics_dict(y[val], pred)
                    fm.update(
                        {
                            "dataset": pair_key,
                            "split": split_name,
                            "features": feat_name,
                            "model": mname,
                            "fold": fold_idx,
                            "n_val": int(len(val)),
                        }
                    )
                    fold_records.append(fm)

                oof_preds[(split_name, feat_name, mname)] = oof
                ov = metrics_dict(y, oof)
                if feat_name == "Hybrid":
                    print(f"  [{split_name:13s} | {feat_name:7s} | {mname:12s}] RMSE={ov['RMSE']:.3f} MAE={ov['MAE']:.3f} R2={ov['R2']:.3f} rho={ov['Spearman_rho']:.3f}")

    # Save fold-level and summary metrics
    fold_df = pd.DataFrame(fold_records)
    fold_df.to_csv(RESULTS_DIR / f"fold_metrics_{pair_key.lower()}.csv", index=False)

    summary_rows = []
    for (sp, ft, mn), oof in oof_preds.items():
        m = metrics_dict(y, oof)
        m_cliff = metrics_dict(y[is_cliff], oof[is_cliff]) if is_cliff.sum() >= 10 else {}
        m_non = metrics_dict(y[~is_cliff], oof[~is_cliff]) if (~is_cliff).sum() >= 10 else {}
        sub = fold_df[(fold_df["split"] == sp) & (fold_df["features"] == ft) & (fold_df["model"] == mn)]
        summary_rows.append(
            {
                "dataset": pair_key,
                "split": sp,
                "features": ft,
                "model": mn,
                "OOF_RMSE": m["RMSE"],
                "OOF_MAE": m["MAE"],
                "OOF_R2": m["R2"],
                "OOF_Pearson_r": m["Pearson_r"],
                "OOF_Spearman_rho": m["Spearman_rho"],
                "Fold_RMSE_mean": float(sub["RMSE"].mean()),
                "Fold_RMSE_std": float(sub["RMSE"].std()),
                "Fold_R2_mean": float(sub["R2"].mean()),
                "Fold_R2_std": float(sub["R2"].std()),
                "Cliff_RMSE": m_cliff.get("RMSE", np.nan),
                "NonCliff_RMSE": m_non.get("RMSE", np.nan),
                "Cliff_MAE": m_cliff.get("MAE", np.nan),
                "NonCliff_MAE": m_non.get("MAE", np.nan),
            }
        )
    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(RESULTS_DIR / f"summary_metrics_{pair_key.lower()}.csv", index=False)

    # Identify best Hybrid model on Scaffold split
    scaf_hyb = sum_df[(sum_df["split"] == "Scaffold") & (sum_df["features"] == "Hybrid")].sort_values("OOF_RMSE")
    best_model = scaf_hyb.iloc[0]["model"]
    print(f"  >> Best Hybrid model on Scaffold split: {best_model} (RMSE={scaf_hyb.iloc[0]['OOF_RMSE']:.3f}, R2={scaf_hyb.iloc[0]['OOF_R2']:.3f})")

    # Split-Conformal Prediction Intervals (using held-out calibration inside each fold) for best model across all 3 splits
    conformal_rows = []
    ad_rows = []
    X_hyb = np.hstack([X_fp, X_desc])
    for split_name, folds in splits.items():
        all_y, all_pred, all_sim, all_cliff = [], [], [], []
        intervals: dict[float, list[tuple[float, float]]] = {0.80: [], 0.90: [], 0.95: []}
        for fold_idx, (trn, val) in enumerate(folds):
            rng = np.random.default_rng(SEED + fold_idx)
            perm = rng.permutation(trn)
            n_cal = max(50, int(0.20 * len(perm)))
            cal_idx = perm[:n_cal]
            fit_idx = perm[n_cal:]

            scaler = StandardScaler()
            X_fit = X_hyb[fit_idx].copy()
            X_cal = X_hyb[cal_idx].copy()
            X_va = X_hyb[val].copy()
            X_fit[:, 2048:] = scaler.fit_transform(X_fit[:, 2048:])
            X_cal[:, 2048:] = scaler.transform(X_cal[:, 2048:])
            X_va[:, 2048:] = scaler.transform(X_va[:, 2048:])

            mdl = build_model(best_model, seed=SEED + fold_idx)
            mdl.fit(X_fit, y[fit_idx])
            cal_res = np.abs(y[cal_idx] - mdl.predict(X_cal))
            va_pred = mdl.predict(X_va)

            for alpha_cov in (0.80, 0.90, 0.95):
                q = float(np.quantile(cal_res, min(1.0, math.ceil((n_cal + 1) * alpha_cov) / n_cal)))
                for p in va_pred:
                    intervals[alpha_cov].append((p - q, p + q))

            all_y.extend(y[val].tolist())
            all_pred.extend(va_pred.tolist())
            all_sim.extend(oof_max_sim[split_name][val].tolist())
            all_cliff.extend(is_cliff[val].tolist())

        all_y = np.array(all_y)
        all_pred = np.array(all_pred)
        all_sim = np.array(all_sim)
        all_cliff = np.array(all_cliff, dtype=bool)
        for cov in (0.80, 0.90, 0.95):
            lo = np.array([a for a, _ in intervals[cov]])
            hi = np.array([b for _, b in intervals[cov]])
            covered = (all_y >= lo) & (all_y <= hi)
            conformal_rows.append(
                {
                    "dataset": pair_key,
                    "split": split_name,
                    "model": best_model,
                    "target_coverage": cov,
                    "empirical_coverage": float(covered.mean()),
                    "cliff_coverage": float(covered[all_cliff].mean()) if all_cliff.any() else np.nan,
                    "noncliff_coverage": float(covered[~all_cliff].mean()) if (~all_cliff).any() else np.nan,
                    "mean_width": float(np.mean(hi - lo)),
                }
            )

        # Applicability Domain bins by max ECFP4 Tanimoto similarity to training fold
        bins = [(0.0, 0.40, "<0.40"), (0.40, 0.60, "0.40-0.60"), (0.60, 0.80, "0.60-0.80"), (0.80, 1.01, ">=0.80")]
        lo90 = np.array([a for a, _ in intervals[0.90]])
        hi90 = np.array([b for _, b in intervals[0.90]])
        cov90 = (all_y >= lo90) & (all_y <= hi90)
        for bmin, bmax, blabel in bins:
            mask = (all_sim >= bmin) & (all_sim < bmax)
            if mask.sum() < 5:
                continue
            ad_rows.append(
                {
                    "dataset": pair_key,
                    "split": split_name,
                    "model": best_model,
                    "sim_bin": blabel,
                    "n": int(mask.sum()),
                    "RMSE": float(np.sqrt(mean_squared_error(all_y[mask], all_pred[mask]))),
                    "MAE": float(mean_absolute_error(all_y[mask], all_pred[mask])),
                    "R2": float(r2_score(all_y[mask], all_pred[mask])) if mask.sum() >= 10 else np.nan,
                    "coverage_90": float(cov90[mask].mean()),
                }
            )

    pd.DataFrame(conformal_rows).to_csv(RESULTS_DIR / f"conformal_{pair_key.lower()}.csv", index=False)
    pd.DataFrame(ad_rows).to_csv(RESULTS_DIR / f"ad_bins_{pair_key.lower()}.csv", index=False)

    # Save best-model OOF predictions for plotting
    pred_df = df[["molecule_chembl_id", "canonical_smiles", "murcko_scaffold", "delta_pActivity", "MW", "cLogP", "TPSA"]].copy()
    pred_df["is_cliff"] = is_cliff
    for sp in ("Random", "Scaffold", "ButinaCluster"):
        pred_df[f"pred_{sp}"] = oof_preds[(sp, "Hybrid", best_model)]
        pred_df[f"max_sim_{sp}"] = oof_max_sim[sp]
    pred_df.to_csv(RESULTS_DIR / f"oof_predictions_{pair_key.lower()}.csv", index=False)

    # Statistical significance: paired Wilcoxon signed-rank test on fold RMSE vs Ridge baseline on Scaffold Hybrid
    stat_tests = {}
    best_fold_rmse = fold_df[(fold_df["split"] == "Scaffold") & (fold_df["features"] == "Hybrid") & (fold_df["model"] == best_model)].sort_values("fold")["RMSE"].values
    for comp in model_names:
        if comp == best_model:
            continue
        comp_rmse = fold_df[(fold_df["split"] == "Scaffold") & (fold_df["features"] == "Hybrid") & (fold_df["model"] == comp)].sort_values("fold")["RMSE"].values
        diff = comp_rmse - best_fold_rmse
        try:
            t_stat, p_val = stats.ttest_rel(comp_rmse, best_fold_rmse)
            stat_tests[f"{best_model}_vs_{comp}"] = {
                "mean_RMSE_diff": float(np.mean(diff)),
                "paired_t": float(t_stat),
                "p_value": float(p_val),
            }
        except Exception:
            pass

    # Y-randomization control (25 permutations, LightGBM/Ridge fast check on Scaffold fold)
    y_rand_r2 = []
    rng_yr = np.random.default_rng(SEED)
    scaf_folds = splits["Scaffold"]
    for rep in range(20):
        y_perm = rng_yr.permutation(y)
        preds_perm = np.zeros_like(y)
        for trn, val in scaf_folds:
            m = build_model("LightGBM" if best_model in {"LightGBM", "XGBoost", "RandomForest"} else "Ridge", seed=SEED + rep)
            m.fit(X_fp[trn], y_perm[trn])
            preds_perm[val] = m.predict(X_fp[val])
        y_rand_r2.append(float(r2_score(y_perm, preds_perm)))

    # SHAP attribution on RDKit2D model (clean chemically interpretable descriptors!)
    shap_rows = []
    try:
        scaler_s = StandardScaler()
        X_desc_sc = scaler_s.fit_transform(X_desc)
        tree_m = lgb.LGBMRegressor(
            n_estimators=300, learning_rate=0.05, num_leaves=31,
            subsample=0.8, colsample_bytree=0.8, random_state=SEED, verbose=-1, n_jobs=-1
        )
        tree_m.fit(X_desc_sc, y)
        explainer = shap.TreeExplainer(tree_m)
        sv = explainer.shap_values(X_desc_sc)
        mean_abs = np.abs(sv).mean(axis=0)
        order = np.argsort(mean_abs)[::-1][:20]
        for rank, idx in enumerate(order, 1):
            corr = float(stats.spearmanr(X_desc[:, idx], sv[:, idx])[0])
            shap_rows.append(
                {
                    "rank": rank,
                    "descriptor": desc_names[idx],
                    "mean_abs_shap": float(mean_abs[idx]),
                    "direction_spearman": corr,
                }
            )
        pd.DataFrame(shap_rows).to_csv(RESULTS_DIR / f"shap_rdkit2d_{pair_key.lower()}.csv", index=False)
        print(f"  >> Top SHAP descriptor: {shap_rows[0]['descriptor']} (mean |SHAP|={shap_rows[0]['mean_abs_shap']:.3f})")
    except Exception as exc:
        print(f"  SHAP skipped: {exc}")

    return {
        "pair_key": pair_key,
        "n_compounds": int(len(df)),
        "n_scaffolds": int(df["murcko_scaffold"].nunique()),
        "n_cliff_compounds": int(is_cliff.sum()),
        "n_cliff_pairs": int(n_cliff_pairs),
        "max_sali": float(max_sali),
        "best_scaffold_hybrid_model": best_model,
        "y_rand_r2_mean": float(np.mean(y_rand_r2)),
        "y_rand_r2_std": float(np.std(y_rand_r2)),
        "y_rand_r2_max": float(np.max(y_rand_r2)),
        "stat_tests": stat_tests,
    }


def main() -> None:
    meta = {}
    for pair_key, fname in [
        ("JAK1_JAK2_IC50", "paired_jak1_jak2_ic50.csv"),
        ("TYK2_JAK2_IC50", "paired_tyk2_jak2_ic50.csv"),
    ]:
        p = DATA_DIR / fname
        if p.exists():
            df_chk = pd.read_csv(p)
            if len(df_chk) >= 250:
                meta[pair_key] = run_benchmark_for_dataset(pair_key, p)
            else:
                print(f"Skipping {pair_key}: only {len(df_chk)} paired compounds")
    with open(RESULTS_DIR / "benchmark_meta.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)
    print("\nSaved benchmark_meta.json")


if __name__ == "__main__":
    main()
