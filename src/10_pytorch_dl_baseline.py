"""PyTorch Deep Learning Baseline (Residual MLP with LayerNorm & Dropout)
benchmarked identically against XGBoost on Random, Scaffold, ButinaCluster, and DocumentDisjoint splits.
"""
from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from scipy import stats
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
RESULTS_DIR = Path(r"C:\ResearchPaper_JCAMD\results")
SEED = 42
MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
DESC_FUNCS = [(n, fn) for n, fn in Descriptors._descList if n not in {"Ipc"}]

torch.manual_seed(SEED)
np.random.seed(SEED)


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


def butina_folds(rd_fps: list, cutoff: float = 0.4, n_splits: int = 5) -> list[tuple[np.ndarray, np.ndarray]]:
    from rdkit.ML.Cluster import Butina
    n = len(rd_fps)
    dists = []
    for i in range(1, n):
        dists.extend([1.0 - s for s in DataStructs.BulkTanimotoSimilarity(rd_fps[i], rd_fps[:i])])
    clusters = Butina.ClusterData(dists, n, cutoff, isDistData=True)
    groups = sorted([list(c) for c in clusters], key=len, reverse=True)
    bins: list[list[int]] = [[] for _ in range(n_splits)]
    for g in groups:
        bins[int(np.argmin([len(b) for b in bins]))].extend(g)
    all_idx = np.arange(n)
    return [(np.setdiff1d(all_idx, np.array(b), assume_unique=True), np.array(sorted(b))) for b in bins]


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


class ResMLP(nn.Module):
    def __init__(self, in_dim: int, hidden: int = 256, dropout: float = 0.25):
        super().__init__()
        self.in_proj = nn.Sequential(nn.Linear(in_dim, hidden), nn.LayerNorm(hidden), nn.SiLU(), nn.Dropout(dropout))
        self.block1 = nn.Sequential(
            nn.Linear(hidden, hidden), nn.LayerNorm(hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden), nn.LayerNorm(hidden),
        )
        self.block2 = nn.Sequential(
            nn.Linear(hidden, hidden), nn.LayerNorm(hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden), nn.LayerNorm(hidden),
        )
        self.act = nn.SiLU()
        self.head = nn.Linear(hidden, 1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        h = self.in_proj(x)
        h = self.act(h + self.block1(h))
        h = self.act(h + self.block2(h))
        return self.head(h).squeeze(-1)


def train_resmlp(X_tr: np.ndarray, y_tr: np.ndarray, X_va: np.ndarray, seed: int = SEED, epochs: int = 45) -> np.ndarray:
    torch.manual_seed(seed)
    model = ResMLP(X_tr.shape[1], hidden=256, dropout=0.30)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=2e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    loss_fn = nn.MSELoss()

    ds = TensorDataset(torch.tensor(X_tr, dtype=torch.float32), torch.tensor(y_tr, dtype=torch.float32))
    dl = DataLoader(ds, batch_size=64, shuffle=True)

    # Simple 10% internal early-stopping split from X_tr (zero leakage from X_va!)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(X_tr))
    n_es = max(32, int(0.10 * len(perm)))
    es_idx, fit_idx = perm[:n_es], perm[n_es:]
    ds_fit = TensorDataset(torch.tensor(X_tr[fit_idx], dtype=torch.float32), torch.tensor(y_tr[fit_idx], dtype=torch.float32))
    dl_fit = DataLoader(ds_fit, batch_size=64, shuffle=True)
    Xt_es = torch.tensor(X_tr[es_idx], dtype=torch.float32)
    yt_es = y_tr[es_idx]

    best_loss = float("inf")
    best_state = {k: v.clone() for k, v in model.state_dict().items()}
    for ep in range(epochs):
        model.train()
        for xb, yb in dl_fit:
            opt.zero_grad()
            loss = loss_fn(model(xb), yb)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            opt.step()
        sched.step()
        model.eval()
        with torch.no_grad():
            val_p = model(Xt_es).numpy()
            val_l = float(np.mean((val_p - yt_es) ** 2))
            if val_l < best_loss:
                best_loss = val_l
                best_state = {k: v.clone() for k, v in model.state_dict().items()}

    model.load_state_dict(best_state)
    model.eval()
    with torch.no_grad():
        preds = model(torch.tensor(X_va, dtype=torch.float32)).numpy()
    return preds


def run_dataset(pair_key: str, fname: str) -> list[dict]:
    df = pd.read_csv(DATA_DIR / fname)
    print(f"\n=== PyTorch ResMLP Baseline: {pair_key} (n={len(df)}) ===")
    y = df["delta_pActivity"].values.astype(np.float64)
    X_fp, X_d, rd_fps = compute_features(df["canonical_smiles"].tolist())
    X_hyb = np.hstack([X_fp, X_d])
    is_cliff = cliff_flags(y, rd_fps)

    doc_col = [c for c in df.columns if c.startswith("document_ids_")][0]
    primary_docs = [str(v).split(";")[0] if pd.notna(v) else f"doc_{i}" for i, v in enumerate(df[doc_col])]

    splits = {
        "Random": list(KFold(n_splits=5, shuffle=True, random_state=SEED).split(np.arange(len(df)))),
        "Scaffold": greedy_group_folds(df["murcko_scaffold"].tolist(), 5),
        "ButinaCluster": butina_folds(rd_fps, cutoff=0.4, n_splits=5),
        "DocumentDisjoint": greedy_group_folds(primary_docs, 5),
    }

    rows = []
    for sp_name, folds in splits.items():
        oof = np.zeros(len(df), dtype=np.float64)
        for fi, (trn, val) in enumerate(folds):
            scaler = StandardScaler()
            X_tr = X_hyb[trn].copy()
            X_va = X_hyb[val].copy()
            X_tr[:, 2048:] = scaler.fit_transform(X_tr[:, 2048:])
            X_va[:, 2048:] = scaler.transform(X_va[:, 2048:])
            # Clip extreme descriptor outliers for neural stability
            X_tr[:, 2048:] = np.clip(X_tr[:, 2048:], -8.0, 8.0)
            X_va[:, 2048:] = np.clip(X_va[:, 2048:], -8.0, 8.0)
            oof[val] = train_resmlp(X_tr, y[trn], X_va, seed=SEED + fi, epochs=45)

        rmse = float(np.sqrt(mean_squared_error(y, oof)))
        mae = float(mean_absolute_error(y, oof))
        r2 = float(r2_score(y, oof))
        rho = float(stats.spearmanr(y, oof)[0])
        c_rmse = float(np.sqrt(mean_squared_error(y[is_cliff], oof[is_cliff])))
        nc_rmse = float(np.sqrt(mean_squared_error(y[~is_cliff], oof[~is_cliff])))
        print(f"  [{sp_name:16s} | ResMLP] RMSE={rmse:.3f} MAE={mae:.3f} R2={r2:.3f} rho={rho:.3f} (cliff={c_rmse:.3f}, non={nc_rmse:.3f})")
        rows.append(
            {
                "dataset": pair_key,
                "split": sp_name,
                "model": "ResMLP (PyTorch)",
                "OOF_RMSE": rmse,
                "OOF_MAE": mae,
                "OOF_R2": r2,
                "OOF_Spearman_rho": rho,
                "Cliff_RMSE": c_rmse,
                "NonCliff_RMSE": nc_rmse,
            }
        )
    return rows


def main() -> None:
    print(f"PyTorch version: {torch.__version__}, device: cpu")
    all_rows = []
    for key, fn in [
        ("JAK1_JAK2_IC50", "paired_jak1_jak2_ic50.csv"),
        ("TYK2_JAK2_IC50", "paired_tyk2_jak2_ic50.csv"),
        ("JAK1_TYK2_IC50", "paired_jak1_tyk2_ic50.csv"),
    ]:
        all_rows.extend(run_dataset(key, fn))
    pd.DataFrame(all_rows).to_csv(RESULTS_DIR / "resmlp_dl_baseline.csv", index=False)
    print("\nSaved resmlp_dl_baseline.csv")


if __name__ == "__main__":
    main()
