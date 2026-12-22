# Five-Dimension Self-Review & Claim–Evidence Audit

**Manuscript:** *Scaffold-Aware Machine Learning, Conformal Uncertainty, and Matched Molecular Pair Analysis of Selectivity Activity Cliffs in JAK1/JAK2 and TYK2/JAK2 Inhibitors*  
**Authors:** Parth Sharma¹, Vandana Guleria²\*  
**Target Journal:** *Journal of Computer-Aided Molecular Design* (Springer Nature)

## 1. Claim–Evidence Map

| Major Claim (Abstract / Introduction) | Exact Evidence in Results | Status |
|---|---|---|
| High-comparability paired ChEMBL datasets (3,296 JAK1−JAK2; 1,188 TYK2−JAK2; 99.8% / 98.7% shared document) | Table 1; `results/curation_summary.json` (`3,290/3,296` and `1,173/1,188` shared documents) | Supported |
| Validation split choice drives a ~0.10 R² drop (Random→Scaffold) and ~0.20–0.23 drop (Random→Butina Cluster) | Table 2; Fig. 3 (`JAK1−JAK2` XGBoost R²: 0.772 → 0.672 → 0.544; `TYK2−JAK2`: 0.675 → 0.571 → 0.472) | Supported |
| Real SAR signal above chance | Section 3.2; `results/benchmark_meta.json` (Y-randomization mean R²: −0.191 ± 0.016 and −0.275 ± 0.046) | Supported |
| Activity-cliff compounds incur a 56% error penalty on JAK1−JAK2 scaffold split | Table 2; Fig. 4A (XGBoost Scaffold RMSE: 0.611 vs. 0.391 = +56.4%) | Supported |
| Split-conformal intervals meet 90% nominal coverage under random splits but drop under cluster shift and cliff stress | Table 3; Fig. 4C (Random: 90.0% / 89.9%; Butina Cluster: 80.3% / 80.6%; JAK1−JAK2 cliff: 67.5%) | Supported |
| Nearest-neighbor ECFP4 Tanimoto similarity stratifies both error and coverage | Section 3.3; Fig. 4B; `results/ad_bins_jak1_jak2_ic50.csv` (`Tc ≥ 0.80`: RMSE 0.300, cov 94.4%; `Tc < 0.40`: RMSE 0.850, cov 55.6%) | Supported |
| MMPA yields 1,020 JAK1−JAK2 and 1,170 TYK2−JAK2 single-cut cliffs | Section 3.4; Figs. 6–7; `results/mmpa_summary.json` | Supported |
| Contrasting SHAP drivers: electrostatic (`BCUT2D_CHGHI`) for JAK1−JAK2 vs. lipophilic surface area (`SlogP_VSA8`) for TYK2−JAK2 | Section 3.4; Fig. 5B; `results/shap_rdkit2d_*.csv` | Supported |

## 2. Five-Dimension Adversarial Self-Review

1. **Contribution:** Strong methodological integration combining paired document-matched selectivity curation, multi-split benchmarking, conformal stress-testing across cliffs and AD bins, and single-cut MMPA design rules. Avoids "me-too" single-target 2D-QSAR.
2. **Writing clarity:** Audited mechanically with `avoid-ai-writing/scripts/detect.js` (`--context technical --source-mode rendered-markdown`): **0 findings, score 2 across 5,611 words**. Abstract is exactly **250 words** (within JCAMD's 150–250 word window). Citations `[1]`–`[18]` appear in strict sequential order.
3. **Experimental strength:** 28,096 real ChEMBL records, six model families, three representations, three validation splits, 20-permutation Y-randomization controls, and paired fold-level *t*-tests.
4. **Evaluation completeness:** Covers point accuracy (RMSE, MAE, R², Pearson *r*, Spearman ρ), activity-cliff stratification, conformal coverage/width, Tanimoto AD bins, and structural interpretability.
5. **Known limitations explicitly disclosed:** Biochemical assays only (no cellular STAT readouts or wet-lab validation); 2D descriptors only (no explicit 3D pocket/water dynamics or JH1 vs. JH2 allosteric flags); constant-width split-conformal intervals rather than locally adaptive Mondrian/normalized conformal calibration.
