# Scaffold-Aware Machine Learning, Conformal Uncertainty, and Matched Molecular Pair Analysis of Selectivity Activity Cliffs in JAK1/JAK2 and TYK2/JAK2 Inhibitors

**Parth Sharma¹**, **Vandana Guleria²\***

¹,²School of Bioengineering and Food Technology, Shoolini University, Solan, Himachal Pradesh, India

\*Corresponding author: Vandana Guleria (`vandanaguleria22@gmail.com`)

**Target Journal:** *Journal of Computer-Aided Molecular Design* (Springer Nature)

**Article Type:** Original Research Article

**Code & Data Repository:** https://github.com/Parth-Sharma01/jak-selectivity-cliffs

---

## Abstract

Achieving isoform selectivity within the human Janus kinase (JAK) family remains difficult because catalytic domains share high sequence identity, while JAK2 inhibition causes dose-limiting hematologic side effects. Most quantitative structure-activity relationship (QSAR) studies model single-target potency under random data splits, obscuring domain-shift failures and selectivity cliffs. Here, we curated three paired selectivity benchmarks from ChEMBL comprising 3,296 JAK1−JAK2, 1,188 TYK2−JAK2, and 2,029 JAK1−TYK2 IC₅₀ compounds, where 98.7% to 99.8% of pairs share a source document. We evaluated six regression algorithms across three molecular representations and four five-fold validation schemes: random, Bemis–Murcko scaffold, Butina cluster, and document-disjoint splits. Direct selectivity modeling outperformed subtraction of separate potency models across all three cohorts and both scaffold and document-disjoint splits (Wilcoxon *p* ≤ 2.4 × 10⁻⁴). On hybrid circular fingerprints and RDKit descriptors, XGBoost achieved JAK1−JAK2 R² of 0.772 on random splits, falling to 0.672 on scaffold splits, 0.544 on cluster splits, and 0.227 on document-disjoint splits. Under scaffold splitting, error rose 56.4% on activity-cliff compounds relative to non-cliff analogs. Standard split-conformal intervals hit nominal 90% coverage on random splits (90.0% and 89.9%) but dropped to 58.5% for JAK1−JAK2 and 75.8% for TYK2−JAK2 under document-disjoint shift; normalizing residuals by random-forest ensemble standard deviation recovered coverage to 81.9% and 87.9% (and 88.8%–90.7% on scaffold splits). Matched molecular pair analysis uncovered 1,020 JAK1−JAK2 and 1,170 TYK2−JAK2 single-cut selectivity cliffs, complemented by Shapley attributions distinguishing electrostatic JAK1−JAK2 drivers from lipophilic TYK2−JAK2 drivers.

**Keywords:** Janus kinase selectivity; Activity cliffs; Matched molecular pair analysis; Scaffold split validation; Conformal prediction; Applicability domain

---

## 1. Introduction

Janus kinases (JAK1, JAK2, JAK3, and TYK2) transmit intracellular signals downstream of type I and type II cytokine receptors in autoimmune, inflammatory, and myeloproliferative disorders [1, 2]. First-generation ATP-competitive inhibitors such as tofacitinib and ruxolitinib established clinical efficacy, yet pan-JAK inhibition narrows the therapeutic window. Off-target JAK2 blockade disrupts erythropoietin and thrombopoietin signaling, producing anemia, neutropenia, and thrombocytopenia [1, 2]. Consequently, medicinal chemistry programs prioritize isoform-selective agents, including JAK1-preferential inhibitors such as upadacitinib [3], filgotinib [4], and abrocitinib [5], as well as allosteric TYK2 pseudokinase (JH2) inhibitors exemplified by deucravacitinib (BMS-986165) [6, 7]. Structural studies of tandem pseudokinase-kinase modules clarified how interdomain packing stabilizes inactive conformations and distinguishes allosteric from orthosteric selectivity mechanisms [8, 9].

Modeling isoform selectivity directly differs from modeling single-target potency. Subtracting predictions from independently trained JAK1 and JAK2 quantitative structure-activity relationship (QSAR) models propagates assay-specific errors and inter-laboratory noise [10, 11]. Training directly on paired selectivity differences (ΔpIC₅₀ = pIC₅₀,target − pIC₅₀,reference) measured for identical molecules cancels baseline affinity and concentrates learning on structural determinants of selectivity [12]. Pairing measurements that share a source document further mitigates heterogeneity across published assay protocols [12, 13].

Validating selectivity models requires evaluation protocols aligned with prospective drug discovery [14–16]. Random cross-validation distributes congeneric analogs across training and test folds, yielding optimistic estimates that collapse on novel chemotypes [17, 18]. Bemis–Murcko scaffold splits [19] and Tanimoto-based Butina cluster splits [20] test structural extrapolation, while document-disjoint (leave-literature-out) splits remove shared publication and laboratory effects altogether [18, 21]. Equally critical is assessing uniformity of error across chemical space. Activity cliffs—pairs of structurally similar compounds exhibiting large shifts in potency or selectivity [22–24]—violate the smooth structure-activity assumption underpinning most QSAR regressors. Studies using structural categorization [25], the Structure–Activity Landscape Index (SALI) [26], and systematic benchmarks such as MoleculeACE [27, 28] showed that standard machine learning models suffer elevated errors on potency cliffs. Whether selectivity cliffs produce comparable degradation in uncertainty quantification remains underexplored.

Distribution-free uncertainty quantification provides a principled alternative to heuristic applicability domain (AD) cutoffs [29–32]. Split-conformal regression transforms calibration residuals into prediction intervals with finite-sample coverage guarantees under exchangeability [33–36]. Large-scale ChEMBL evaluations confirm its practical value for target prediction [37]. Under real-world covariate shift, however, new scaffolds, unseen publications, and activity-cliff analogs violate exchangeability [38]. Evaluating constant-width versus locally adaptive (normalized) conformal intervals across random, scaffold, cluster, and document-disjoint splits therefore directly tests when uncertainty bounds remain trustworthy.

Here, we present a reproducible paired-selectivity workflow covering human JAK1−JAK2, TYK2−JAK2, and JAK1−TYK2 IC₅₀ datasets retrieved from ChEMBL [39, 40] and linked to UniProt accessions [41] (Fig. 1). Specifically, we: (1) compare direct selectivity modeling against indirect subtraction of single-target potency models across scaffold and document-disjoint splits; (2) benchmark six model families across three molecular representations with Y-randomization controls and fold-level significance tests; (3) quantify activity-cliff penalties, AD similarity decay, and conformal coverage collapse under literature shift, evaluating random-forest-normalized adaptive intervals as a mitigation; and (4) extract single-cut selectivity cliffs and recurrent R-group switches via matched molecular pair analysis (MMPA) [42] alongside SHapley Additive exPlanations (SHAP) [43, 44].

![Figure 1. Editable workflow schematic of paired JAK1−JAK2, TYK2−JAK2, and JAK1−TYK2 selectivity curation, anti-leakage validation splits, multi-model benchmarking, conformal uncertainty calibration, applicability domain stratification, and matched molecular pair activity-cliff analysis.](../figures/fig1_workflow_schematic.png)

---

## 2. Materials and Methods

### 2.1 Data Acquisition and Curation

Quantitative bioactivity records for human JAK1 ([UniProt P23458](https://www.uniprot.org/uniprotkb/P23458), `CHEMBL2835`), JAK2 ([UniProt O60674](https://www.uniprot.org/uniprotkb/O60674), `CHEMBL2971`), and TYK2 ([UniProt P29597](https://www.uniprot.org/uniprotkb/P29597), `CHEMBL3553`) were retrieved from the [ChEMBL REST API](https://www.ebi.ac.uk/chembl/) [39, 40]. Only exact endpoints (`standard_type` ∈ {IC₅₀, Kᵢ}, `standard_relation` = `=`) with valid molar units and no ChEMBL data-validity flags were retained. Concentrations outside 1 pM to 1 mM were discarded to exclude likely unit-entry errors. Binding (`B`) and functional (`F`) assays were kept and converted to pActivity = −log₁₀(molar concentration).

Chemical structures were standardized in RDKit following Fourches et al. [12]: salt stripping (`LargestFragmentChooser`), neutralization (`Uncharger`), canonical isomeric SMILES generation, molecular weight filtering (120–1,000 Da), and element restriction (H, C, N, O, F, P, S, Cl, Br, I, B, Si). Duplicate measurements sharing an InChIKey and endpoint type were collapsed using the median pActivity; groups with range > 1.5 log units and standard deviation > 0.75 log units were removed as inter-assay conflicts, reflecting documented variability in aggregated IC₅₀ data [13].

Paired datasets were formed by inner-joining curated records on InChIKey within each endpoint type, defining ΔpIC₅₀ = pIC₅₀(target) − pIC₅₀(reference). Pairs sharing at least one ChEMBL document ID were flagged to quantify assay comparability. Because IC₅₀ cohorts were substantially larger and spanned wider selectivity ranges than Kᵢ cohorts (Table 1), IC₅₀ pairs served as the primary benchmarks.

### 2.2 Molecular Representations

Three feature sets were constructed for each standardized molecule:

- **Morgan ECFP4 fingerprints:** 2,048-bit binary circular fingerprints (radius 2) capturing local atom-centered neighborhoods [45].
- **RDKit 2D descriptors:** physicochemical, topological, electronic, Burden-matrix (BCUT) [46], Wildman–Crippen lipophilicity (`SlogP`) [47], and fragment-count descriptors (`Ipc` excluded). Columns with >10% missing values or zero variance were removed, leaving 200 descriptors for JAK1−JAK2 and 195 for TYK2−JAK2; missing entries were median-imputed.
- **Hybrid features:** concatenation of ECFP4 and RDKit 2D blocks, with continuous descriptors scaled via `StandardScaler` strictly inside each training fold to eliminate leakage.

### 2.3 Validation Splitting Strategies

Four five-fold cross-validation protocols assessed generalization under escalating domain shift:

- **Random split:** shuffled five-fold partition (`seed = 42`) as an optimistic baseline.
- **Bemis–Murcko scaffold split:** ring-and-linker frameworks [19] assigned greedily in descending size order to balanced folds with zero train–test scaffold overlap.
- **Butina cluster split:** pairwise ECFP4 Tanimoto distances clustered using the Butina algorithm [20] (distance cutoff 0.40, similarity ≥ 0.60) and allocated greedily so closely related chemotypes stay within the same fold.
- **Document-disjoint (leave-literature-out) split:** compounds grouped by their primary ChEMBL document ID and assigned greedily to balanced folds, removing shared publications and assay protocols between training and test sets [18, 21].

### 2.4 Models, Direct vs. Indirect Comparison, and Controls

Six classical and gradient-boosted regressors were implemented with scikit-learn [48], XGBoost [49], and LightGBM [50]: Ridge (`α = 10.0`), ElasticNet (`α = 0.05`, `l1_ratio = 0.5`), RBF-kernel support vector regression (SVR [51], `C = 2.0`, `ε = 0.1`), Random Forest (RF [52], 250 trees, `min_samples_leaf = 2`), LightGBM (400 trees, learning rate 0.05, 31 leaves, column subsampling 0.7), and XGBoost (400 trees, learning rate 0.05, max depth 6, `λ = 2.0`). All six models ran on ECFP4 and Hybrid features; Ridge, SVR, RF, and LightGBM also ran on RDKit 2D alone. As a deep-learning baseline, we trained a PyTorch [53] residual multilayer perceptron (`ResMLP`: two residual blocks of width 256 with `LayerNorm`, `SiLU`, dropout 0.30, `AdamW`, cosine annealing, and 10% internal early stopping) across all three cohorts and all four validation splits using Hybrid features (descriptor values clipped to [−8, +8] after in-fold scaling).

To test whether modeling ΔpIC₅₀ directly outperforms subtracting separate single-target models, XGBoost models were trained identically on scaffold and document-disjoint folds to predict (a) ΔpIC₅₀ directly and (b) pIC₅₀,A and pIC₅₀,B independently, computing p̂A − p̂B. Absolute prediction errors were compared per compound using paired two-sided Wilcoxon signed-rank tests. Chance correlation was excluded via Y-randomization (20 target permutations across the five scaffold folds). Fold-level differences between the best scaffold-split model and competing baselines were evaluated with paired *t*-tests.

### 2.5 Activity-Cliff Stratification and Matched Molecular Pair Analysis

Compounds participating in at least one pair with ECFP4 Tanimoto similarity (*T*c) ≥ 0.65 and |ΔpIC₅₀(i) − ΔpIC₅₀(j)| ≥ 1.0 log unit were flagged as activity-cliff compounds. SALI values were computed as |Δy| / max(1 − *T*c, 0.01) [26]. Single-cut MMPA used RDKit `rdMMPA.FragmentMol` (`maxCuts = 1`, `maxCutBonds = 25`), following Hussain and Rea [42]. The larger fragment defined the constant core and the smaller fragment (≤ 13 heavy atoms) the variable R-group. Pairs sharing an identical core with |ΔΔpIC₅₀| ≥ 1.0 log unit were cataloged as selectivity cliff MMPs. Transformations observed in ≥ 3 pairs were aggregated to assess directional consistency.

### 2.6 Conformal Prediction, Applicability Domain, and SHAP Interpretation

Standard split-conformal intervals [33–36] were computed for Hybrid XGBoost by reserving 20% of each outer training fold (minimum 50 compounds) as a calibration set, setting half-width `q` to the finite-sample quantile of absolute residuals |y − ŷ| at target coverages 1 − α ∈ {0.80, 0.90, 0.95}. To address heteroscedasticity and domain-shift under-coverage, we also evaluated locally adaptive (normalized) split-conformal intervals [34, 38], scaling residuals by an ensemble uncertainty estimate `σ(x)` equal to the tree-level prediction standard deviation of an RF regressor (120 trees) fit strictly on the proper training subset (with floor +0.05 to avoid division near zero). Calibration quantiles `q_norm` of |y − ŷ| / `σ(x)` produced adaptive intervals `[ŷ − q_norm·σ(x), ŷ + q_norm·σ(x)]`. AD stratification binned test compounds by maximum ECFP4 *T*c to the training fold (`< 0.40`, `0.40–0.60`, `0.60–0.80`, `≥ 0.80`). Global physicochemical drivers were quantified via TreeSHAP [43, 44] on LightGBM trained on RDKit 2D descriptors, with directional bias summarized by Spearman correlation (*r*s) between descriptor value and SHAP contribution.

---

## 3. Results

### 3.1 Dataset Curation and Paired Selectivity Space

ChEMBL retrieval yielded 12,000 raw records for JAK1, 9,000 for JAK2, and 7,096 for TYK2 (28,096 total). Structural standardization and conflict removal produced 8,543 unique (InChIKey, endpoint) entries for JAK1, 6,546 for JAK2, and 4,140 for TYK2. Inner-joining yielded three primary IC₅₀ benchmarks (Table 1): **3,296 JAK1−JAK2** compounds (1,142 scaffolds; 99.8% shared document), **1,188 TYK2−JAK2** compounds (493 scaffolds; 98.7% shared document), and **2,029 JAK1−TYK2** compounds (737 scaffolds; 99.5% shared document).

| Paired Dataset | n Compounds | Shared Doc (%) | Scaffolds | ΔpActivity (Mean ± SD) | Min / Max | \|Δ\| ≥ 1.0 (%) | \|Δ\| ≥ 2.0 (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| JAK1−JAK2 (IC₅₀) | 3,296 | 99.8% | 1,142 | +0.69 ± 0.80 | −3.73 / +3.32 | 42.2% | 3.0% |
| TYK2−JAK2 (IC₅₀) | 1,188 | 98.7% | 493 | −0.36 ± 0.79 | −3.42 / +3.26 | 27.4% | 1.3% |
| JAK1−TYK2 (IC₅₀) | 2,029 | 99.5% | 737 | +0.61 ± 1.17 | −3.69 / +3.12 | 58.3% | 11.6% |
| JAK1−JAK2 (Kᵢ) | 738 | 100.0% | 291 | +0.01 ± 0.51 | −1.55 / +1.96 | 4.5% | 0.0% |
| TYK2−JAK2 (Kᵢ) | 221 | 100.0% | 118 | −0.69 ± 0.89 | −1.98 / +1.63 | 36.2% | 0.0% |

*Table 1. Curated paired selectivity datasets derived from human JAK1 (`CHEMBL2835`), JAK2 (`CHEMBL2971`), and TYK2 (`CHEMBL3553`) ChEMBL bioactivities.*

The JAK1−JAK2 cohort skewed toward JAK1 selectivity (mean +0.69, 42.2% selective by ≥ 10-fold), whereas TYK2−JAK2 skewed mildly toward JAK2 (mean −0.36, 27.4% with |ΔpIC₅₀| ≥ 1.0; Fig. 2A). Potency parity plots (Fig. 2B) span 5 to 10 pIC₅₀ units with clear off-diagonal selective series. Selective JAK1−JAK2 compounds (|ΔpIC₅₀| ≥ 1.0) also displayed elevated median topological polar surface area (TPSA) relative to pan-JAK analogs (Fig. 2C).

![Figure 2. Overview of curated JAK selectivity data. (A) Distributions of paired ΔpIC₅₀ selectivity for JAK1−JAK2 (n = 3,296) and TYK2−JAK2 (n = 1,188). (B) JAK1 versus JAK2 potency space colored by ΔpIC₅₀. (C) Topological polar surface area (TPSA) for selective (|ΔpIC₅₀| ≥ 1.0) versus non-selective JAK1−JAK2 compounds.](../figures/fig2_dataset_overview.png)

### 3.2 Benchmark Performance Across Splits and Representations

Validation split design governed apparent model accuracy (Table 2; Fig. 3). On JAK1−JAK2 with Hybrid features, XGBoost moved from R² = 0.772 (RMSE = 0.382) on random splits to R² = 0.672 (RMSE = 0.458) on Bemis–Murcko scaffold splits and R² = 0.544 (RMSE = 0.540) on Butina cluster splits. TYK2−JAK2 showed the same pattern: R² declined from 0.675 (RMSE = 0.448) to 0.571 (RMSE = 0.514) and 0.472 (RMSE = 0.571).

| Dataset | Split | Model | OOF RMSE | OOF MAE | OOF R² | Spearman ρ | Cliff RMSE | Non-Cliff RMSE |
|---|---|---|---:|---:|---:|---:|---:|---:|
| JAK1−JAK2 | Random | Ridge | 0.417 | 0.292 | 0.727 | 0.846 | 0.564 | 0.353 |
| JAK1−JAK2 | Random | ElasticNet | 0.568 | 0.410 | 0.495 | 0.703 | 0.668 | 0.529 |
| JAK1−JAK2 | Random | SVR | 0.396 | 0.266 | 0.755 | 0.865 | 0.513 | 0.346 |
| JAK1−JAK2 | Random | Random Forest | 0.394 | 0.266 | 0.757 | 0.869 | 0.542 | 0.327 |
| JAK1−JAK2 | Random | LightGBM | 0.393 | 0.265 | 0.758 | 0.867 | 0.546 | 0.323 |
| JAK1−JAK2 | Random | XGBoost | **0.382** | **0.260** | **0.772** | **0.872** | 0.526 | **0.317** |
| JAK1−JAK2 | Scaffold | Ridge | 0.495 | 0.347 | 0.617 | 0.783 | 0.628 | 0.439 |
| JAK1−JAK2 | Scaffold | ElasticNet | 0.626 | 0.434 | 0.387 | 0.629 | 0.747 | 0.578 |
| JAK1−JAK2 | Scaffold | SVR | 0.490 | 0.320 | 0.624 | 0.797 | 0.634 | 0.429 |
| JAK1−JAK2 | Scaffold | Random Forest | 0.503 | 0.325 | 0.604 | 0.784 | 0.669 | 0.430 |
| JAK1−JAK2 | Scaffold | LightGBM | 0.503 | 0.324 | 0.603 | 0.782 | 0.674 | 0.428 |
| JAK1−JAK2 | Scaffold | XGBoost | **0.458** | **0.306** | **0.672** | **0.821** | **0.611** | **0.391** |
| JAK1−JAK2 | Butina Cluster | LightGBM | **0.539** | 0.363 | **0.546** | **0.744** | **0.678** | **0.481** |
| JAK1−JAK2 | Butina Cluster | XGBoost | 0.540 | **0.361** | 0.544 | 0.741 | 0.680 | 0.482 |
| TYK2−JAK2 | Random | SVR | 0.460 | 0.330 | 0.657 | **0.822** | 0.520 | 0.433 |
| TYK2−JAK2 | Random | XGBoost | **0.448** | **0.325** | **0.675** | 0.819 | 0.510 | **0.420** |
| TYK2−JAK2 | Scaffold | SVR | 0.522 | 0.386 | 0.558 | **0.766** | 0.581 | 0.496 |
| TYK2−JAK2 | Scaffold | XGBoost | **0.514** | **0.380** | **0.571** | 0.765 | **0.580** | **0.486** |
| TYK2−JAK2 | Butina Cluster | Random Forest | 0.592 | 0.436 | 0.431 | 0.654 | **0.623** | 0.579 |
| TYK2−JAK2 | Butina Cluster | XGBoost | **0.571** | **0.421** | **0.472** | **0.677** | 0.626 | **0.546** |

*Table 2. Five-fold out-of-fold (OOF) performance on Hybrid (ECFP4 + RDKit 2D) features across validation splits. Bold entries mark the best value within each dataset-split block.*

Representation interacted distinctly with model architecture on scaffold splits. Standalone ECFP4 outperformed Hybrid features for SVR on both JAK1−JAK2 (RMSE = 0.449, R² = 0.684 vs. Hybrid 0.490) and TYK2−JAK2 (0.505 vs. 0.522), whereas XGBoost benefited from Hybrid features on JAK1−JAK2 (0.458 vs. ECFP4-only 0.476). RDKit 2D descriptors alone yielded weaker scaffold-split error (best RMSE = 0.521 on JAK1−JAK2 and 0.549 on TYK2−JAK2). Paired fold-level *t*-tests on JAK1−JAK2 Hybrid scaffold splits showed XGBoost significantly outperformed Ridge (*p* = 0.013), ElasticNet (*p* = 0.014), and Random Forest (*p* = 0.041), while tying SVR (*p* = 0.339) and LightGBM (*p* = 0.149). Y-randomization (20 permutations) produced mean R² = −0.191 ± 0.016 (max −0.163) for JAK1−JAK2 and −0.275 ± 0.046 (max −0.199) for TYK2−JAK2, confirming genuine SAR signal.

![Figure 3. Five-fold out-of-fold RMSE (error bars show fold SD) comparing six model families across Random, Bemis–Murcko Scaffold, and Butina Cluster splits using Hybrid (ECFP4 + RDKit 2D) features for JAK1−JAK2 (left) and TYK2−JAK2 (right).](../figures/fig3_benchmark_splits.png)

### 3.3 Direct vs. Indirect Selectivity and Leave-Literature-Out Shift

Direct selectivity modeling (ΔpIC₅₀) outperformed indirect subtraction of separate single-target potency models (p̂A − p̂B) across **all three cohorts and both scaffold and document-disjoint splits** (Table 3; Fig. 8A). Every comparison was statistically significant by paired Wilcoxon signed-rank test (*p* ≤ 2.4 × 10⁻⁴), with error reductions of 0.028–0.059 log units and R² gains of 0.039–0.136. Notably, document-disjoint splitting exposed an even deeper drop than scaffold splitting for closely homologous kinase pairs: JAK1−JAK2 R² fell from 0.672 (scaffold) to 0.227 (document-disjoint), and TYK2−JAK2 fell from 0.571 to 0.211. By contrast, JAK1−TYK2 retained strong out-of-literature performance (scaffold R² = 0.790; document-disjoint R² = 0.647), consistent with its broader selectivity range (SD = 1.17 vs. 0.79–0.80) and distinct chemotype partitioning between catalytic JAK1 and allosteric TYK2 series.

| Dataset | Split | Strategy | OOF RMSE | OOF MAE | OOF R² | Spearman ρ | Wilcoxon *p* |
|---|---|---|---:|---:|---:|---:|---:|
| JAK1−JAK2 | Scaffold | Direct (ΔpIC₅₀) | **0.458** | **0.306** | **0.672** | **0.821** | 4.21 × 10⁻³⁷ |
| JAK1−JAK2 | Scaffold | Indirect (p̂₁ − p̂₂) | 0.508 | 0.340 | 0.597 | 0.777 | — |
| JAK1−JAK2 | Document-Disjoint | Direct (ΔpIC₅₀) | **0.703** | **0.517** | **0.227** | **0.520** | 1.75 × 10⁻²⁸ |
| JAK1−JAK2 | Document-Disjoint | Indirect (p̂₁ − p̂₂) | 0.762 | 0.562 | 0.091 | 0.440 | — |
| TYK2−JAK2 | Scaffold | Direct (ΔpIC₅₀) | **0.514** | **0.380** | **0.571** | **0.765** | 2.42 × 10⁻⁴ |
| TYK2−JAK2 | Scaffold | Indirect (p̂T − p̂₂) | 0.542 | 0.397 | 0.523 | 0.728 | — |
| TYK2−JAK2 | Document-Disjoint | Direct (ΔpIC₅₀) | **0.697** | **0.516** | **0.211** | **0.484** | 1.05 × 10⁻⁸ |
| TYK2−JAK2 | Document-Disjoint | Indirect (p̂T − p̂₂) | 0.745 | 0.556 | 0.100 | 0.415 | — |
| JAK1−TYK2 | Scaffold | Direct (ΔpIC₅₀) | **0.534** | **0.349** | **0.790** | **0.870** | 2.78 × 10⁻⁶ |
| JAK1−TYK2 | Scaffold | Indirect (p̂₁ − p̂T) | 0.581 | 0.371 | 0.751 | 0.849 | — |
| JAK1−TYK2 | Document-Disjoint | Direct (ΔpIC₅₀) | **0.692** | **0.476** | **0.647** | **0.791** | 4.05 × 10⁻¹³ |
| JAK1−TYK2 | Document-Disjoint | Indirect (p̂₁ − p̂T) | 0.742 | 0.506 | 0.595 | 0.765 | — |

*Table 3. Direct paired selectivity modeling versus indirect subtraction of independently trained single-target XGBoost potency models (Hybrid features) across scaffold and document-disjoint splits.*

### 3.4 Activity-Cliff Penalty, Applicability Domain, and Adaptive Conformal Recovery

Activity-cliff compounds comprised 25.8% of JAK1−JAK2 (849 compounds, 1,379 cliff pairs; max SALI = 125.4) and 28.9% of TYK2−JAK2 (343 compounds, 732 cliff pairs; max SALI = 144.2). Every model incurred a steep cliff error penalty (Fig. 4A): under JAK1−JAK2 scaffold splitting, Hybrid XGBoost RMSE increased from 0.391 (non-cliffs) to 0.611 (cliffs, +56.4%).

Standard constant-width split-conformal intervals tracked nominal coverage under random splitting (JAK1−JAK2 90.0%, TYK2−JAK2 89.9% at 90% target) but degraded under chemical and literature shift (Fig. 4C): on JAK1−JAK2, overall 90% coverage fell to 85.3% (scaffold), 80.3% (Butina cluster), and 58.5% (document-disjoint), while cliff coverage dropped to 67.5% on cluster splits (49.0% at the 80% target) and 56.2% on document-disjoint splits. Maximum ECFP4 *T*c to the training fold cleanly explained this decay (Fig. 4B): for JAK1−JAK2 scaffold splits, *T*c ≥ 0.80 (*n* = 1,036) achieved RMSE = 0.300, R² = 0.775, and 94.4% coverage, whereas *T*c < 0.40 (*n* = 36) fell to RMSE = 0.850, R² = −0.114, and 55.6% coverage.

| Dataset | Split | Method (90% Target) | Coverage All | Cliff Coverage | Non-Cliff Coverage | Mean Width |
|---|---|---|---:|---:|---:|---:|
| JAK1−JAK2 | Scaffold | Standard | 0.853 | 0.763 | 0.885 | 1.104 |
| JAK1−JAK2 | Scaffold | RF-Std Normalized | **0.888** | 0.763 | 0.932 | 1.298 |
| JAK1−JAK2 | Document-Disjoint | Standard | 0.585 | 0.562 | 0.593 | 1.098 |
| JAK1−JAK2 | Document-Disjoint | RF-Std Normalized | **0.819** | **0.711** | 0.856 | 1.861 |
| TYK2−JAK2 | Scaffold | Standard | 0.857 | 0.808 | 0.877 | 1.401 |
| TYK2−JAK2 | Scaffold | RF-Std Normalized | **0.907** | **0.834** | 0.936 | 1.742 |
| TYK2−JAK2 | Document-Disjoint | Standard | 0.758 | 0.697 | 0.782 | 1.587 |
| TYK2−JAK2 | Document-Disjoint | RF-Std Normalized | **0.879** | **0.790** | 0.915 | 2.224 |
| JAK1−TYK2 | Scaffold | Standard | 0.863 | 0.793 | 0.909 | 1.536 |
| JAK1−TYK2 | Scaffold | RF-Std Normalized | **0.906** | **0.823** | 0.961 | 1.725 |
| JAK1−TYK2 | Document-Disjoint | Standard | 0.720 | 0.679 | 0.747 | 1.386 |
| JAK1−TYK2 | Document-Disjoint | RF-Std Normalized | **0.917** | **0.897** | 0.930 | 2.307 |

*Table 4. Standard constant-width versus locally adaptive (RF-std normalized) split-conformal prediction intervals at the 90% nominal target across scaffold and document-disjoint splits.*

Locally adaptive RF-std normalization substantially restored calibration across all six cohort-split combinations (Table 4; Fig. 8B). On scaffold splits, overall 90% coverage rose to 88.8% (JAK1−JAK2), 90.7% (TYK2−JAK2), and 90.6% (JAK1−TYK2). Under severe document-disjoint shift, coverage jumped by **+23.4 percentage points** for JAK1−JAK2 (58.5% → 81.9%), **+12.1 pp** for TYK2−JAK2 (75.8% → 87.9%), and **+19.7 pp** for JAK1−TYK2 (72.0% → 91.7%; cliff coverage 67.9% → 89.7%), at the cost of wider intervals that appropriately reflect extrapolation uncertainty.

![Figure 4. Error stratification, applicability domain, and conformal uncertainty on JAK1−JAK2 ΔpIC₅₀. (A) RMSE on activity-cliff versus non-cliff compounds under scaffold splitting. (B) Error growth across maximum ECFP4 Tanimoto similarity bins to the training fold. (C) Empirical versus target conformal coverage across Random, Scaffold, and Butina Cluster splits (solid lines: all compounds; dotted lines: cliff compounds; Butina cliff coverage at 0.80 target is 0.490, below the displayed y-axis minimum of 0.55).](../figures/fig4_cliffs_ad_conformal.png)

![Figure 8. Direct versus indirect selectivity modeling and adaptive conformal recovery. (A) Five-fold OOF RMSE comparing direct ΔpIC₅₀ prediction against subtracting single-target potency models across all three cohorts and two splits (all paired Wilcoxon *p* ≤ 2.4 × 10⁻⁴). (B) Empirical 90% conformal coverage under document-disjoint (leave-literature-out) shift comparing standard constant-width intervals against RF-std locally adaptive normalization for all compounds and activity-cliff subsets.](../figures/fig8_direct_vs_indirect_and_adaptive_conformal.png)

### 3.5 SHAP Attribution and Matched Molecular Pair Selectivity Cliffs

Scaffold OOF parity plots (Fig. 5A) show tight bulk alignment alongside extreme cliff outliers where predictions regress toward the mean. TreeSHAP revealed sharply contrasting physicochemical levers across isoforms (Fig. 5B). For **JAK1−JAK2**, electrostatic and polar descriptors led: `BCUT2D_CHGHI` (mean |SHAP| = 0.142, *r*s = +0.520), primary amide count `fr_priamide` (0.114, *r*s = +0.848), `BCUT2D_MWLOW` (0.090, *r*s = −0.778), and `BCUT2D_CHGLO` (0.058, *r*s = −0.844). For **TYK2−JAK2**, lipophilic surface area dominated: `SlogP_VSA8` (0.164, *r*s = −0.807) pushed strongly toward JAK2, followed by `fr_aniline` (0.101, *r*s = +0.335), `BCUT2D_LOGPHI` (0.048, *r*s = −0.549), and `SlogP_VSA2` (0.045, *r*s = −0.802), while aromatic nitrogen count `fr_Ar_N` (0.033, *r*s = +0.860) favored TYK2.

![Figure 5. Interpretability of scaffold-split JAK1−JAK2 selectivity models. (A) Observed versus predicted ΔpIC₅₀ on Bemis–Murcko scaffold OOF predictions. (B) Top 15 RDKit 2D descriptors ranked by mean absolute TreeSHAP value (blue bars: +JAK1 bias; red bars: +JAK2 bias).](../figures/fig5_parity_and_shap.png)

Single-cut RDKit MMPA identified **1,020** JAK1−JAK2 selectivity cliffs (44 severe flips ≥ 2.0 log units; 459 recurrent transformations) and **1,170** TYK2−JAK2 cliffs (209 severe flips; 63 recurrent transformations). Representative high-similarity JAK1−JAK2 cliffs (Fig. 6) include replacing *para*-chloro (`CHEMBL5564520`) with *para*-cyano (`CHEMBL5542947`) on benzylpiperidine (**ΔΔpIC₅₀ = +2.52**, *T*c = 0.80), a single nitrogen walk from 3-pyrazolyl (`CHEMBL5532584`) to 4-pyrazolyl (`CHEMBL5542400`, **ΔΔ = +2.49**, *T*c = 0.75), cyanopropyl to *meta*-cyanobenzyl extension (**ΔΔ = +4.36**, *T*c = 0.68), and 5-bromopyrimidine to methylsulfonamidopyridine replacement (**ΔΔ = +3.23**, *T*c = 0.61). In TYK2−JAK2 (Fig. 7), swapping a branched hexafluoroisopropyl group (`CHEMBL3916457`) for *para*-trifluoromethylbenzyl (`CHEMBL3900746`) reversed selectivity by **+3.02 log units** (*T*c = 0.67); cyclic sultam to 3-hydroxyazetidine gave **+2.03** (*T*c = 0.67); and pyrazole *N*-deethylation (`CHEMBL3622148` to `CHEMBL3622150`) shifted selectivity by **+1.97** (*T*c = 0.77).

| Recurrent JAK1−JAK2 Transformation (`LHS >> RHS`) | n Pairs | Median ΔΔpIC₅₀ | Mean ΔΔpIC₅₀ | % ≥ +0.5 | % ≥ +1.0 |
|---|---:|---:|---:|---:|---:|
| `O[*:1] >> CC1(C)CN([*:1])C1` (hydroxyl → 3,3-dimethylazetidinyl) | 11 | **+1.079** | +0.901 | 81.8% | **63.6%** |
| `O[*:1] >> C[C@H](N[*:1])C1CC1` (hydroxyl → (1-cyclopropylethyl)amino) | 12 | +0.826 | +0.720 | 75.0% | 25.0% |
| `N#C[C@H]1C[C@@H](O)CC[C@@H]1[*:1] >> ...N2CCC2...` (OH → azetidinyl) | 11 | +0.756 | +0.709 | 72.7% | 27.3% |
| `N#C[C@H]1CCCC[C@@H]1[*:1] >> ...N2CCC2...` (H → azetidinyl) | 11 | +0.643 | +0.570 | 63.6% | 0.0% |
| `c1ccc(N[*:1])cc1 >> Fc1cc(N[*:1])ccn1` (anilino → fluoropyridylamino) | 13 | +0.236 | +0.346 | 23.1% | 7.7% |
| `Fc1ccc(N[*:1])cc1 >> Fc1cc(N[*:1])ccn1` (fluoroanilino → fluoropyridylamino) | 24 | +0.186 | +0.211 | 8.3% | 0.0% |

*Table 5. Selected recurrent single-cut R-group transformations across multiple matched molecular pairs in the JAK1−JAK2 IC₅₀ dataset (`n ≥ 11` distinct pairs).*

![Figure 6. Representative diverse single-cut matched molecular pair selectivity cliffs for JAK1−JAK2 IC₅₀ (*T*c ≥ 0.61), rendered from standardized ChEMBL structures. Arrows point toward the more JAK1-selective analog.](../figures/fig6_mmp_cliffs_jak1_jak2.png)

![Figure 7. Representative single-cut matched molecular pair selectivity cliffs for TYK2−JAK2 IC₅₀ (*T*c ≥ 0.67). Arrows point toward the more TYK2-selective analog.](../figures/fig7_mmp_cliffs_tyk2_jak2.png)

### 3.6 Deep-Learning Crossover and 3D Structural Analysis of Flagship Cliffs

Comparing the PyTorch `ResMLP` baseline against XGBoost revealed a clear interaction between dataset scale and distribution shift (Table 6; Fig. 9A). On in-domain random splits, XGBoost held a modest advantage on `JAK1−JAK2` (R² = 0.772 vs. `ResMLP` 0.757) and `TYK2−JAK2` (0.675 vs. 0.672). Under progressively stricter shifts on the larger cohorts, however, `ResMLP` pulled decisively ahead: on `JAK1−JAK2` (*n* = 3,296), `ResMLP` improved R² from 0.672 to **0.677** on scaffold splits, 0.544 to **0.572** on Butina cluster splits, and **0.227 to 0.335 (+0.108 R², RMSE 0.703 → 0.652)** on document-disjoint splits. On `JAK1−TYK2` (*n* = 2,029), `ResMLP` similarly boosted document-disjoint R² from **0.647 to 0.697 (RMSE 0.692 → 0.642)**. On the smaller `TYK2−JAK2` cohort (*n* = 1,188), regularized XGBoost remained slightly ahead across all three out-of-distribution splits (document-disjoint R² = 0.211 vs. 0.189).

| Cohort | Split | XGBoost RMSE / R² | ResMLP (PyTorch) RMSE / R² | ΔR² (ResMLP − XGB) |
|---|---|---:|---:|---:|
| JAK1−JAK2 (*n* = 3,296) | Random | **0.382 / 0.772** | 0.394 / 0.757 | −0.015 |
| JAK1−JAK2 (*n* = 3,296) | Scaffold | 0.458 / 0.672 | **0.454 / 0.677** | +0.005 |
| JAK1−JAK2 (*n* = 3,296) | Butina Cluster | 0.540 / 0.544 | **0.523 / 0.572** | +0.028 |
| JAK1−JAK2 (*n* = 3,296) | Document-Disjoint | 0.703 / 0.227 | **0.652 / 0.335** | **+0.108** |
| TYK2−JAK2 (*n* = 1,188) | Random | **0.448 / 0.675** | 0.449 / 0.672 | −0.003 |
| TYK2−JAK2 (*n* = 1,188) | Scaffold | **0.514 / 0.571** | 0.521 / 0.559 | −0.012 |
| TYK2−JAK2 (*n* = 1,188) | Document-Disjoint | **0.697 / 0.211** | 0.707 / 0.189 | −0.022 |
| JAK1−TYK2 (*n* = 2,029) | Scaffold | **0.534 / 0.790** | 0.550 / 0.777 | −0.013 |
| JAK1−TYK2 (*n* = 2,029) | Document-Disjoint | 0.692 / 0.647 | **0.642 / 0.697** | **+0.050** |

*Table 6. Out-of-fold comparison of XGBoost and PyTorch `ResMLP` (Hybrid features) across validation splits and cohort sizes.*

To connect 2D MMPA cliffs to physical 3D geometry, we generated 30-conformer ETKDGv3 ensembles [54] minimized with MMFF94 [55] for seven flagship cliff pairs, aligned the lowest-energy conformers with RDKit Open3DAlign (O3A), and computed 3D molecular volume, Gasteiger dipole magnitude, and 3D shape Tanimoto similarity (Table 7; Fig. 9B). In parallel, querying RCSB PDB identified ultra-high-resolution human JH1 crystal structures—JAK1 ([PDB 6N7A](https://www.rcsb.org/structure/6N7A), 1.33 Å), JAK2 ([PDB 8BXH](https://www.rcsb.org/structure/8BXH), 1.30 Å), and TYK2 ([PDB 3LXP](https://www.rcsb.org/structure/3LXP), 1.65 Å)—whose canonical UniProt JH1 catalytic domains share 56.2% (JAK1 vs. JAK2), 52.4% (TYK2 vs. JAK2), and 59.5% (JAK1 vs. TYK2) pairwise global sequence identity.

The 3D conformer metrics separated **isosteric directional switches** from **bulk steric/electrostatic switches**. The `JAK1−JAK2` pyrazole nitrogen walk (`3-pyrazolyl → 4-pyrazolyl`, **ΔΔpIC₅₀ = +2.49**) changed molecular volume by only **+0.1 Å³** and dipole magnitude by **+0.07 D** while maintaining **3D shape Tanimoto = 0.845** (`O3A RMSD = 0.259 Å`), indicating that selectivity arises from local hydrogen-bond vector orientation rather than steric clash. Likewise, `p-Cl → p-CN` (**ΔΔ = +2.52**) altered volume by just **+3.3 Å³** (`O3A RMSD = 0.218 Å`). By contrast, all three `TYK2−JAK2` flagship cliffs involved substantial steric or electrostatic perturbations: `hexafluoro-iPr → p-CF3-Bn` (**ΔV = +40.1 Å³**, **Δμ = +2.39 D**), `sultam → 3-OH-azetidine` (**ΔV = −23.7 Å³**, **Δμ = −2.54 D**, `3D shape Tc = 0.336`), and `N-Et-pyr → NH-pyr` (**ΔV = −34.1 Å³**).

| Cohort | R-Group Switch (A → B) | ΔΔpIC₅₀ | ΔVol (Å³) | ΔDipole (D) | 3D Shape Tc | O3A RMSD (Å) |
|---|---|---:|---:|---:|---:|---:|
| JAK1−JAK2 | `p-Cl → p-CN` | +2.52 | +3.3 | +0.16 | 0.511 | 0.218 |
| JAK1−JAK2 | `3-pyrazolyl → 4-pyrazolyl` | +2.49 | **+0.1** | **+0.07** | **0.845** | 0.259 |
| JAK1−JAK2 | `cyanopropyl → m-cyanobenzyl` | +4.36 | +55.2 | +1.60 | 0.493 | 0.628 |
| JAK1−JAK2 | `5-Br-pyr → MeSO₂NH-py` | +3.23 | +48.3 | +2.23 | 0.452 | 0.572 |
| TYK2−JAK2 | `hexafluoro-iPr → p-CF₃-Bn` | +3.02 | +40.1 | +2.39 | 0.532 | 0.559 |
| TYK2−JAK2 | `sultam → 3-OH-azetidine` | +2.03 | −23.7 | −2.54 | 0.336 | 0.262 |
| TYK2−JAK2 | `N-Et-pyr → NH-pyr` | +1.97 | −34.1 | +0.47 | 0.599 | 0.332 |

*Table 7. Three-dimensional ETKDGv3/MMFF94 conformer perturbation metrics across seven flagship MMPA selectivity cliff pairs.*

![Figure 9. Deep-learning baseline comparison and 3D structural perturbation analysis. (A) Five-fold out-of-fold R² for PyTorch `ResMLP` versus XGBoost across Random, Scaffold, Butina Cluster, and Document-Disjoint splits, highlighting `ResMLP` gains under literature shift at larger sample size (+0.108 R² on `JAK1−JAK2`). (B) Absolute 3D MMFF94 volume change versus Gasteiger dipole shift across seven flagship MMPA cliff pairs (marker area proportional to ΔΔpIC₅₀).](../figures/fig9_dl_vs_xgb_and_3d_cliffs.png)

---

## 4. Discussion

Four design principles emerge for computational kinase selectivity modeling. First, **direct ΔpIC₅₀ training should replace subtraction of independent potency models**. Across all three JAK isoform pairs and both scaffold and document-disjoint splits, direct modeling achieved statistically significant reductions in error (Wilcoxon *p* ≤ 2.4 × 10⁻⁴). Subtracting separate regressors compounds epistemic variance and assay-level noise, especially when extrapolating to unseen publications.

Second, **leave-literature-out evaluation reveals hidden generalization risk**. Even after Bemis–Murcko scaffold splitting—the field's standard stress test [17, 19]—R² fell sharply further under document-disjoint splitting for JAK1−JAK2 (0.672 → 0.227) and TYK2−JAK2 (0.571 → 0.211). Shared publication bias therefore contributes substantially to apparent predictability in highly homologous ATP pockets. Reporting random, scaffold, cluster, and document-disjoint metrics together gives reviewers a realistic picture of prospective utility [14, 18].

Third, **locally adaptive conformal normalization is essential under domain shift**. Constant-width split-conformal intervals satisfy exchangeability only on random splits [33–38], collapsing to 58.5% coverage on JAK1−JAK2 document-disjoint folds and 49.0–56.2% on extreme activity-cliff subsets. Scaling residuals by ensemble tree disagreement (`RF-std`) required zero test labels and restored coverage near the nominal 90% level across scaffold splits (88.8–90.7%) while recovering +12.1 to +23.4 percentage points under literature shift. Coupling adaptive intervals with an ECFP4 *T*c ≥ 0.60 AD gate provides a practical two-tier trust filter for virtual screening.

Fourth, **combining global SHAP attributions with recurrent MMPA rules bridges prediction and synthesis**. Electrostatic charge eigenvalues (`BCUT2D_CHGHI`, `BCUT2D_CHGLO`) and primary amides drove JAK1−JAK2 selectivity, whereas lipophilic surface area (`SlogP_VSA8`) penalized TYK2 selectivity relative to JAK2. Recurrent R-group replacements (Table 5)—such as replacing hydroxyl with 3,3-dimethylazetidinyl (median **+1.079** across 11 pairs)—offer testable, transferable hypotheses for prospective optimization and physics-based free-energy follow-up.

Limitations remain explicit. All endpoints come from public biochemical assays rather than cellular STAT phosphorylation or prospective synthesis; latent differences in ATP concentration or enzyme construct across publications persist despite shared-document pairing (98.7–99.8%). Second, 2D representations omit 3D pocket dynamics, conserved water displacement, and explicit binding-site differentiation between catalytic JH1 and allosteric JH2 pockets [6–9]. Third, while RF-std normalization markedly improved coverage, wider intervals on distant chemotypes trade sharpness for reliability; future studies should integrate structure-based binding-pocket features, paired graph neural networks trained directly on MMPs, and relative binding free energy calculations across the highest-SALI cliffs cataloged here.

---

## 5. Conclusions

Using 28,096 raw ChEMBL records curated into three document-matched selectivity benchmarks (3,296 JAK1−JAK2, 1,188 TYK2−JAK2, and 2,029 JAK1−TYK2 IC₅₀ pairs), we demonstrated that direct ΔpIC₅₀ modeling decisively outperforms subtracting single-target potency models across both scaffold and document-disjoint splits (*p* ≤ 2.4 × 10⁻⁴). Validation split severity strongly modulates both accuracy and uncertainty calibration: standard split-conformal intervals fail silently under cluster, literature, and cliff shifts, whereas RF-std locally adaptive normalization restores nominal coverage on scaffold splits (88.8–90.7%) and recovers up to 23.4 percentage points under leave-literature-out shift. Paired with Tanimoto AD gating, SHAP physicochemical attribution, and 2,190 single-cut MMPA cliffs, these benchmarks offer a reproducible framework for selective JAK inhibitor design.

---

## Data and Code Availability

All raw bioactivity records were retrieved from the public [ChEMBL database](https://www.ebi.ac.uk/chembl/) (CC BY-SA 3.0) and mapped to human kinase sequences in [UniProt](https://www.uniprot.org/). All Python scripts, curated paired datasets, benchmark metrics, conformal calibration tables, MMPA cliff catalogs, editable SVG schematics, and high-resolution figures are openly available at https://github.com/Parth-Sharma01/jak-selectivity-cliffs under the MIT License.

## Funding

No external funding was received for this computational study.

## Conflict of Interest

The authors declare no competing financial or non-financial interests.

## Author Contributions

**Parth Sharma:** Conceptualization, data curation, software development, machine learning benchmarking, matched molecular pair analysis, conformal uncertainty analysis, visualization, and original draft preparation. **Vandana Guleria:** Supervision, methodological oversight, critical manuscript revision, and corresponding authorship.

---

## References

[1] Schwartz DM, Kanno Y, Villarino A, Ward M, Gadina M, O'Shea JJ (2017) JAK inhibition as a therapeutic strategy for immune and inflammatory diseases. *Nat Rev Drug Discov* 16(12):843–862. https://doi.org/10.1038/nrd.2017.201

[2] Spinelli FR, Meylan F, O'Shea JJ, Gadina M (2021) JAK inhibitors: ten years after. *Eur J Immunol* 51(7):1615–1627. https://doi.org/10.1002/eji.202048922

[3] Parmentier JM, Voss J, Graff C, Schwartz A, Argiriadi M, Friedman M, et al. (2018) In vitro and in vivo characterization of the JAK1 selectivity of upadacitinib (ABT-494). *BMC Rheumatol* 2:23. https://doi.org/10.1186/s41927-018-0031-x

[4] Van Rompaey L, Galien R, van der Aar EM, Clement-Lacroix P, Nelles L, Smets B, et al. (2013) Preclinical characterization of GLPG0634, a selective inhibitor of JAK1, for the treatment of inflammatory diseases. *J Immunol* 191(7):3568–3577. https://doi.org/10.4049/jimmunol.1201348

[5] Vazquez ML, Kaila N, Strohbach JW, Trzupek JD, Brown MF, Flanagan ME, et al. (2018) Identification of *N*-{*cis*-3-[methyl(7*H*-pyrrolo[2,3-*d*]pyrimidin-4-yl)amino]cyclobutyl}propane-1-sulfonamide (PF-04965842): a selective JAK1 clinical candidate for the treatment of autoimmune diseases. *J Med Chem* 61(3):1130–1152. https://doi.org/10.1021/acs.jmedchem.7b01598

[6] Moslin R, Zhang Y, Wrobleski ST, Lin S, Mertzman M, Spergel S, et al. (2019) Identification of *N*-methyl nicotinamide and *N*-methyl pyridazine-3-carboxamide pseudokinase domain ligands as highly selective allosteric inhibitors of tyrosine kinase 2 (TYK2). *J Med Chem* 62(20):8953–8972. https://doi.org/10.1021/acs.jmedchem.9b00443

[7] Wrobleski ST, Moslin R, Lin S, Zhang Y, Spergel S, Kempson J, et al. (2019) Highly selective inhibition of tyrosine kinase 2 (TYK2) for the treatment of autoimmune diseases: discovery of the allosteric inhibitor BMS-986165. *J Med Chem* 62(20):8973–8995. https://doi.org/10.1021/acs.jmedchem.9b00444

[8] Lupardus PJ, Ultsch M, Wallweber H, Bir Kohli P, Johnson AR, Eigenbrot C (2014) Structure of the pseudokinase-kinase domains from protein kinase TYK2 reveals a mechanism for Janus kinase (JAK) autoinhibition. *Proc Natl Acad Sci USA* 111(22):8025–8030. https://doi.org/10.1073/pnas.1401180111

[9] Tokarski JS, Zupa-Fernandez A, Tredup JA, Pike K, Chang C, Xie D, et al. (2015) Tyrosine kinase 2-mediated signal transduction in T lymphocytes is blocked by pharmacological stabilization of its pseudokinase domain. *J Biol Chem* 290(17):11061–11074. https://doi.org/10.1074/jbc.M114.619502

[10] Golbraikh A, Tropsha A (2002) Beware of q²! *J Mol Graph Model* 20(4):269–276. https://doi.org/10.1016/S1093-3263(01)00123-1

[11] Walters WP, Murcko M (2020) Assessing the impact of generative AI on medicinal chemistry. *Nat Biotechnol* 38(2):143–145. https://doi.org/10.1038/s41587-020-0418-2

[12] Fourches D, Muratov E, Tropsha A (2010) Trust, but verify: on the importance of chemical structure curation in cheminformatics and QSAR modeling research. *J Chem Inf Model* 50(7):1189–1204. https://doi.org/10.1021/ci100176x

[13] Kalliokoski T, Kramer C, Vulpetti A, Gedeck P (2013) Comparability of mixed IC₅₀ data: a statistical analysis. *PLoS One* 8(4):e61007. https://doi.org/10.1371/journal.pone.0061007

[14] Tropsha A (2010) Best practices for QSAR model development, validation, and exploitation. *Mol Inform* 29(6–7):476–488. https://doi.org/10.1002/minf.201000061

[15] Gramatica P (2007) Principles of QSAR models validation: internal and external. *QSAR Comb Sci* 26(5):694–701. https://doi.org/10.1002/qsar.200610151

[16] Netzeva TI, Worth AP, Aldenberg T, Benigni R, Cronin MTD, Gramatica P, et al. (2005) Current status of methods for defining the applicability domain of (quantitative) structure-activity relationships. *Altern Lab Anim* 33(2):155–173. https://doi.org/10.1177/026119290503300209

[17] Wu Z, Ramsundar B, Feinberg EN, Gomes J, Geniesse C, Pappu AS, et al. (2018) MoleculeNet: a benchmark for molecular machine learning. *Chem Sci* 9(2):513–530. https://doi.org/10.1039/C7SC02664A

[18] Sheridan RP (2013) Time-split cross-validation as a method for estimating the goodness of prospective prediction. *J Chem Inf Model* 53(4):783–790. https://doi.org/10.1021/ci400084k

[19] Bemis GW, Murcko MA (1996) The properties of known drugs. 1. Molecular frameworks. *J Med Chem* 39(15):2887–2893. https://doi.org/10.1021/jm9602928

[20] Butina D (1999) Unsupervised data base clustering based on Daylight's fingerprint and Tanimoto similarity: a fast and automated way to cluster small and large data sets. *J Chem Inf Comput Sci* 39(4):747–750. https://doi.org/10.1021/ci9803381

[21] Landrum G, Riniker S (2024) Combining IC₅₀ or Kᵢ values from different sources is a source of significant noise. *J Chem Inf Model* 64(5):1560–1567. https://doi.org/10.1021/acs.jcim.4c00049

[22] Maggiora GM (2006) On outliers and activity cliffs—why QSAR often disappoints. *J Chem Inf Model* 46(4):1535. https://doi.org/10.1021/ci060117s

[23] Stumpfe D, Bajorath J (2012) Exploring activity cliffs in medicinal chemistry. *J Med Chem* 55(7):2932–2942. https://doi.org/10.1021/jm201706b

[24] Menet CJ, Fletcher SR, Van Lommen G, Geney R, Blanc J, Smits K, et al. (2014) Triazolopyridines as selective JAK1 inhibitors: from hit identification to GLPG0634. *J Med Chem* 57(22):9323–9342. https://doi.org/10.1021/jm501262q

[25] Hu Y, Bajorath J (2012) Extending the activity cliff concept: structural categorization of activity cliffs and systematic identification of different types of cliffs in the ChEMBL database. *J Chem Inf Model* 52(7):1806–1817. https://doi.org/10.1021/ci300274c

[26] Guha R, Van Drie JH (2008) Structure–activity landscape index: identifying and quantifying activity cliffs. *J Chem Inf Model* 48(3):646–658. https://doi.org/10.1021/ci7004093

[27] van Tilborg D, Alenicheva A, Grisoni F (2022) Exposing the limitations of molecular machine learning with activity cliffs. *J Chem Inf Model* 62(23):5938–5951. https://doi.org/10.1021/acs.jcim.2c01073

[28] Dablander M, Hanser T, Lambiotte R, Morris GM (2023) Exploring QSAR models for activity-cliff prediction. *J Cheminform* 15:47. https://doi.org/10.1186/s13321-023-00708-w

[29] Jaworska J, Nikolova-Jeliazkova N, Aldenberg T (2005) QSAR applicability domain estimation by projection of the training set descriptor space: a review. *Altern Lab Anim* 33(5):445–459. https://doi.org/10.1177/026119290503300508

[30] Mathea M, Klingspohn W, Baumann K (2016) Chemoinformatic classification methods and their applicability domain. *Mol Inform* 35(5):160–180. https://doi.org/10.1002/minf.201501019

[31] Norinder U, Carlsson L, Boyer S, Eklund M (2014) Introducing conformal prediction in predictive modeling: a transparent and flexible alternative to applicability domain determination. *J Chem Inf Model* 54(6):1596–1603. https://doi.org/10.1021/ci5001168

[32] Cortés-Ciriano I, Bender A (2019) Concepts and applications of conformal prediction in computational drug discovery. *arXiv:1908.03569*. https://arxiv.org/abs/1908.03569

[33] Shafer G, Vovk V (2008) A tutorial on conformal prediction. *J Mach Learn Res* 9:371–421. https://www.jmlr.org/papers/v9/shafer08a.html

[34] Svensson F, Aniceto N, Norinder U, Cortes-Ciriano I, Lagarias P, Bender A, et al. (2018) Conformal regression for quantitative structure–activity relationship modeling—quantifying prediction uncertainty. *J Chem Inf Model* 58(5):1132–1140. https://doi.org/10.1021/acs.jcim.8b00054

[35] Angelopoulos AN, Bates S (2023) Conformal prediction: a gentle introduction. *Found Trends Mach Learn* 16(4):494–591. https://doi.org/10.1561/2200000101

[36] Cortés-Ciriano I, Bender A (2019) KekuleScope: prediction of cancer cell line sensitivity and compound potency using convolutional neural networks trained on compound images. *J Cheminform* 11:41. https://doi.org/10.1186/s13321-019-0364-5

[37] Bosc N, Atkinson F, Félix E, Gaulton A, Hersey A, Leach AR (2019) Large scale comparison of QSAR and conformal prediction methods and their applications in drug discovery. *J Cheminform* 11:4. https://doi.org/10.1186/s13321-018-0325-4

[38] Tibshirani RJ, Barber RF, Candès EJ, Ramdas A (2019) Conformal prediction under covariate shift. *Adv Neural Inf Process Syst* 32:2530–2540.

[39] Mendez D, Gaulton A, Bento AP, Chambers J, De Veij M, Félix E, et al. (2019) ChEMBL: towards direct deposition of bioassay data. *Nucleic Acids Res* 47(D1):D930–D940. https://doi.org/10.1093/nar/gky1075

[40] Zdrazil B, Félix E, Hunter F, Manners EJ, Blackshaw J, Corbett S, et al. (2024) The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Res* 52(D1):D1180–D1192. https://doi.org/10.1093/nar/gkad1004

[41] The UniProt Consortium (2023) UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Res* 51(D1):D523–D531. https://doi.org/10.1093/nar/gkac1052

[42] Hussain J, Rea C (2010) Computationally efficient algorithm to identify matched molecular pairs (MMPs) in large data sets. *J Chem Inf Model* 50(3):339–348. https://doi.org/10.1021/ci900450m

[43] Lundberg SM, Lee SI (2017) A unified approach to interpreting model predictions. *Adv Neural Inf Process Syst* 30:4765–4774.

[44] Lundberg SM, Erion G, Chen H, DeGrave A, Prutkin JM, Nair B, et al. (2020) From local explanations to global understanding with explainable AI for trees. *Nat Mach Intell* 2(1):56–67. https://doi.org/10.1038/s42256-019-0138-9

[45] Rogers D, Hahn M (2010) Extended-connectivity fingerprints. *J Chem Inf Model* 50(5):742–754. https://doi.org/10.1021/ci100050t

[46] Pearlman RS, Smith KM (1999) Metric validation and the receptor-relevant subspace concept. *J Chem Inf Comput Sci* 39(1):28–35. https://doi.org/10.1021/ci980137x

[47] Wildman SA, Crippen GM (1999) Prediction of physicochemical parameters by atomic contributions. *J Chem Inf Comput Sci* 39(5):868–873. https://doi.org/10.1021/ci990307l

[48] Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. (2011) Scikit-learn: machine learning in Python. *J Mach Learn Res* 12:2825–2830.

[49] Chen T, Guestrin C (2016) XGBoost: a scalable tree boosting system. In: *Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining*, pp 785–794. https://doi.org/10.1145/2939672.2939785

[50] Ke G, Meng Q, Finley T, Wang T, Chen W, Ma W, et al. (2017) LightGBM: a highly efficient gradient boosting decision tree. *Adv Neural Inf Process Syst* 30:3146–3154.

[51] Cortes C, Vapnik V (1995) Support-vector networks. *Mach Learn* 20(3):273–297. https://doi.org/10.1007/BF00994018

[52] Breiman L (2001) Random forests. *Mach Learn* 45(1):5–32. https://doi.org/10.1023/A:1010933404324

[53] Paszke A, Gross S, Massa F, Lerer A, Bradbury J, Chanan G, et al. (2019) PyTorch: an imperative style, high-performance deep learning library. *Adv Neural Inf Process Syst* 32:8024–8035.

[54] Riniker S, Landrum GA (2015) Better informed distance geometry: using what we know to improve conformation generation. *J Chem Inf Model* 55(12):2562–2574. https://doi.org/10.1021/acs.jcim.5b00654

[55] Halgren TA (1996) Merck molecular force field. I. Basis, form, scope, parameterization, and performance of MMFF94. *J Comput Chem* 17(5–6):490–519. https://doi.org/10.1002/(SICI)1096-987X(199604)17:5/6<490::AID-JCC1>3.0.CO;2-P
