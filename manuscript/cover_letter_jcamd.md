December 23, 2026

Editor-in-Chief  
*Journal of Computer-Aided Molecular Design*  
Springer Nature

Dear Editor-in-Chief,

We submit our original research manuscript titled **"Scaffold-Aware Machine Learning, Conformal Uncertainty, and Matched Molecular Pair Analysis of Selectivity Activity Cliffs in JAK1/JAK2 and TYK2/JAK2 Inhibitors"** for consideration for publication in the *Journal of Computer-Aided Molecular Design*.

Designing isoform-selective Janus kinase (JAK) inhibitors remains a recurring challenge in medicinal chemistry because closely related catalytic pockets make it difficult to spare JAK2 and avoid dose-limiting hematologic side effects. Most published QSAR models predict single-target potency under random cross-validation, which masks both inter-laboratory noise and prediction failures on novel chemotypes and activity cliffs.

Our study addresses these gaps with a fully reproducible *in silico* benchmark built from 28,096 human ChEMBL records across JAK1 (`CHEMBL2835`), JAK2 (`CHEMBL2971`), and TYK2 (`CHEMBL3553`), curated into three paired IC₅₀ cohorts in which 98.7%–99.8% of pairs share a source document (3,296 JAK1−JAK2, 1,188 TYK2−JAK2, and 2,029 JAK1−TYK2 compounds). Four findings should interest your readership:

- Direct modeling of paired selectivity (ΔpIC₅₀) outperformed subtracting independently trained single-target potency models across all three cohorts and both Bemis–Murcko scaffold and document-disjoint splits (paired Wilcoxon *p* ≤ 2.4 × 10⁻⁴).
- Leave-literature-out (document-disjoint) validation exposed substantial hidden generalization loss beyond scaffold splitting for closely homologous pairs (JAK1−JAK2 R² declining from 0.672 to 0.227; TYK2−JAK2 from 0.571 to 0.211), while JAK1−TYK2 retained strong out-of-literature accuracy (R² = 0.647).
- Standard constant-width split-conformal intervals hit nominal 90% coverage on random splits (89.9%–90.0%) but fell to 58.5%–75.8% under document-disjoint shift and 56.2%–69.7% on activity-cliff subsets; locally adaptive residual normalization using random-forest ensemble standard deviation recovered +12.1 to +23.4 percentage points under literature shift and restored 88.8%–90.7% coverage on scaffold splits.
- Single-cut matched molecular pair analysis identified 1,020 JAK1−JAK2 and 1,170 TYK2−JAK2 selectivity cliffs alongside recurrent R-group switches (for example, hydroxyl to 3,3-dimethylazetidinyl, median ΔΔpIC₅₀ = +1.08 across 11 pairs), while TreeSHAP separated electrostatic drivers in JAK1−JAK2 (`BCUT2D_CHGHI`) from lipophilic surface-area drivers in TYK2−JAK2 (`SlogP_VSA8`).
- A PyTorch residual neural network (`ResMLP`) benchmark exposed a scale-by-shift crossover, improving document-disjoint R² over XGBoost by +0.108 on JAK1−JAK2 (`0.227 → 0.335`) and +0.050 on JAK1−TYK2 (`0.647 → 0.697`), while 3D ETKDGv3/MMFF94 conformer analysis distinguished isosteric directional switches (`3-pyrazolyl → 4-pyrazolyl`, ΔVol = +0.1 Å³, 3D shape *T*c = 0.845) from bulk steric/electrostatic TYK2−JAK2 perturbations.

All code, curated paired datasets, result tables, editable SVG schematics, and high-resolution figures are openly available under the MIT License at https://github.com/Parth-Sharma01/jak-selectivity-cliffs. All underlying bioactivity data derive from the public [ChEMBL database](https://www.ebi.ac.uk/chembl/) (CC BY-SA 3.0).

We confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. Both authors have approved the submitted version and declare no conflicts of interest. No external funding supported this study.

Thank you for your time and consideration.

Sincerely,

**Vandana Guleria** (Corresponding Author)  
School of Bioengineering and Food Technology  
Shoolini University, Solan, Himachal Pradesh, India  
Email: vandanaguleria22@gmail.com

On behalf of **Parth Sharma** (First Author) and **Vandana Guleria** (Corresponding Author)  
School of Bioengineering and Food Technology  
Shoolini University, Solan, Himachal Pradesh, India
