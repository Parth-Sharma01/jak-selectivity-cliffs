# Scaffold-Aware Machine Learning, Conformal Uncertainty, and Matched Molecular Pair Analysis of Selectivity Activity Cliffs in JAK1/JAK2 and TYK2/JAK2 Inhibitors

Reproducible code, curated paired selectivity datasets, benchmark outputs, figures, and manuscript files accompanying:

> **Parth Sharma¹ and Vandana Guleria²\***  
> ¹,²School of Bioengineering and Food Technology, Shoolini University, Solan, Himachal Pradesh, India  
> \*Corresponding author: `vandanaguleria22@gmail.com`  
> Target journal: *Journal of Computer-Aided Molecular Design* (Springer Nature)

## Repository Layout

| Path | Description |
|---|---|
| `src/01_fetch_chembl_activities.py` | Paginated retrieval of exact human JAK1 (`CHEMBL2835`), JAK2 (`CHEMBL2971`), and TYK2 (`CHEMBL3553`) `IC50`/`Ki` records from ChEMBL |
| `src/02_curate_and_pair.py` | RDKit salt stripping, neutralization, InChIKey deduplication, conflict filtering, and paired selectivity calculation |
| `src/03_benchmark_models.py` | Five-fold Random, Bemis–Murcko Scaffold, and Butina Cluster benchmarks across 6 model families, 3 representations, Y-randomization, split-conformal intervals, AD bins, and SHAP |
| `src/04_mmpa_cliffs.py` | RDKit single-cut Matched Molecular Pair Analysis (MMPA) and SALI cliff extraction |
| `src/04b_redraw_cliff_grids.py` | High-resolution 2D structure pair depictions of representative selectivity cliffs |
| `src/05_generate_figures.py` | Publication-grade 300-DPI Matplotlib/Seaborn figures (PNG + SVG) |
| `src/06_build_workflow_svg.py` | Editable vector SVG workflow and translational selectivity schematic (Figure 1) |
| `src/07_build_docx_manuscript.py` | Converts `manuscript_jcamd.md` into a black-ink Springer/JCAMD `.docx` with clickable hyperlinks |
| `src/08_advanced_analyses.py` | Direct vs. indirect selectivity modeling, document-disjoint (leave-literature-out) validation, locally adaptive RF-std normalized conformal intervals, and `JAK1−TYK2` cohort benchmark |
| `data/` | Curated CSV datasets (`paired_jak1_jak2_ic50.csv`, `paired_tyk2_jak2_ic50.csv`, `paired_jak1_tyk2_ic50.csv`, and `Ki` tables) |
| `results/` | Complete fold-level and summary metrics, conformal calibration tables, AD bins, SHAP rankings, and MMPA cliff catalogs |
| `figures/` | All publication figures in PNG (300 DPI) and SVG formats |
| `manuscript/` | Markdown manuscript, black-ink Word submission draft (`.docx`), and claim–evidence self-review |

## Quickstart

```bash
python -m venv .venv
source .venv/bin/activate   # On Windows: .venv\Scripts\activate
pip install -r requirements.txt

python src/02_curate_and_pair.py     # after running 01_fetch_chembl_activities.py
python src/03_benchmark_models.py
python src/04_mmpa_cliffs.py
python src/04b_redraw_cliff_grids.py
python src/08_advanced_analyses.py
python src/05_generate_figures.py
python src/06_build_workflow_svg.py
python src/07_build_docx_manuscript.py
```

## Data License & Attribution

All raw bioactivity records were retrieved from the public [ChEMBL database](https://www.ebi.ac.uk/chembl/) (CC BY-SA 3.0). Code in this repository is released under the [MIT License](LICENSE).
