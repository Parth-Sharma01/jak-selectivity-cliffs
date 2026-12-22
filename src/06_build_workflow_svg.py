"""Generate Figure 1: editable BioRender-inspired SVG workflow & mechanism schematic
for JAK1/JAK2 and TYK2/JAK2 selectivity activity-cliff modeling.
"""
from __future__ import annotations

from pathlib import Path

OUT_DIR = Path(r"C:\ResearchPaper_JCAMD\figures")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def build_svg() -> str:
    return '''<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 540" width="1200" height="540" font-family="Arial, Helvetica, sans-serif">
  <defs>
    <marker id="arrow" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#3B5B6E"/>
    </marker>
    <marker id="arrow-red" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#C0392B"/>
    </marker>
    <filter id="soft-shadow" x="-5%" y="-5%" width="110%" height="115%">
      <feDropShadow dx="0" dy="2" stdDeviation="2.5" flood-color="#1E3A4C" flood-opacity="0.10"/>
    </filter>
  </defs>

  <!-- Clean white background -->
  <rect id="canvas-bg" x="0" y="0" width="1200" height="540" fill="#FFFFFF"/>

  <!-- Title Bar -->
  <g id="title-group">
    <text x="600" y="34" text-anchor="middle" font-size="18" font-weight="700" fill="#1C2E3D">Paired Selectivity Modeling, Conformal Uncertainty, and Activity-Cliff Analysis Workflow</text>
    <text x="600" y="54" text-anchor="middle" font-size="11.5" fill="#5A6E7F">Human JAK Family Kinase Selectivity (JAK1 vs. JAK2 and TYK2 vs. JAK2) from Curated ChEMBL Bioactivities</text>
  </g>

  <!-- Stage 1: Biological Motivation & Data Acquisition -->
  <g id="stage-1-data" filter="url(#soft-shadow)">
    <rect x="28" y="82" width="210" height="275" rx="14" fill="#F2F7FA" stroke="#B8CFD9" stroke-width="1.5"/>
    <rect x="28" y="82" width="210" height="36" rx="14" fill="#1B6B93"/>
    <rect x="28" y="102" width="210" height="16" fill="#1B6B93"/>
    <text x="133" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">1. Data Curation</text>

    <!-- Kinase domain icons -->
    <g id="icon-jak1">
      <circle cx="72" cy="158" r="22" fill="#DCEEF5" stroke="#1B6B93" stroke-width="1.6"/>
      <text x="72" y="155" text-anchor="middle" font-size="9.5" font-weight="700" fill="#144D69">JAK1</text>
      <text x="72" y="167" text-anchor="middle" font-size="7.5" fill="#3B5B6E">P23458</text>
    </g>
    <g id="icon-jak2">
      <circle cx="133" cy="158" r="22" fill="#FDE8E6" stroke="#C0392B" stroke-width="1.6"/>
      <text x="133" y="155" text-anchor="middle" font-size="9.5" font-weight="700" fill="#8C261B">JAK2</text>
      <text x="133" y="167" text-anchor="middle" font-size="7.5" fill="#7D3B33">O60674</text>
    </g>
    <g id="icon-tyk2">
      <circle cx="194" cy="158" r="22" fill="#E8F4F2" stroke="#2C7A7B" stroke-width="1.6"/>
      <text x="194" y="155" text-anchor="middle" font-size="9.5" font-weight="700" fill="#1E5657">TYK2</text>
      <text x="194" y="167" text-anchor="middle" font-size="7.5" fill="#386666">P29597</text>
    </g>

    <text x="133" y="203" text-anchor="middle" font-size="10.5" font-weight="600" fill="#233747">ChEMBL Exact IC50 / Ki</text>
    <text x="133" y="220" text-anchor="middle" font-size="9.5" fill="#4A5D6E">Salt stripping &amp; neutralization</text>
    <text x="133" y="236" text-anchor="middle" font-size="9.5" fill="#4A5D6E">InChIKey deduplication</text>
    <text x="133" y="252" text-anchor="middle" font-size="9.5" fill="#4A5D6E">Conflict filter (SD ≤ 0.75)</text>

    <rect x="44" y="270" width="178" height="66" rx="8" fill="#FFFFFF" stroke="#C8DCE6" stroke-width="1.1"/>
    <text x="133" y="289" text-anchor="middle" font-size="10" font-weight="700" fill="#1B6B93">Paired Selectivity Targets</text>
    <text x="133" y="307" text-anchor="middle" font-size="9.5" fill="#2C3E50">ΔpIC50 = pIC50(JAK1) − pIC50(JAK2)</text>
    <text x="133" y="323" text-anchor="middle" font-size="9.5" fill="#2C3E50">ΔpIC50 = pIC50(TYK2) − pIC50(JAK2)</text>
  </g>

  <!-- Arrow 1 -> 2 -->
  <line id="conn-1-2" x1="238" y1="219" x2="268" y2="219" stroke="#3B5B6E" stroke-width="2.2" marker-end="url(#arrow)"/>

  <!-- Stage 2: Representations & Anti-Leakage Splits -->
  <g id="stage-2-splits" filter="url(#soft-shadow)">
    <rect x="272" y="82" width="212" height="275" rx="14" fill="#FBF6F1" stroke="#DFC8B0" stroke-width="1.5"/>
    <rect x="272" y="82" width="212" height="36" rx="14" fill="#D95F02"/>
    <rect x="272" y="102" width="212" height="16" fill="#D95F02"/>
    <text x="378" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">2. Features &amp; Splits</text>

    <rect x="288" y="132" width="180" height="82" rx="8" fill="#FFFFFF" stroke="#E8D4BE" stroke-width="1.1"/>
    <text x="378" y="150" text-anchor="middle" font-size="10" font-weight="700" fill="#B24E02">Molecular Representations</text>
    <text x="378" y="168" text-anchor="middle" font-size="9.5" fill="#2C3E50">• Morgan ECFP4 (2048-bit)</text>
    <text x="378" y="185" text-anchor="middle" font-size="9.5" fill="#2C3E50">• RDKit 2D Descriptors</text>
    <text x="378" y="202" text-anchor="middle" font-size="9.5" fill="#2C3E50">• Hybrid (in-fold scaling)</text>

    <rect x="288" y="228" width="180" height="108" rx="8" fill="#FFFFFF" stroke="#E8D4BE" stroke-width="1.1"/>
    <text x="378" y="246" text-anchor="middle" font-size="10" font-weight="700" fill="#B24E02">5-Fold Validation Splits</text>
    <rect x="300" y="256" width="156" height="20" rx="5" fill="#E6F2F8"/>
    <text x="378" y="270" text-anchor="middle" font-size="9" font-weight="600" fill="#1B6B93">Random (optimistic baseline)</text>
    <rect x="300" y="281" width="156" height="20" rx="5" fill="#FDECE0"/>
    <text x="378" y="295" text-anchor="middle" font-size="9" font-weight="600" fill="#B24E02">Bemis–Murcko Scaffold</text>
    <rect x="300" y="306" width="156" height="20" rx="5" fill="#ECEAF7"/>
    <text x="378" y="320" text-anchor="middle" font-size="9" font-weight="600" fill="#5A5299">Butina Cluster (Tc dist 0.4)</text>
  </g>

  <!-- Arrow 2 -> 3 -->
  <line id="conn-2-3" x1="484" y1="219" x2="514" y2="219" stroke="#3B5B6E" stroke-width="2.2" marker-end="url(#arrow)"/>

  <!-- Stage 3: Multi-Model Benchmarking -->
  <g id="stage-3-models" filter="url(#soft-shadow)">
    <rect x="518" y="82" width="212" height="275" rx="14" fill="#F4F3FA" stroke="#C5C2DF" stroke-width="1.5"/>
    <rect x="518" y="82" width="212" height="36" rx="14" fill="#5E569E"/>
    <rect x="518" y="102" width="212" height="16" fill="#5E569E"/>
    <text x="624" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">3. Model Benchmarking</text>

    <g id="model-pills">
      <rect x="536" y="134" width="84" height="28" rx="6" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="578" y="152" text-anchor="middle" font-size="9.5" font-weight="600" fill="#3B3569">Ridge</text>
      <rect x="628" y="134" width="84" height="28" rx="6" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="670" y="152" text-anchor="middle" font-size="9.5" font-weight="600" fill="#3B3569">ElasticNet</text>

      <rect x="536" y="170" width="84" height="28" rx="6" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="578" y="188" text-anchor="middle" font-size="9.5" font-weight="600" fill="#3B3569">SVR (RBF)</text>
      <rect x="628" y="170" width="84" height="28" rx="6" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="670" y="188" text-anchor="middle" font-size="9.5" font-weight="600" fill="#3B3569">Random Forest</text>

      <rect x="536" y="206" width="84" height="28" rx="6" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="578" y="224" text-anchor="middle" font-size="9.5" font-weight="600" fill="#3B3569">LightGBM</text>
      <rect x="628" y="206" width="84" height="28" rx="6" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="670" y="224" text-anchor="middle" font-size="9.5" font-weight="600" fill="#3B3569">XGBoost</text>
    </g>

    <rect x="534" y="250" width="180" height="86" rx="8" fill="#FFFFFF" stroke="#C5C2DF" stroke-width="1.1"/>
    <text x="624" y="268" text-anchor="middle" font-size="10" font-weight="700" fill="#4B4485">Validation Controls</text>
    <text x="624" y="286" text-anchor="middle" font-size="9.3" fill="#2C3E50">• RMSE, MAE, R², Pearson r, ρ</text>
    <text x="624" y="303" text-anchor="middle" font-size="9.3" fill="#2C3E50">• Paired t-test across folds</text>
    <text x="624" y="320" text-anchor="middle" font-size="9.3" fill="#2C3E50">• Y-randomization (20 perms)</text>
  </g>

  <!-- Arrow 3 -> 4 -->
  <line id="conn-3-4" x1="730" y1="219" x2="760" y2="219" stroke="#3B5B6E" stroke-width="2.2" marker-end="url(#arrow)"/>

  <!-- Stage 4: Uncertainty & Applicability Domain -->
  <g id="stage-4-uncertainty" filter="url(#soft-shadow)">
    <rect x="764" y="82" width="196" height="275" rx="14" fill="#F1F8F7" stroke="#B4D8D5" stroke-width="1.5"/>
    <rect x="764" y="82" width="196" height="36" rx="14" fill="#2C7A7B"/>
    <rect x="764" y="102" width="196" height="16" fill="#2C7A7B"/>
    <text x="862" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">4. Trust &amp; Uncertainty</text>

    <rect x="778" y="134" width="168" height="94" rx="8" fill="#FFFFFF" stroke="#B4D8D5" stroke-width="1.1"/>
    <text x="862" y="152" text-anchor="middle" font-size="10" font-weight="700" fill="#1F5F60">Split-Conformal Intervals</text>
    <text x="862" y="170" text-anchor="middle" font-size="9.2" fill="#2C3E50">80% / 90% / 95% bands</text>
    <text x="862" y="187" text-anchor="middle" font-size="9.2" fill="#2C3E50">Empirical vs. target coverage</text>
    <text x="862" y="204" text-anchor="middle" font-size="9.2" fill="#C0392B">Cliff coverage stress-test</text>

    <rect x="778" y="242" width="168" height="94" rx="8" fill="#FFFFFF" stroke="#B4D8D5" stroke-width="1.1"/>
    <text x="862" y="260" text-anchor="middle" font-size="10" font-weight="700" fill="#1F5F60">Applicability Domain</text>
    <text x="862" y="278" text-anchor="middle" font-size="9.2" fill="#2C3E50">Max ECFP4 Tanimoto to train</text>
    <text x="862" y="295" text-anchor="middle" font-size="9.2" fill="#2C3E50">4 bins: &lt;0.40 to ≥0.80</text>
    <text x="862" y="312" text-anchor="middle" font-size="9.2" fill="#2C3E50">Error &amp; coverage vs. novelty</text>
  </g>

  <!-- Arrow 4 -> 5 -->
  <line id="conn-4-5" x1="960" y1="219" x2="990" y2="219" stroke="#C0392B" stroke-width="2.2" marker-end="url(#arrow-red)"/>

  <!-- Stage 5: Mechanistic Interpretability & Design -->
  <g id="stage-5-mmpa" filter="url(#soft-shadow)">
    <rect x="994" y="82" width="180" height="275" rx="14" fill="#FDF3F2" stroke="#E5B9B5" stroke-width="1.5"/>
    <rect x="994" y="82" width="180" height="36" rx="14" fill="#C0392B"/>
    <rect x="994" y="102" width="180" height="16" fill="#C0392B"/>
    <text x="1084" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">5. Cliff Design Rules</text>

    <rect x="1007" y="134" width="154" height="94" rx="8" fill="#FFFFFF" stroke="#E5B9B5" stroke-width="1.1"/>
    <text x="1084" y="152" text-anchor="middle" font-size="10" font-weight="700" fill="#922B21">RDKit MMPA Cliffs</text>
    <text x="1084" y="170" text-anchor="middle" font-size="9.1" fill="#2C3E50">Single-cut R-group swaps</text>
    <text x="1084" y="187" text-anchor="middle" font-size="9.1" fill="#2C3E50">|ΔΔpIC50| ≥ 1.0 log unit</text>
    <text x="1084" y="204" text-anchor="middle" font-size="9.1" fill="#2C3E50">SALI ranking &amp; recurrence</text>

    <rect x="1007" y="242" width="154" height="94" rx="8" fill="#FFFFFF" stroke="#E5B9B5" stroke-width="1.1"/>
    <text x="1084" y="260" text-anchor="middle" font-size="10" font-weight="700" fill="#922B21">SHAP Attribution</text>
    <text x="1084" y="278" text-anchor="middle" font-size="9.1" fill="#2C3E50">Physicochemical drivers</text>
    <text x="1084" y="295" text-anchor="middle" font-size="9.1" fill="#2C3E50">Polarity, lipophilicity, shape</text>
    <text x="1084" y="312" text-anchor="middle" font-size="9.1" fill="#2C3E50">Directional isoform bias</text>
  </g>

  <!-- Bottom Biological Mechanism Strip -->
  <g id="bottom-mechanism-strip" filter="url(#soft-shadow)">
    <rect x="28" y="388" width="1146" height="122" rx="14" fill="#F8FAFB" stroke="#CFDCE3" stroke-width="1.4"/>
    <text x="600" y="412" text-anchor="middle" font-size="11.5" font-weight="700" fill="#1C2E3D">Translational Selectivity Rationale in Cytokine Signaling (ATP-Competitive JH1 &amp; Allosteric JH2 Context)</text>

    <!-- JAK1 selective -->
    <rect x="52" y="428" width="335" height="66" rx="10" fill="#EBF5FA" stroke="#85B8D1" stroke-width="1.2"/>
    <text x="219" y="449" text-anchor="middle" font-size="10.5" font-weight="700" fill="#144D69">Desired: JAK1-Selective (ΔpIC50 ≥ +1.0)</text>
    <text x="219" y="467" text-anchor="middle" font-size="9.3" fill="#2C3E50">Modulates IL-6 / IFN-γ / γc-chain signaling</text>
    <text x="219" y="482" text-anchor="middle" font-size="9.3" fill="#2C3E50">Spares EPO/TPO-driven JAK2 signaling</text>

    <!-- JAK2 liability -->
    <rect x="432" y="428" width="335" height="66" rx="10" fill="#FDECEB" stroke="#DF9F9A" stroke-width="1.2"/>
    <text x="599" y="449" text-anchor="middle" font-size="10.5" font-weight="700" fill="#922B21">Off-Target Liability: JAK2 Inhibition</text>
    <text x="599" y="467" text-anchor="middle" font-size="9.3" fill="#2C3E50">High JH1 catalytic-pocket homology</text>
    <text x="599" y="482" text-anchor="middle" font-size="9.3" fill="#2C3E50">Associated with anemia &amp; thrombocytopenia</text>

    <!-- TYK2 selective -->
    <rect x="812" y="428" width="335" height="66" rx="10" fill="#EAF5F4" stroke="#84BFBC" stroke-width="1.2"/>
    <text x="979" y="449" text-anchor="middle" font-size="10.5" font-weight="700" fill="#1E5657">Desired: TYK2-Selective (ΔpIC50 ≥ +1.0)</text>
    <text x="979" y="467" text-anchor="middle" font-size="9.3" fill="#2C3E50">Targets IL-12 / IL-23 / Type-I IFN axis</text>
    <text x="979" y="482" text-anchor="middle" font-size="9.3" fill="#2C3E50">Avoids pan-JAK safety liabilities</text>
  </g>
</svg>
'''


def main() -> None:
    svg_path = OUT_DIR / "fig1_workflow_schematic.svg"
    svg_path.write_text(build_svg(), encoding="utf-8")
    print(f"Saved editable SVG schematic: {svg_path}")


if __name__ == "__main__":
    main()
