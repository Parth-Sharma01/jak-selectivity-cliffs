"""Generate Figure 1 (v2, fully synced with final manuscript):
editable BioRender-inspired SVG workflow & mechanism schematic for JAK1/JAK2/TYK2 selectivity.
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

  <rect id="canvas-bg" x="0" y="0" width="1200" height="540" fill="#FFFFFF"/>

  <g id="title-group">
    <text x="600" y="34" text-anchor="middle" font-size="18" font-weight="700" fill="#1C2E3D">Paired Selectivity Modeling, Adaptive Conformal Uncertainty, and Cliff Analysis Workflow</text>
    <text x="600" y="54" text-anchor="middle" font-size="11.5" fill="#5A6E7F">Human JAK Family Selectivity (JAK1−JAK2, TYK2−JAK2, JAK1−TYK2) from Curated ChEMBL Bioactivities</text>
  </g>

  <!-- Stage 1: Data Curation -->
  <g id="stage-1-data" filter="url(#soft-shadow)">
    <rect x="28" y="82" width="210" height="275" rx="14" fill="#F2F7FA" stroke="#B8CFD9" stroke-width="1.5"/>
    <rect x="28" y="82" width="210" height="36" rx="14" fill="#1B6B93"/>
    <rect x="28" y="102" width="210" height="16" fill="#1B6B93"/>
    <text x="133" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">1. Data Curation</text>

    <g id="icon-jak1">
      <circle cx="72" cy="156" r="21" fill="#DCEEF5" stroke="#1B6B93" stroke-width="1.6"/>
      <text x="72" y="153" text-anchor="middle" font-size="9.5" font-weight="700" fill="#144D69">JAK1</text>
      <text x="72" y="165" text-anchor="middle" font-size="7.3" fill="#3B5B6E">P23458</text>
    </g>
    <g id="icon-jak2">
      <circle cx="133" cy="156" r="21" fill="#FDE8E6" stroke="#C0392B" stroke-width="1.6"/>
      <text x="133" y="153" text-anchor="middle" font-size="9.5" font-weight="700" fill="#8C261B">JAK2</text>
      <text x="133" y="165" text-anchor="middle" font-size="7.3" fill="#7D3B33">O60674</text>
    </g>
    <g id="icon-tyk2">
      <circle cx="194" cy="156" r="21" fill="#E8F4F2" stroke="#2C7A7B" stroke-width="1.6"/>
      <text x="194" y="153" text-anchor="middle" font-size="9.5" font-weight="700" fill="#1E5657">TYK2</text>
      <text x="194" y="165" text-anchor="middle" font-size="7.3" fill="#386666">P29597</text>
    </g>

    <text x="133" y="198" text-anchor="middle" font-size="10.2" font-weight="600" fill="#233747">28,096 ChEMBL Records</text>
    <text x="133" y="214" text-anchor="middle" font-size="9.2" fill="#4A5D6E">Salt stripping &amp; neutralization</text>
    <text x="133" y="229" text-anchor="middle" font-size="9.2" fill="#4A5D6E">InChIKey deduplication</text>
    <text x="133" y="244" text-anchor="middle" font-size="9.2" fill="#4A5D6E">Conflict filter (SD ≤ 0.75)</text>

    <rect x="42" y="259" width="182" height="82" rx="8" fill="#FFFFFF" stroke="#C8DCE6" stroke-width="1.1"/>
    <text x="133" y="276" text-anchor="middle" font-size="9.8" font-weight="700" fill="#1B6B93">3 Paired IC₅₀ Cohorts</text>
    <text x="133" y="294" text-anchor="middle" font-size="9.1" fill="#2C3E50">JAK1−JAK2: n = 3,296 (99.8% doc)</text>
    <text x="133" y="310" text-anchor="middle" font-size="9.1" fill="#2C3E50">TYK2−JAK2: n = 1,188 (98.7% doc)</text>
    <text x="133" y="326" text-anchor="middle" font-size="9.1" fill="#2C3E50">JAK1−TYK2: n = 2,029 (99.5% doc)</text>
  </g>

  <line id="conn-1-2" x1="238" y1="219" x2="268" y2="219" stroke="#3B5B6E" stroke-width="2.2" marker-end="url(#arrow)"/>

  <!-- Stage 2: Features & 4 Splits -->
  <g id="stage-2-splits" filter="url(#soft-shadow)">
    <rect x="272" y="82" width="212" height="275" rx="14" fill="#FBF6F1" stroke="#DFC8B0" stroke-width="1.5"/>
    <rect x="272" y="82" width="212" height="36" rx="14" fill="#D95F02"/>
    <rect x="272" y="102" width="212" height="16" fill="#D95F02"/>
    <text x="378" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">2. Features &amp; 4 Splits</text>

    <rect x="288" y="130" width="180" height="76" rx="8" fill="#FFFFFF" stroke="#E8D4BE" stroke-width="1.1"/>
    <text x="378" y="147" text-anchor="middle" font-size="9.8" font-weight="700" fill="#B24E02">Molecular Representations</text>
    <text x="378" y="164" text-anchor="middle" font-size="9.2" fill="#2C3E50">• Morgan ECFP4 (2048-bit)</text>
    <text x="378" y="179" text-anchor="middle" font-size="9.2" fill="#2C3E50">• RDKit 2D Descriptors</text>
    <text x="378" y="194" text-anchor="middle" font-size="9.2" fill="#2C3E50">• Hybrid (in-fold scaling)</text>

    <rect x="288" y="218" width="180" height="123" rx="8" fill="#FFFFFF" stroke="#E8D4BE" stroke-width="1.1"/>
    <text x="378" y="235" text-anchor="middle" font-size="9.8" font-weight="700" fill="#B24E02">5-Fold Validation Splits</text>
    <rect x="299" y="244" width="158" height="19" rx="5" fill="#E6F2F8"/>
    <text x="378" y="257" text-anchor="middle" font-size="8.8" font-weight="600" fill="#1B6B93">Random (optimistic baseline)</text>
    <rect x="299" y="268" width="158" height="19" rx="5" fill="#FDECE0"/>
    <text x="378" y="281" text-anchor="middle" font-size="8.8" font-weight="600" fill="#B24E02">Bemis–Murcko Scaffold</text>
    <rect x="299" y="292" width="158" height="19" rx="5" fill="#ECEAF7"/>
    <text x="378" y="305" text-anchor="middle" font-size="8.8" font-weight="600" fill="#5A5299">Butina Cluster (Tc dist 0.4)</text>
    <rect x="299" y="316" width="158" height="19" rx="5" fill="#FDECEB"/>
    <text x="378" y="329" text-anchor="middle" font-size="8.8" font-weight="600" fill="#922B21">Document-Disjoint (LLO)</text>
  </g>

  <line id="conn-2-3" x1="484" y1="219" x2="514" y2="219" stroke="#3B5B6E" stroke-width="2.2" marker-end="url(#arrow)"/>

  <!-- Stage 3: 7 Models & Controls -->
  <g id="stage-3-models" filter="url(#soft-shadow)">
    <rect x="518" y="82" width="212" height="275" rx="14" fill="#F4F3FA" stroke="#C5C2DF" stroke-width="1.5"/>
    <rect x="518" y="82" width="212" height="36" rx="14" fill="#5E569E"/>
    <rect x="518" y="102" width="212" height="16" fill="#5E569E"/>
    <text x="624" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">3. 7 Models &amp; Controls</text>

    <g id="model-pills">
      <rect x="536" y="130" width="84" height="24" rx="5" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="578" y="146" text-anchor="middle" font-size="9.1" font-weight="600" fill="#3B3569">Ridge</text>
      <rect x="628" y="130" width="84" height="24" rx="5" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="670" y="146" text-anchor="middle" font-size="9.1" font-weight="600" fill="#3B3569">ElasticNet</text>

      <rect x="536" y="160" width="84" height="24" rx="5" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="578" y="176" text-anchor="middle" font-size="9.1" font-weight="600" fill="#3B3569">SVR (RBF)</text>
      <rect x="628" y="160" width="84" height="24" rx="5" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="670" y="176" text-anchor="middle" font-size="9.1" font-weight="600" fill="#3B3569">Random Forest</text>

      <rect x="536" y="190" width="84" height="24" rx="5" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="578" y="206" text-anchor="middle" font-size="9.1" font-weight="600" fill="#3B3569">LightGBM</text>
      <rect x="628" y="190" width="84" height="24" rx="5" fill="#FFFFFF" stroke="#B7B3D6"/>
      <text x="670" y="206" text-anchor="middle" font-size="9.1" font-weight="600" fill="#3B3569">XGBoost</text>

      <rect x="536" y="220" width="176" height="24" rx="5" fill="#E8E6F7" stroke="#5E569E" stroke-width="1.2"/>
      <text x="624" y="236" text-anchor="middle" font-size="9.1" font-weight="700" fill="#3B3569">ResMLP (PyTorch Deep Learning)</text>
    </g>

    <rect x="534" y="256" width="180" height="85" rx="8" fill="#FFFFFF" stroke="#C5C2DF" stroke-width="1.1"/>
    <text x="624" y="273" text-anchor="middle" font-size="9.8" font-weight="700" fill="#4B4485">Validation Controls</text>
    <text x="624" y="290" text-anchor="middle" font-size="9.0" fill="#2C3E50">• Direct ΔpIC₅₀ vs. p̂A − p̂B</text>
    <text x="624" y="306" text-anchor="middle" font-size="9.0" fill="#2C3E50">• Wilcoxon &amp; paired t-tests</text>
    <text x="624" y="322" text-anchor="middle" font-size="9.0" fill="#2C3E50">• Y-randomization (20 perms)</text>
  </g>

  <line id="conn-3-4" x1="730" y1="219" x2="760" y2="219" stroke="#3B5B6E" stroke-width="2.2" marker-end="url(#arrow)"/>

  <!-- Stage 4: Adaptive Uncertainty & AD -->
  <g id="stage-4-uncertainty" filter="url(#soft-shadow)">
    <rect x="764" y="82" width="196" height="275" rx="14" fill="#F1F8F7" stroke="#B4D8D5" stroke-width="1.5"/>
    <rect x="764" y="82" width="196" height="36" rx="14" fill="#2C7A7B"/>
    <rect x="764" y="102" width="196" height="16" fill="#2C7A7B"/>
    <text x="862" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">4. Trust &amp; Uncertainty</text>

    <rect x="778" y="132" width="168" height="98" rx="8" fill="#FFFFFF" stroke="#B4D8D5" stroke-width="1.1"/>
    <text x="862" y="149" text-anchor="middle" font-size="9.8" font-weight="700" fill="#1F5F60">Conformal Calibration</text>
    <text x="862" y="167" text-anchor="middle" font-size="9.0" fill="#2C3E50">Standard split-conformal</text>
    <text x="862" y="183" text-anchor="middle" font-size="9.0" font-weight="600" fill="#1B6B93">RF-Std Normalized (adaptive)</text>
    <text x="862" y="199" text-anchor="middle" font-size="9.0" fill="#C0392B">Cliff &amp; LLO coverage audit</text>
    <text x="862" y="215" text-anchor="middle" font-size="8.7" fill="#555555">(+12.1 to +23.4 pp recovery)</text>

    <rect x="778" y="242" width="168" height="99" rx="8" fill="#FFFFFF" stroke="#B4D8D5" stroke-width="1.1"/>
    <text x="862" y="260" text-anchor="middle" font-size="9.8" font-weight="700" fill="#1F5F60">Applicability Domain</text>
    <text x="862" y="278" text-anchor="middle" font-size="9.0" fill="#2C3E50">Max ECFP4 Tanimoto to train</text>
    <text x="862" y="294" text-anchor="middle" font-size="9.0" fill="#2C3E50">4 bins: &lt;0.40 to ≥0.80</text>
    <text x="862" y="310" text-anchor="middle" font-size="9.0" fill="#2C3E50">Error &amp; coverage vs. novelty</text>
    <text x="862" y="326" text-anchor="middle" font-size="8.7" fill="#555555">Recommended gate: Tc ≥ 0.60</text>
  </g>

  <line id="conn-4-5" x1="960" y1="219" x2="990" y2="219" stroke="#C0392B" stroke-width="2.2" marker-end="url(#arrow-red)"/>

  <!-- Stage 5: Cliffs, SHAP & 3D Physics -->
  <g id="stage-5-mmpa" filter="url(#soft-shadow)">
    <rect x="994" y="82" width="180" height="275" rx="14" fill="#FDF3F2" stroke="#E5B9B5" stroke-width="1.5"/>
    <rect x="994" y="82" width="180" height="36" rx="14" fill="#C0392B"/>
    <rect x="994" y="102" width="180" height="16" fill="#C0392B"/>
    <text x="1084" y="105" text-anchor="middle" font-size="12.5" font-weight="700" fill="#FFFFFF">5. Cliffs &amp; 3D Rules</text>

    <rect x="1007" y="132" width="154" height="68" rx="8" fill="#FFFFFF" stroke="#E5B9B5" stroke-width="1.1"/>
    <text x="1084" y="149" text-anchor="middle" font-size="9.6" font-weight="700" fill="#922B21">RDKit MMPA Cliffs</text>
    <text x="1084" y="166" text-anchor="middle" font-size="8.9" fill="#2C3E50">2,190 single-cut swaps</text>
    <text x="1084" y="182" text-anchor="middle" font-size="8.9" fill="#2C3E50">|ΔΔpIC₅₀| ≥ 1.0, SALI</text>

    <rect x="1007" y="208" width="154" height="62" rx="8" fill="#FFFFFF" stroke="#E5B9B5" stroke-width="1.1"/>
    <text x="1084" y="225" text-anchor="middle" font-size="9.6" font-weight="700" fill="#922B21">TreeSHAP Drivers</text>
    <text x="1084" y="242" text-anchor="middle" font-size="8.9" fill="#2C3E50">Electrostatic vs. lipophilic</text>
    <text x="1084" y="257" text-anchor="middle" font-size="8.9" fill="#2C3E50">directional isoform bias</text>

    <rect x="1007" y="278" width="154" height="63" rx="8" fill="#FFFFFF" stroke="#E5B9B5" stroke-width="1.1"/>
    <text x="1084" y="295" text-anchor="middle" font-size="9.6" font-weight="700" fill="#922B21">3D &amp; PDB JH1 Audit</text>
    <text x="1084" y="311" text-anchor="middle" font-size="8.8" fill="#2C3E50">ETKDGv3 / MMFF94 / O3A</text>
    <text x="1084" y="326" text-anchor="middle" font-size="8.8" fill="#2C3E50">6N7A · 8BXH · 3LXP</text>
  </g>

  <!-- Bottom Biological Mechanism Strip -->
  <g id="bottom-mechanism-strip" filter="url(#soft-shadow)">
    <rect x="28" y="388" width="1146" height="122" rx="14" fill="#F8FAFB" stroke="#CFDCE3" stroke-width="1.4"/>
    <text x="600" y="412" text-anchor="middle" font-size="11.5" font-weight="700" fill="#1C2E3D">Translational Selectivity Rationale in Cytokine Signaling (JH1 Catalytic Domain Identity: 52.4%–59.5%)</text>

    <rect x="52" y="428" width="335" height="66" rx="10" fill="#EBF5FA" stroke="#85B8D1" stroke-width="1.2"/>
    <text x="219" y="449" text-anchor="middle" font-size="10.5" font-weight="700" fill="#144D69">Desired: JAK1-Selective (ΔpIC₅₀ ≥ +1.0)</text>
    <text x="219" y="467" text-anchor="middle" font-size="9.3" fill="#2C3E50">Modulates IL-6 / IFN-γ / γc-chain signaling</text>
    <text x="219" y="482" text-anchor="middle" font-size="9.3" fill="#2C3E50">Spares EPO/TPO-driven JAK2 signaling</text>

    <rect x="432" y="428" width="335" height="66" rx="10" fill="#FDECEB" stroke="#DF9F9A" stroke-width="1.2"/>
    <text x="599" y="449" text-anchor="middle" font-size="10.5" font-weight="700" fill="#922B21">Off-Target Liability: JAK2 Inhibition</text>
    <text x="599" y="467" text-anchor="middle" font-size="9.3" fill="#2C3E50">High JH1 catalytic-pocket conservation</text>
    <text x="599" y="482" text-anchor="middle" font-size="9.3" fill="#2C3E50">Associated with anemia &amp; thrombocytopenia</text>

    <rect x="812" y="428" width="335" height="66" rx="10" fill="#EAF5F4" stroke="#84BFBC" stroke-width="1.2"/>
    <text x="979" y="449" text-anchor="middle" font-size="10.5" font-weight="700" fill="#1E5657">Desired: TYK2-Selective (ΔpIC₅₀ ≥ +1.0)</text>
    <text x="979" y="467" text-anchor="middle" font-size="9.3" fill="#2C3E50">Targets IL-12 / IL-23 / Type-I IFN axis</text>
    <text x="979" y="482" text-anchor="middle" font-size="9.3" fill="#2C3E50">Avoids pan-JAK safety liabilities</text>
  </g>
</svg>
'''


def main() -> None:
    svg_path = OUT_DIR / "fig1_workflow_schematic.svg"
    svg_path.write_text(build_svg(), encoding="utf-8")
    print(f"Saved synced editable SVG schematic: {svg_path}")


if __name__ == "__main__":
    main()
