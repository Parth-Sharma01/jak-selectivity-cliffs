"""Fetch paginated ChEMBL bioactivities (IC50 and Ki) for human JAK1, JAK2, TYK2 via chembl_api.py."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

DATA_DIR = Path(r"C:\ResearchPaper_JCAMD\data")
CHEMBL_SCRIPT = Path(r"C:\Users\parth\.gemini\config\plugins\chemistry\skills\chembl_database\scripts\chembl_api.py")


def find_single_protein_target(json_path: Path, expected_acc: str) -> str:
    with open(json_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    for t in data.get("targets", []):
        if t.get("target_type") == "SINGLE PROTEIN" and t.get("organism") == "Homo sapiens":
            comps = t.get("target_components", [])
            if any(c.get("accession") == expected_acc for c in comps):
                return t["target_chembl_id"]
    raise RuntimeError(f"Could not find human SINGLE PROTEIN target for {expected_acc} in {json_path}")


def fetch_all_activities(target_id: str, label: str, max_records: int = 8000) -> Path:
    out_path = DATA_DIR / f"activities_{label.lower()}.json"
    all_acts: list[dict] = []
    limit = 1000
    offset = 0
    page = 1

    while offset < max_records:
        tmp_path = DATA_DIR / f"_tmp_{label.lower()}_p{page}.json"
        cmd = [
            "uv",
            "run",
            str(CHEMBL_SCRIPT),
            "activity",
            "--filter",
            f"target_chembl_id={target_id}",
            "standard_type__in=IC50,Ki",
            "standard_relation==",
            "--limit",
            str(limit),
            "--offset",
            str(offset),
            "--output",
            str(tmp_path),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[{label}] page {page} failed: {res.stderr[:300]}", file=sys.stderr)
            break
        with open(tmp_path, "r", encoding="utf-8") as fh:
            payload = json.load(fh)
        acts = payload.get("activities", [])
        meta = payload.get("page_meta", {})
        total = meta.get("total_count", len(acts))
        all_acts.extend(acts)
        print(f"[{label} {target_id}] page {page}: got {len(acts)} (total so far {len(all_acts)} / {total})")
        tmp_path.unlink(missing_ok=True)
        if not meta.get("next") or not acts:
            break
        offset += limit
        page += 1

    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump({"target_chembl_id": target_id, "label": label, "activities": all_acts}, fh)
    print(f"[{label}] Saved {len(all_acts)} records to {out_path}")
    return out_path


def main() -> None:
    specs = [
        ("JAK1", "P23458", DATA_DIR / "target_jak1.json", 12000),
        ("JAK2", "O60674", DATA_DIR / "target_jak2.json", 15000),
        ("TYK2", "P29597", DATA_DIR / "target_tyk2.json", 8000),
    ]
    summary = {}
    for label, acc, tjson, max_rec in specs:
        tid = find_single_protein_target(tjson, acc)
        summary[label] = {"uniprot": acc, "target_chembl_id": tid}
        print(f"Resolved {label} ({acc}) -> {tid}")
        fetch_all_activities(tid, label, max_records=max_rec)

    with open(DATA_DIR / "resolved_targets.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
