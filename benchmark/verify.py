"""Recount all paired top-three outcomes from the released per-structure table."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    with (HERE / "paired_targets.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    ids = {row["id"] for row in rows}
    if len(rows) != len(ids) or len(ids) != 222:
        raise ValueError("Expected 222 distinct apo structures")
    baseline, ranked = set(), set()
    for row in rows:
        if float(row["geometry_best_top3_iou"]) >= 0.30:
            baseline.add(row["id"])
        if float(row["pooled_best_top3_iou"]) >= 0.30:
            ranked.add(row["id"])
    observed = dict(structures=len(ids), baseline_hits=len(baseline), pooled_top3_hits=len(ranked),
                    gained=len(ranked - baseline), lost=len(baseline - ranked), net=len(ranked) - len(baseline))
    saved = json.loads((HERE / "paired_summary.json").read_text(encoding="utf-8"))
    if observed != {k: saved[k] for k in observed}:
        raise ValueError("Per-structure outcomes disagree with the published summary")
    print(json.dumps(observed, indent=2))


if __name__ == "__main__":
    main()
