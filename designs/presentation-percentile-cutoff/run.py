"""Replay two placements of the MHCflurry presentation gate on the PR1 candidates."""
import argparse
import csv
import hashlib
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from mhcflurry.class1_presentation_predictor import load_percent_rank_transforms

HERE = Path(__file__).resolve().parent
PR1 = HERE.parent / "mhcflurry-presentation" / "tables"
sys.path.insert(0, str(HERE.parent / "presentation-rank-support"))
from rerank import tiebreak


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def peptide_scores(models):
    calibration = models / "percent_ranks.json"
    if hashlib.sha256(calibration.read_bytes()).hexdigest() != "39e53c5ea6ad30d19f59b9822e47832d8b154cd8b28d5a8cab365540fb40e233":
        raise ValueError("Expected PR1's 2.3.0 presentation calibration")
    pairs = read(PR1 / "peptide-hla.tsv")
    n = len({r["query"] for r in pairs})
    scores = np.array([float(r["flurry_score"]) for r in pairs])
    transform = load_percent_rank_transforms(str(models))["presentation_score"]
    pct = transform.transform(scores, survival=True)
    points = defaultdict(float)
    best = {}
    for row, percentile in zip(pairs, pct):
        q = row["query"]
        rank = float(row["flurry_rank"]) if percentile <= 2 else n
        points[q] = max(points[q], n - rank)
        if q not in best or percentile < best[q][0]:
            best[q] = (float(percentile), row["peptide"], row["allele"])
    return points, best


def score_windows(points, best):
    groups = defaultdict(list)
    for w in read(PR1 / "windows.tsv"):
        if w["exclusion"]:
            continue
        queries = w["query_ids"].split(",")
        w["early_points"] = sum(points[q] for q in queries)
        w["late_points"] = float(w["points"])
        w["passing_targets"] = sum(best[q][0] <= 2 for q in queries)
        w["best"] = min(best[q] for q in queries)
        w["start"] = int(w["start"])
        if w["target_start"]:
            w["target_start"] = int(w["target_start"])
        groups[w["event"]].append(w)
    return groups


def result(w, options, method, ref):
    raw = w[method + "_points"]
    proxy = w["expression_proxy"]
    pct, peptide, allele = w["best"]
    status = "passes" if w["passing_targets"] else "excluded"
    if status == "excluded" and ref.get("admission_exception") == "DRIVER_JUNCTION_ABOVE_500NM":
        status = "driver exception"
    selected_id = ref.get("region_id") if ref.get("sequence") == w["sequence"] else w["prior_id"]
    if not selected_id:
        selected_id = "PS_" + hashlib.sha256((w["event"]+"|"+w["sequence"]).encode()).hexdigest()[:20]
    return dict(method=method, region_id=selected_id if status != "excluded" else "", gene=w["gene"], source=w["source"], event=w["event"], status=status,
                window=w["window"], start=w["start"], sequence=w["sequence"], targets=w["targets"],
                passing_targets=w["passing_targets"], best_percentile=pct, best_peptide=peptide, best_allele=allele,
                max_presentation_score=w["max_flurry_ps"], points=raw, expression_proxy=proxy,
                weighted_points=raw*math.sqrt(float(proxy)) if proxy else "",
                winning_ties=sum(x[method+"_points"] == raw for x in options),
                design4_id=ref.get("region_id", ""), design4_start=ref.get("window_start_0based") or ref.get("window_start",""),
                matches_design4=(w["sequence"]==ref["sequence"] if ref else ""),
                design4_points=ref.get("native_affinity_sum",""),
                design4_weighted=ref.get("weighted_score") or ref.get("weighted_score_left",""),
                design4_primary_rank=ref.get("primary_rank",""))


def comparison_ranks(rows, original, proposed):
    # Both sides use identical membership and the same denominator.
    paired = [r for r in rows if r["status"] != "excluded" and r[original] != "" and r[proposed] != ""]
    for key in (original, proposed):
        for r in rows:
            r[key+"_rank"] = ""
        for r in paired:
            r[key+"_rank"] = 1 + sum(float(s[key]) > float(r[key]) for s in paired)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", type=Path, required=True, help="PR1 class I presentation model directory")
    parser.add_argument("--output", type=Path, required=True, help="destination TSV")
    args = parser.parse_args()
    points, best = peptide_scores(args.models)
    groups = score_windows(points, best)
    design4 = {r["event_id"]: r for r in read(HERE.parent/"design-4/selection/selected.tsv")}
    rows = []
    for method in ("early", "late"):
        selected = []
        for event, options in groups.items():
            winner = min(options, key=lambda w: (-w[method+"_points"], tiebreak(w)))
            if method == "late" and winner["chosen"] != "True":
                raise ValueError("Could not reproduce PR1's winning window for " + event)
            selected.append(result(winner, options, method, design4.get(event,{})))
        comparison_ranks(selected, "design4_points", "points")
        comparison_ranks(selected, "design4_weighted", "weighted_points")
        rows.extend(selected)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
