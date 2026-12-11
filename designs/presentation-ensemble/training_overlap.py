"""Compare unique YASH targets to the released training sequences used in the benchmark."""
import argparse
import bz2
import csv
from collections import defaultdict
from pathlib import Path


TABLES = Path(__file__).resolve().parent / "tables"


def pools():
    with (TABLES / "peptides.tsv").open() as f:
        queries = {r["query"]: r["peptide"] for r in csv.DictReader(f, delimiter="\t")}
    candidates, selected = set(), set()
    sources = defaultdict(lambda: (set(), set()))
    with (TABLES / "windows.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["exclusion"]:
                continue
            targets = {queries[q] for q in row["query_ids"].split(",")}
            source = row["gene"] if row["source"] == "CTA" else row["source"]
            sources[source][0].update(targets)
            candidates.update(targets)
            if row["chosen"] == "True":
                selected.update(targets)
                sources[source][1].update(targets)
    if candidates != set(queries.values()) or not selected <= candidates:
        raise ValueError("Window and query tables disagree")
    return candidates, selected, sources


def csv_matches(path, column, candidates):
    opener = bz2.open if path.suffix == ".bz2" else open
    with opener(path, "rt", newline="") as f:
        reader = csv.reader(f)
        index = next(reader).index(column)
        return candidates.intersection(row[index].strip().upper() for row in reader if row)


def audit(models, net_train, munis_el_train):
    candidates, selected, sources = pools()
    matches = {"MHCflurry": set(), "NetMHCpan": set(), "MUNIS": set()}
    for component in ("affinity_predictor", "processing_predictor_with_flanks",
                      "processing_predictor_no_flank"):
        path = models / f"{component}_train_data.csv.bz2"
        matches["MHCflurry"].update(csv_matches(path, "peptide", candidates))
    for source in ("ba", "el", "iedb", "cedar"):
        for fold in range(5):
            with (net_train / f"c00{fold}_{source}").open("rb") as f:
                for line in f:
                    fields = line.split(None, 1)
                    if fields:
                        peptide = fields[0].decode("ascii").upper()
                        if peptide in candidates:
                            matches["NetMHCpan"].add(peptide)
    matches["MUNIS"] = csv_matches(munis_el_train, "pep", candidates)
    matches["Any model"] = set.union(*matches.values())
    print("Training set\tCandidates\tSelected windows")
    for model, hits in matches.items():
        counts = []
        for pool in (candidates, selected):
            n = len(pool & hits)
            counts.append(f"{n}/{len(pool)} ({n/len(pool):.2%})")
        print(model, *counts, sep="\t")
    hits = matches["Any model"]
    print("Source\tCandidate sequences (matches)\tSelected sequences (matches)")
    for source, pools_by_stage in sorted(sources.items()):
        print(source, *(f"{len(p)} ({len(p & hits)})" for p in pools_by_stage), sep="\t")
    print("Without a known match", len(candidates - hits), len(selected - hits), sep="\t")
    return matches


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", type=Path, help="Extracted MHCflurry presentation bundle")
    parser.add_argument("net_train", type=Path, help="Directory of NetMHCpan 4.2 partitions")
    parser.add_argument("munis_el_train", type=Path, help="MUNIS el_train.csv")
    args = parser.parse_args()
    audit(args.models, args.net_train, args.munis_el_train)
