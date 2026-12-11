"""Re-rank only the 874 targets that enter Design 4 per-antigen QC."""
import argparse
import csv
import gzip
import hashlib
import io
import math
from pathlib import Path

from inputs import load_inputs

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def table(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def prediction_index(file, keys, alleles, *, binding=False, peptide_only=False):
    """Materialize the exact Cartesian product, rejecting duplicates and incomplete model output."""
    result = {}
    expected = {(k[0] if peptide_only else k, h) for k in keys for h in alleles}
    opener = gzip.open if file.suffix == ".gz" else open
    with opener(file, "rt") as stream:
        for row in csv.DictReader(stream):
            key = row["pep"] if peptide_only else (row["pep"], row["left"], row["right"])
            pair = (key, row["mhc"])
            score = float(row["score"])
            if pair in result or not 0 <= score <= 1:
                raise ValueError(f"Duplicate or invalid score in {file.name}")
            if binding:
                nm = float(row["affinity_nm"])
                if not math.isfinite(nm) or nm <= 0:
                    raise ValueError("Invalid affinity")
                result[pair] = score, nm
            else:
                result[pair] = score
    if result.keys() != expected:
        raise ValueError(f"Incomplete or unexpected keys in {file.name}")
    return result


def midranks(values):
    """One-based descending ranks. Twice the midrank is always an integer."""
    ordered = sorted(values, key=values.get, reverse=True)
    out = {}
    i = 0
    while i < len(ordered):
        j = i + 1
        while j < len(ordered) and values[ordered[j]] == values[ordered[i]]:
            j += 1
        for k in ordered[i:j]:
            out[k] = i + 1 + j
        i = j
    return out


def contribution(a):
    if a >= 5000:
        return 0.0
    value = (1 + math.exp(-350/150)) / (1 + math.exp((a-350)/150))
    return value if value >= 1e-5 else 0.0


def rank_pool(keys, alleles, predictors, flurry):
    # Compute all model ranks within an allele before taking the best allele.
    by_hla = {}
    details = []
    for h in alleles:
        ranks = [midranks({k: predict(k, h) for k in keys}) for predict in predictors]
        by_hla[h] = {k: sum(r[k] for r in ranks) for k in keys}
        for k in sorted(keys):
            row = dict(peptide=k[0], allele=h)
            for name, ranks_by_model in zip(("presentation", "net_el", "munis"), ranks):
                row[name + "_rank"] = ranks_by_model[k]/2
            row["mean_rank"] = by_hla[h][k]/(2*len(ranks))
            details.append(row)
    scale = 2*len(predictors)
    values, report = {}, []
    for k in sorted(keys):
        best = min(r[k] for r in by_hla.values())
        points = len(keys)*scale - best
        nm = [flurry[k, h][1] for h in alleles]
        values[k] = (points, math.fsum(map(contribution, nm)))
        report.append(dict(peptide=k[0],
                           best_alleles=",".join(h for h in alleles if by_hla[h][k] == best),
                           best_rank=best/scale, reverse_points=points/scale))
    return values, scale, report, details


def expression(row):
    # Keep the recorded evidence and missingness. Never substitute a plasma fraction for RNA.
    if row["source"] == "MUTATION":
        x = row["expression_proxy"]
        if x and not math.isclose(float(x), float(row["supplied_gene_value"]) *
                                  float(row["rna_alternate_fraction"])):
            raise ValueError("Mutation expression proxy mismatch")
    else:
        x = row["expression_proxy_left"]
    return float(x) if x else None


def compute(flurry_path, extra_models):
    rows, groups, keys, alleles = load_inputs(ROOT)
    flurry = prediction_index(flurry_path, keys, alleles, binding=True)
    predictors = [lambda k, h: flurry[k, h][0]] + extra_models
    values, scale, peptides, pairs = rank_pool(keys, alleles, predictors, flurry)
    report = []
    owners = {}
    for row in rows:
        rid = row["region_id"]
        targets = groups[rid]
        for key in targets:
            owners[key[0]] = rid
        points = sum(values[k][0] for k in targets) / scale
        ba = math.fsum(values[k][1] for k in targets)
        proxy = expression(row)
        report.append(dict(antigen_id=row["antigen_id"], gene=row["gene"], source=row["source"],
                           region_id=rid, targets=len(targets), reverse_sum=points, fresh_ba_sum=ba,
                           expression_proxy=proxy,
                           weighted_reverse=None if proxy is None else points*math.sqrt(proxy),
                           weighted_ba=None if proxy is None else ba*math.sqrt(proxy)))
    for col, field in [("weighted_reverse", "reverse_rank"), ("weighted_ba", "ba_rank")]:
        for row in report:
            others = [t for t in report if t["source"] == row["source"] and t[col] is not None]
            # A source with only one weighted region has no within-source competition.
            row[field] = (None if row[col] is None or len(others) < 2 else
                          1 + sum(t[col] > row[col] for t in others))
    for row in peptides:
        row["region_id"] = owners[row["peptide"]]
    peptides.sort(key=lambda r: (r["best_rank"], r["peptide"]))
    print(f"{len(pairs)} peptide-HLA pairs, {len(peptides)} targets, {len(report)} fixed regions.")
    return {"peptide-hla.tsv": table(pairs), "peptides.tsv": table(peptides),
            "regions.tsv": table(report)}


def cli(directory, extra=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, help="Write a new directory instead of verifying")
    parser.add_argument("--fresh", type=Path, help="Read freshly generated CSV predictions")
    args = parser.parse_args()
    if args.fresh and not args.output:
        parser.error("Use --output with --fresh")
    if not args.fresh:
        for folder in (HERE, directory):
            for line in (folder/"checksums.sha256").read_text().splitlines():
                digest, relative = line.split("  ", 1)
                if hashlib.sha256((ROOT/relative).read_bytes()).hexdigest() != digest:
                    raise ValueError(f"Changed input: {relative}")
    path = args.fresh/"flurry.csv" if args.fresh else HERE/"flurry.csv.gz"
    models = extra(args.fresh) if extra else []
    files = compute(path, models)
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
        for name, body in files.items():
            (args.output/name).write_bytes(body)
    else:
        for name, body in files.items():
            if (directory/"tables"/name).read_bytes() != body:
                raise ValueError(f"Replay mismatch: {name}")
        print("Verified all three tables.")
