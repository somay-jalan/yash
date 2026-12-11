"""Reconstruct only the target/HLA inputs of the Design 4 per-antigen QC loop."""
import csv
from collections import Counter
from pathlib import Path


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_inputs(root):
    d = root / "designs/design-4"
    rows = read_tsv(d / "selection/selected.tsv")
    regions = {r["region_id"]: r for r in rows}
    alleles = [r["allele"] for r in read_tsv(root / "data/hla/class-I.tsv")]
    components = read_tsv(d / "construct/protein/components.tsv")
    seq = "".join((d / "construct/protein/cassette.fasta").read_text().splitlines()[1:])
    if len(seq) != 673 or seq != "".join(c["aa"] for c in components):
        raise ValueError("Unexpected cassette sequence")
    groups = {}
    for c in components:
        if c["kind"] != "antigen":
            continue
        rid = c["region_id"]
        r = regions[rid]
        start, stop = int(c["start_aa"]), int(c["end_aa"])
        if rid in groups or stop-start != 25 or seq[start:stop] != r["sequence"]:
            raise ValueError(f"Component identity mismatch for {rid}")
        lo, hi = r["target_start_in_window"], r["target_end_in_window"]
        lo, hi = (int(lo), int(hi)) if lo and hi else (0, 25)
        # Exactly the span rule used by design-4/pipeline/assemble.py (per-antigen QC).
        targets = {}
        for length in (8, 9, 10, 11):
            for offset in range(26-length):
                valid = (offset < hi and offset+length > lo) if hi > lo else (offset < lo < offset+length)
                if not valid:
                    continue
                i = start + offset
                j = i + length
                pep = seq[i:j]
                context = (pep, seq[max(0, i-15):i], seq[j:j+15])
                if targets.setdefault(pep, context) != context:
                    raise ValueError("Ambiguous repeated target context")
        groups[rid] = sorted(targets.values())
    keys = sorted({k for ts in groups.values() for k in ts})
    counts = Counter(regions[r]["source"] for r in groups for _ in groups[r])
    if (len(rows) != 22 or set(groups) != set(regions) or len(alleles) != len(set(alleles)) or
            len(alleles) != 6 or len(keys) != 874 or len({k[0] for k in keys}) != 874 or
            counts != {"MUTATION": 670, "SPLICE": 12, "CTA/SELF": 66, "FUSION": 126}):
        raise ValueError("Design 4 input coverage changed")
    return rows, groups, keys, alleles


def export(root, destination):
    _, _, keys, alleles = load_inputs(root)
    destination.mkdir(parents=True, exist_ok=True)
    for filename, width in (("flurry-input", 15), ("munis-input", 5)):
        with (destination / (filename + ".csv")).open("x", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["pep", "mhc", "left", "right"])
            w.writerows((p, h, l[-width:], r[:width]) for p, l, r in keys for h in alleles)
    peps = [k[0] for k in keys]
    for start in range(0, len(peps), 500):
        (destination / f"net-{start//500}.txt").write_text("".join(p+"\n" for p in peps[start:start+500]))
    (destination / "alleles.txt").write_text(",".join(alleles)+"\n")
    print(f"{len(keys)} Design 4 targets x {len(alleles)} alleles = {len(keys)*len(alleles)} pairs")


if __name__ == "__main__":
    import sys
    export(Path(__file__).resolve().parents[2], Path(sys.argv[1]))
