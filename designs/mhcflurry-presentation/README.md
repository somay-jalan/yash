# MHCflurry presentation ranks on the fixed Design 4 targets

**Question.** How does expression-weighted ordering change when a peptide contributes its best MHCflurry presentation rank instead of a sum of binding-affinity contributions? All 22 published regions and all 5,244 target–HLA pairs stay fixed.

**Finding.** Nine of the 11 mutation regions with an expression-weighted comparison changed rank. KLF5 stayed first. HSPG2 moved from fifth to second, PLEC from tenth to fourth and RXRA from fourth to sixth. These are relative movements within this analysis. They do not justify adding or dropping a region.

| Output | What to check |
|---|---|
| [22 region comparisons](tables/regions.tsv) | Raw and weighted sums, target counts and within-source ranks. Blank weights preserve missing or inapplicable values. |
| [874 peptide scores](tables/peptides.tsv) | Best allele(s), within-allele rank and points. |
| [5,244 pair ranks](tables/peptide-hla.tsv) | One rank per peptide and allele before taking the minimum. |

[Methods, fresh inputs and limitations](../presentation-rank-support/README.md) · [Offline benchmark and full reproduction steps](../presentation-rank-support/benchmark/README.md)

### Why test this scoring rule?

In 20 MULTIALLELIC-RECENT experiments, after excluding known training matches, presentation averaged 46.03% precision at 10 against 13.00% for the affinity aggregation. The paired gain was 33.03 percentage points (95% interval 21.83 to 44.33, Holm-adjusted p = 0.00122). Mean AP was 14.05% versus 4.14%. With all peptides, P@10 was 79.58% versus 51.50%.

That comparison evaluates peptide retrieval in external data. It does not validate the sum over regions, the expression multiplier, immunogenicity or efficacy. In particular, the fixed 22 regions were selected upstream and a rank sum can reward larger target sets. The benchmark comparator is the historical affinity aggregation alone.

### Run from the repository root

```sh
python3 designs/mhcflurry-presentation/run.py
python3 designs/presentation-rank-support/benchmark/replay.py
# Optional paired inference check with NumPy installed
python3 designs/presentation-rank-support/benchmark/replay.py --stats
```

The first command uses the fresh MHCflurry predictions included in this submission and checks all three tables byte for byte. It requires only the standard library. For a new model run, complete the [fresh inference instructions](../presentation-rank-support/README.md#reproduce-the-inputs-and-fresh-mhcflurry-inference), then use the following command.

```sh
python3 designs/mhcflurry-presentation/run.py --fresh work/design4-rescore --output work/flurry-results
```

All paths outside this directory and the new support directory are read-only inputs. No original candidate, clinical evidence, assembly objective, sequence or shared package code changes.
