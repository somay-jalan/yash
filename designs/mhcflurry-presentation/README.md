# MHCflurry presentation ranks for Design #4 region selection

What changes if presentation replaces binding affinity before the winning windows are chosen? Use the lowest of six allele-specific MHCflurry presentation ranks. Subtract that rank from 3,136, sum across eligible targets in each 25-residue window, then apply the recorded expression weighting to the winning window where available. Retain every eligible event without a score cutoff.

## Results

From 3,317 reconstructed windows, 3,301 pass the evidence and hydropathy checks. The [24 selected regions](tables/regions.tsv) include all 22 published events. Of those, 21 retain the same sequence and one changes window. Two additional paired variants enter the list.

| Difference from Design #4 | Finding | Interpretation |
|---|---|---|
| SERPINA1 S22Y added | Best affinity 806.50 nM, maximum MHCflurry presentation 0.1111 | Its high expression proxy moves it to first among 13 weighted paired variants. The [signal-peptide annotation](../community-hxrdxkxvxd/references/serpina1-signal-receipt.json) places S22Y outside the mature chain. Presentation remains uncertain. |
| CTDSP2 added | Best affinity 1,199.80 nM, maximum MHCflurry presentation 0.0379 | It ranks last among the 13 weighted paired variants. |
| CDH1--NRG1 frameshift window moved | Zero-based start 511 → 543. The separate in-frame junction stays fixed. | The sum rises from 133,930 to 156,115 with 52 → 66 targets. Mean points per target fall from 2,575.58 to 2,365.38. |

**Why the two additions appear.** The [matched affinity control](tables/comparison.tsv) also retains both when its 500 nM admission gate is removed. Both fail that gate. The changed fusion window is the only sequence difference from the ungated affinity control. Summing nonnegative points favors windows with more eligible targets. The fusion result demonstrates this sensitivity.

This is an antigen-selection analysis. The [candidate reconstruction and scoring rules](../presentation-rank-support/README.md) explain what could be recovered from archived source spans and the limited splice and CTA audits. Earlier discovery remains a source of selection bias. The analysis does not establish immunogenicity or clinical benefit. No cassette, junction optimization or RNA encoding is proposed.

## Inspect and reproduce

Run from the repository root using Python 3.11 or 3.12. The first two commands use only the standard library and work offline. The third adds paired statistics with NumPy. The selection replay checks input and score hashes, reconstructs the candidates, selects winners, then compares all six outputs byte for byte.

```sh
python3 -B designs/mhcflurry-presentation/run.py
python3 -B designs/presentation-rank-support/benchmark/replay.py
python3 -B designs/presentation-rank-support/benchmark/replay.py --stats
```

* [Regions](tables/regions.tsv) and [controls](tables/comparison.tsv) show membership, sequences, expression weights, ranks and the matched affinity comparison.
* [Windows](tables/windows.tsv) lists every start, target IDs, exclusions and selection flags. [Evidence exclusions](tables/excluded.tsv) includes candidates with no usable window.
* [Peptide contexts](tables/peptides.tsv) gives flanks, tied best alleles and points. [Peptide–HLA scores](tables/peptide-hla.tsv) gives all 18,816 comparisons. Join by query ID because some peptides occur with different source flanks.

## External evidence

MHCflurry presentation had mean AP of 34.91% and P@10 of 79.58% on all candidates, compared with 19.50% and 51.50% for the affinity aggregation. After known training-sequence matches were removed and ranks recomputed, presentation reached 14.05% and 46.03% versus 4.14% and 13.00%. The filtered P@10 gain was 33.03 percentage points (Holm-adjusted p = 0.00122).

The [20-experiment MULTIALLELIC-RECENT benchmark](../presentation-rank-support/benchmark/README.md) includes AP, precision at 5, 10, 20 and 50, random expectations, overlap definitions and rerun instructions. Its unit of evaluation is the peptide. It cannot validate the window sums, expression multiplier or admission policy. The separate MHCflurry presentation-combiner training data could not be fully audited.

## Fresh inference

First follow the [input and MHCflurry instructions](../presentation-rank-support/README.md#reproduce-the-inputs-and-fresh-mhcflurry-inference). The saved case predictions were generated specifically for this candidate pool. Replay uses those files. A new inference run can differ slightly by platform or service version.

Use a new output directory for a fresh run. Compare its regions and windows to the checked-in tables.

```sh
python3 -B designs/mhcflurry-presentation/run.py --fresh work/selection-run --output work/mhcflurry-presentation-fresh
diff -u designs/mhcflurry-presentation/tables/regions.tsv work/mhcflurry-presentation-fresh/regions.tsv
```
