# Where should a 2% presentation cutoff enter region selection?

[PR #1](https://github.com/somay-jalan/yash/pull/1) left open how to admit targets after replacing binding affinity with MHCflurry presentation. I use **presentation percentile ≤2.0%** here. MHCflurry gives 2% as an example filter for comparing presentation predictions across samples. This supplies an explicit screening rule for this analysis. Its equivalence to the 500 nM binding gate and its performance as a region-level threshold are unestablished. [MHCflurry interpretation guide](https://www.openvax.org/mhcflurry/interpreting_predictions.html#presentation-score-cutoffs)

Applying the cutoff before window scoring retains all 22 Design 4 events once its in-frame driver exception is carried forward. The only sequence change is PRAME, from start 446 to 250.

I compared two placements of that cutoff using PR #1’s flanked predictions, eligible targets, tie-breaker and expression weights. Lower percentiles indicate stronger predicted presentation. The percentile comes from MHCflurry’s reference distribution. The rank used to award points comes from the 3,136 peptide contexts in this candidate pool.

1. **Apply the cutoff to each peptide–HLA pair before scoring windows (chosen method).** A pair above 2.0% receives last rank and zero points. A passing pair keeps its original within-allele rank. Each peptide takes its best allele and contributes `3,136 − best rank`. Sum the contributions in each eligible window and select the highest sum for each event. Require at least one passing target for admission, subject to the driver exception below.
2. **Apply the cutoff after choosing each winning window.** Score every eligible peptide as in PR #1 and select the highest-scoring window for the event. Admit that winner if at least one peptide on any allele meets 2.0%, subject to the same exception. This follows the order of operations for Design 4’s paired-mutation affinity gate. The underlying score here is still PR #1’s presentation score.

### Why I chose the first method

With a cutoff after selection, one passing target admits the whole winning window, including points contributed by weak predictions. For the **CDH1–NRG1 frameshift**, 57 of the 66 targets at start 543 fail on every allele. They supply **128,549 of its 156,115 points (82.3%)** in the original sum. With the cutoff first, the published window at 511 wins with **12** passing targets and **36,849** points, ahead of the **9** passing targets and **27,548** points at 543.

For **PRAME**, both windows contain 66 targets. Window 446 has **23** passing targets and window 250 has **26**. Counting only passing pairs gives them **70,678** and **79,689** points, respectively. Window 446 still has more targets with best allele rank ≤20 (7 versus 3). Window 250 wins on the sum across qualifying targets. Five candidate windows tie for the highest score and PR #1’s tie-breaker selects start 250.

### The in-frame driver exception and SERPINA1

Design 4 explicitly included the canonical **CDH1::NRG1 in-frame driver junction** by exception. I carry that decision forward. Its best junction peptide, `ATDNATSTST` on HLA-A\*01:01, has a **presentation percentile of 2.577%**, just outside 2.0%. Its previously reported 0.711% is a *binding-affinity* percentile. The in-frame region stays in the proposed list **by exception**, with **zero passing targets and zero window points** under the chosen method. Its expression weight is unavailable. [Design 4 fusion record](../../data/shared-rna/fusions/README.md)

The same proximity argument warrants consideration for **SERPINA1**. Its best peptide, `LCCLVPVYL` on HLA-C\*01:02, reaches **2.709%**. This proposal carries forward Design 4’s documented driver-junction exception only. SERPINA1 has no passing target, has no corresponding exception in Design 4 and is excluded here. Its S22Y variant is also in the cleaved signal peptide. **CTDSP2** likewise stays outside the selection, with a best percentile of **6.204%**.

### Changes from Design 4

Starts are zero-based protein coordinates. Each method admits 21 events by score and retains the in-frame driver as the 22nd. Each changes one of the 22 published window sequences. The in-frame row records a threshold failure even though the event is retained.

| Region | Published Design 4 | Cutoff before window scoring | Cutoff after window selection |
|---|---|---|---|
| PRAME | 446 | **250** | 446 |
| CDH1–NRG1 frameshift | 511 | 511 | **543** |
| CDH1::NRG1 in-frame | 558, driver exception | 558, 0 pass, retained by exception | 558, 0 pass, retained by exception |
| Remaining 19 Design 4 regions | Published windows | Same sequences | Same sequences |
| SERPINA1 and CTDSP2 | Absent | Excluded | Excluded |

### Scores for every region under the chosen method

Window points are the sum before expression weighting. The final score is window points × √(expression proxy). **Best PS** is the highest raw presentation score for a target–allele pair in that window, on a 0–1 scale. The full table also gives the exact sequence, best peptide and allele, percentile, expression proxy, unrounded scores, stable region IDs and both methods. [Full results](regions.tsv)

Rank arrows compare **Design 4 → this proposal**. I ranked the same events on each side using Design 4’s recorded affinity sums and this proposal’s presentation points. Before weighting, 21 selected events have a score under both methods. After weighting, 14 do. The Design 4 weighted comparison uses the recorded score corresponding to the expression proxy carried into PR #1. These descriptive cross-source ranks differ from the published mutation-only primary ranks and from cassette order. A dash marks an unavailable value or an inapplicable comparison. The in-frame proposal has a genuine raw score of zero, but Design 4 supplied no corresponding affinity sum for a rank comparison. [Published Design 4 selection](../design-4/selection/selected.tsv)

| Region | Window start | Best PS | Passing targets | Window points | Weighted score | Rank before weighting | Rank after weighting |
|---|---:|---:|---:|---:|---:|---:|---:|
| KLF5 | 12 | 0.9581 | 11 | 34,050 | 623,676 | 5 → 6 | 1 → 1 |
| PRAME | 250 | 0.9320 | 26 | 79,689 | 328,705 | 1 → 1 | 2 → 2 |
| SF1 | 12 | 0.8715 | 13 | 39,698 | 280,947 | 4 → 3 | 3 → 3 |
| AQP3 | 0 | 0.9716 | 15 | 46,328 | 145,162 | 2 → 2 | 5 → 4 |
| HSPG2 | 0 | 0.4683 | 4 | 12,089 | 116,657 | 17 → 13 | 8 → 5 |
| CDH1–NRG1 frameshift | 511 | 0.8825 | 12 | 36,849 | 103,940 | 3 → 5 | 6 → 6 |
| NBPF14 | 0 | 0.8997 | 2 | 6,248 | 72,278 | 16 → 17 | 4 → 7 |
| TGFBR2 | 5 | 0.7687 | 3 | 9,187 | 44,060 | 15 → 15 | 9 → 8 |
| PLEC | 6 | 0.2737 | 2 | 6,033 | 40,981 | 21 → 20 | 13 → 9 |
| VPS11 | 12 | 0.8424 | 5 | 15,301 | 33,454 | 11 → 9 | 11 → 10 |
| RXRA | 12 | 0.8755 | 3 | 9,378 | 33,293 | 8 → 14 | 7 → 11 |
| ARHGAP40 | 12 | 0.4328 | 6 | 18,192 | 30,561 | 10 → 7 | 12 → 12 |
| PPIC | 11 | 0.8594 | 2 | 6,153 | 24,617 | 12 → 19 | 10 → 13 |
| SYT12 | 5 | 0.7517 | 2 | 6,154 | 8,660 | 20 → 18 | 14 → 14 |
| ERBB4 | 12 | 0.9709 | 12 | 36,885 | — | 6 → 4 | — |
| RAF1 | 12 | 0.8730 | 5 | 15,460 | — | 14 → 8 | — |
| AR | 12 | 0.7934 | 4 | 12,387 | — | 7 → 10 | — |
| KMT2D | 12 | 0.7454 | 4 | 12,373 | — | 9 → 11 | — |
| DHX36 | 12 | 0.5757 | 4 | 12,325 | — | 13 → 12 | — |
| H2BC12 | 12 | 0.4153 | 3 | 9,186 | — | 18 → 16 | — |
| TJP2 | 0 | 0.4722 | 2 | 6,027 | — | 19 → 21 | — |
| CDH1::NRG1 in-frame (exception) | 558 | 0.1195 | 0 | 0 | — | — | — |
| CTDSP2 (excluded) | 12 | 0.0379 | 0 | 0 | 0 | — | — |
| SERPINA1 (excluded) | 9 | 0.1111 | 0 | 0 | 0 | — | — |

### Reproduce

Use Python 3.12, MHCflurry 2.5.38 and the 2.3.0 presentation model bundle used by PR #1. The starting inputs are PR #1’s peptide–HLA predictions and eligible window table, together with Design 4’s published selection. This comparison reuses the saved inference. The script checks the bundle’s calibration file, evaluates both cutoff placements and verifies the original PR #1 winners for the after-selection method. The table covers all 24 evaluated events under both rules. [Model download and environment](../presentation-rank-support/README.md#reproduce-the-inputs-and-fresh-mhcflurry-inference)

From the repository root, with PR #1’s environment and extracted model directory available:

```sh
work/selection-run/flurry-env/bin/python -B designs/presentation-percentile-cutoff/run.py \
  --models work/selection-run/models --output /tmp/presentation-cutoff-regions.tsv
cmp /tmp/presentation-cutoff-regions.tsv designs/presentation-percentile-cutoff/regions.tsv
```
