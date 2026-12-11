# Can we improve on PR #1 when peptides have no known training match?

[PR #1](https://github.com/somay-jalan/yash/pull/1) used MHCflurry presentation to rank candidate peptides. It had the highest mean average precision and precision at 5, 10, 20 and 50 among individual models in both versions of the MULTIALLELIC-RECENT benchmark. My next question is whether combining predictors helps when we remove peptides that appear in the available training data.

## Why the filtered comparison matters for YASH

**Only 514 of 2,914 distinct YASH candidate peptides (17.64%) matched at least one released training sequence.** That leaves 2,400 (82.36%) with no known match. This makes the filtered benchmark particularly relevant to the peptides we need to score. It cannot tell us which peptides are actually presented in YASH.

The two YASH peptide counts describe different stages of selection.

1. **Before selection, I scored 2,914 distinct peptides.** These short sequences of 8–11 amino acids occur across 3,301 eligible stretches of protein. Each stretch, called a window, is 25 amino acids long. A short peptide can occur in several overlapping windows, so I count each sequence once.
2. **After selection, 920 of those peptides remained in the chosen stretches.** I kept one window for each of 24 eligible events. The other 1,994 peptides occurred only in windows that did not win. For example, KLF5 had 17 competing windows. The highest-scoring one contributed 38 of the 920 short peptides.

The table counts distinct short peptides in each pool. Parentheses show how many have an exact match in any audited training source.

| Source | Before window selection | After window selection |
|---|---:|---:|
| PRAME | 1,946 (512 matches) | 66 (9 matches) |
| Paired DNA/RNA mutations | 556 (2 matches) | 556 (2 matches) |
| Plasma mutations | 190 (0 matches) | 190 (0 matches) |
| Fusions | 210 (0 matches) | 96 (0 matches) |
| Splice | 12 (0 matches) | 12 (0 matches) |
| **All sources** | 2,914 (514 matches) | 920 (11 matches) |

PRAME accounts for 512 of the 514 known matches. Choosing one of its 2,883 windows reduced the PRAME target count from 1,946 to 66. Across all 24 chosen windows, **11 of 920 peptides (1.20%)** have a known match.

| Released training data | Before selection | In the 24 chosen windows |
|---|---:|---:|
| MHCflurry affinity and processing | 41 / 2,914 (1.41%) | 3 / 920 (0.33%) |
| NetMHCpan 4.2 | 490 / 2,914 (16.82%) | 9 / 920 (0.98%) |
| MUNIS EL | 38 / 2,914 (1.30%) | 3 / 920 (0.33%) |
| **At least one model** | **514 / 2,914 (17.64%)** | **11 / 920 (1.20%)** |

The [overlap audit](training_overlap.py) matches exact peptide sequences regardless of HLA, flanks or training label, including decoys. A sequence can match multiple models, so the last row counts each sequence once. A match does not establish that the same peptide–HLA pair was a positive training example. The separate MHCflurry presentation-combiner training table was unavailable. **I kept all YASH candidates in the scoring pool.** The overlap filter applies only to the external benchmark.

## Approach

I combined **MHCflurry presentation, NetMHCpan 4.2 EL and flanked MUNIS**. The three models report scores on different scales. Averaging ranks gives the models equal weight without having to calibrate their raw scores against each other.

1. Rank peptides within each HLA allele for each model, highest score first. Ties share their average rank.
2. Average the three ranks **on the same allele**. For example, ranks 2, 5 and 8 on one allele give a mean rank of 5.
3. Take the best (lowest) allele mean for each peptide. This lets one allele support a peptide while requiring the three models to be compared on that allele.
4. For YASH, keep PR #1's scoring and expression rules. Distinct source flanks turn 2,914 unique sequences into 3,136 peptide contexts. For each context I calculate `3,136 − best mean rank`, sum the points within each window and keep the highest sum per event. The [selection code](../presentation-rank-support/rerank.py#L112-L140) marks each winner with `chosen=True` in the [window table](tables/windows.tsv). Where expression is available, I multiply the winning sum by the square root of its expression proxy.

The [candidate reconstruction](../presentation-rank-support/README.md) uses the same source spans, evidence checks and six HLA alleles as PR #1. The only change to the ranking rule is the average across models.

## Results on 20 MULTIALLELIC-RECENT experiments

Each experiment receives equal weight. Average precision (AP) measures how well the full ranking retrieves observed HLA-I ligands. Precision at K (P@K) measures the fraction of observed ligands in the first K positions.

### Known training overlaps removed

I removed exact training-sequence matches from every method's candidate pool, then recalculated ranks within each allele. The filtered benchmark contains 2,214,517 experiment–peptide pairs, including 3,849 observed ligands.

| Method | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| PR #1 · MHCflurry presentation | 14.05% | 47.90% | 46.03% | 41.57% | 32.19% |
| NetMHCpan 4.2 EL | 10.42% | 38.42% | 35.15% | 31.71% | 27.19% |
| MUNIS | 12.86% | 39.83% | 37.82% | 35.35% | 29.00% |
| PR #2 · Equal-weight rank average | **16.31%** | **52.70%** | **49.43%** | **43.65%** | **35.48%** |

**The ensemble had the highest filtered mean on all five metrics.** The clearest evidence was for AP, which rose from 14.05% to 16.31% (+2.26 percentage points). It improved in 16 of 20 experiments. The paired 95% interval was +1.38 to +3.16 points and the Holm-adjusted p-value was 0.0041.

At the primary cutoff, P@10 rose from 46.03% to 49.43% (+3.40 points). The ensemble won 10 experiments, tied four and lost six. The 95% interval ranged from −1.57 to +8.27 points, so the gain at 10 remains uncertain. None of the four precision gains cleared the 5% significance threshold after adjustment.

### All candidates

The unfiltered benchmark contains 2,678,188 experiment–peptide pairs, including 25,309 observed ligands.

| Method | AP | P@5 | P@10 | P@20 | P@50 |
|---|---:|---:|---:|---:|---:|
| PR #1 · MHCflurry presentation | 34.91% | 79.50% | **79.58%** | **75.15%** | **70.50%** |
| NetMHCpan 4.2 EL | 27.36% | 69.25% | 64.12% | 63.19% | 57.44% |
| MUNIS | 32.79% | 73.00% | 72.60% | 68.39% | 63.86% |
| PR #2 · Equal-weight rank average | **36.16%** | **80.17%** | 78.25% | 74.96% | 69.38% |

With all candidates, the ensemble led on AP and P@5. PR #1 led on P@10, P@20 and P@50. Filtering removes many observed ligands and changes their prevalence, so the useful comparison is between methods within each table. The [full benchmark](../presentation-rank-support/benchmark/README.md) includes the affinity and random baselines, [per-experiment metrics](../presentation-rank-support/benchmark/per_experiment_metrics.csv) and [paired tests](../presentation-rank-support/benchmark/paired_statistics.csv).

## What changed for YASH?

**Both methods chose the same 24 windows.** Among the 13 paired DNA/RNA regions with expression weights, three changed rank. The table compares [PR #1](https://github.com/somay-jalan/yash/blob/96acac138f25a82d72d892604d355348b31237d4/designs/mhcflurry-presentation/tables/regions.tsv) with [PR #2](tables/regions.tsv) within that group, using unrounded scores for sorting.

| Region | PR #1 rank | PR #2 rank | PR #1 weighted score | PR #2 weighted score |
|---|---:|---:|---:|---:|
| RXRA | 8 | 7 | 265,045 | 271,997 |
| PPIC | 9 | 8 | 213,167 | 254,508 |
| TGFBR2 | 7 | 9 | 269,593 | 245,292 |

The other ten paired ranks were unchanged. In the descriptive ordering across all 16 weighted regions used in PR #1, the same three moved. RXRA went from 11th to 10th, PPIC from 12th to 11th and TGFBR2 from 10th to 12th. Expression proxies differ by source, so the table above compares only paired variants.

PRAME, NBPF14 and the frameshift fusion have expression weights but no other weighted event in their respective source groups. Eight further regions lack comparable weights and remain unranked. The external benchmark tests peptide retrieval. It does not validate the window sums, expression weights or clinical benefit.

## The cutoff question remains open

**I still have no validated ensemble threshold corresponding to the 500 nM binding-affinity criterion.** An average rank depends on which candidates compete. A high rank alone cannot tell us whether any peptide in a region is likely enough to be presented.

As in PR #1, every eligible event contributes a window. Both drafts retain all 22 Design #4 events, move the CDH1–NRG1 frameshift window from zero-based start 511 to 543 and add SERPINA1 and CTDSP2. The [affinity control](tables/comparison.tsv) also includes those two when its cutoff is removed. Their inclusion follows from dropping the cutoff. The fusion window illustrates a separate limitation of summing points. It contains 66 eligible targets instead of 52, so its total increases even as its average per target falls. A future analysis should choose a threshold on separate development data and test ligand recovery and false positives on independent experiments.

## Reproduce the work

From the repository root, use Python 3.11 or 3.12. The first two commands verify all six selection tables and the external metrics offline with the standard library. The third checks the paired statistics with NumPy.

```sh
python3 -B designs/presentation-ensemble/run.py
python3 -B designs/presentation-rank-support/benchmark/replay.py
python3 -B designs/presentation-rank-support/benchmark/replay.py --stats
```

[Peptide contexts](tables/peptides.tsv) and [allele-level scores](tables/peptide-hla.tsv) show the inputs to the ranking. The [window table](tables/windows.tsv) connects those contexts to events through query IDs. See the [exclusion ledger](tables/excluded.tsv) for evidence decisions.

### Recompute YASH training overlap

Obtain the MHCflurry, NetMHCpan and MUNIS training files listed in the [benchmark instructions](../presentation-rank-support/benchmark/README.md#rebuild-the-cohorts-from-public-data). Check their [SHA-256 digests](../presentation-rank-support/benchmark/sources.sha256) and unpack both archives. With the extracted directories and MUNIS CSV under `work/validation`, run the following local scan.

```sh
W=work/validation
python3 -B designs/presentation-ensemble/training_overlap.py "$W/models" "$W/NetMHCpan_train" "$W/el_train.csv"
```

The script joins `query_ids` in eligible windows to the sequences in `peptides.tsv` and counts each distinct short sequence once. It repeats the count using only rows where `chosen=True`. Both counts include eligible targets only. They exclude linkers, junctions between regions and other peptides from a hypothetical assembled sequence.

### Reproduce the PR #1 comparison

The same MHCflurry predictions and inputs are included here. To regenerate PR #1's single-model tables locally, use a new output directory and compare the result with [the baseline at 96acac1](https://github.com/somay-jalan/yash/blob/96acac138f25a82d72d892604d355348b31237d4/designs/mhcflurry-presentation/tables/regions.tsv).

```sh
python3 -B - <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, "designs/presentation-rank-support")
from rerank import compute
out = Path("work/pr1-replay")
out.mkdir(parents=True, exist_ok=False)
for name, data in compute(Path("designs/presentation-ensemble"), ensemble=False).items():
    (out / name).write_bytes(data)
PY
```

Join the two region tables by `event` and compare `window`, `sequence` and `within_source_rank`. For the descriptive cross-source ordering, sort the nonempty `weighted_points` values in descending numeric order separately for each method.

## Fresh inference

First follow the [input and MHCflurry instructions](../presentation-rank-support/README.md#reproduce-the-inputs-and-fresh-mhcflurry-inference). The saved case predictions were generated specifically for this candidate pool. Replay uses those files. A new inference run can differ slightly by platform or service version.

### NetMHCpan 4.2 EL

The [raw EL scores](net.csv.gz) came from six fresh IEDB Next-Gen requests, five of 500 peptides and one of 414. One sequence receives one score for each allele regardless of flanks, giving 17,484 rows. Generate the request bodies offline.

```sh
E=designs/presentation-ensemble
W=work/selection-run
python3 "$E/iedb_requests.py" "$W"
```

For external inference, review the six JSON files and follow the [provider's terms](https://nextgen-tools.iedb.org/) for human-derived data. Each request contains only peptide sequences and allele names. No included script submits data. Submit each body sequentially to `POST https://api-nextgen-tools.iedb.org/api/v1/pipeline`. For each returned `result_id`, retrieve `GET https://api-nextgen-tools.iedb.org/api/v1/results/{result_id}` until complete. Save the JSON responses in matching batch order. The importer checks complete peptides and unique keys and extracts `netmhcpan_el-4.2_score`. Service percentiles are ignored.

```sh
python3 "$E/import_iedb.py" "$W" "$W/result-0.json" "$W/result-1.json" "$W/result-2.json" "$W/result-3.json" "$W/result-4.json" "$W/result-5.json"
```

### MUNIS

The [MUNIS scores](munis.csv.gz) average the sigmoid outputs from five [flanked checkpoints](https://github.com/jwohlwend/munis/tree/bff4e92f665631f088617a8e34c143ed1378489e/models/flanks). Nearest-five-residue flanks reduce the input to 2,982 combinations and 17,892 allele rows. The [runner](score_munis.py) checks the [checkpoint digests](weights.sha256) before loading trusted Lightning checkpoints with pickle support. It runs the upstream forward pass in float32 with TF32 disabled. Use a separate Python 3.12 environment. The recorded run used PyTorch 2.8.0+cu129 on an NVIDIA RTX PRO 4000 Blackwell with batch size 192. Use a compatible PyTorch build for your hardware and change the device to cpu if needed.

```sh
E=designs/presentation-ensemble
W=work/selection-run
M="$W/munis"
git clone https://github.com/jwohlwend/munis.git "$M"
git -C "$M" checkout --detach bff4e92f665631f088617a8e34c143ed1378489e
python3 -m venv "$W/munis-env"
P="$W/munis-env/bin/python"
"$P" -m pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cu129
"$P" -m pip install fair-esm==2.0.0 pytorch-lightning==2.0.2 torchmetrics==1.4.0 'setuptools<81' scikit-learn
"$P" "$E/score_munis.py" "$M" "$W" --device cuda --batch 192 --cache "$W/cache"
```

The upstream library can download the [ESM-2 backbone](https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t6_8M_UR50D.pt) and [contact regression](https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t6_8M_UR50D-contact-regression.pt). The cached SHA-256 values were `46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928` and `8f7a4557d57713b97ba0e484303007efb7230d25299c0ac47a0a1b12a87bbb9d`, respectively.

We verified all five files against the input order and reproduced their float32 mean exactly. On 32 evenly spaced rows the largest absolute CPU/GPU difference was 1.85 × 10⁻⁶ in a single fold and 3.28 × 10⁻⁷ in the mean. To repeat the CPU control, add `--sample` and use `--device cpu`. The runner writes separate control files.

Use a new output directory for a fresh run. Compare its regions and windows to the checked-in tables.

```sh
python3 -B designs/presentation-ensemble/run.py --fresh work/selection-run --output work/presentation-ensemble-fresh
diff -u designs/presentation-ensemble/tables/regions.tsv work/presentation-ensemble-fresh/regions.tsv
```

## Shared-code or evidence changes

The analysis uses the same eligibility and expression rules as PR #1. The earlier transcript discovery and limited RNA audits restrict which candidates could be reconstructed. The overlap audit reads local files and has no effect on selection. Existing designs and shared evidence are unchanged. The analysis ends at region selection.
