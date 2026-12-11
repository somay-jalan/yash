# Three-model presentation ranks for Design #4 region selection

What changes if presentation replaces binding affinity before the winning windows are chosen? Average the ranks of MHCflurry presentation, NetMHCpan 4.2 EL and flanked MUNIS for each allele. Use the lowest of the six mean ranks. Subtract that rank from 3,136, sum across eligible targets in each 25-residue window, then apply the recorded expression weighting to the winning window where available. Retain every eligible event without a score cutoff.

## Results

From 3,317 reconstructed windows, 3,301 pass the evidence and hydropathy checks. The [24 selected regions](tables/regions.tsv) include all 22 published events. Of those, 21 retain the same sequence and one changes window. Two additional paired variants enter the list.

| Difference from Design #4 | Finding | Interpretation |
|---|---|---|
| SERPINA1 S22Y added | Best affinity 806.50 nM, maximum MHCflurry presentation 0.1111 | Its high expression proxy moves it to first among 13 weighted paired variants. The [signal-peptide annotation](../community-hxrdxkxvxd/references/serpina1-signal-receipt.json) places S22Y outside the mature chain. Presentation remains uncertain. |
| CTDSP2 added | Best affinity 1,199.80 nM, maximum MHCflurry presentation 0.0379 | It ranks last among the 13 weighted paired variants. |
| CDH1--NRG1 frameshift window moved | Zero-based start 511 → 543. The separate in-frame junction stays fixed. | The sum rises from 130,638.33 to 149,343.50 with 52 → 66 targets. Mean points per target fall from 2,512.28 to 2,262.78. |

**Why the two additions appear.** The [matched affinity control](tables/comparison.tsv) also retains both when its 500 nM admission gate is removed. Both fail that gate. The changed fusion window is the only sequence difference from the ungated affinity control. Summing nonnegative points favors windows with more eligible targets. The fusion result demonstrates this sensitivity.

This is an antigen-selection analysis. The [candidate reconstruction and scoring rules](../presentation-rank-support/README.md) explain what could be recovered from archived source spans and the limited splice and CTA audits. Earlier discovery remains a source of selection bias. The analysis does not establish immunogenicity or clinical benefit. No cassette, junction optimization or RNA encoding is proposed.

## Inspect and reproduce

Run from the repository root using Python 3.11 or 3.12. The first two commands use only the standard library and work offline. The third adds paired statistics with NumPy. The selection replay checks input and score hashes, reconstructs the candidates, selects winners, then compares all six outputs byte for byte.

```sh
python3 -B designs/presentation-ensemble/run.py
python3 -B designs/presentation-rank-support/benchmark/replay.py
python3 -B designs/presentation-rank-support/benchmark/replay.py --stats
```

* [Regions](tables/regions.tsv) and [controls](tables/comparison.tsv) show membership, sequences, expression weights, ranks and the matched affinity comparison.
* [Windows](tables/windows.tsv) lists every start, target IDs, exclusions and selection flags. [Evidence exclusions](tables/excluded.tsv) includes candidates with no usable window.
* [Peptide contexts](tables/peptides.tsv) gives flanks, tied best alleles and points. [Peptide–HLA scores](tables/peptide-hla.tsv) gives all 18,816 comparisons. Join by query ID because some peptides occur with different source flanks.

## External evidence

The ensemble had mean AP of 36.16% and P@10 of 78.25% on all candidates. MHCflurry presentation alone reached 34.91% and 79.58%. After known training-sequence matches were removed and ranks recomputed, the ensemble reached 16.31% and 49.43% versus 14.05% and 46.03%. The filtered AP gain was 2.26 percentage points (Holm-adjusted p = 0.00410). The P@10 difference was inconclusive (pointwise 95% interval −1.57 to +8.27 points, adjusted p = 1.00).

The [20-experiment MULTIALLELIC-RECENT benchmark](../presentation-rank-support/benchmark/README.md) includes AP, precision at 5, 10, 20 and 50, random expectations, overlap definitions and rerun instructions. Its unit of evaluation is the peptide. It cannot validate the window sums, expression multiplier or admission policy. The separate MHCflurry presentation-combiner training data could not be fully audited.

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
