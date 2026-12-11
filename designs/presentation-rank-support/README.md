# Design 4 target set and scoring rules

This directory holds the inputs, comparison rule and [external benchmark](benchmark/README.md) used by a local scoring proposal. The analysis is conditional on the 22 regions already admitted to [Design 4](../design-4/README.md). It asks how the relative ordering changes if presentation ranks replace binding contributions at the scoring step. It cannot discover targets outside those regions.

## Which peptides enter the comparison?

[inputs.py](inputs.py) follows the [per-antigen loop in the reference implementation](../design-4/pipeline/assemble.py#L753-L795) at upstream revision [d3ccd53](https://github.com/popvax/yash/tree/d3ccd53176a3ccce14ab2a63382c3f766a794800). It reads the [selected rows](../design-4/selection/selected.tsv), the [component positions](../design-4/construct/protein/components.tsv), the [assembled protein](../design-4/construct/protein/cassette.fasta) and the [six alleles](../../data/hla/class-I.tsv). It does not import a prediction table from the authors.

For each 25-residue region take the unique 8–11-mers overlapping its annotated target interval. A zero-width boundary requires residues on both sides. If either bound is absent, use the entire region as in the reference code. The table counts distinct targets.

| Source | Regions | Peptides | Peptide–HLA pairs |
|---|---:|---:|---:|
| Mutation | 18 | 670 | 4,020 |
| Splice | 1 | 12 | 72 |
| CTA/self | 1 | 66 | 396 |
| Fusion | 2 | 126 | 756 |
| **Total** | **22** | **874** | **5,244** |

The authors' full-chain verification file contains 2,402 distinct peptides, including boundary peptides and other internal peptides. We use only the 874 entering per-antigen QC. Every pair occurs in that file, checked by identifiers alone. The published target rule applies before our ranking. There is no further affinity cutoff for the 874. No alternative Design 3 windows enter this analysis.

## How scores are combined

Every model supplies one raw score for every target on each allele. Within each allele, sort the same 874 peptides by descending raw score and give tied scores their average rank. Average the model ranks **for the same allele** when using multiple models. Keep the lowest allele rank for each peptide and report every tied best allele. For a single model, this reduces to its own best allele rank.

```text
peptide points = 874 − minimum over alleles of mean within-allele rank
region points  = sum of peptide points for the region
weighted value = region points × sqrt(recorded expression proxy)
```

The winning allele comes after averaging. Rank 1 gives 873 points and rank 874 gives zero. There is no reciprocal transformation or second ranking of peptide minima. The calculated ranks are relative to this specific panel. They are different from model-supplied percentiles. More targets can increase a region's sum even if many scores are mediocre. The number of targets is provided for every region.

MHCflurry internally combines predicted binding and antigen processing to estimate presentation. The [single prediction call](infer_flurry.py) returns both presentation and affinity in nM. Only the presentation column enters the proposed ranks. Affinity has no separate vote and never filters the fixed inputs.

For comparison, the binding baseline uses the affinity returned by that same call. Of 874 peptides, 671 contribute zero to this baseline after rounding weak contributions down to zero. All 874 still enter every presentation rank calculation. For an affinity a in nM, it computes `(1 + exp(−350/150)) / (1 + exp((a−350)/150))`, with zero for a ≥ 5,000 nM or contributions below 0.00001. It sums all six contributions per peptide, then sums across region targets. This applies the [historical binding formula](../design-3/methods.md#4-hla-i-prediction-and-25-aa-selection) to the fixed Design 4 QC set. The resulting affinity order is a comparison calculated here. The two scales are not directly comparable.

The same expression multiplier applies to both sums. For paired mutations, the [recorded proxy](../design-2/methods.md#binding-predictions-and-window-scores) is supplied gene value times RNA alternate fraction. For the other sources we use the recorded left-hand proxy when present. Eight rows remain unweighted, including five plasma nominations, H2BC12, TJP2 and the in-frame fusion. The five plasma nominations lack the required tumour RNA fraction. A plasma DNA fraction cannot replace it. H2BC12 and TJP2 have RNA support but no assigned gene expression proxy here. A blank weight does not mean no expression. To avoid ranking unlike evidence types together, ranks are reported within a source when it has at least two weighted rows. Only 11 mutation regions meet this condition. All 22 regions receive raw sums and 14 receive weighted values.

The reference [selection code](../design-4/selection.py) carries forward 21 Design 3 regions and adds TJP2 from the earlier paired analysis. Its evidence decisions remain unchanged. This analysis changes neither assembly nor expression values. It is a computational sensitivity analysis, with no new patient assays or evidence of clinical benefit.

## Reproduce the inputs and fresh MHCflurry inference

The default runs in each proposal verify the [pinned input hashes](checksums.sha256) and regenerate all tables locally with Python 3.11 or 3.12. The compressed [fresh scores](flurry.csv.gz) include the original keys, presentation and affinity. For new inference from the repository root, use a new work directory and the [MHCflurry 2.3.0 presentation bundle](https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_presentation.20260928.tar.bz2). The model archive SHA-256 is recorded in [sources.sha256](benchmark/sources.sha256).

```sh
S=designs/presentation-rank-support
W=work/design4-rescore
mkdir -p "$W"
python3 "$S/inputs.py" "$W"
python3 -m venv "$W/flurry-venv"
"$W/flurry-venv/bin/python" -m pip install mhcflurry==2.5.38
# Set MODELS to the extracted directory containing affinity_predictor and weights.csv.
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 "$W/flurry-venv/bin/python" "$S/infer_flurry.py" "$MODELS" "$W/flurry-input.csv" "$W/flurry.csv"
```

MHCflurry receives 15 residues on either side from the actual Design 4 protein. The script uses the updated 2.5.38 software with the 2.3.0 weights. The authors reported software 2.3.14. This analysis holds the input identities fixed, while regenerating predictions. The input builder also emits the five-residue contexts for MUNIS and two peptide-only text batches for NetMHCpan. It makes no network requests. A new inference run can differ by small floating-point amounts. Use a new output directory to inspect the effect on ranks.
