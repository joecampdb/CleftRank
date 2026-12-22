# CleftRank

CleftRank takes an apo protein structure in mmCIF format and nominates up to three binding pockets. Each nomination includes its score, center in ångströms, chain-aware lining residues, candidate source and original source rank. Prediction runs locally on CPU using the included trained models.

## Run on your own structure

Use Python 3.12. From the checkout, install into a fresh virtual environment.

```sh
python -m venv .venv
# macOS and Linux
. .venv/bin/activate
# Windows PowerShell
# .\.venv\Scripts\Activate.ps1
python -m pip install .
cleftrank predict my_apo.cif -o pockets.json
```

Omit `-o` to write JSON to standard output. For a working example from this checkout, run `cleftrank predict tests/data/1R2D.cif`. This small human Bcl-xL input comes directly from the experimental [PDB 1R2D deposit](https://www.rcsb.org/structure/1R2D).

The model uses protein heavy atoms from the first model in the file. All eligible protein chains in the deposited asymmetric unit compete for the same three slots. Residues use author chain and integer residue number, following the benchmark convention. The reported center uses the input coordinate system. Scores express model ranking preference. A higher score favors a candidate; score differences have no calibrated thermodynamic or probability interpretation.

## How candidates are ranked

The static branch applies Pocketeer to the apo coordinates and refines the lining residues in its original top three proposals. The ensemble branch runs native Lacuna on the apo input and 15 generated normal-mode conformers. CleftRank pools all nonempty Lacuna linings and the refined static linings, merges exact duplicates and evaluates 61 features with a frozen gradient-boosted ranker. The three nominations favor distinct sites: candidates overlapping an already nominated site at residue Jaccard ≥0.50 are deferred while other options remain.

## Benchmark

On the 222-structure CryptoBench test fold, success required at least one of the first three predictions to reach residue Jaccard ≥0.30 against an individual experimental reference on the correct chains.

| Method | Structures recovered | Top-three recovery |
|---|---:|---:|
| Native Lacuna under this protocol | 50/222 | 22.5% |
| Static geometry-only refiner | 63/222 | 28.4% |
| **CleftRank** | **87/222** | **39.2%** |

CleftRank gained 37 structures and lost 13 against the geometry-only baseline. On 26 of those gains, both original methods had missed in their top three. For 3H8A, CleftRank promoted the native Lacuna rank-54 pocket to rank 2. Its lining reached Jaccard 0.762.

Training used the four CryptoBench training folds (885 structures). Out-of-fold predictions supplied geometry boundaries for training the pooled ranker. We selected the scoring objective and overlap rule by training-fold top-three recovery, then froze both before evaluating the 222 structures. Earlier experiments on this same test split motivated pooling. These results measure retrospective recovery of known sites. [Per-structure results](benchmark/paired_targets.csv) · [Paired counts and uncertainty](benchmark/paired_summary.json) · [Sources and credits](NOTICE.md)

After installation, run `python -m unittest discover -s tests -v` for the end-to-end CLI checks. Run `python benchmark/verify.py` to recount the 222 paired outcomes from the released table.
