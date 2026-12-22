# CleftRank

Give CleftRank an apo protein structure in mmCIF format. It runs locally on CPU and returns up to three candidate binding pockets, each with a center, a set of lining residues, and the method that proposed it.

[![Three views of the same apo Bcl-xL structure. Amber, teal, and lilac highlight the predicted lining residues for ranks 1, 2, and 3, respectively.](docs/figures/bcl-xl-pockets.png)][viewer]

**[Explore the three pockets in 3D][viewer]** · [Prediction JSON](docs/examples/1R2D.pockets.json) · [Experimental structure, PDB 1R2D](https://www.rcsb.org/structure/1R2D)

On human Bcl-xL, CleftRank shortlisted three of 11 candidates. Ranks 2 and 3 share four residues on chain A (97, 101, 103, and 105). In the viewer, use **Next State** to switch ranks and drag to rotate. Colored sticks identify the predicted lining of each pocket on the experimental apo structure.

## Run a prediction

From a fresh checkout with Python 3.12, install into a virtual environment.

```sh
python -m venv .venv
# macOS and Linux
. .venv/bin/activate
# Windows PowerShell
# .\.venv\Scripts\Activate.ps1
python -m pip install .
cleftrank predict my_apo.cif -o pockets.json
```

To reproduce the figure's predictions, run `cleftrank predict tests/data/1R2D.cif`. Omitting `-o` prints the JSON to standard output.

<details>
<summary>How to read a pocket record</summary>

| Field | Meaning |
|---|---|
| `rank` | Position on the final shortlist. |
| `source`, `sourceRank` | Proposing method and its original rank. The first Bcl-xL pocket was the geometry refiner’s third proposal. |
| `center` | Cartesian coordinates in ångströms in the input structure’s coordinate system. |
| `residues` | Lining residues identified by author chain and integer residue number. For example, `A_97` is residue 97 of chain A. |
| `score` | Model ranking score. Higher values indicate a stronger ranking preference. Scores are uncalibrated for binding probability or affinity. |

CleftRank uses protein heavy atoms from the first coordinate model. All eligible chains in the deposited asymmetric unit compete for the same three slots.

</details>

## CryptoBench results

[![Top-three recovery on 222 apo structures. CleftRank recovered a reference site on 87 structures, the geometry-only refiner on 63, and native Lacuna on 50. CleftRank gained 37 and lost 13 against the geometry baseline.](docs/figures/benchmark.png)](benchmark/paired_targets.csv)

Each structure counts once if any top-three prediction reaches a residue Jaccard index of **0.30** against an individual experimental reference on the correct chains. Among the 135 structures CleftRank missed in its top three, **69** had a qualifying pocket farther down its list. For the other **66**, the candidate pool contained no qualifying pocket. [Per-structure results](benchmark/paired_targets.csv) · [Paired counts and uncertainty](benchmark/paired_summary.json)

For **3H8A**, CleftRank moved Lacuna’s 54th candidate to second place, recovering the reference lining with Jaccard **0.762**. Across the test fold, 26 of CleftRank’s 37 gains came from structures that both original shortlists missed.

<details>
<summary>How CleftRank generates candidates and how the benchmark was evaluated</summary>

The static branch refines the lining residues of Pocketeer’s first three proposals on the apo structure. The ensemble branch runs native Lacuna on the apo structure and 15 generated normal-mode conformers. CleftRank pools the candidates, merges identical residue sets, and scores 61 features with a frozen gradient-boosted ranker. When selecting the top three, it defers pockets with residue Jaccard ≥0.50 against an already selected pocket while other candidates are available.

Training used four CryptoBench folds (885 structures). Out-of-fold predictions supplied geometry boundaries for training the pooled ranker. The scoring objective and overlap rule were selected on the training folds and frozen before evaluation on the 222 test structures. Earlier experiments on that test split motivated pooling. The benchmark measures retrospective recovery of known sites. [Sources and credits](NOTICE.md)

Run `python benchmark/verify.py` to recount the paired outcomes and `python -m unittest discover -s tests -v` to run the end-to-end CLI checks.

</details>

[viewer]: https://molstar.org/viewer/?mvs-format=mvsj&mvs-url=https%3A%2F%2Fraw.githubusercontent.com%2Fjoecampdb%2FCleftRank%2Fmain%2Fdocs%2Fexamples%2F1R2D.mvsj&hide-controls=1
