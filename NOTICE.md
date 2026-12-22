# Attribution

CleftRank combines two sources of candidate binding pockets and scores their residue boundaries using models trained on the CryptoBench training folds. The accompanying per-structure results are CleftRank evaluation outputs. [CryptoBench paper](https://doi.org/10.1093/bioinformatics/btae745) · [Dataset and official folds](https://osf.io/pz4a9/)

Static candidate detection uses Pocketeer 0.4.0. Ensemble generation, the alpha detector, site clustering and native ensemble ranking use Lacuna 1.5.0 by Clayton Moore. The CleftRank integration includes code adapted from Lacuna for efficient computations. Its MIT notice is included in this distribution. [Pocketeer](https://pypi.org/project/pocketeer/0.4.0/) · [Lacuna](https://pypi.org/project/lacuna-pockets/1.5.0/) · [Lacuna license](third_party/Lacuna-LICENSE.txt)

Structure identifiers refer to entries in the Protein Data Bank. Example and verification inputs are identified by their PDB accessions. [Worldwide Protein Data Bank data usage](https://www.wwpdb.org/about/usage-policies)
