# Acceptance test structures

The three mmCIF files contain experimental structures deposited in the Protein Data Bank. The PDB archive distributes these files under CC0 1.0. Each CIF includes its original depositor and citation records. [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies)

| Entry | Purpose | SHA-256 of included CIF |
|---|---|---|
| [1R2D](https://www.rcsb.org/structure/1R2D) | Human Bcl-xL crystal structure, obtained directly from RCSB PDB. Its ID was absent from all four CryptoBench training folds and the 222-entry test fold used by CleftRank. The test runs the full pipeline on these coordinates and checks the prediction format. | `66a7997c68dcbf4f51c150dc9ce478599b581c0e6f5b20fbc82aef300c79b83c` |
| [1ZM0](https://www.rcsb.org/structure/1ZM0) | Human pleckstrin PH domain. The coordinate file is the PDB deposition distributed with the archived CryptoBench test inputs. Its top three contain both sources and two multichain linings. | `7fc01ea19373a4f751603f079dee2a033ba4ffb5dbcecacecf4c57ea8a9c6815` |
| [1BK2](https://www.rcsb.org/structure/1BK2) | Chicken alpha-spectrin SH3 domain D48G. The archived benchmark produced zero candidates on this valid input. | `62a2c14545320107723a26c483486f12c7f3555ca792738119100b88789fcea6` |

`1ZM0.expected.json` contains the source identities, rank, residue boundaries and scores recorded in the original CleftRank benchmark, with site centers drawn from those same source candidates. The regression test recomputes results from the CIF and compares them to that saved record. [CryptoBench data](https://osf.io/pz4a9/)
