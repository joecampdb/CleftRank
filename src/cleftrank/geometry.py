"""Predict lining membership for the three leading static Pocketeer proposals."""
from collections import defaultdict

import numpy as np
import pocketeer
from scipy.spatial import cKDTree

AMINO = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL UNK".split()
POLAR_OR_CHARGED = {"ARG", "ASN", "ASP", "GLN", "GLU", "HIS", "LYS", "SER", "THR", "TYR"}
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def norm(x):
    return np.linalg.norm(x, axis=-1)


def valid_frame(byname):
    if not all(k in byname for k in ("N", "CA", "C")):
        return False
    x, y = byname["C"] - byname["CA"], byname["N"] - byname["CA"]
    return norm(x) >= 1e-6 and norm(np.cross(x, y)) >= 1e-6


def features_for_pocket(atoms, coords, groups, tree, pocket):
    center = np.asarray(pocket["center"], dtype=float)
    members = []
    for key in pocket["residues"]:
        idx = groups[key]
        # All variants at the same author position share a residue label. Use the
        # uninserted (or first) variant for the representative CA and backbone.
        first_code = min(atoms.ins_code[idx])
        primary = [i for i in idx if atoms.ins_code[i] == first_code]
        byname = {str(atoms.atom_name[i]): coords[i] for i in primary}
        side = [v for name, v in byname.items() if name not in BACKBONE]
        ca = byname.get("CA", coords[primary].mean(axis=0))
        side_center = np.mean(side, axis=0) if side else ca
        members.append((byname, coords[idx], ca, side_center, side, valid_frame(byname),
                        str(atoms.res_name[primary[0]]), str(atoms.chain_id[primary[0]])))
    ca_all = np.stack([m[2] for m in members])
    radii = norm(ca_all - center)
    typical_radius = max(float(np.median(radii)), 1e-6)
    counts = [tree.query_ball_point(ca_all, r, return_length=True) for r in (6., 9.)]
    rows = []
    for i, (byname, xyz, ca, side_center, side, has_frame, aa, chain) in enumerate(members):
        atom_dist = norm(xyz - center)
        separation = norm(ca_all - ca)
        neighbors = [j for j in np.argsort(np.round(separation, 5), kind="stable") if j != i][:3]
        row = [int(aa == a or (a == "UNK" and aa not in AMINO)) for a in AMINO]
        row.extend([pocket["score"], np.log1p(pocket["volume"]), np.log1p(pocket["sphereCount"]),
                    np.log1p(len(members)), len(xyz), "CA" in byname, has_frame, atom_dist.min(),
                    atom_dist.mean(), radii[i], radii[i] / typical_radius,
                    min(norm(np.asarray(side) - center)) if side else 0., bool(side)])
        row.extend(norm(byname[name] - center) if name in byname else -1. for name in ("N", "C", "O", "CB"))
        row.extend([counts[0][i], counts[1][i], np.count_nonzero(separation < 8.) - 1])
        for j in neighbors:
            _, _, _, other_side, _, other_frame, other_aa, other_chain = members[j]
            row.extend([1., other_frame, separation[j], norm(other_side - side_center),
                        radii[j], chain == other_chain, other_aa in POLAR_OR_CHARGED])
        row.extend([0.] * (7 * (3 - len(neighbors))))
        rows.append(row)
    values = np.asarray(rows, dtype=np.float32)
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite geometry features")
    return values


def geometry_candidates(atoms, classifier):
    coords = atoms.coord.astype(np.float64)
    tree = cKDTree(coords)
    groups = defaultdict(list)
    for i, (chain, number) in enumerate(zip(atoms.chain_id, atoms.res_id)):
        groups[f"{chain}_{number}"].append(i)
    proposals = []
    for rank, site in enumerate(pocketeer.find_pockets(atoms)[:3], 1):
        residues = sorted({f"{chain}_{number}" for chain, number, _ in site.residues})
        pocket = {"rank": rank, "residues": residues, "center": site.centroid.round(5).tolist(),
                  "score": float(site.score), "volume": float(site.volume), "sphereCount": int(site.n_spheres)}
        values = features_for_pocket(atoms, coords, groups, tree, pocket)
        p = classifier.predict_proba(values)[:, 1]
        pocket.update(residues=[key for key, prob in zip(residues, p) if prob >= 0.05],
                      rawResidueCount=len(residues), meanProbability=float(np.mean(p)), maxProbability=float(p.max()))
        proposals.append(pocket)
    return proposals
