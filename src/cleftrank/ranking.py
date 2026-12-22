"""Build the same apo-only features and select the frozen three nominations."""
from collections import Counter
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree


AMINO = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()


def iou(a, b):
    n = len(a & b)
    return n / (len(a) + len(b) - n)


@dataclass
class Pocket:
    source: str
    rank: int
    lining: frozenset
    center: np.ndarray
    raw: dict


def residue_environment(atoms):
    groups = {}
    for i, (chain, number) in enumerate(zip(atoms.chain_id, atoms.res_id)):
        groups.setdefault(f"{chain}_{number}", []).append(i)
    points, names, chains = [], [], []
    for rows in groups.values():
        # Prefer the uninserted author position, then the first insertion variant.
        first = min(atoms.ins_code[rows])
        indices = np.asarray(rows)[atoms.ins_code[rows] == first]
        ca = indices[atoms.atom_name[indices] == "CA"]
        points.append(atoms.coord[ca[0]] if len(ca) else atoms.coord[indices].mean(axis=0))
        names.append(atoms.res_name[indices[0]])
        chains.append(atoms.chain_id[indices[0]])
    points = np.asarray(points, dtype=np.float32)
    tree = cKDTree(points)
    counts = tree.query_ball_point(points, 10.0, return_length=True) - 1
    return np.asarray(list(groups)), points, np.asarray(names), np.asarray(chains), counts


def pool_candidates(geometry, lacuna):
    pools, originals = {}, {}
    for source, proposals in (("geometry", geometry), ("lacuna", lacuna)):
        originals[source] = []
        for p in proposals:
            lining = frozenset(p["residues"])
            if not lining:
                continue
            pocket = Pocket(source, p["rank"], lining, np.asarray(p["center"]), p)
            originals[source].append(pocket)
            pools.setdefault(lining, pocket)
    return list(pools.values()), originals


def agreement(p, rivals):
    if not rivals:
        return {"cross_best_iou": 0., "cross_max_coverage": 0., "cross_best_source_rank": np.nan,
                "cross_center_distance": np.nan, "cross_best_distance": np.nan}
    overlaps = [len(p.lining & q.lining) for q in rivals]
    jaccards = [n / (len(p.lining) + len(q.lining) - n) for n, q in zip(overlaps, rivals)]
    best = int(np.argmax(jaccards))
    distances = np.linalg.norm(np.stack([q.center for q in rivals]) - p.center, axis=1)
    return {"cross_best_iou": jaccards[best], "cross_max_coverage": max(overlaps) / len(p.lining),
            "cross_best_source_rank": np.log1p(rivals[best].rank) if overlaps[best] else np.nan,
            "cross_center_distance": distances.min(), "cross_best_distance": distances[best] if overlaps[best] else np.nan}


def build_features(atoms, pockets, originals):
    keys, xyz, aa, chains, neighbors = residue_environment(atoms)
    index = {key: i for i, key in enumerate(keys)}
    center = xyz.mean(axis=0)
    radius = max(1., float(np.sqrt(np.mean(np.sum((xyz - center)**2, axis=1)))))
    chain_sizes = Counter(chains)
    last_rank = {src: max((q.rank for q in entries), default=0) for src, entries in originals.items()}
    xyz_tree = cKDTree(xyz)
    data, schema = [], []
    if pockets:
        centers = np.stack([p.center for p in pockets])
        nearby_sites = cKDTree(centers).query_ball_point(centers, 8.0, return_length=True) - 1
        near_ca = [xyz_tree.query_ball_point(centers, r, return_length=True) for r in (6., 12.)]
    for i, p in enumerate(pockets):
        geometric = p.source == "geometry"
        idx = np.array([index[k] for k in sorted(p.lining)])
        points = xyz[idx].astype(np.float64)
        offsets = points - points.mean(axis=0)
        shape = np.maximum(0, np.linalg.eigvalsh(offsets.T @ offsets / len(points)))
        distances = np.linalg.norm(points - p.center, axis=1)
        counts = Counter(chains[idx])
        main_chain = counts.most_common(1)[0][0]
        types = Counter(aa[idx])
        row = {
            "geometry_source": float(geometric), "log_source_rank": np.log1p(p.rank), "inverse_source_rank": 1/p.rank,
            "rank_fraction": p.rank / last_rank[p.source],
            "log_lacuna_count": np.log1p(len(originals["lacuna"])), "geometry_count": len(originals["geometry"]),
            "log_protein_size": np.log1p(len(xyz)), "protein_chain_count": len(chain_sizes),
            "log_residues": np.log1p(len(idx)), "residue_fraction": len(idx)/len(xyz),
            "pocket_chain_count": len(counts), "dominant_chain_fraction": counts[main_chain]/len(idx),
            "dominant_chain_coverage": counts[main_chain]/chain_sizes[main_chain],
            "relative_center_distance": np.linalg.norm(p.center - center)/radius,
            "lining_center_offset": np.linalg.norm(p.center - points.mean(axis=0)),
            "mean_radial_distance": distances.mean(), "max_radial_distance": distances.max(),
            "min_radial_distance": distances.min(), "radius_of_gyration": np.sqrt(shape.sum()),
            "thin_axis_ratio": shape[0]/max(shape[-1], 1.e-8),
            "middle_axis_ratio": shape[1]/max(shape[-1], 1.e-8),
            "mean_packing": neighbors[idx].mean(), "std_packing": neighbors[idx].std(),
            "center_ca_6A": near_ca[0][i], "center_ca_12A": near_ca[1][i], "nearby_sites_8A": nearby_sites[i],
            "pocketeer_score": p.raw.get("score", np.nan) if geometric else np.nan,
            "pocketeer_log_volume": np.log1p(p.raw["volume"]) if geometric else np.nan,
            "geometry_retained_fraction": len(idx)/p.raw["rawResidueCount"] if geometric else np.nan,
            "geometry_mean_probability": p.raw.get("meanProbability", np.nan),
            "geometry_max_probability": p.raw.get("maxProbability", np.nan),
            "lacuna_persistence": p.raw.get("persistence", np.nan), "lacuna_druggability": p.raw.get("druggability", np.nan),
        }
        row.update(agreement(p, originals["lacuna" if geometric else "geometry"]))
        for group, members in (("aromatic", ("PHE", "TRP", "TYR")), ("charged", ("ARG", "LYS", "ASP", "GLU")),
                               ("nonpolar", ("ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"))):
            row["frac_" + group] = sum(types[a] for a in members) / len(idx)
        row.update({"frac_" + a: types[a]/len(idx) for a in AMINO})
        if not schema:
            schema = list(row)
        data.append(list(row.values()))
    features = np.asarray(data, dtype=np.float32).reshape(len(data), len(schema))
    if np.isinf(features).any():
        raise ValueError("Infinite pocket features")
    return features, schema


def ranked_indices(pockets, scores, suppression):
    if len(pockets) != len(scores) or not np.isfinite(scores).all():
        raise ValueError("Incomplete candidate scores")
    # Stable sorting preserves geometry first and original rank as tie breakers.
    order = np.argsort(-scores, kind="stable").tolist()
    if suppression is None or len(order) < 2:
        return order
    selected = []
    for i in order:
        if all(iou(pockets[i].lining, pockets[j].lining) < suppression for j in selected):
            selected.append(i)
            if len(selected) == 3:
                break
    return selected + [i for i in order if i not in selected]
