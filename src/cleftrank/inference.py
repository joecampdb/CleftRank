"""Single-structure, ligand-blind prediction using the frozen CleftRank model."""
from hashlib import sha256
from importlib.resources import files
from pathlib import Path
import warnings

import joblib
import numpy as np
from biotite.structure import filter_amino_acids, get_residue_starts
from biotite.structure.io.pdbx import CIFFile, get_structure
from lacuna.ensemble.nma_backend import NMABackend
from lacuna.models import Atom, Residue, Structure
from lacuna.pockets.clusterer import cluster_pockets
from threadpoolctl import threadpool_limits
from xgboost import Booster

from .geometry import geometry_candidates
from .native_grid import detect_pockets
from .ranking import build_features, pool_candidates, ranked_indices
from .sparse_nma import UnderconstrainedNetwork, sparse_frames


MODEL_DIGESTS = {
    "geometry.joblib": "2068652938205ca648b7dfd37fc3681553e623d818060bca9f71066a93aa3ac7",
    "reranker.ubj": "c87f30a14c32af7023f0bd3fba36d3a5a2c3658ba4dddc6ed88bd448985cd3b3",
}


def model_bytes(name):
    data = files("cleftrank").joinpath("models", name).read_bytes()
    if sha256(data).hexdigest() != MODEL_DIGESTS[name]:
        raise ValueError(f"Installed model file failed its checksum: {name}")
    return data


def protein_atoms(path):
    cif = CIFFile.read(path)
    raw = get_structure(cif, model=1, altloc="occupancy", use_author_fields=True)
    atoms = raw[(~raw.hetero) & (~np.isin(raw.element, ["H", "D"])) & filter_amino_acids(raw)]
    if not len(atoms) or not np.isfinite(atoms.coord).all():
        raise ValueError("Input needs protein heavy atoms with finite coordinates in model 1")
    if np.count_nonzero(atoms.atom_name == "CA") < 6:
        raise ValueError("Normal-mode sampling requires at least six protein C-alpha atoms")
    return atoms


def lacuna_structure(atoms, path):
    # Give both detectors exactly the same filtered atoms and author IDs.
    native_atoms = [
        Atom(i, str(name), str(resname), str(chain), int(seq), tuple(xyz.tolist()), str(element))
        for i, (name, resname, chain, seq, xyz, element) in enumerate(
            zip(atoms.atom_name, atoms.res_name, atoms.chain_id, atoms.res_id, atoms.coord, atoms.element)
        )
    ]
    starts = get_residue_starts(atoms, add_exclusive_stop=True)
    residues = []
    for first, end in zip(starts, starts[1:]):
        a = native_atoms[first]
        residues.append(Residue(a.chain_id, a.res_seq, a.res_name, list(range(int(first), int(end)))))
    return Structure(str(path), native_atoms, residues)


def conformers(atoms):
    backend = NMABackend(seed=42)
    beads = atoms.coord[atoms.atom_name == "CA"]
    if len(beads) > 900:
        try:
            return sparse_frames(atoms, backend, 15)
        except UnderconstrainedNetwork:
            # Lacuna's reference solver selects the basis on a disconnected network.
            pass
    return [atoms.coord, *backend._sample_ensemble(atoms.coord, beads, 15)]


def ensemble_candidates(atoms, path):
    structure = lacuna_structure(atoms, path)
    residue_keys = {r.label: f"{r.chain_id}_{r.seq_num}" for r in structure.residues}
    observations = []
    for frame_index, coords in enumerate(conformers(atoms)):
        if not np.isfinite(coords).all():
            raise ValueError("The normal-mode sampler returned nonfinite coordinates")
        sites = detect_pockets(coords, structure)
        for site in sites:
            site.conformer_idx = frame_index
        observations.append(sites)
    clusters = cluster_pockets(observations, n_conformers=len(observations), rank_by="learned", nucleic=False)
    return [
        {"rank": c.rank, "residues": sorted({residue_keys[k] for k in c.lining_residues}),
         "center": list(c.centroid), "persistence": c.persistence, "druggability": c.druggability}
        for c in clusters
    ]


def predict(path):
    """Return up to three sites on the protein chains in the first experimental model."""
    from io import BytesIO

    path = Path(path)
    atoms = protein_atoms(path)
    with threadpool_limits(limits=1):
        # Only the checksum-verified, bundled model is deserialized.
        classifier = joblib.load(BytesIO(model_bytes("geometry.joblib")))
        geometry = geometry_candidates(atoms, classifier)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", RuntimeWarning)
            lacuna = ensemble_candidates(atoms, path)
        messages = list(dict.fromkeys(str(w.message) for w in caught))
        pockets, originals = pool_candidates(geometry, lacuna)
        shortlist = []
        if pockets:
            matrix, _ = build_features(atoms, pockets, originals)
            model = Booster(params={"nthread": 1})
            model.load_model(bytearray(model_bytes("reranker.ubj")))
            scores = model.inplace_predict(matrix)
            for rank, i in enumerate(ranked_indices(pockets, scores, 0.50)[:3], 1):
                p = pockets[i]
                shortlist.append({"rank": rank, "source": p.source, "sourceRank": p.rank, "score": float(scores[i]),
                                  "center": p.center.tolist(), "residues": sorted(p.lining)})
    return {"input": path.name, "proteinAtoms": len(atoms), "chains": sorted(set(map(str, atoms.chain_id))),
            "states": 16, "candidateCount": len(pockets), "pockets": shortlist, "warnings": messages}
