"""Sparse equivalent of Lacuna's normal-mode calculation for large assemblies."""
import numpy as np
from lacuna.ensemble.nma_backend import _NULL_WINDOW_RTOL, _degenerate_runs, canonical_basis, canonical_sign
from scipy.sparse import bsr_matrix, coo_matrix, eye
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, eigsh, splu
from scipy.spatial import cKDTree


class UnderconstrainedNetwork(Exception):
    """The native dense solver determines this network's zero-mode basis."""


def contact_matrix(ca, cutoff):
    pairs = cKDTree(ca).query_pairs(cutoff, output_type="ndarray")
    n = len(ca)
    rows, cols = np.concatenate([pairs, pairs[:, ::-1]]).T
    order = np.lexsort((cols, rows))
    rows, cols = rows[order], cols[order]
    delta = ca[rows] - ca[cols]
    r = np.sqrt(delta[:, 0] ** 2 + delta[:, 1] ** 2 + delta[:, 2] ** 2)
    valid = (r > 1e-6) & (r <= cutoff)
    rows, cols, delta, r = rows[valid], cols[valid], delta[valid], r[valid]
    block = -1.0 / r[:, None, None] ** 2 * (delta[:, :, None] * delta[:, None, :])
    diagonal = np.zeros((n, 3, 3))
    # add.at accumulates in bead order, as in Lacuna's diagonal add.accumulate.
    np.add.at(diagonal, rows, block)
    diagonal *= -1
    rid = np.arange(n)
    rows, cols = np.r_[rows, rid], np.r_[cols, rid]
    data = np.concatenate([block, diagonal])
    order = np.lexsort((cols, rows))
    indptr = np.r_[0, np.cumsum(np.bincount(rows, minlength=n))]
    matrix = bsr_matrix((data[order], cols[order], indptr), shape=(3*n, 3*n)).tocsc()
    matrix.eliminate_zeros()
    return matrix


def modes_from_sparse(matrix, backend):
    window_size = min(6 + 4 * backend.n_modes, matrix.shape[0] - 1)
    shift = -1e-5
    stiffest = float(matrix.diagonal().max())
    # A negative shift puts every mode of the PSD harmonic Hessian above it,
    # so sorting by distance from this shift is sorting by ascending frequency.
    factor = splu(matrix - shift * eye(matrix.shape[0], format="csc"),
                  permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0)
    inverse = LinearOperator(matrix.shape, matvec=factor.solve, dtype=np.float64)
    k = window_size
    while True:
        vals, vecs = eigsh(matrix, k=k, sigma=shift, OPinv=inverse, which="LM",
                           tol=1e-12, ncv=min(matrix.shape[0], max(2*k+1, 100)),
                           v0=np.random.default_rng(615).normal(size=matrix.shape[0]))
        order = np.argsort(vals)
        vals, vecs = vals[order], vecs[:,order]
        window = vals[:window_size]
        largest = float(abs(window).max())
        valid = np.flatnonzero(window > largest * 1e-3)
        residuals = np.linalg.norm(matrix @ vecs - vecs * vals, axis=0)
        if max(residuals) > max(1, stiffest) * 1e-8:
            raise RuntimeError("Hessian eigensolver residual exceeds tolerance")
        if not len(valid) or largest <= stiffest * _NULL_WINDOW_RTOL:
            raise UnderconstrainedNetwork
        keep = valid[:backend.n_modes]
        runs = _degenerate_runs(vals, int(keep[0]), int(keep[-1]))
        if runs[-1][1] < len(vals)-1:
            break
        k *= 2
        if k >= matrix.shape[0]:
            raise RuntimeError("Degenerate group exhausts sparse window")
    modes = vecs[:,keep].T.copy()
    for first, last in runs:
        if first < last:
            basis = canonical_basis(vecs[:,first:last+1].T)
            low, high = max(first, keep[0]), min(last, keep[-1])
            modes[low-keep[0]:high-keep[0]+1] = basis[:high-low+1]
    freqs = np.maximum(vals[keep], 1e-6)
    return canonical_sign(modes), freqs


def sparse_frames(atoms, backend, n_conformers):
    base = np.asarray(atoms.coord, dtype=np.float64)
    beads = base[atoms.atom_name == "CA"]
    # Every disconnected component contributes three independent translations.
    # When they fill the requested eigenvalue window the release uses LAPACK's
    # null-space basis. Avoid iterative searches for arbitrary zero-mode bases.
    pairs = cKDTree(beads).query_pairs(backend.cutoff, output_type="ndarray")
    graph = coo_matrix((np.ones(len(pairs), dtype=bool), pairs.T), shape=(len(beads), len(beads)))
    components = connected_components(graph, directed=False, return_labels=False)
    window = min(6 + 4 * backend.n_modes, 3 * len(beads) - 1)
    if 3 * components >= window:
        raise UnderconstrainedNetwork
    modes, freqs = modes_from_sparse(contact_matrix(beads, backend.cutoff), backend)
    count = n_conformers
    moves = [backend._sample_ca(beads, modes, freqs, (i+1)/count * backend.max_rmsd, i)
             for i in range(count)]
    frames = np.empty((count+1, len(base), 3), dtype=np.float32)
    frames[0] = base
    for start in range(0, len(base), 256):
        slab = base[start:start+256]
        backend._weights_memo = (slab, beads, backend._propagation_weights(slab, beads))
        for i, displaced in enumerate(moves, start=1):
            frames[i, start:start+len(slab)] = backend._propagate(slab, beads, displaced)
    backend._weights_memo = None
    return frames
