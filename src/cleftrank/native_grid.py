# Portions adapted from Lacuna, Copyright (c) 2026 Clayton Moore (MIT).
"""Lacuna 1.5.0's geometric detector with bounding-box enumeration of cavities.

The grids and pocket characterization both come from the pinned installation.
Only enumeration changes: each connected component is inspected in its bounding
box, while all voxel coordinates passed for characterization stay on the global
grid. This avoids re-reading the entire protein grid for each individual cavity.
"""

import numpy as np
from scipy import ndimage
from lacuna.pockets import detector


class _IndexedVoid:
    """Supply Lacuna's three read-only mask operations from occupied voxel indices.

    np.argwhere returns exactly the integer array the native characterization
    uses for coordinates. Keeping those integer indices global preserves the
    summation order and arithmetic of native centroid and shape calculations.
    """
    def __init__(self, indices):
        self.indices = indices

    def any(self):
        return len(self.indices) != 0

    def sum(self):
        return len(self.indices)

    def __array_function__(self, func, types, args, kwargs):
        if func is np.argwhere and args[0] is self and not kwargs:
            return self.indices
        return NotImplemented


def detect_pockets(coords, structure, grid_spacing=detector.GRID_SPACING,
                   min_volume_a3=detector.MIN_VOLUME_A3):
    if not np.isfinite(coords).all() or min_volume_a3 <= 0:
        return detector.detect_pockets(coords, structure, grid_spacing, min_volume_a3)
    ctx = detector._build_grid_context(coords, structure, grid_spacing)
    maxima = ctx.dist == ndimage.maximum_filter(ctx.dist, size=3)
    alpha = maxima & (ctx.dist >= detector.ALPHA_DIST_MIN) & (ctx.dist <= detector.ALPHA_DIST_MAX)
    if not np.any(alpha):
        return []
    radius = max(1, int(np.ceil(detector.CLUSTER_RADIUS_A / grid_spacing)))
    dilated = ndimage.binary_dilation(alpha, structure=ndimage.generate_binary_structure(3, 1), iterations=radius)
    labeled, count = ndimage.label(dilated)
    pockets = []
    for label_id, bounds in enumerate(ndimage.find_objects(labeled, max_label=count), 1):
        cluster = labeled[bounds] == label_id
        void = cluster & ~ctx.protein_mask[bounds]
        volume = float(void.sum()) * ctx.voxel_vol
        if volume < min_volume_a3 or volume > detector.MAX_VOLUME_A3:
            continue
        offset = np.array([s.start for s in bounds], dtype=np.intp)
        voxels = _IndexedVoid(np.argwhere(void) + offset)
        # Advanced indexing in C voxel order produces the same density vector
        # as boolean indexing with the full-sized cluster mask.
        cluster_index = tuple((np.argwhere(cluster) + offset).T)
        pockets.append(detector._pocket_from_cavity(voxels, cluster_index, ctx))
    return pockets
