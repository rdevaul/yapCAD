"""Octree sampling of the dual-contouring corner lattice.

This is stage A of ``docs/sdf-adaptive-contouring.md``: a pointer-free
octree over the corner lattice that :func:`yapcad.sdf.contour.dual_contour`
already builds, used to decide which corners need a field sample.  The
output mesh is unchanged -- byte for byte -- but only corners near the
surface are evaluated, where chunk pruning evaluates every corner of any
32-cell chunk the surface comes near.

**Blocks and keys.**  A block at size ``s`` (a power of two, in cells) and
key ``(i, j, k)`` covers the corners ``i*s .. (i+1)*s`` along x, and so on,
clipped to the lattice.  The root block covers everything.  Keys are
integers on the block's own level, so the tree needs no pointers and is
walked a level at a time in key order, which is what keeps it
deterministic.

**The test (R1 of the design note).**  For a block with centre ``c`` and
half-diagonal ``r``, a field value ``|f(c)| > L * (r + h)``, with ``L`` the
node's Lipschitz bound and ``h`` the cell, proves there is no surface
within one cell of any corner of the block.  Then no lattice edge from
those corners crosses the surface, and every corner has the sign of
``f(c)``, so it is filled with that value instead of sampled.  Blocks the
test cannot prove empty are split, down to ``leaf`` cells, whose corners
are then sampled exactly.

**Why the output is identical.**  Dual contouring reads the corner values
through their signs, except at the two ends of an edge the surface
crosses, where it interpolates.  Every corner here has its true sign, and
both ends of every crossing edge lie within a cell of the surface, so they
are never in a proved block and are always sampled exactly.  A point's
value does not depend on the batch it is evaluated in
(:func:`yapcad.sdf.evaluate.evaluate_batches`), so those samples are the
values the dense lattice would hold.
"""

import math
from collections import namedtuple

import numpy as np

from yapcad.sdf.evaluate import DEFAULT_BACKEND, evaluate, evaluate_batches
from yapcad.sdf.node import SdfError

#: What :func:`sample_corners_octree` returns: the corner lattice, and how
#: many block centres and corners it evaluated to fill it.
OctreeSample = namedtuple(
    "OctreeSample", ("values", "centre_evaluations", "corner_evaluations"))

#: Corners evaluated per batch.
_BATCH = 1 << 16

#: Proved blocks at least this many cells across are filled one slice at a
#: time; smaller ones, which are far more numerous, in one vectorised write.
_SLICE_FILL = 8

#: The 8 children of a block, in key order.
_CHILDREN = np.array(
    [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)],
    dtype=np.int64)


def root_size(counts):
    """Cells across the root block: the least power of two covering the
    lattice."""
    longest = max(int(c) for c in counts)
    return 1 << max(0, math.ceil(math.log2(longest)))


def sample_corners_octree(node, origin, spacing, counts, leaf=2,
                          backend=DEFAULT_BACKEND):
    """Fill the ``(nx+1, ny+1, nz+1)`` corner lattice, sampling only the
    corners the Lipschitz bound cannot prove far from the surface.

    :param leaf: the block size, in cells, below which blocks are not
        split; their corners are all sampled.  A power of two.
    :returns: an :class:`OctreeSample`.

    A node with no usable Lipschitz bound cannot prove anything, so every
    corner is sampled.
    """
    leaf = int(leaf)
    if leaf < 1 or leaf & (leaf - 1):
        raise SdfError(f"octree leaf must be a power of two, got {leaf}")
    origin = np.asarray(origin, dtype=float)
    spacing = float(spacing)
    counts = np.asarray(counts, dtype=np.int64)
    shape = tuple(int(c) + 1 for c in counts)
    lipschitz = node.lipschitz
    if not (math.isfinite(lipschitz) and lipschitz > 0.0):
        from yapcad.sdf.contour import sample_corners
        dense = sample_corners(node, origin, spacing, tuple(counts),
                               prune=False, backend=backend)
        return OctreeSample(dense, 0, dense.size)

    values = np.full(shape, np.nan, dtype=float)
    size = root_size(counts)
    keys = np.zeros((1, 3), dtype=np.int64)
    centre_evaluations = 0

    while size > leaf:
        lo = keys * size
        hi = np.minimum(lo + size, counts)
        centres = origin + 0.5 * (lo + hi).astype(float) * spacing
        radii = 0.5 * spacing * np.linalg.norm((hi - lo).astype(float),
                                               axis=1)
        found = np.asarray(evaluate(node, centres, backend=backend),
                           dtype=float).reshape(-1)
        centre_evaluations += len(keys)
        far = np.abs(found) > lipschitz * (radii + spacing)
        _fill(values, lo[far], hi[far], found[far], size)

        near = keys[~far]
        size //= 2
        keys = (2 * near[:, None, :] + _CHILDREN[None, :, :]).reshape(-1, 3)
        # Children that start past the last corner hold nothing: the corner
        # on the lattice's far face belongs to the block below it.
        keys = keys[np.all(keys * size < counts, axis=1)]

    corner_evaluations = _sample_leaves(node, values, origin, spacing,
                                        counts, keys, size, backend)
    if np.isnan(values).any():      # pragma: no cover - an internal error
        raise SdfError("octree sampling left corners unfilled")
    return OctreeSample(values, centre_evaluations, corner_evaluations)


def _fill(values, lo, hi, found, size):
    """Write each proved block's centre value over its corners."""
    if len(lo) == 0:
        return
    if size >= _SLICE_FILL:
        for (x0, y0, z0), (x1, y1, z1), v in zip(lo, hi, found):
            values[x0:x1 + 1, y0:y1 + 1, z0:z1 + 1] = v
        return
    for idx, inside in _block_corners(lo, hi, size):
        values[idx[inside, 0], idx[inside, 1], idx[inside, 2]] = \
            found[inside]


def _block_corners(lo, hi, size):
    """Yield, for each corner offset in a block, the corner index of every
    block at that offset and whether it lies inside the (clipped) block.

    One offset at a time keeps the temporaries at the size of the block
    list rather than ``(size + 1) ** 3`` times it.
    """
    for dx in range(size + 1):
        for dy in range(size + 1):
            for dz in range(size + 1):
                idx = lo + np.array((dx, dy, dz), dtype=np.int64)
                yield idx, np.all(idx <= hi, axis=1)


def _sample_leaves(node, values, origin, spacing, counts, keys, size,
                   backend):
    """Sample every corner of the unproved leaf blocks, each once."""
    if len(keys) == 0:
        return 0
    lo = keys * size
    hi = np.minimum(lo + size, counts)
    wanted = np.zeros(values.shape, dtype=bool)
    for idx, inside in _block_corners(lo, hi, size):
        wanted[idx[inside, 0], idx[inside, 1], idx[inside, 2]] = True
    # C order, so each corner once and the batches in a fixed order.
    flat = np.flatnonzero(wanted)
    del wanted
    ijk = np.unravel_index(flat, values.shape)
    # The same arithmetic as the dense lattice, so the same coordinates.
    points = np.empty((len(flat), 3), dtype=float)
    for a in range(3):
        points[:, a] = origin[a] + ijk[a].astype(float) * spacing
    batches = [points[start:start + _BATCH]
               for start in range(0, len(points), _BATCH)]
    sampled = np.concatenate(
        evaluate_batches(node, batches, backend=backend))
    values.reshape(-1)[flat] = sampled
    return len(flat)


# ---------------------------------------------------------------------------
# Merging cells upward (stage B)
# ---------------------------------------------------------------------------

#: What :func:`merge_cells` returns.  ``leaf_of`` maps each finest-cell
#: vertex to its leaf; the other arrays are per leaf: its vertex, the mass
#: point of its crossings, the low corner of its box, the box's edge, and
#: its level (0 for a finest cell).
Leaves = namedtuple(
    "Leaves", ("leaf_of", "vertices", "centre", "cell_lo", "size", "level"))

#: The 27 sample points of a parent cell, as offsets in half-parent units.
_POINTS = np.array(
    [(x, y, z) for x in range(3) for y in range(3) for z in range(3)],
    dtype=np.int64)


def _point(a, b, c):
    return a * 9 + b * 3 + c


def _safety_rules():
    """The Gerstner-Pajarola conditions Ju et al. (2002) use: each
    non-corner point of the 27, with the corners its sign must match at
    least one of."""
    rules = []
    for p in _POINTS:
        middles = [a for a in range(3) if p[a] == 1]
        if not middles:
            continue
        ends = []
        for bits in range(1 << len(middles)):
            q = p.copy()
            for n, a in enumerate(middles):
                q[a] = 2 * ((bits >> n) & 1)
            ends.append(_point(*q))
        rules.append((_point(*p), ends))
    return rules


_SAFETY = _safety_rules()
_CORNERS = [_point(2 * (c & 1), 2 * ((c >> 1) & 1), 2 * ((c >> 2) & 1))
            for c in range(8)]


def _topology_safe(values, lo, half):
    """Whether merging the 8 children of each parent keeps the surface's
    topology: the sign at each edge, face and centre midpoint matches a
    corner it spans, and the parent's own corners give one component."""
    from yapcad.sdf.contour import _COMPONENT_COUNT
    inside = np.empty((len(lo), 27), dtype=bool)
    for n, p in enumerate(_POINTS):
        at = lo + p * half
        inside[:, n] = values[at[:, 0], at[:, 1], at[:, 2]] < 0.0
    safe = np.ones(len(lo), dtype=bool)
    for mid, ends in _SAFETY:
        safe &= (inside[:, ends] == inside[:, [mid]]).any(axis=1)
    config = np.zeros(len(lo), dtype=np.int64)
    for c, n in enumerate(_CORNERS):
        config |= inside[:, n].astype(np.int64) << c
    return safe & (_COMPONENT_COUNT[config] <= 1)


def _balanced(cell_ijk, level, counts, l, gkey):
    """Whether merging each parent at level ``l`` leaves every leaf within
    a parent's reach no more than one level finer than it."""
    shift = l - 1
    blocks = cell_ijk >> shift
    shape = tuple(int(c) for c in (np.asarray(counts) >> shift) + 3)
    finest = np.full(shape, np.iinfo(np.int16).max, dtype=np.int16)
    np.minimum.at(finest, tuple((blocks + 1).T), level.astype(np.int16))
    ok = np.ones(len(gkey), dtype=bool)
    base = 2 * gkey            # padded index of the block before the parent
    for dx in range(4):
        for dy in range(4):
            for dz in range(4):
                ok &= finest[base[:, 0] + dx, base[:, 1] + dy,
                             base[:, 2] + dz] >= shift
    return ok


def merge_cells(values, origin, spacing, counts, cell_ijk, simple, vertices,
                ata, atb_rel, btb_rel, mass, tally, levels=5,
                tolerance=None, balance=True, cap=None):
    """Merge finest cells upward into larger leaves (§3 of
    ``docs/sdf-adaptive-contouring.md``).

    :param values: the corner lattice.
    :param cell_ijk: ``(n, 3)`` finest cell of each vertex.
    :param simple: ``(n,)`` whether that cell has one surface component.
    :param vertices: ``(n, 3)`` the finest-cell vertices.
    :param ata, mass, tally: each vertex's QEF, as
        :func:`~yapcad.sdf.contour.dual_contour` accumulates it.
    :param atb_rel, btb_rel: its linear and constant terms, about
        ``origin``.
    :param levels: the most times a cell may double.
    :param tolerance: the root-mean-square plane distance a merged vertex
        may have, in model units.
    :param balance: refuse merges that would leave a neighbouring leaf more
        than one level finer.
    :param cap: ``(n,)`` the highest level each vertex's leaf may reach,
        where an earlier attempt found a merge that made a defect.
    :returns: :class:`Leaves`.

    One level at a time, the up to eight children of a parent cell merge
    when every child is a leaf of the level below with at most one
    component, the parent lies wholly inside the lattice, the 27-point
    topology test passes, and the parent's QEF, the sum of its children's,
    is solved within ``tolerance`` inside the parent's box.  Every decision
    at a level is made from the state at its start, so the result does not
    depend on order.
    """
    from yapcad.sdf.contour import solve_qef
    n = len(vertices)
    counts = np.asarray(counts, dtype=np.int64)
    leaf = np.arange(n, dtype=np.int64)
    level = np.zeros(n, dtype=np.int64)
    position = np.array(vertices, dtype=float, copy=True)
    tol2 = float(tolerance) ** 2 if tolerance is not None else 0.0
    ready = np.asarray(simple, dtype=bool).copy()

    for l in range(1, int(levels) + 1):
        if n == 0:
            break
        size = 1 << l
        half = size >> 1
        key = cell_ijk >> l
        gkey, group = np.unique(key, axis=0, return_inverse=True)
        group = group.ravel()
        m = len(gkey)
        able = ready & (level == l - 1)
        if cap is not None:
            able &= cap >= l
        bad = np.bincount(group, weights=~able, minlength=m) > 0
        lo = gkey * size
        ok = ~bad & np.all(lo + size <= counts, axis=1)
        idx = np.nonzero(ok)[0]
        if len(idx):
            safe = _topology_safe(values, lo[idx], half)
            idx = idx[safe]
        if len(idx) and balance:
            idx = idx[_balanced(cell_ijk, level, counts, l, gkey[idx])]
        if len(idx) == 0:
            break

        # Sum the QEFs of the candidates' vertices.
        member = np.isin(group, idx)
        g = np.searchsorted(idx, group[member])
        k = len(idx)

        def total(a):
            a = a[member]
            if a.ndim == 1:
                return np.bincount(g, weights=a, minlength=k)
            return np.stack([np.bincount(g, weights=a[:, c], minlength=k)
                             for c in range(a.shape[1])], axis=1)

        A, b, c, M, T = (total(ata), total(atb_rel), total(btb_rel),
                         total(mass), total(tally))
        _, solved = solve_qef(A, b + np.einsum(
            "nij,j->ni", A.reshape(-1, 3, 3), origin), M, T)
        box_lo = origin + lo[idx].astype(float) * spacing
        solved = np.clip(solved, box_lo, box_lo + size * spacing)
        x = solved - origin
        error = (np.einsum("ni,nij,nj->n", x, A.reshape(-1, 3, 3), x)
                 - 2.0 * np.einsum("ni,ni->n", b, x) + c)
        accept = error <= tol2 * T
        if not accept.any():
            break

        # Each accepted parent's leaf is named by its first vertex.
        chosen = idx[accept]
        first = np.full(m, n, dtype=np.int64)
        np.minimum.at(first, group, np.arange(n))
        merged = np.isin(group, chosen)
        leaf[merged] = first[group[merged]]
        level[merged] = l
        position[first[chosen]] = solved[accept]

    names, leaf_of = np.unique(leaf, return_inverse=True)
    leaf_of = leaf_of.ravel()
    k = len(names)
    lv = level[names]
    size = spacing * (1 << lv).astype(float)
    cell_lo = origin + ((cell_ijk[names] >> lv[:, None]) << lv[:, None]
                        ).astype(float) * spacing
    mass_sum = np.stack([np.bincount(leaf_of, weights=mass[:, c],
                                     minlength=k) for c in range(3)], axis=1)
    centre = mass_sum / np.bincount(leaf_of, weights=tally, minlength=k)[:,
                                                                          None]
    return Leaves(leaf_of, position[names], centre, cell_lo, size, lv)
