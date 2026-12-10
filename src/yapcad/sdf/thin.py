"""Walls and gaps thinner than a cell, which the corner lattice missed.

Dual contouring sees the field only at the lattice corners.  A wall
thinner than a cell can pass between two corners without either landing
inside it, and a gap thinner than a cell between two inside corners, so
the mesh comes out closed and manifold and still wrong: a thin wall full
of holes, a tube in pieces, two parts fused across a clearance.  The
manifold check cannot see that, so this looks for it in the field.

**Finding what was missed.**  Along an edge whose ends ``f0`` and ``f1``
have one sign, a field with Lipschitz bound ``L`` can reach the other sign
only if ``|f0| + |f1| < L * h``.  Those *quiet* edges are probed by
bisection, :data:`PROBE_DEPTH` levels deep, skipping any half the same
bound clears.  An edge where a probe finds the other sign hides material
(both ends outside) or a gap (both inside).  The other sign means strictly:
a zero between two inside corners is a face two unioned parts share, which
is no gap.

**Which misses matter.**  Every sharp edge hides a sliver of material
past the last corner inside it, at any cell size; that is the rounding
dual contouring always does, and refining only halves it.  What sets a
wall or gap apart is that it goes on: the two ends of an edge across a
sharp tip are joined by a short walk around the tip, through corners of
their own sign, and the two ends of an edge across a wall or gap are not.
So a hidden edge is *significant* when no walk of at most
:data:`WALK_REACH` lattice edges joins its ends, through corners of their
sign and along edges that hide nothing.  Significant edges are where the
lattice changed the part's shape, not only rounded it.

A gap or hole narrower than about two cells across *in every direction*
-- a pinhole -- can be walked around, and is not reported.
"""

from collections import namedtuple

import numpy as np

from yapcad.sdf.evaluate import DEFAULT_BACKEND
from yapcad.sdf.lattice import evaluate_points

#: Bisection levels a quiet edge is probed to: a feature down to an
#: eighth of a cell thick, along the edge, is found.
PROBE_DEPTH = 3

#: The longest walk, in lattice edges, that counts as going around a
#: hidden feature rather than through it.
WALK_REACH = 6

#: What :func:`missed_features` returns.  ``walls`` and ``gaps`` count the
#: significant hidden edges of each kind, ``points`` holds the midpoint of
#: each (walls first), and ``checked`` is False when the field has no
#: usable Lipschitz bound, so nothing could be looked for.
Missed = namedtuple("Missed", ("walls", "gaps", "points", "checked"))


def _empty(checked):
    return Missed(0, 0, np.zeros((0, 3), dtype=float), checked)


def missed_features(node, lattice, origin, spacing, backend=DEFAULT_BACKEND,
                    depth=PROBE_DEPTH, reach=WALK_REACH):
    """The walls and gaps thinner than a cell that ``lattice`` missed.

    :param lattice: the corner lattice dual contouring sampled, a
        :class:`~yapcad.sdf.lattice.DenseLattice` or
        :class:`~yapcad.sdf.lattice.SparseLattice`; either gives the same
        answer.
    :returns: a :class:`Missed`.
    """
    lipschitz = float(node.lipschitz)
    if not (np.isfinite(lipschitz) and lipschitz > 0.0):
        return _empty(False)
    origin = np.asarray(origin, dtype=float)
    spacing = float(spacing)
    hidden = [_hidden(node, lattice, origin, spacing, axis, lipschitz,
                      depth, backend) for axis in range(3)]
    if not any(h.size for h in hidden):
        return _empty(True)
    shape = tuple(int(s) for s in lattice.shape)
    stride = np.array([shape[1] * shape[2], shape[2], 1], dtype=np.int64)
    low = np.concatenate(hidden)
    axis = np.concatenate([np.full(h.size, a, dtype=np.int64)
                           for a, h in enumerate(hidden)])
    high = low + stride[axis]
    inside = _inside(lattice, low, shape)
    joined = _walk(lattice, shape, stride, hidden, low, high, inside, reach)
    significant = ~joined
    ijk = np.stack(np.unravel_index(low, shape), axis=1).astype(float)
    mid = origin + ijk * spacing
    mid[np.arange(len(low)), axis] += 0.5 * spacing
    walls = significant & ~inside
    gaps = significant & inside
    return Missed(int(walls.sum()), int(gaps.sum()),
                  np.concatenate([mid[walls], mid[gaps]]), True)


def _hidden(node, lattice, origin, spacing, axis, lipschitz, depth,
            backend):
    """The flat low corner, sorted, of each edge along ``axis`` that hides
    the other sign."""
    shape = tuple(int(s) for s in lattice.shape)
    idx, f0, f1 = lattice.quiet(axis, lipschitz * spacing)
    n = len(f0)
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    base = origin + np.stack(idx, axis=1).astype(float) * spacing
    sign = f0 < 0.0
    found = np.zeros(n, dtype=bool)
    edge = np.arange(n)
    t0 = np.zeros(n)
    t1 = np.ones(n)
    for _ in range(int(depth)):
        open_ = ((np.abs(f0) + np.abs(f1) < lipschitz * spacing * (t1 - t0))
                 & ~found[edge])
        edge, t0, t1, f0, f1 = (a[open_] for a in (edge, t0, t1, f0, f1))
        if edge.size == 0:
            break
        tm = 0.5 * (t0 + t1)
        points = base[edge]
        points[:, axis] += tm * spacing
        fm = evaluate_points(node, points, backend=backend)
        # Strictly the other sign: a zero between two inside corners is a
        # face two unioned parts share, not a gap.
        found[edge[np.where(sign[edge], fm > 0.0, fm < 0.0)]] = True
        edge = np.concatenate([edge, edge])
        t0, t1 = np.concatenate([t0, tm]), np.concatenate([tm, t1])
        f0, f1 = np.concatenate([f0, fm]), np.concatenate([fm, f1])
    return np.ravel_multi_index(tuple(i[found] for i in idx), shape)


def _inside(lattice, flat, shape):
    """Whether each corner (flat indices) is inside."""
    i, j, k = np.unravel_index(flat, shape)
    return np.asarray(lattice.at(i, j, k)) < 0.0


def _walk(lattice, shape, stride, hidden, low, high, inside, reach):
    """Whether a walk of at most ``reach`` edges joins each hidden edge's
    ends, through corners of their sign along edges that hide nothing.

    Every edge's walk is taken at once, a step at a time, as an array of
    (edge, corner) pairs, with each pair visited once."""
    m = len(low)
    size = int(np.prod(shape))
    joined = np.zeros(m, dtype=bool)
    edge = np.arange(m, dtype=np.int64)
    corner = low.copy()
    seen = np.sort(edge * size + corner)
    for _ in range(int(reach)):
        coords = np.unravel_index(corner, shape)
        steps_e, steps_c = [], []
        for axis in range(3):
            for step in (-1, 1):
                ok = ((coords[axis] + step >= 0)
                      & (coords[axis] + step < shape[axis]))
                nxt = corner[ok] + step * stride[axis]
                lowest = np.minimum(corner[ok], nxt)
                ok_edge = ~_member(hidden[axis], lowest)
                steps_e.append(edge[ok][ok_edge])
                steps_c.append(nxt[ok_edge])
        edge = np.concatenate(steps_e)
        corner = np.concatenate(steps_c)
        if edge.size == 0:
            break
        key, first = np.unique(edge * size + corner, return_index=True)
        fresh = ~_member(seen, key)
        edge, corner, key = edge[first][fresh], corner[first][fresh], \
            key[fresh]
        # Corners of the other sign end a walk.
        same = _inside(lattice, corner, shape) == inside[edge]
        edge, corner, key = edge[same], corner[same], key[same]
        seen = np.union1d(seen, key)
        joined[edge[corner == high[edge]]] = True
        live = ~joined[edge]
        edge, corner = edge[live], corner[live]
        if edge.size == 0:
            break
    return joined


def _member(sorted_keys, keys):
    """Whether each of ``keys`` is in the sorted array ``sorted_keys``."""
    if sorted_keys.size == 0 or keys.size == 0:
        return np.zeros(keys.shape, dtype=bool)
    at = np.searchsorted(sorted_keys, keys)
    at = np.minimum(at, sorted_keys.size - 1)
    return sorted_keys[at] == keys


__all__ = ["Missed", "PROBE_DEPTH", "WALK_REACH", "missed_features"]
