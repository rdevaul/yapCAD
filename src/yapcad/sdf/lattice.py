"""The corner lattice dual contouring reads, held densely or sparsely.

:func:`yapcad.sdf.contour.dual_contour` reads corner values in only two
ways: the signs of the corners it asks about, and the exact values at the
two ends of each edge the surface crosses, which it interpolates.  Both
lattices here answer those two questions, through :meth:`at` and
:meth:`crossings`, so the mesher does not need to know which it has.

:class:`DenseLattice` wraps the ``(nx+1, ny+1, nz+1)`` array that chunk
sampling fills.  :class:`SparseLattice` holds only the corners octree
sampling evaluated -- the band within about a cell of the surface (stage B2
of ``docs/sdf-adaptive-contouring.md``) -- in the bricks of a
:class:`BrickIndex`, so its memory follows the surface rather than the
bounding box.  A corner outside the band is evaluated when first asked for
and kept.

**Why the two give the same mesh.**  Every corner outside the band lies in
a block the Lipschitz bound proved free of surface, so its exact value has
the sign the dense lattice gives it (the value of the block's centre).
Only the sign of such a corner is read; the ends of every crossing edge
are in the band, where both lattices hold the same samples.
"""

import numpy as np

from yapcad.sdf.evaluate import DEFAULT_BACKEND, evaluate_batches

#: Corners evaluated per batch.
BATCH = 1 << 16


def edge_crossings(values, axis):
    """Boolean array of sign-changing edges along ``axis`` of a dense
    lattice.

    ``f < 0`` is inside; a sample of exactly zero counts as outside, which
    keeps the inside test consistent and avoids double-counting a corner the
    surface passes exactly through.
    """
    inside = values < 0.0
    lower = [slice(None)] * 3
    upper = [slice(None)] * 3
    lower[axis] = slice(0, -1)
    upper[axis] = slice(1, None)
    return inside[tuple(lower)] != inside[tuple(upper)]


def lattice_points(ijk, origin, spacing):
    """The positions of corners ``ijk`` (a tuple of three index arrays),
    with the arithmetic the dense lattice uses, so the same coordinates."""
    points = np.empty((len(ijk[0]), 3), dtype=float)
    for a in range(3):
        points[:, a] = origin[a] + np.asarray(ijk[a]).astype(float) * spacing
    return points


def evaluate_points(node, points, backend=DEFAULT_BACKEND):
    """Field values at ``points``, in fixed batches."""
    if len(points) == 0:
        return np.zeros(0, dtype=float)
    batches = [points[start:start + BATCH]
               for start in range(0, len(points), BATCH)]
    return np.concatenate(evaluate_batches(node, batches, backend=backend))


class DenseLattice:
    """Every corner's value, in one array."""

    def __init__(self, values):
        self.values = np.asarray(values, dtype=float)
        self.shape = self.values.shape

    def at(self, i, j, k):
        """The values at corners ``(i, j, k)``, arrays of any one shape."""
        return self.values[i, j, k]

    def crossings(self, axis):
        """The low corner of each edge along ``axis`` the surface crosses,
        as a tuple of index arrays in C order."""
        return np.nonzero(edge_crossings(self.values, axis))

    def zeros(self):
        """The corners whose value is exactly zero, as index arrays in C
        order."""
        return np.nonzero(self.values == 0.0)

    def assign(self, ijk, values):
        """Overwrite the values at corners ``ijk``."""
        self.values[ijk] = values

    def quiet(self, axis, limit):
        """The edges along ``axis`` whose ends have one sign but whose
        values are small enough -- ``|f0| + |f1| < limit`` -- that the field
        could cross zero and back between them: the low corners, as index
        arrays in C order, and the values at both ends."""
        lower = [slice(None)] * 3
        upper = [slice(None)] * 3
        lower[axis] = slice(0, -1)
        upper[axis] = slice(1, None)
        f0 = self.values[tuple(lower)]
        f1 = self.values[tuple(upper)]
        idx = np.nonzero(((f0 < 0.0) == (f1 < 0.0))
                         & (np.abs(f0) + np.abs(f1) < limit))
        return idx, f0[idx], f1[idx]


class BrickIndex:
    """Slots for a sparse set of points of an integer grid, in bricks.

    The grid is cut into bricks of ``BRICK ** 3`` points; a dense directory
    of bricks, ``BRICK ** 3`` times smaller than the grid, names the bricks
    in use, and each point of a brick in use has a slot,
    ``brick * BRICK ** 3 + offset``.  Finding a point's slot is two array
    lookups, with no search; memory follows the bricks in use.  Bricks are
    numbered in the order they are first asked for, and within a call in
    C order of the directory, so slot numbers are deterministic.
    """

    SHIFT = 3
    BRICK = 1 << SHIFT
    SLOTS = BRICK ** 3

    def __init__(self, shape):
        self.shape = tuple(int(s) for s in shape)
        self.directory = np.full(
            tuple(-(-s >> self.SHIFT) for s in self.shape), -1,
            dtype=np.int32)
        #: The directory index of each brick in use.
        self.bricks = np.zeros((0, 3), dtype=np.int64)

    def __len__(self):
        """Slots allocated: bricks in use times ``SLOTS``."""
        return len(self.bricks) * self.SLOTS

    def slots(self, i, j, k, allocate=False):
        """The slot of each point, negative for one in no brick in use.
        With ``allocate``, bricks are added so that every point has one."""
        s, m = self.SHIFT, self.BRICK - 1
        i = np.asarray(i, dtype=np.int64)
        j = np.asarray(j, dtype=np.int64)
        k = np.asarray(k, dtype=np.int64)
        _, dy, dz = self.directory.shape
        where = ((i >> s) * dy + (j >> s)) * dz + (k >> s)
        flat = self.directory.reshape(-1)
        brick = flat.take(where)
        if allocate:
            missing = brick < 0
            if missing.any():
                flat[where[missing]] = -2
                new = np.flatnonzero(flat == -2)
                flat[new] = np.arange(len(self.bricks),
                                      len(self.bricks) + len(new),
                                      dtype=np.int32)
                self.bricks = np.concatenate(
                    [self.bricks,
                     np.stack(np.unravel_index(new, self.directory.shape),
                              axis=1).astype(np.int64)])
                brick = flat.take(where)
        # A brick of -1 gives a negative slot, whatever the offset.
        return ((brick.astype(np.int64) << (3 * s))
                | ((i & m) << (2 * s)) | ((j & m) << s) | (k & m))

    def points(self, slot):
        """The grid point of each slot, as a tuple of index arrays."""
        slot = np.asarray(slot, dtype=np.int64)
        s, m = self.SHIFT, self.BRICK - 1
        base = self.bricks[slot >> (3 * s)] << s
        return (base[:, 0] + ((slot >> (2 * s)) & m),
                base[:, 1] + ((slot >> s) & m),
                base[:, 2] + (slot & m))


def grow(array, length, fill):
    """``array`` extended to ``length`` along its first axis with
    ``fill``."""
    extra = length - len(array)
    if extra <= 0:
        return array
    return np.concatenate([array, np.full((extra,) + array.shape[1:], fill,
                                          dtype=array.dtype)])


class SparseLattice:
    """The corners of the band, in bricks, and how to evaluate any other
    corner on demand.

    A slot holds ``nan`` until its corner is evaluated.  Build one with
    :meth:`from_points`.
    """

    def __init__(self, node, origin, spacing, shape,
                 backend=DEFAULT_BACKEND):
        self.node = node
        self.origin = np.asarray(origin, dtype=float)
        self.spacing = float(spacing)
        self.shape = tuple(int(s) for s in shape)
        self.backend = backend
        self.index = BrickIndex(self.shape)
        self.values = np.zeros(0, dtype=float)
        #: Corners evaluated: in the band, and later, on demand.
        self.band_evaluations = 0
        self.late_evaluations = 0

    def add(self, i, j, k):
        """Evaluate the corners ``(i, j, k)`` not yet held; returns their
        slots."""
        slot = self.index.slots(i, j, k, allocate=True)
        self.values = grow(self.values, len(self.index), np.nan)
        fresh = slot[np.isnan(self.values[slot])]
        if len(fresh):
            if len(fresh) > 1:
                fresh = np.unique(fresh)
            self.values[fresh] = evaluate_points(
                self.node, lattice_points(self.index.points(fresh),
                                          self.origin, self.spacing),
                backend=self.backend)
            self.late_evaluations += len(fresh)
        return slot

    def mark(self, i, j, k, wanted):
        """Flag the corners ``(i, j, k)`` in ``wanted`` (a boolean array
        over the slots, grown as needed), without evaluating them."""
        slot = self.index.slots(i, j, k, allocate=True)
        wanted = grow(wanted, len(self.index), False)
        wanted[slot] = True
        return wanted

    def evaluate_marked(self, wanted):
        """Evaluate the flagged corners, in slot order."""
        self.values = grow(self.values, len(self.index), np.nan)
        wanted = grow(wanted, len(self.index), False)
        fresh = np.flatnonzero(wanted & np.isnan(self.values))
        self.values[fresh] = evaluate_points(
            self.node, lattice_points(self.index.points(fresh), self.origin,
                                      self.spacing), backend=self.backend)
        self.band_evaluations += len(fresh)

    def at(self, i, j, k):
        """The values at corners ``(i, j, k)``, arrays of any one shape;
        corners not yet evaluated are evaluated now, and kept."""
        i, j, k = np.broadcast_arrays(np.asarray(i), np.asarray(j),
                                      np.asarray(k))
        shape = i.shape
        slot = self.index.slots(i.ravel(), j.ravel(), k.ravel())
        if len(slot) and ((slot < 0).any()
                          or np.isnan(self.values[slot]).any()):
            slot = self.add(i.ravel(), j.ravel(), k.ravel())
        return self.values[slot].reshape(shape)

    def crossings(self, axis):
        """The low corner of each edge along ``axis`` the surface crosses,
        as a tuple of index arrays in C order.

        Only edges with both ends evaluated are looked at: an edge with an
        end outside the band cannot cross, since that end lies in a block
        proved to have no surface within a cell of it.
        """
        held = np.flatnonzero(~np.isnan(self.values))
        ijk = list(self.index.points(held))
        low = ijk[axis] < self.shape[axis] - 1
        held = held[low]
        ijk = [c[low] for c in ijk]
        ijk[axis] = ijk[axis] + 1
        other = self.index.slots(*ijk)
        found = other >= 0
        other = np.where(found, other, 0)
        value = self.values[other]
        found &= ~np.isnan(value)
        crossing = found & ((self.values[held] < 0.0) != (value < 0.0))
        ijk[axis] = ijk[axis] - 1
        _, sy, sz = self.shape
        flat = np.sort((ijk[0][crossing] * sy + ijk[1][crossing]) * sz
                       + ijk[2][crossing])
        return np.unravel_index(flat, self.shape)

    def zeros(self):
        """The corners held whose value is exactly zero, as index arrays in
        C order."""
        held = np.flatnonzero(self.values == 0.0)
        ijk = self.index.points(held)
        _, sy, sz = self.shape
        flat = np.sort((ijk[0] * sy + ijk[1]) * sz + ijk[2])
        return np.unravel_index(flat, self.shape)

    def assign(self, ijk, values):
        """Overwrite the values at corners ``ijk``, which must be held."""
        self.values[self.index.slots(*ijk)] = values

    def quiet(self, axis, limit):
        """What :meth:`DenseLattice.quiet` returns, from the corners held.

        An edge with an end outside the band is never quiet: that end lies
        in a block proved to have no surface within a cell of it, so its
        value is at least ``limit`` (the Lipschitz bound times a cell)."""
        held = np.flatnonzero(~np.isnan(self.values))
        ijk = list(self.index.points(held))
        low = ijk[axis] < self.shape[axis] - 1
        held = held[low]
        ijk = [c[low] for c in ijk]
        ijk[axis] = ijk[axis] + 1
        other = self.index.slots(*ijk)
        ijk[axis] = ijk[axis] - 1
        found = other >= 0
        f1 = self.values[np.where(found, other, 0)]
        f0 = self.values[held]
        found &= ~np.isnan(f1)
        found &= (f0 < 0.0) == (f1 < 0.0)
        found &= np.abs(f0) + np.abs(f1) < limit
        _, sy, sz = self.shape
        flat = (ijk[0][found] * sy + ijk[1][found]) * sz + ijk[2][found]
        order = np.argsort(flat, kind="stable")
        return (np.unravel_index(flat[order], self.shape),
                f0[found][order], f1[found][order])
