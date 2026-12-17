"""Dual contouring: SDF node DAG to an indexed triangle mesh.

Design document §5.1 calls for dual contouring rather than marching cubes,
for one decisive reason: dual contouring places one vertex per surface cell
by solving for the point that best fits the surface planes crossing that
cell, so a box meshes with actual edges and corners instead of the stair-step
chamfer marching cubes produces.  It needs surface normals to do that, which
an SDF supplies for free from its gradient.

Three properties of this implementation are load-bearing.

**It is deterministic.**  yapCAD signs packages, and a preview that
regenerates differently run to run would churn package hashes.  Vertex order
is the C-order of the active-cell mask and triangle order follows the edge
axes in turn, so identical parameters give byte-identical output.  Nothing
here iterates a dict or a set.

**It is crack-free.**  Every surface-crossing grid edge emits exactly one
quad joining the vertices of the four cells around it, so the result is a
closed manifold whenever the sampled region encloses the surface.

**It bounds its own memory.**  The corner lattice is filled in chunks rather
than as one allocation, and chunks that provably cannot contain the surface
are skipped using the node's Lipschitz constant — the first place the Phase 1
bookkeeping pays for itself. A chunk whose centre satisfies
``|f| > L * (circumradius + margin)`` has no surface within ``margin`` of it;
with ``margin`` at least one cell diagonal, no edge touching that chunk can
cross, so filling it with the centre value is sign-correct and safe.

What this is not, yet: the octree here is uniform in *output* resolution.
Chunk pruning makes the work adaptive — empty space costs almost nothing —
but every emitted cell is the same size.  Genuinely adaptive output, with
variable leaf depth and QEF-error-driven collapse, needs the crack-patching
traversal of Ju et al. and is deferred; see the design document.
"""

import collections
import math
from collections import namedtuple

import numpy as np

from yapcad.geom import epsilon
from yapcad.geometry_utils import DEGENERATE_ASPECT, degenerate_faces
from yapcad.sdf.evaluate import (
    DEFAULT_BACKEND,
    evaluate,
    evaluate_batches,
    gradient,
    thread_count,
)
from yapcad.sdf.lattice import (BrickIndex, DenseLattice, edge_crossings,
                                evaluate_points, grow)
from yapcad.sdf.node import INF, SdfError, bounds_is_empty

#: The result of :func:`dual_contour`.
#:
#: ``vertices`` and ``normals`` are ``(V, 3)``; ``triangles`` is ``(T, 3)``
#: of vertex indices, wound counter-clockwise seen from outside the solid.
Mesh = namedtuple("Mesh", ("vertices", "normals", "triangles"))

#: Eigenvalues below this fraction of a cell's largest are treated as
#: unconstrained directions in the QEF solve (Ju et al.'s truncation).
QEF_TRUNCATION = 1e-2

#: With ``sampling="auto"``, lattices of more corners than this are sampled
#: by octree, into a sparse lattice; smaller ones in chunks, into a dense
#: one.  The mesh is the same either way.  A dense lattice costs about 12
#: bytes a corner while it is in use, so this is about 400 MB; below it,
#: chunks are as fast or faster with the compiled backend, and the band of
#: a small lattice is a large part of it anyway.
SPARSE_SAMPLING_CORNERS = 1 << 25

#: With ``adaptive``, the default number of times a cell may double, so the
#: largest leaf is 32 finest cells across.
ADAPTIVE_LEVELS = 5

#: With ``adaptive``, the default error a triangle may have where cells
#: merged, as a fraction of the finest cell: a twentieth, the simplifier's
#: own default (:data:`yapcad.sdf.simplify.DEFAULT_TOLERANCE_CELLS`).
#: Finished adaptive parts are simplified like uniform ones, and the
#: simplifier cannot bring a mesh closer to the field than it starts, so
#: this is what keeps them as close as a simplified uniform part.
ADAPTIVE_TOLERANCE = 0.05


# For an edge along axis ``a``, the four cells sharing it, in counter-
# clockwise order seen from ``+a``.  The perpendicular axes are taken as
# ``(a+1) % 3`` and ``(a+2) % 3`` to preserve handedness, and the cyclic
# order of the four quadrants around the edge is then always
# ``(0,-1), (0,0), (-1,0), (-1,-1)`` in those two axes.
_QUAD_CELL_OFFSETS = (
    ((0, 0, -1), (0, 0, 0), (0, -1, 0), (0, -1, -1)),   # x edges
    ((-1, 0, 0), (0, 0, 0), (0, 0, -1), (-1, 0, -1)),   # y edges
    ((0, -1, 0), (0, 0, 0), (-1, 0, 0), (-1, -1, 0)),   # z edges
)


def _resolve_region(node, bounds, resolution, padding, cell_mm=None):
    """Return ``(origin, spacing, counts)`` for a lattice of cubic cells.

    The cell comes either from ``resolution`` -- cells across the longest
    axis -- or straight from ``cell_mm``, which takes precedence.  Cells are
    kept cubic because the QEF solve weights all three axes equally;
    anisotropic cells would bias vertex placement.
    """
    region = node.bounds if bounds is None else bounds
    if bounds_is_empty(region):
        raise SdfError("dual_contour: the region to mesh is empty")
    lo, hi = region
    for i in range(3):
        if lo[i] in (INF, -INF) or hi[i] in (INF, -INF):
            raise SdfError(
                "dual_contour: this field is unbounded; supply explicit "
                "bounds (intersect it with a solid, or pass bounds=)"
            )
    lo = np.asarray(lo, dtype=float)
    hi = np.asarray(hi, dtype=float)
    extent = hi - lo
    if not np.all(extent >= 0.0):
        raise SdfError("dual_contour: bounds are inverted")

    longest = float(np.max(extent))
    if longest <= 0.0:
        raise SdfError("dual_contour: the region to mesh has no extent")
    if cell_mm is None:
        resolution = int(resolution)
        if resolution < 2:
            raise SdfError("dual_contour: resolution must be at least 2")
        spacing = longest / resolution
    else:
        spacing = float(cell_mm)
        if not math.isfinite(spacing) or spacing <= 0.0:
            raise SdfError(
                "dual_contour: cell_mm must be positive and finite"
            )

    # Pad outward so the surface never sits exactly on the lattice boundary,
    # where a cell would be clipped and the mesh left open.
    pad = 2.0 * spacing if padding is None else float(padding)
    if pad < 0.0:
        raise SdfError("dual_contour: padding must be non-negative")

    counts = np.maximum(
        np.ceil((extent + 2.0 * pad) / spacing).astype(int), 2
    )
    # Recentre so the padded lattice straddles the region symmetrically.
    origin = 0.5 * (lo + hi) - 0.5 * counts * spacing
    return origin, spacing, tuple(int(c) for c in counts)


def _chunk_spans(n, size):
    """Split ``range(n)`` into contiguous spans of at most ``size``."""
    return [(start, min(start + size, n)) for start in range(0, n, size)]


def sample_corners(node, origin, spacing, counts, chunk=32, prune=True,
                   backend=DEFAULT_BACKEND):
    """Fill the ``(nx+1, ny+1, nz+1)`` corner lattice with field values.

    Evaluates in chunks so that peak memory stays proportional to the chunk
    rather than to the whole lattice, and skips chunks the Lipschitz bound
    proves the surface cannot reach.
    """
    shape = tuple(c + 1 for c in counts)
    values = np.empty(shape, dtype=float)

    spans = [_chunk_spans(shape[a], max(int(chunk), 2)) for a in range(3)]
    blocks = [
        (sx, sy, sz) for sx in spans[0] for sy in spans[1] for sz in spans[2]
    ]

    # A chunk is safe to skip only if no edge *touching* it can cross, so the
    # margin has to cover one cell beyond the chunk in every direction.
    margin = spacing * math.sqrt(3.0) * 2.0
    lipschitz = node.lipschitz

    if prune:
        centres = np.empty((len(blocks), 3), dtype=float)
        radii = np.empty(len(blocks), dtype=float)
        for n, (sx, sy, sz) in enumerate(blocks):
            starts = np.array([sx[0], sy[0], sz[0]], dtype=float)
            stops = np.array([sx[1] - 1, sy[1] - 1, sz[1] - 1], dtype=float)
            low = origin + starts * spacing
            high = origin + stops * spacing
            centres[n] = 0.5 * (low + high)
            radii[n] = 0.5 * float(np.linalg.norm(high - low))
        centre_values = evaluate(node, centres, backend=backend)
        far = np.abs(centre_values) > lipschitz * (radii + margin)
    else:
        centre_values = None
        far = np.zeros(len(blocks), dtype=bool)

    def corners(block):
        axes = [
            origin[a] + np.arange(span[0], span[1], dtype=float) * spacing
            for a, span in enumerate(block)
        ]
        grid = np.meshgrid(*axes, indexing="ij")
        return np.stack([g.ravel() for g in grid], axis=1)

    near = []
    for n, (sx, sy, sz) in enumerate(blocks):
        if far[n]:
            # Sign-correct by construction: no surface within `margin`, so
            # the field cannot change sign anywhere in this chunk.
            values[slice(*sx), slice(*sy), slice(*sz)] = centre_values[n]
        else:
            near.append(n)

    # The chunks that may hold surface are independent of one another, so
    # they are evaluated across threads -- a wave of them at a time, which
    # keeps peak memory proportional to a few chunks rather than to all.
    wave = max(1, 2 * thread_count())
    for start in range(0, len(near), wave):
        group = [blocks[n] for n in near[start:start + wave]]
        sampled = evaluate_batches(node, [corners(block) for block in group],
                                   backend=backend)
        for (sx, sy, sz), block_values in zip(group, sampled):
            values[slice(*sx), slice(*sy), slice(*sz)] = block_values.reshape(
                tuple(s[1] - s[0] for s in (sx, sy, sz)))
    return values


#: Sign-changing edges of a dense lattice (kept here for its callers).
_edge_crossings = edge_crossings


def _crossing_points(lattice, axis, idx, origin, spacing, node=None,
                     backend=DEFAULT_BACKEND):
    """Linear-interpolated surface crossings on the given edges.

    Along one cell of an exact distance field the function is very nearly
    linear, so plain interpolation is accurate and — unlike a bisection loop
    with a tolerance — exactly reproducible.  An edge with an end
    :func:`_settle_zeros` settled inside is the exception: that end's value
    is not a distance, so its crossing is bisected for instead, a fixed
    number of steps, given ``node``.
    """
    f0 = lattice.at(*idx)
    upper = list(idx)
    upper[axis] = upper[axis] + 1
    f1 = lattice.at(*upper)

    denom = f0 - f1
    # A sign change guarantees f0 != f1, but guard the division anyway so a
    # denormal cannot produce a nan that silently corrupts the mesh.
    t = np.where(np.abs(denom) > 0.0, f0 / np.where(denom == 0.0, 1.0, denom),
                 0.5)
    t = np.clip(t, 0.0, 1.0)

    base = np.stack(idx, axis=1).astype(float)
    points = origin + base * spacing
    if node is not None:
        settled = (f0 == _SETTLED) | (f1 == _SETTLED)
        if settled.any():
            t[settled] = _bisect_crossings(
                node, points[settled], axis, f0[settled] < 0.0, spacing,
                backend)
    points[:, axis] += t * spacing
    return points


#: Bisection steps for a crossing on an edge with a settled end: enough to
#: reach the last bit of a double, so a crossing on a face lands on it.
_BISECTIONS = 54


def _bisect_crossings(node, starts, axis, start_inside, spacing, backend):
    """Where, as a fraction of the cell from ``starts`` along ``axis``, each
    edge goes from inside to outside, by the test :func:`_settle_zeros`
    uses: below zero, or exactly zero with material either side.

    The answer is the end of the final bracket on the outside: a point on
    the surface itself tests outside, so that end is the surface wherever
    the surface is a representable point."""
    lo = np.zeros(len(starts))
    hi = np.ones(len(starts))
    for _ in range(_BISECTIONS):
        mid = 0.5 * (lo + hi)
        points = starts.copy()
        points[:, axis] += mid * spacing
        same = _inside(node, points, spacing, backend) == start_inside
        lo = np.where(same, mid, lo)
        hi = np.where(same, hi, mid)
    return np.where(start_inside, hi, lo)


def _incident_cells(idx, offset, counts):
    """Cell indices adjacent to edges ``idx`` at ``offset``, and a validity
    mask for those that fall inside the lattice."""
    ci = idx[0] + offset[0]
    cj = idx[1] + offset[1]
    ck = idx[2] + offset[2]
    ok = (
        (ci >= 0) & (ci < counts[0])
        & (cj >= 0) & (cj < counts[1])
        & (ck >= 0) & (ck < counts[2])
    )
    return ci, cj, ck, ok


def _edge_normals(node, points, axis, eps, backend):
    """Unit surface normals at the crossings, from the field gradient.

    Where the gradient vanishes — a crossing that lands on the medial axis —
    fall back to the edge direction, which is at least a plane the surface
    genuinely crosses and keeps the QEF matrix non-singular.
    """
    grad = gradient(node, points, eps=eps, backend=backend)
    lengths = np.linalg.norm(grad, axis=1)
    usable = lengths > 0.0
    normals = np.zeros_like(grad)
    normals[usable] = grad[usable] / lengths[usable, None]
    if not np.all(usable):
        fallback = np.zeros(3)
        fallback[axis] = 1.0
        normals[~usable] = fallback
    return normals


# ---------------------------------------------------------------------------
# Manifold dual contouring: one vertex per surface component of a cell
# ---------------------------------------------------------------------------
#
# Plain dual contouring places one vertex per cell.  Where the surface
# passes through a cell twice -- a thin wall, or the thin wedge of material
# near any acute edge, such as a helical gear's tooth tip -- that one vertex
# serves two sheets and the mesh comes out non-manifold, at any resolution.
# Following Schaefer, Ju and Warren's Manifold Dual Contouring, each cell
# instead gets a vertex per connected component of the surface within it.
#
# A cell's sign configuration fixes those components.  Two crossing edges of
# the cell belong to one component when they bound one surface segment on a
# face the cell shares: a face with two crossings has one segment joining
# them; a face with four -- inside corners on a diagonal -- has two, each
# cutting off one inside corner.  That rule depends only on the face, so the
# two cells sharing a face always agree, which is what keeps the result
# manifold.  A cell with a single component gets exactly the vertex plain
# dual contouring would give it.

#: Local cell edges as (axis, u, v): u and v are the edge's offsets along the
#: axes (axis + 1) % 3 and (axis + 2) % 3.  Index = axis * 4 + u * 2 + v.
_CELL_EDGES = [(a, u, v) for a in range(3) for u in (0, 1) for v in (0, 1)]


def _edge_corners(edge):
    """The two corners of a local edge, as (x, y, z) offsets."""
    a, u, v = edge
    ends = []
    for t in (0, 1):
        c = [0, 0, 0]
        c[a] = t
        c[(a + 1) % 3] = u
        c[(a + 2) % 3] = v
        ends.append(tuple(c))
    return ends


def _corner_bit(c):
    return c[0] | (c[1] << 1) | (c[2] << 2)


def _component_table():
    """For each of the 256 sign configurations, the component of each of
    the 12 cell edges (-1 where the edge has no crossing), and the count."""
    edge_ends = [_edge_corners(e) for e in _CELL_EDGES]
    table = np.full((256, 12), -1, dtype=np.int64)
    count = np.zeros(256, dtype=np.int64)
    for config in range(256):
        def inside(c):
            return bool((config >> _corner_bit(c)) & 1)
        crossing = [inside(a) != inside(b) for a, b in edge_ends]
        parent = list(range(12))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for normal in range(3):
            for side in (0, 1):
                on_face = [e for e, ends in enumerate(edge_ends)
                           if _CELL_EDGES[e][0] != normal
                           and ends[0][normal] == side and crossing[e]]
                if len(on_face) == 2:
                    a, b = on_face
                    parent[find(a)] = find(b)
                elif len(on_face) == 4:
                    # Pair the two edges around each inside corner.
                    corners = {c for e in on_face for c in edge_ends[e]}
                    for c in sorted(corners):
                        if not inside(c):
                            continue
                        pair = [e for e in on_face if c in edge_ends[e]]
                        parent[find(pair[0])] = find(pair[1])
        roots = {}
        for e in range(12):
            if crossing[e]:
                root = find(e)
                table[config, e] = roots.setdefault(root, len(roots))
        count[config] = len(roots)
    return table, count


_COMPONENT, _COMPONENT_COUNT = _component_table()


def _cell_configs(lattice, cells):
    """Sign configuration (bit per corner, set when inside) of each cell."""
    ci, cj, ck = cells
    bits = np.arange(8)
    inside = lattice.at(ci[None, :] + (bits & 1)[:, None],
                        cj[None, :] + ((bits >> 1) & 1)[:, None],
                        ck[None, :] + ((bits >> 2) & 1)[:, None]) < 0.0
    config = np.zeros(ci.size, dtype=np.int64)
    for c in range(8):
        config |= inside[c].astype(np.int64) << c
    return config


def _local_edge(axis, offset):
    """Local index, within an incident cell, of a grid edge along ``axis``
    reached from that cell at ``offset`` (each component 0 or -1)."""
    u = -offset[(axis + 1) % 3]
    v = -offset[(axis + 2) % 3]
    return axis * 4 + u * 2 + v


def proves_empty(node, resolution=64, bounds=None, padding=None, chunk=32,
                 backend=DEFAULT_BACKEND, cell_mm=None):
    """True when this lattice *proves* that nothing in the region is inside
    ``node``, so an empty mesh of it is the right answer and not a miss.

    It is the chunk-pruning argument applied to the whole lattice: a field
    that never changes faster than its Lipschitz constant ``L`` cannot fall
    to zero within ``r`` of a sample whose value exceeds ``L * r``, so if
    every corner sample does, with ``r`` the half-diagonal of a cell, there
    is no interior anywhere between the samples either.

    ``False`` means *not proved*, not *occupied*: the surface may be there
    and too thin to show on this lattice, which is exactly the case
    :func:`yapcad.sdf.to_solid` responds to by meshing finer.

    Pruning is off here on purpose.  A pruned chunk is filled with its
    centre value, which can read higher than the values it stands for, and
    this proof needs a true minimum.
    """
    lipschitz = node.lipschitz
    if not math.isfinite(lipschitz) or lipschitz <= 0.0:
        return False
    origin, spacing, counts = _resolve_region(node, bounds, resolution,
                                              padding, cell_mm)
    values = sample_corners(node, origin, spacing, counts, chunk=chunk,
                            prune=False, backend=backend)
    return float(values.min()) > lipschitz * 0.5 * math.sqrt(3.0) * spacing


def solve_qef(ata, atb, mass, tally):
    """Solve each cell's quadratic error function.

    ``ata`` is ``(n, 9)``, ``atb`` and ``mass`` ``(n, 3)``, ``tally``
    ``(n,)``.  Returns ``(centre, vertex)``: the mass point of each cell's
    crossings, and the point minimising its QEF.

    It is solved about the mass point, using a pseudo-inverse with
    singular-value truncation rather than uniform damping.  ATA is
    symmetric positive semi-definite, and its rank is the number of
    directions the surface actually constrains: one inside a flat cell,
    two along an edge, three at a corner.  Keeping only the
    well-conditioned directions solves exactly for those and leaves the
    vertex at the mass point along the rest.  Uniform Tikhonov damping
    instead lets an ill-conditioned flat cell slide its vertex far along
    the surface, which is what drives vertices out of their cells and
    produces coincident points where two neighbours both clamp to the
    corner they share.
    """
    matrices = ata.reshape(-1, 3, 3)
    centre = mass / tally[:, None]
    residual = atb - np.einsum("nij,nj->ni", matrices, centre)

    evals, evecs = np.linalg.eigh(matrices)
    largest = evals[:, 2:3]
    keep = evals > QEF_TRUNCATION * largest
    usable = keep & (evals > 0.0)
    inverted = np.where(
        usable, 1.0 / np.where(evals > 0.0, evals, 1.0), 0.0
    )
    projected = np.einsum("nik,ni->nk", evecs, residual) * inverted
    vertices = centre + np.einsum("nik,nk->ni", evecs, projected)
    # A cell with no usable direction keeps its mass point.
    vertices = np.where(largest > 0.0, vertices, centre)
    return centre, vertices


def _adaptive_counts(counts, levels):
    """Extend the lattice on its far side to whole leaves of the largest
    size, so that the surface near that side can merge as far as anywhere
    else; and keep the largest leaf to a quarter of the longest axis, so a
    small part does not grow a lattice several times its own size.

    The origin does not move, so the finest lattice points are the uniform
    mesher's."""
    longest = max(counts)
    levels = max(0, min(int(levels), int(math.floor(math.log2(
        max(longest / 4.0, 1.0))))))
    leaf = 1 << levels
    return tuple(-(-int(c) // leaf) * leaf for c in counts), levels


def dual_contour(node, resolution=64, bounds=None, padding=None,
                 chunk=32, prune=True, backend=DEFAULT_BACKEND,
                 cell_mm=None, sampling="auto", adaptive=False,
                 levels=ADAPTIVE_LEVELS, tolerance=ADAPTIVE_TOLERANCE,
                 balance=True, diagnostics=None):
    """Mesh the surface of ``node`` by dual contouring.

    :param resolution: cells across the longest axis of the region.
    :param bounds: region to mesh; defaults to the node's own bounds, which
        must then be finite.
    :param padding: outward margin; defaults to two cells, so the surface
        never lands on the lattice boundary.
    :param chunk: corner-lattice chunk edge, trading memory for call count.
    :param prune: use the Lipschitz bound to skip empty chunks.
    :param cell_mm: the cell size to mesh at, in model units, instead of
        deriving one from ``resolution``.
    :param sampling: how the corner lattice is filled.  ``"chunks"`` samples
        every corner of each ``chunk``-sized block the surface may reach,
        into a dense lattice.  ``"octree"`` subdivides further and samples
        only corners within about a cell of the surface
        (:mod:`yapcad.sdf.octree`), and keeps only those
        (:class:`yapcad.sdf.lattice.SparseLattice`), so memory follows the
        surface rather than the bounding box.  ``"auto"``, the default, is
        ``"octree"`` for a lattice of more than
        :data:`SPARSE_SAMPLING_CORNERS` corners and ``"chunks"`` otherwise.
        The mesh is identical, byte for byte, whichever is used.
        ``prune=False`` samples every corner, densely, either way.
    :param adaptive: merge cells upward after sampling, where the merge
        keeps the surface's topology and stays within ``tolerance``
        (:func:`yapcad.sdf.octree.merge_cells`).  The finest cell is still
        the one ``resolution`` or ``cell_mm`` sets, so the adaptive mesh
        finds what the uniform one finds, with fewer triangles.
    :param levels: with ``adaptive``, how many times a cell may double:
        the largest leaf is ``2 ** levels`` finest cells across.
    :param tolerance: with ``adaptive``, how far the mesh may stray from
        the surface where cells merged, as a fraction of the finest cell.
        A merge is tried when the root-mean-square distance from its vertex
        to the surface planes it gathers is within it, and kept when no
        triangle it touches has ``|f|`` above it anywhere across it --
        what :func:`yapcad.sdf.simplify_mesh` calls its tolerance.  A
        triangle across a sharp edge, which dual contouring rounds at any
        cell size, is not held to it.
    :param balance: with ``adaptive``, refuse merges that leave a leaf more
        than one level coarser than a neighbour, which keeps triangles from
        fanning out where leaf sizes change.
    :param diagnostics: a dict to fill with what the lattice missed, or
        ``None``.  It gains ``"missed"``, a
        :class:`yapcad.sdf.thin.Missed`: the walls and gaps thinner than a
        cell that passed between lattice corners, which leave a mesh that
        is closed and manifold but has holes in a thin wall, a thin tube in
        pieces, or two parts fused across a narrow clearance.  Looking
        costs a few field evaluations per edge near the surface; the mesh
        is the same either way.
    :returns: a :class:`Mesh`.

    An empty :class:`Mesh` means the lattice found no surface, which is
    either empty space or a part thinner than a cell; :func:`proves_empty`
    is the test that tells those apart, and
    :func:`yapcad.sdf.to_solid` uses it to decide whether to mesh finer.

    The result is deterministic: identical arguments give identical arrays.
    """
    if adaptive:
        levels = int(levels)
        tolerance = float(tolerance)
        if levels < 0:
            raise SdfError("dual_contour: levels must be non-negative")
        if not (math.isfinite(tolerance) and tolerance >= 0.0):
            raise SdfError(
                "dual_contour: tolerance must be non-negative and finite")
    if sampling not in ("auto", "chunks", "octree"):
        raise SdfError(
            f"dual_contour: sampling must be 'auto', 'chunks' or 'octree', "
            f"got {sampling!r}")
    origin, spacing, counts = _resolve_region(node, bounds, resolution,
                                              padding, cell_mm)
    if adaptive:
        counts, levels = _adaptive_counts(counts, levels)
    if sampling == "auto":
        corners = math.prod(int(c) + 1 for c in counts)
        sampling = "octree" if corners > SPARSE_SAMPLING_CORNERS else "chunks"
    if prune and sampling == "octree":
        from yapcad.sdf.octree import sample_band
        lattice = sample_band(node, origin, spacing, counts, backend=backend)
    else:
        lattice = DenseLattice(sample_corners(
            node, origin, spacing, counts, chunk=chunk, prune=prune,
            backend=backend))

    _settle_zeros(node, lattice, origin, spacing, backend)
    if diagnostics is not None:
        from yapcad.sdf.thin import missed_features
        diagnostics["missed"] = missed_features(node, lattice, origin,
                                                spacing, backend)

    edge_idx = [lattice.crossings(axis) for axis in range(3)]

    # Which cells the surface passes through, held in bricks so that
    # nothing the size of the cell lattice is allocated, and numbered in
    # the C order of the cell lattice.
    cell_slots = BrickIndex(counts)
    flagged = np.zeros(0, dtype=bool)
    for axis in range(3):
        for offset in _QUAD_CELL_OFFSETS[axis]:
            ci, cj, ck, ok = _incident_cells(edge_idx[axis], offset, counts)
            slot = cell_slots.slots(ci[ok], cj[ok], ck[ok],
                                    allocate=True)
            flagged = grow(flagged, len(cell_slots), False)
            flagged[slot] = True
    flagged = np.flatnonzero(flagged)
    _, cy, cz = (int(c) for c in counts)
    where = cell_slots.points(flagged)
    order = np.argsort((where[0] * cy + where[1]) * cz + where[2])
    active_idx = tuple(w[order] for w in where)
    n_active = int(order.size)
    # The rank, in that order, of the active cell in each slot.
    cell_rank = np.full(len(cell_slots), -1, dtype=np.int64)
    cell_rank[flagged[order]] = np.arange(n_active, dtype=np.int64)
    if n_active == 0:
        empty = np.zeros((0, 3), dtype=float)
        return Mesh(empty, empty, np.zeros((0, 3), dtype=np.int64))

    # C-order of the mask, then component order within a cell, so vertex
    # numbering is reproducible.  A cell holds one vertex per surface
    # component; almost every cell has exactly one.
    config = _cell_configs(lattice, active_idx)
    components = _COMPONENT_COUNT[config]
    first_vertex = np.concatenate([[0], np.cumsum(components)[:-1]])
    n_vertices = int(components.sum())
    cell_of_vertex = np.repeat(np.arange(n_active), components)

    def vertex_of(ci, cj, ck, axis, offset):
        """The vertex, in cells (ci, cj, ck), of the component containing
        the grid edge they reach at ``offset``.  Every cell asked about is
        active: it is incident to a crossing edge."""
        cell = cell_rank[cell_slots.slots(ci, cj, ck)]
        local = _local_edge(axis, offset)
        comp = _COMPONENT[config[cell], local]
        return first_vertex[cell] + comp

    ata = np.zeros((n_vertices, 9), dtype=float)
    atb = np.zeros((n_vertices, 3), dtype=float)
    mass = np.zeros((n_vertices, 3), dtype=float)
    tally = np.zeros(n_vertices, dtype=float)
    normal_sum = np.zeros((n_vertices, 3), dtype=float)
    if adaptive:
        # The error test needs the constant term of each QEF, and summing
        # it in absolute coordinates would cancel badly away from the
        # origin, so these are taken about the lattice origin instead.
        atb_rel = np.zeros((n_vertices, 3), dtype=float)
        btb_rel = np.zeros(n_vertices, dtype=float)

    eps = 1e-4 * spacing
    crossing_points = []
    for axis in range(3):
        idx = edge_idx[axis]
        if idx[0].size == 0:
            crossing_points.append(None)
            continue
        pts = _crossing_points(lattice, axis, idx, origin, spacing, node,
                               backend)
        nrm = _edge_normals(node, pts, axis, eps, backend)
        crossing_points.append(pts)

        outer = (nrm[:, :, None] * nrm[:, None, :]).reshape(-1, 9)
        plane_d = np.sum(nrm * pts, axis=1)
        nb = nrm * plane_d[:, None]
        if adaptive:
            rel_d = np.sum(nrm * (pts - origin), axis=1)
            nb_rel = nrm * rel_d[:, None]
            dd_rel = rel_d * rel_d

        for offset in _QUAD_CELL_OFFSETS[axis]:
            ci, cj, ck, ok = _incident_cells(idx, offset, counts)
            cells = vertex_of(ci[ok], cj[ok], ck[ok], axis, offset)
            for comp in range(9):
                ata[:, comp] += np.bincount(
                    cells, weights=outer[ok, comp], minlength=n_vertices
                )
            for comp in range(3):
                atb[:, comp] += np.bincount(
                    cells, weights=nb[ok, comp], minlength=n_vertices
                )
                mass[:, comp] += np.bincount(
                    cells, weights=pts[ok, comp], minlength=n_vertices
                )
                normal_sum[:, comp] += np.bincount(
                    cells, weights=nrm[ok, comp], minlength=n_vertices
                )
            tally += np.bincount(cells, minlength=n_vertices)
            if adaptive:
                for comp in range(3):
                    atb_rel[:, comp] += np.bincount(
                        cells, weights=nb_rel[ok, comp],
                        minlength=n_vertices)
                btb_rel += np.bincount(cells, weights=dd_rel[ok],
                                       minlength=n_vertices)

    centre, vertices = solve_qef(ata, atb, mass, tally)

    # Keep each vertex in its own cell; an unclamped QEF can place a vertex
    # far outside on a nearly-degenerate configuration and tangle the mesh.
    cell_lo = origin + np.stack(active_idx, axis=1).astype(float)[
        cell_of_vertex] * spacing
    vertices = np.clip(vertices, cell_lo, cell_lo + spacing)

    if not adaptive:
        triangles = _emit_triangles(lattice, edge_idx, vertex_of, counts,
                                    vertices)
        vertices, triangles, kept = _weld_coincident(
            vertices, triangles, cell_lo, centre, spacing)
        vertices, triangles, kept = _repair_degenerate(
            vertices, triangles, kept, _SHORT_EDGE * spacing)
        vertices, triangles, kept = _split_pinched(
            vertices, triangles, kept, spacing)
        normals = _vertex_normals(node, vertices, normal_sum[kept], eps,
                                  backend)
        return Mesh(vertices, normals, triangles)

    from yapcad.sdf.octree import merge_cells
    cell_ijk = np.stack(active_idx, axis=1)[cell_of_vertex]
    simple = components[cell_of_vertex] == 1
    quads = _emit_quads(lattice, edge_idx, vertex_of, counts)
    # A merge can still leave a defect the uniform mesh does not have --
    # most often a fan of zero-area triangles where a merged vertex lands
    # on a sharp edge its finer neighbours also lie on -- or a triangle
    # that strays further from the surface than ``tolerance``: the merge
    # test bounds each vertex's distance to its planes, not the chord a
    # triangle cuts between vertices across a curve.  Each pass splits the
    # merged leaves that touch either back into their children and merges
    # again, so it ends, at worst, at the uniform mesh.
    cap = np.full(n_vertices, levels, dtype=np.int64)
    for _ in range(levels + 1):
        leaves = merge_cells(
            lattice, origin, spacing, counts, cell_ijk, simple, vertices,
            ata, atb_rel, btb_rel, mass, tally, levels=levels,
            tolerance=tolerance * spacing, balance=balance, cap=cap)
        mesh, kept = _assemble_leaves(node, leaves, quads, normal_sum, eps,
                                      backend, _SHORT_EDGE * spacing)
        bad = np.union1d(kept[_defect_vertices(mesh)],
                         kept[_strayed_vertices(node, mesh, tolerance
                                                * spacing, spacing,
                                                backend,
                                                leaves.level[kept])])
        bad = bad[leaves.level[bad] > 0]
        if bad.size == 0:
            break
        undo = np.isin(leaves.leaf_of, bad)
        cap[undo] = np.minimum(cap[undo],
                               leaves.level[leaves.leaf_of[undo]] - 1)
    # Pinched vertices are parted once, on the mesh the loop settled on;
    # unmerging does not change them.
    vertices, triangles, source = _split_pinched(
        mesh.vertices, mesh.triangles, np.arange(len(mesh.vertices)),
        leaves.size[kept])
    return Mesh(vertices, mesh.normals[source], triangles)


#: A corner settled inside by :func:`_settle_zeros` gets this value: below
#: zero, so inside, and small enough that a crossing interpolated from it
#: lands on the corner.
_SETTLED = -np.finfo(float).tiny


def _settle_zeros(node, lattice, origin, spacing, backend):
    """Count a corner where the field is exactly zero as inside when there
    is material either side of it along an axis.

    A zero is read as outside, which is right on a surface.  But where two
    unioned parts share a face -- a fin standing on a plate -- the union of
    their exact distances is zero across the whole face, and a lattice
    plane landing on it reads it as a sheet of outside between the parts:
    dual contouring meshes a zero-thickness wall there, which parts them.
    Such a corner has material a hair away on both sides, along the axis
    across the face, where a corner on a real surface has it on one side
    only.  Testing a millionth of a cell either way tells them apart.
    """
    ijk = lattice.zeros()
    if ijk[0].size == 0:
        return
    points = origin + np.stack(ijk, axis=1).astype(float) * spacing
    inside = _sandwiched(node, points, spacing, backend)
    if inside.any():
        lattice.assign(tuple(i[inside] for i in ijk), _SETTLED)


def _sandwiched(node, points, spacing, backend):
    """Whether the field is below zero a millionth of a cell either side of
    each point along some axis."""
    step = 1e-6 * spacing
    inside = np.zeros(len(points), dtype=bool)
    for axis in range(3):
        offset = np.zeros(3)
        offset[axis] = step
        ahead = evaluate_points(node, points + offset, backend=backend)
        behind = evaluate_points(node, points - offset, backend=backend)
        inside |= (ahead < 0.0) & (behind < 0.0)
    return inside


def _inside(node, points, spacing, backend):
    """Inside as a settled lattice reads it: below zero, or exactly zero
    with material either side."""
    f = evaluate_points(node, points, backend=backend)
    inside = f < 0.0
    zero = f == 0.0
    if zero.any():
        inside[zero] = _sandwiched(node, points[zero], spacing, backend)
    return inside


def _assemble_leaves(node, leaves, quads, normal_sum, eps, backend,
                     floor=0.0):
    """Mesh the leaves: the finest quads with their corners mapped to
    leaves, collapsed, split, welded and flipped as the uniform mesh is,
    with edges shorter than ``floor`` collapsed.
    Returns the mesh and, per vertex, the leaf it came from."""
    quads = [None if q is None else leaves.leaf_of[q] for q in quads]
    triangles = _emit_triangles_from_quads(quads, leaves.vertices)
    k = len(leaves.vertices)
    leaf_normals = np.stack(
        [np.bincount(leaves.leaf_of, weights=normal_sum[:, c], minlength=k)
         for c in range(3)], axis=1)
    vertices, triangles, kept = _weld_coincident(
        leaves.vertices, triangles, leaves.cell_lo, leaves.centre,
        leaves.size[:, None])
    vertices, triangles, kept = _repair_degenerate(vertices, triangles, kept,
                                                   floor)
    normals = _vertex_normals(node, vertices, leaf_normals[kept], eps,
                              backend)
    return Mesh(vertices, normals, triangles), kept


def _defect_vertices(mesh):
    """Indices of the vertices on any defect :func:`manifold_defects`
    counts."""
    triangles = np.asarray(mesh.triangles)
    if triangles.size == 0:
        return np.zeros(0, dtype=np.int64)
    edges = np.sort(np.concatenate([
        triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]
    ]), axis=1)
    uniq, counts = np.unique(edges, axis=0, return_counts=True)
    found = [uniq[counts != 2].ravel(),
             triangles[degenerate_faces(np.asarray(mesh.vertices),
                                        triangles)].ravel()]
    keys = np.round(np.asarray(mesh.vertices) / epsilon).astype(np.int64)
    _, inverse, at = np.unique(keys, axis=0, return_inverse=True,
                               return_counts=True)
    found.append(np.nonzero(at[inverse.ravel()] > 1)[0])
    # Pinched vertices are not looked for: unmerging does not part them,
    # and _split_pinched parts every one in the finished mesh.
    return np.unique(np.concatenate(found)).astype(np.int64)



#: With ``adaptive``, a triangle whose vertex normals spread wider than this
#: (the cosine of 45 degrees), and whose leaves are all at most
#: :data:`_SHARP_EDGE_LEVEL`, straddles a sharp edge.  Dual contouring
#: rounds a sharp edge at every cell size, so such a triangle is not held to
#: ``tolerance``: splitting its leaves to the finest cell would cost cells
#: all along the edge (a gear's every tooth) and leave the error where the
#: uniform mesh has it.  Spread alone does not tell an edge from a tight
#: curve -- a large triangle on a small torus spans as wide an angle -- but
#: a curve's chord shrinks with the leaves, so a large triangle is always
#: held to it.
_SHARP_EDGE_COSINE = 0.7
_SHARP_EDGE_LEVEL = 1


def _strayed_vertices(node, mesh, limit, spacing, backend, level):
    """Indices of the vertices of any triangle whose ``|f|``, sampled
    across it as :func:`yapcad.sdf.simplify_mesh` samples it, exceeds
    ``limit``, unless it straddles a sharp edge.  ``level`` is each
    vertex's leaf level."""
    triangles = np.asarray(mesh.triangles)
    if triangles.size == 0:
        return np.zeros(0, dtype=np.int64)
    from yapcad.sdf.simplify import _max_error
    error = _max_error(node, np.asarray(mesh.vertices)[triangles], spacing,
                       backend=backend)
    n = np.asarray(mesh.normals)[triangles]
    spread = np.minimum.reduce([np.einsum("ij,ij->i", n[:, a], n[:, b])
                                for a, b in ((0, 1), (1, 2), (2, 0))])
    sharp = ((spread < _SHARP_EDGE_COSINE)
             & (np.asarray(level)[triangles].max(axis=1)
                <= _SHARP_EDGE_LEVEL))
    strayed = (error > limit) & ~sharp
    return np.unique(triangles[strayed]).astype(np.int64)


def _position_keys(vertices):
    """Vertex positions quantised the way :func:`yapcad.geom3d._point_to_key`
    quantises them, so a collision here is one ``issolidclosed`` would see."""
    return np.round(np.asarray(vertices) / epsilon).astype(np.int64)


def _weld_coincident(vertices, triangles, cell_lo, centre, spacing):
    """Merge vertices that share a position, or move them apart.

    Clamping each vertex to its closed cell lets two neighbouring cells put
    their vertices at the same point on the face, edge or corner they share.
    Two vertices at one position are a defect for every consumer that keys
    the mesh by position -- :func:`yapcad.geom3d.issolidclosed`, and any STL
    reader, which has nothing else to go on.

    First, a zero-thickness wall -- two sheets at the same positions with
    opposite windings, which a union of parts sharing a face produces -- is
    dropped.  Then, where the two vertices are joined by a mesh edge and collapsing that
    edge keeps the surface a manifold (the *link condition*: the only
    vertices they both neighbour are the two opposite that edge), they are
    merged and the two triangles on the edge, which have no area, are
    dropped.  Nothing moves, so the surface is exactly the one the QEF
    chose.

    Two vertices that share no triangle -- the two sides of the seam a
    dropped wall leaves -- are welded when every edge at the result is used
    once in each direction, which zips the seam closed.

    What cannot be merged -- two surface components of one cell that meet at
    a point -- is moved
    apart by one position quantum instead, as it always was.  Merging is
    what fixes #121: the 40 nm edges that nudge used to leave between
    neighbouring cells collapsed when the mesh was stored as float32.

    :returns: ``(vertices, triangles, kept)``, where ``kept`` indexes the
        surviving vertices in the input, so per-vertex arrays can follow.
    """
    n = len(vertices)
    keys = _position_keys(vertices)
    _, inverse, counts = np.unique(
        keys, axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.ravel()
    colliding = np.nonzero(counts[inverse] > 1)[0]
    if colliding.size == 0 or triangles.size == 0:
        return vertices, triangles, np.arange(n)

    tris = triangles.copy()
    alive = np.ones(len(tris), dtype=bool)
    is_colliding = np.zeros(n, dtype=bool)
    is_colliding[colliding] = True
    incident = {int(v): set() for v in colliding}
    for t in np.nonzero(is_colliding[tris].any(axis=1))[0]:
        for v in tris[t]:
            if is_colliding[v]:
                incident[int(v)].add(int(t))

    # A zero-thickness wall -- where two unioned parts share a face, the
    # union of their exact distances is 0 across it -- meshes as two sheets
    # at the same positions with opposite windings.  They enclose nothing,
    # so drop both.  This leaves the surface on either side open along the
    # same loop, which the zip below closes.
    canon = {}
    for t in np.nonzero(is_colliding[tris].all(axis=1))[0]:
        k = [tuple(keys[v]) for v in tris[t]]
        if len(set(k)) < 3:
            # Two corners at one point: a triangle the collapse below
            # removes, and one whose orientation a position key can't tell.
            continue
        i = k.index(min(k))
        canon.setdefault(tuple(k[i:] + k[:i]), []).append(int(t))
    for key, ts in canon.items():
        twins = canon.get((key[0], key[2], key[1]), [])
        if key < (key[0], key[2], key[1]):
            for t, u in zip(ts, twins):
                for x in (t, u):
                    alive[x] = False
                    for w in tris[x]:
                        incident[int(w)].discard(x)

    def neighbours(v):
        out = set()
        for t in incident[v]:
            out.update(int(x) for x in tris[t])
        out.discard(v)
        return out

    def collapse(u, v):
        """Merge ``v`` into ``u`` if the edge between them allows it."""
        shared = incident[u] & incident[v]
        if len(shared) != 2:
            return False
        opposite = set()
        for t in shared:
            opposite.update(int(x) for x in tris[t])
        opposite -= {u, v}
        if len(opposite) != 2 or neighbours(u) & neighbours(v) != opposite:
            return False
        for t in shared:
            alive[t] = False
            for w in tris[t]:
                if is_colliding[w] and int(w) not in (u, v):
                    incident[int(w)].discard(t)
        for t in incident[v] - shared:
            tris[t][tris[t] == v] = u
        incident[u] = (incident[u] | incident[v]) - shared
        incident[v] = set()
        return True

    def zip_weld(u, v):
        """Merge ``v`` into ``u`` -- two open boundaries at the same place --
        if no edge at ``u`` afterwards is used twice in one direction.

        Triangles that hold both have no area, since ``u`` and ``v`` share a
        position, and are dropped.  Where a face lies on a lattice plane
        and meets another part's edge there (#128), the pair can share two
        such slivers and also a third neighbour, which fails the link
        condition :func:`collapse` holds to; the slivers then fold back over
        the seam and leave it open however the pair is nudged, while
        merging the pair and dropping them closes it."""
        shared = incident[u] & incident[v]
        rest = (incident[u] | incident[v]) - shared
        directed = collections.Counter()
        for t in rest:
            tri = [u if int(x) == v else int(x) for x in tris[t]]
            for k in range(3):
                a, b = tri[k], tri[(k + 1) % 3]
                if u in (a, b):
                    directed[(a, b)] += 1
        if any(c > 1 for c in directed.values()):
            return False
        if shared and any((b, a) not in directed for a, b in directed):
            # Dropping triangles is only allowed when it seals the seam.
            return False
        faces = [frozenset(u if int(x) == v else int(x) for x in tris[t])
                 for t in rest]
        if len(set(faces)) != len(faces):
            return False
        for t in shared:
            alive[t] = False
            for w in tris[t]:
                if is_colliding[w] and int(w) not in (u, v):
                    incident[int(w)].discard(t)
        for t in incident[v] - shared:
            tris[t][tris[t] == v] = u
        incident[u] = rest
        incident[v] = set()
        return True

    removed = np.zeros(n, dtype=bool)
    stranded = []
    order = colliding[np.argsort(inverse[colliding], kind="stable")]
    groups = np.split(order, np.nonzero(np.diff(inverse[order]))[0] + 1)
    # Several cells can put a vertex on one lattice point -- a face that
    # lands on a lattice plane does it at every corner -- and a vertex may be
    # joined by an edge to only some of the others.  Merge pairs until
    # nothing more is allowed, in a fixed order for determinism.  Every
    # collapse, in every group, comes before any zip: a zip changes the
    # neighbourhoods a collapse elsewhere is judged on.
    pending = []
    for group in groups:
        # A vertex left with no triangle -- inside a dropped wall -- is
        # simply gone.
        survivors = []
        for x in (int(x) for x in group):
            if incident[x]:
                survivors.append(x)
            else:
                removed[x] = True
        pending.append(survivors)

    def merge_one(survivors, join):
        for a in range(len(survivors)):
            for b in range(a + 1, len(survivors)):
                u, v = survivors[a], survivors[b]
                if join(u, v):
                    removed[v] = True
                    survivors.pop(b)
                    return True
        return False

    for joins in ((collapse,), (zip_weld, collapse)):
        for survivors in pending:
            while len(survivors) > 1 and any(merge_one(survivors, join)
                                             for join in joins):
                pass
    for survivors in pending:
        if len(survivors) > 1:
            stranded.extend(survivors)

    vertices = vertices.copy()
    if stranded:
        # Moved only as far as one position quantum needs, so a face that
        # lands on a lattice plane keeps its exact position.  This distance
        # does not survive float32 far from the origin, which is why every
        # vertex that can be merged is merged instead: what reaches here is
        # rare -- two components of one cell that pinch at a point.
        s = np.asarray(stranded)
        size = spacing[s] if np.ndim(spacing) else spacing
        inset = np.minimum(4.0 * epsilon, 0.25 * size)
        # The inset separates neighbouring cells; it comes first, so that
        # clipping cannot undo the step below.  (Clipping after the step
        # once put both vertices of a pair at a cell corner on the same
        # inset point, leaving them coincident.)
        lo = cell_lo[s] + inset
        hi = cell_lo[s] + size - inset
        inside = np.clip(vertices[s], lo, hi)
        # Each vertex then steps away from the others of its group, along
        # the difference of their mass points, so the members of a group
        # move apart rather than in parallel.  A vertex whose mass point is
        # its group's mean steps towards its own mass point instead.
        group = inverse[s]
        _, member = np.unique(group, return_inverse=True)
        member = member.ravel()
        mean = np.stack([
            np.bincount(member, weights=centre[s][:, a])
            / np.bincount(member) for a in range(3)], axis=1)
        away = centre[s] - mean[member]
        toward = centre[s] - inside

        def unit(x):
            n = np.linalg.norm(x, axis=1, keepdims=True)
            return np.where(n > 0.0, x / np.where(n > 0.0, n, 1.0), 0.0), n

        away, a_len = unit(away)
        toward, _ = unit(toward)
        direction = np.where(a_len > 1e-12 * size, away, toward)
        # Half an inset keeps the vertex in its closed cell (it is an inset
        # inside on every axis) and moves a pair a whole inset apart.
        vertices[s] = inside + 0.5 * inset * direction

    kept = np.nonzero(~removed)[0]
    remap = np.full(n, -1, dtype=np.int64)
    remap[kept] = np.arange(kept.size)
    return vertices[kept], remap[tris[alive]], kept


def _vertex_normals(node, vertices, normal_sum, eps, backend):
    """Field gradient at each vertex, falling back to the accumulated
    edge normals where the gradient vanishes."""
    grad = gradient(node, vertices, eps=eps, backend=backend)
    lengths = np.linalg.norm(grad, axis=1)
    usable = lengths > 0.0
    normals = np.zeros_like(grad)
    normals[usable] = grad[usable] / lengths[usable, None]
    if not np.all(usable):
        spare = normal_sum[~usable]
        spare_len = np.linalg.norm(spare, axis=1)
        good = spare_len > 0.0
        replacement = np.tile(np.array([0.0, 0.0, 1.0]), (spare.shape[0], 1))
        replacement[good] = spare[good] / spare_len[good, None]
        normals[~usable] = replacement
    return normals


def _shape_quality(a, b, c):
    """Twice a triangle's area over its longest edge squared, per row:
    dimensionless, 0 for a degenerate triangle and about 0.87 at best."""
    cross = np.linalg.norm(np.cross(b - a, c - a), axis=1)
    longest = np.maximum.reduce([
        np.einsum("ij,ij->i", b - a, b - a),
        np.einsum("ij,ij->i", c - b, c - b),
        np.einsum("ij,ij->i", a - c, a - c),
    ])
    return np.where(longest > 0.0, cross / np.where(longest > 0.0, longest, 1.0), 0.0)


#: Shape quality below which a triangle has no meaningful normal.
_DEGENERATE = DEGENERATE_ASPECT


def _flip_degenerate(vertices, triangles, rounds=8):
    """Remove zero-area triangles by flipping their longest edge.

    A triangle whose vertices lie on one line -- four vertices of a quad
    clamped onto a lattice line along a sharp edge, where neither diagonal
    helps -- has a third vertex on its longest edge.  Flipping that edge
    with the triangle across it splits the neighbour at that vertex: two
    triangles covering exactly the neighbour's area, so the surface does not
    move and nothing folds.  A flip is skipped when the new edge already
    exists, and the pass repeats for chains of such triangles.
    """
    tris = np.asarray(triangles).copy()
    if tris.size == 0:
        return tris
    for _ in range(rounds):
        P = vertices[tris]
        quality = _shape_quality(P[:, 0], P[:, 1], P[:, 2])
        bad = np.nonzero(quality < _DEGENERATE)[0]
        if bad.size == 0:
            break
        edges = {}
        for t, (a, b, c) in enumerate(tris.tolist()):
            edges[(a, b)] = t
            edges[(b, c)] = t
            edges[(c, a)] = t
        done = set()
        flipped = 0
        for t in bad.tolist():
            if t in done:
                continue
            tri = tris[t].tolist()
            lengths = [np.sum((vertices[tri[(k + 1) % 3]] - vertices[tri[k]]) ** 2)
                       for k in range(3)]
            k = int(np.argmax(lengths))
            a, b, c = tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]
            t2 = edges.get((b, a))
            if t2 is None or t2 in done:
                continue
            other = tris[t2].tolist()
            d = other[(other.index(b) + 2) % 3]
            if d == c or (c, d) in edges or (d, c) in edges:
                continue
            new1, new2 = [a, d, c], [d, b, c]
            q = _shape_quality(vertices[[a, d]], vertices[[d, b]], vertices[[c, c]])
            if q.min() < _DEGENERATE:
                continue
            tris[t], tris[t2] = new1, new2
            for key in ((a, b), (b, c), (c, a), (b, a), (a, d), (d, b)):
                edges.pop(key, None)
            for e in ((a, d), (d, c), (c, a), (d, b), (b, c), (c, d)):
                edges[e] = t if e in ((a, d), (d, c), (c, a)) else t2
            done.update((t, t2))
            flipped += 1
        if not flipped:
            break
    return tris


class _EdgeCollapse:
    """Edge collapses on a triangle mesh, each made only where it is safe.

    Merging ``v`` into ``u`` drops the two triangles on the edge between
    them and moves ``v``'s other triangles to ``u``, which keeps its
    position.  It is made only where the result stays a manifold (the link
    condition: the only vertices both neighbour are the two opposite the
    edge), no triangle round the merged vertex turns over or becomes
    degenerate, and no triangle is duplicated.

    Incidence is kept only round ``involved``, the vertices that can take
    part.  ``tris[alive]`` is the mesh so far; ``removed`` flags the
    vertices merged away, which no live triangle references.
    """

    def __init__(self, vertices, tris, involved):
        self.vertices = vertices
        self.tris = tris
        self.alive = np.ones(len(tris), dtype=bool)
        self.removed = np.zeros(len(vertices), dtype=bool)
        self.incident = collections.defaultdict(set)
        touch = np.flatnonzero(np.isin(tris, involved).any(axis=1))
        for t in touch.tolist():
            for v in tris[t].tolist():
                self.incident[v].add(t)

    def quality(self, t):
        P = self.vertices[np.asarray(t)]
        return _shape_quality(P[:, 0], P[:, 1], P[:, 2])

    def normal(self, t):
        P = self.vertices[np.asarray(t)]
        return np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])

    def faces_of(self, v):
        return {t for t in self.incident[v] if self.alive[t]}

    def ring(self, v):
        out = set()
        for t in self.faces_of(v):
            out.update(self.tris[t].tolist())
        out.discard(v)
        return out

    def merge(self, u, v):
        """Merge ``v`` into ``u`` if that is safe; True if it was made."""
        tris, incident = self.tris, self.incident
        if v not in incident or u not in incident:
            return False
        shared = self.faces_of(u) & self.faces_of(v)
        if len(shared) != 2:
            return False
        opposite = set()
        for s in shared:
            opposite.update(tris[s].tolist())
        opposite -= {u, v}
        if len(opposite) != 2 or self.ring(u) & self.ring(v) != opposite:
            return False
        moved = sorted(self.faces_of(v) - shared)
        new = [[u if x == v else x for x in tris[m].tolist()]
               for m in moved]
        if new:
            if self.quality(new).min() < _DEGENERATE:
                return False
            if np.any(np.einsum("ij,ij->i", self.normal(new),
                                self.normal(tris[moved])) <= 0.0):
                return False
            keep = {frozenset(tris[f].tolist())
                    for f in self.faces_of(u) - shared}
            if any(frozenset(n) in keep for n in new) or \
                    len({frozenset(n) for n in new}) != len(new):
                return False
        for s in shared:
            self.alive[s] = False
        for m, n in zip(moved, new):
            tris[m] = n
            incident[u].add(m)
        incident[v] = set()
        self.removed[v] = True
        return True


def _collapse_degenerate(vertices, triangles):
    """Collapse what flipping left: a zero-area triangle whose flip would
    duplicate an edge that already exists.

    Its middle vertex lies on its longest edge, so merging it into the
    nearer end of that edge moves the surface by no more than that short
    edge.  The merge is the usual edge collapse, made only where it is safe
    (:class:`_EdgeCollapse`).

    Returns ``(triangles, removed)``: ``removed`` flags the vertices merged
    away, which no triangle references any more.
    """
    tris = np.asarray(triangles).copy()
    removed = np.zeros(len(vertices), dtype=bool)
    if tris.size == 0:
        return tris, removed
    P = vertices[tris]
    bad = np.flatnonzero(_shape_quality(P[:, 0], P[:, 1], P[:, 2])
                         < _DEGENERATE)
    if bad.size == 0:
        return tris, removed
    edit = _EdgeCollapse(vertices, tris, np.unique(tris[bad]))
    for t in bad.tolist():
        if not edit.alive[t] or edit.quality(tris[t:t + 1])[0] >= _DEGENERATE:
            continue
        tri = tris[t].tolist()
        lengths = [np.sum((vertices[tri[(k + 1) % 3]] - vertices[tri[k]])
                          ** 2) for k in range(3)]
        k = int(np.argmax(lengths))
        a, b, c = tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]
        ends = sorted((a, b), key=lambda u: np.sum((vertices[u]
                                                    - vertices[c]) ** 2))
        if any(edit.merge(u, c) for u in ends):
            continue
    return tris[edit.alive], edit.removed


#: An edge shorter than this fraction of a cell is collapsed: 1e-3 of a
#: cell, so the surface moves by no more than that.
_SHORT_EDGE = 1e-3


def _collapse_short(vertices, triangles, floor):
    """Collapse edges shorter than ``floor``.

    Two cells either side of a lattice plane can both clamp their vertices
    onto it a few micrometres apart -- next to a crease just outside the
    cell, such as the seam where two unioned parts meet (#143).  The
    triangles on that edge are not degenerate, but storing the mesh as
    float32 merges the two vertices once the part sits far enough from the
    origin, and the file is then not closed.  Collapsing the edge, where
    that is safe (:class:`_EdgeCollapse`), moves the surface by less than
    ``floor``.  An edge that cannot be collapsed is kept.

    Returns ``(triangles, removed)``, as :func:`_collapse_degenerate` does.
    """
    tris = np.asarray(triangles).copy()
    removed = np.zeros(len(vertices), dtype=bool)
    # A collapse can leave another short edge at the merged vertex, whose
    # neighbourhood the next round sees afresh.
    for _ in range(4):
        if tris.size == 0:
            break
        edges = np.concatenate(
            [tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
        length = np.linalg.norm(vertices[edges[:, 0]]
                                - vertices[edges[:, 1]], axis=1)
        short = np.flatnonzero(length < floor)
        if short.size == 0:
            break
        edges, first = np.unique(np.sort(edges[short], axis=1), axis=0,
                                 return_index=True)
        edges = edges[np.argsort(length[short][first], kind="stable")]
        edit = _EdgeCollapse(vertices, tris, np.unique(edges))
        merged = False
        for u, v in edges.tolist():
            if edit.removed[u] or edit.removed[v]:
                continue
            merged |= edit.merge(u, v) or edit.merge(v, u)
        tris = tris[edit.alive]
        removed |= edit.removed
        if not merged:
            break
    return tris, removed


def _repair_degenerate(vertices, triangles, kept, floor=0.0):
    """Flip, then collapse, zero-area triangles; collapse edges shorter
    than ``floor``; drop the vertices a collapse merged away.  ``kept``
    (input vertex of each vertex) is narrowed to match, so per-vertex
    arrays can follow."""
    triangles = _flip_degenerate(vertices, triangles)
    triangles, removed = _collapse_degenerate(vertices, triangles)
    if floor > 0.0:
        triangles, short = _collapse_short(vertices, triangles, floor)
        removed |= short
    if not removed.any():
        return vertices, triangles, kept
    survive = np.flatnonzero(~removed)
    remap = np.full(len(vertices), -1, dtype=np.int64)
    remap[survive] = np.arange(len(survive))
    return vertices[survive], remap[triangles], kept[survive]


#: A direction no lattice plane or diagonal is normal to, for ranking
#: points by position when two choices are otherwise equal.
_TIE_DIRECTION = np.array([0.5773502691, 0.5773614523, 0.5773390859])


def _emit_quads(lattice, edge_idx, vertex_of, counts):
    """One quad per interior crossing edge, per axis (``None`` where an
    axis has none), wound counter-clockwise seen from outside the solid.

    Winding is taken from the direction the field increases along the edge,
    so every triangle made from these comes out counter-clockwise seen from
    outside -- yapCAD's convention, and what makes ``volumeof`` positive.
    """
    quads = []
    for axis in range(3):
        idx = edge_idx[axis]
        if idx[0].size == 0:
            quads.append(None)
            continue

        corners = []
        valid = np.ones(idx[0].size, dtype=bool)
        for offset in _QUAD_CELL_OFFSETS[axis]:
            ci, cj, ck, ok = _incident_cells(idx, offset, counts)
            valid &= ok
            corners.append((ci, cj, ck, offset))
        if not np.any(valid):
            quads.append(None)
            continue

        # Each quad corner is the vertex of the component, in that cell,
        # that this edge's crossing belongs to.
        quad = np.stack(
            [vertex_of(c[0][valid], c[1][valid], c[2][valid], axis, c[3])
             for c in corners],
            axis=1,
        )

        inside_first = (lattice.at(*idx) < 0.0)[valid]
        flip = ~inside_first
        quad[flip] = quad[flip][:, ::-1]
        quads.append(quad)
    return quads


def _emit_triangles(lattice, edge_idx, vertex_of, counts, vertices=None):
    """One quad per interior crossing edge, split into two triangles.

    Given ``vertices``, each quad is split along whichever diagonal leaves
    its worse triangle the better shaped.  A fixed diagonal makes a
    zero-area triangle whenever three of the quad's vertices are clamped
    onto one line of the lattice, and that triangle is load-bearing: it
    closes the mesh by index while having no normal for anything that
    reads it (#85).
    """
    return _emit_triangles_from_quads(
        _emit_quads(lattice, edge_idx, vertex_of, counts), vertices)


def _collapse_quads(quad):
    """Quads whose corners merged into fewer leaves.

    Around a lattice edge the four cells are consecutive, and leaves are
    boxes, so two corners in one leaf are always neighbours in the cycle:
    four distinct corners stay a quad, three make a triangle (the repeated
    corner dropped, the cyclic order and so the winding kept), and two or
    one make nothing.  Returns ``(quads, triangles)``.
    """
    same = quad == np.roll(quad, -1, axis=1)
    repeats = same.sum(axis=1)
    keep = quad[repeats == 0]
    tri = quad[repeats == 1]
    if len(tri):
        drop = np.argmax(same[repeats == 1], axis=1)
        order = (drop[:, None] + np.arange(1, 4)[None, :]) % 4
        tri = np.take_along_axis(tri, order, axis=1)[:, :3]
    else:
        tri = tri[:, :3]
    return keep, tri


def _emit_triangles_from_quads(quads, vertices=None):
    """Split each axis's quads into triangles, collapsing any whose
    corners share a vertex."""
    pieces = []
    if vertices is not None:
        _, inverse, counts_at = np.unique(
            _position_keys(vertices), axis=0,
            return_inverse=True, return_counts=True)
        shared = counts_at[inverse.ravel()] > 1
    for quad in quads:
        if quad is None:
            continue
        quad, tri = _collapse_quads(quad)
        if vertices is None:
            other = np.zeros(len(quad), dtype=bool)
        else:
            p = [vertices[quad[:, k]] for k in range(4)]
            first = np.minimum(_shape_quality(p[0], p[1], p[2]),
                               _shape_quality(p[0], p[2], p[3]))
            second = np.minimum(_shape_quality(p[0], p[1], p[3]),
                                _shape_quality(p[1], p[2], p[3]))
            # On a tie -- a flat quad -- split by position, not by corner
            # order, so two quads on the same four points split the same
            # way whichever way they wind: a zero-thickness wall's two
            # sheets then match triangle for triangle and can be dropped.
            rank = [p[k] @ _TIE_DIRECTION for k in range(4)]
            by_position = (np.minimum(rank[1], rank[3])
                           < np.minimum(rank[0], rank[2]))
            # Only where all four corners share their positions with other
            # vertices, which is the only place a twin sheet can be;
            # elsewhere the corner order decides, as it always did.
            tie = (np.abs(second - first) <= 1e-12) & shared[quad].all(axis=1)
            other = np.where(tie, by_position, second > first)
        keep = quad[~other]
        swap = quad[other]
        pieces.extend([keep[:, [0, 1, 2]], keep[:, [0, 2, 3]],
                       swap[:, [0, 1, 3]], swap[:, [1, 2, 3]], tri])

    if not pieces:
        return np.zeros((0, 3), dtype=np.int64)
    return np.concatenate(pieces, axis=0)


def _fans(triangles):
    """The fan of faces round its vertex that each corner of ``triangles``
    belongs to: faces joined through an edge, used by exactly two of
    them, that both share the vertex.

    Returns ``(fan, n_fans)``, with ``fan`` shaped like ``triangles``.
    A closed manifold has one fan per vertex.
    """
    F = np.asarray(triangles, dtype=np.int64)
    T = len(F)
    corner = np.arange(3 * T).reshape(T, 3)
    a, b = F.ravel(), F[:, [1, 2, 0]].ravel()
    key = np.minimum(a, b) * (int(F.max()) + 1) + np.maximum(a, b)
    order = np.argsort(key, kind="stable")
    k = key[order]
    start = np.flatnonzero(np.r_[True, k[1:] != k[:-1]])
    count = np.diff(np.r_[start, len(order)])
    pair = start[count == 2]
    h1, h2 = order[pair], order[pair + 1]
    f1, s1 = h1 // 3, h1 % 3
    f2, s2 = h2 // 3, h2 % 3
    # Half-edge (t, s) runs F[t, s] -> F[t, s + 1]; the other face's may run
    # either way, so match the corners by vertex.
    same_dir = F[f2, s2] == F[f1, s1]
    c_a2, c_b2 = corner[f2, s2], corner[f2, (s2 + 1) % 3]
    rows = np.concatenate([corner[f1, s1], corner[f1, (s1 + 1) % 3]])
    cols = np.concatenate([np.where(same_dir, c_a2, c_b2),
                           np.where(same_dir, c_b2, c_a2)])
    labels = _components(3 * T, rows, cols)
    _, fan = np.unique(labels, return_inverse=True)
    fan = fan.ravel()
    return fan.reshape(T, 3), int(fan.max()) + 1 if T else 0


def _components(n, rows, cols):
    """A label per node of the undirected graph on ``n`` nodes with edges
    ``rows[i] -- cols[i]``: the smallest node of its component.

    Labels spread to the smaller end of every edge and then jump to their
    own label's label, until nothing changes.  Numpy only (scipy is not a
    dependency); the graphs here are fans, a few faces each, so it takes a
    handful of rounds."""
    labels = np.arange(n)
    if len(rows) == 0:
        return labels
    while True:
        low = np.minimum(labels[rows], labels[cols])
        new = labels.copy()
        np.minimum.at(new, rows, low)
        np.minimum.at(new, cols, low)
        new = new[new]
        if np.array_equal(new, labels):
            return labels
        labels = new


def _pinched(triangles, fans=None):
    """``(vertex, fan)`` pairs, one per fan, of every pinched vertex: where
    two or more fans of faces meet at one vertex and every edge there is
    used by exactly two triangles, so no edge count can see it.  ``fans``
    is :func:`_fans` of ``triangles``, if it is to hand."""
    F = np.asarray(triangles, dtype=np.int64)
    if F.size == 0:
        return np.zeros((0, 2), dtype=np.int64)
    fan, n_fans = _fans(F) if fans is None else fans
    # One-dimensional keys: sorting rows (np.unique with an axis) cost
    # seconds on a mesh of a million triangles.
    key = np.unique(F.ravel() * n_fans + fan.ravel())
    pairs = np.stack([key // n_fans, key % n_fans], axis=1)
    per_vertex = np.bincount(pairs[:, 0])
    # A vertex on a boundary or non-manifold edge has split fans too; those
    # are counted as the edge defects they are.
    n = int(F.max()) + 1
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    ekey, counts = np.unique(E.min(axis=1) * n + E.max(axis=1),
                             return_counts=True)
    bad = ekey[counts != 2]
    on_bad = np.zeros(len(per_vertex), dtype=bool)
    on_bad[bad // n] = True
    on_bad[bad % n] = True
    pinched = (per_vertex > 1) & ~on_bad
    return pairs[pinched[pairs[:, 0]]]


def _split_pinched(vertices, triangles, kept, size):
    """Give each fan of a pinched vertex its own vertex.

    Two sheets of the surface that meet at one vertex -- a needle tip
    thinner than a cell sampled as a lone corner and welded to the body, a
    tangency -- have every edge used twice, but the vertex is not a
    manifold point.  Each fan gets its own copy, moved a thousandth of a
    cell (at least eight position quanta) into its own material, against
    the fan's outward normal, so the sheets part.  That is far inside the mesher's own error,
    and far enough apart to survive float32 at any sensible part size, as
    one position quantum (#121) would not.

    ``size`` is the cell size, a number or one per vertex.  Returns
    ``(vertices, triangles, kept)``, with ``kept`` extended so the copies
    follow their originals' per-vertex data.
    """
    if np.asarray(triangles).size == 0:
        return vertices, triangles, kept
    fans = _fans(triangles)
    pairs = _pinched(triangles, fans)
    if len(pairs) == 0:
        return vertices, triangles, kept
    F = np.asarray(triangles, dtype=np.int64).copy()
    fan = fans[0]
    V = np.asarray(vertices, dtype=float)
    # The first fan of each vertex keeps it; the rest get new vertices.
    first = np.r_[True, pairs[1:, 0] != pairs[:-1, 0]]
    target = np.where(first, pairs[:, 0],
                      len(V) + np.cumsum(~first) - 1)
    lookup = {(int(v), int(f)): int(t)
              for (v, f), t in zip(pairs.tolist(), target.tolist())}
    ring = collections.defaultdict(list)
    faces = collections.defaultdict(list)
    hit = np.isin(F, pairs[:, 0])
    for t, s in zip(*np.nonzero(hit)):
        key = (int(F[t, s]), int(fan[t, s]))
        if key in lookup:
            ring[key].extend(F[t, [(s + 1) % 3, (s + 2) % 3]].tolist())
            faces[key].append(int(t))
            F[t, s] = lookup[key]
    V = np.concatenate([V, V[pairs[~first, 0]]])
    step = np.maximum(1e-3 * (np.asarray(size, dtype=float).ravel()
                              if np.ndim(size)
                              else np.full(len(vertices), size)),
                      8.0 * epsilon)
    moved = V.copy()
    tri = np.asarray(triangles, dtype=np.int64)
    for (v, f), t in lookup.items():
        # Into the fan's own material, against its outward normal: that
        # parts two sheets stacked in one plane, a tip welded to a body and
        # two solids sharing an edge alike.  A fan whose normals cancel
        # steps towards its own middle instead.
        P = V[tri[faces[(v, f)]]]
        normal = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]).sum(axis=0)
        n = np.linalg.norm(normal)
        if n > 1e-12:
            moved[t] = V[v] - normal * (step[v] / n)
            continue
        d = V[np.unique(ring[(v, f)])].mean(axis=0) - V[v]
        n = np.linalg.norm(d)
        if n > 0.0:
            moved[t] = V[v] + d * (step[v] / n)
    kept = np.concatenate([kept, kept[pairs[~first, 0]]])
    return moved, F, kept


def manifold_defects(mesh):
    """Count the ways ``mesh`` fails to be a closed manifold.

    :returns: ``{"boundary": n, "nonmanifold": n, "coincident": n,
        "degenerate": n, "pinched": n}`` — edges used by exactly one
        triangle, edges used by three or more, vertices sharing a position
        with another vertex, triangles with no meaningful normal
        (:func:`yapcad.geometry_utils.triangle_normal`), and vertices where
        two sheets of the surface meet at a point (every edge there used
        twice, but the faces round the vertex in more than one fan).

    Dual contouring places **one** vertex per cell, so a cell that the
    surface passes through twice cannot represent both sheets and the result
    is non-manifold there.  In practice that means a wall thinner than a
    cell, or two lattice sheets approaching within a cell of each other.
    :func:`dual_contour` already places one vertex per surface *component*
    of a cell (the vertex-splitting half of Manifold Dual Contouring), so
    what remains is a cell whose components the corner signs cannot tell
    apart; the cure is more resolution, or an adaptive grid.

    Coincident vertices are counted separately because yapCAD's own
    :func:`yapcad.geom3d.issolidclosed` keys edges by vertex *position*
    rather than index, so two vertices at the same point merge two distinct
    edges and the solid reads as open even when the index topology is sound.
    ``volumeof`` then refuses it. Index manifoldness alone is therefore not
    enough to promise the downstream a usable solid.

    Checking is cheap next to meshing, and design document §5.3 argues that
    a tool which states its limits beats one that degrades silently — so
    :func:`~yapcad.sdf.convert.to_solid` runs this by default.
    """
    triangles = np.asarray(mesh.triangles)
    if triangles.size == 0:
        return {"boundary": 0, "nonmanifold": 0, "coincident": 0,
                "degenerate": 0, "pinched": 0}
    edges = np.concatenate([
        triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]
    ])
    _, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)

    # Quantised the same way geom3d._point_to_key quantises, so this agrees
    # with what issolidclosed will conclude.
    keys = np.round(np.asarray(mesh.vertices) / epsilon).astype(np.int64)
    distinct = len(np.unique(keys, axis=0))
    return {
        "boundary": int(np.sum(counts == 1)),
        "nonmanifold": int(np.sum(counts > 2)),
        "coincident": int(len(mesh.vertices) - distinct),
        "degenerate": int(np.sum(
            degenerate_faces(np.asarray(mesh.vertices), triangles))),
        "pinched": int(len(np.unique(_pinched(triangles)[:, 0]))),
    }


def is_manifold(mesh):
    """True when ``mesh`` is a closed manifold with no coincident vertices."""
    return not any(manifold_defects(mesh).values())
