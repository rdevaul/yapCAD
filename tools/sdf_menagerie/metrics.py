"""What the menagerie measures on a mesh.

* :func:`topology` -- closed surfaces and total genus, from the Euler
  characteristic of each connected component;
* :func:`field_error` -- how far the mesh strays from the surface:
  ``|f|`` at points sampled uniformly by area and at every triangle's
  centroid and edge midpoints, in cells;
* :func:`coverage` -- how far the true surface (points of a finer
  reference mesh, projected onto the field's zero set) lies from the mesh,
  in cells: the error ``field_error`` cannot see, a feature the mesh lost;
* :func:`volume` and :func:`defect_edges`.
"""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from yapcad.sdf.evaluate import evaluate, gradient


def _edges(F):
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    return np.sort(E, axis=1)


def _fans(F):
    """Label every corner ``(face, slot)`` of ``F`` by the fan of faces
    round its vertex it belongs to -- faces joined through edges at that
    vertex -- and every face by its edge-connected component.

    Returns ``(fan, n_fans, component, n_components)``: ``fan`` is
    ``(T, 3)``.  A vertex with more than one fan is pinched: two sheets
    meet there at a point, which edge counts cannot see."""
    T = len(F)
    corner = np.arange(3 * T).reshape(T, 3)
    # Half-edges: face t, from slot s to slot s+1.
    a = F.ravel()
    b = F[:, [1, 2, 0]].ravel()
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    order = np.lexsort((hi, lo))
    lo_s, hi_s = lo[order], hi[order]
    same = (lo_s[1:] == lo_s[:-1]) & (hi_s[1:] == hi_s[:-1])
    # Only edges used exactly twice join anything.
    start = np.flatnonzero(np.r_[True, ~same])
    count = np.diff(np.r_[start, len(order)])
    pair = start[count == 2]
    h1, h2 = order[pair], order[pair + 1]
    f1, s1 = h1 // 3, h1 % 3
    f2, s2 = h2 // 3, h2 % 3
    # Half-edge (t, s) runs F[t, s] -> F[t, s+1]; match corners by vertex.
    a1 = F[f1, s1]
    c_a1, c_b1 = corner[f1, s1], corner[f1, (s1 + 1) % 3]
    a2 = F[f2, s2]
    c_a2, c_b2 = corner[f2, s2], corner[f2, (s2 + 1) % 3]
    # The other face's half-edge may run either way.
    same_dir = a2 == a1
    rows = np.concatenate([c_a1, c_b1])
    cols = np.concatenate([np.where(same_dir, c_a2, c_b2),
                           np.where(same_dir, c_b2, c_a2)])
    n = 3 * T
    g = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    n_fans, fan = connected_components(g, directed=False)
    fg = coo_matrix((np.ones(len(f1)), (f1, f2)), shape=(T, T))
    n_comp, comp = connected_components(fg, directed=False)
    return fan.reshape(T, 3), n_fans, comp, n_comp


def topology(V, F, cell=0.0):
    """``{"surfaces", "genus", "islands", "euler", "pinched",
    "genus_by_surface"}``.

    Surfaces are edge-connected components; each vertex counts once per
    fan of faces round it, so a pinch (sheets meeting at a point) splits
    rather than joins.  A surface enclosing less than a cell cubed is an
    **island** -- debris such as the tip of a needle thinner than a cell,
    sampled as a lone inside corner -- counted apart and left out of
    ``surfaces`` and ``genus``.  ``genus`` is None where a surface is not
    closed."""
    F = np.asarray(F, dtype=np.int64)
    if len(F) == 0:
        return {"surfaces": 0, "genus": 0, "euler": 0, "pinched": 0,
                "islands": 0}
    fan, n_fans, comp, k = _fans(F)
    # Fans per vertex: a vertex with more than one is pinched.
    vf = np.unique(np.stack([F.ravel(), fan.ravel()], axis=1), axis=0)
    per_vertex = np.bincount(vf[:, 0])
    pinched = int((per_vertex > 1).sum())
    fan_comp = np.zeros(n_fans, dtype=np.int64)
    fan_comp[fan.ravel()] = np.repeat(comp, 3)
    verts = np.bincount(fan_comp, minlength=k)
    E = _edges(F)
    keys, inv, counts = np.unique(E, axis=0, return_inverse=True,
                                  return_counts=True)
    inv = inv.ravel()
    edge_face = np.tile(np.arange(len(F)), 3)
    first = np.zeros(len(keys), dtype=np.int64)
    first[inv[::-1]] = edge_face[::-1]
    edges = np.bincount(comp[first], minlength=k)
    faces = np.bincount(comp, minlength=k)
    closed = np.ones(k, dtype=bool)
    bad = counts != 2
    if bad.any():
        closed[np.unique(comp[first[bad]])] = False
    chi = verts - edges + faces
    genus = (2 - chi) // 2
    T = np.asarray(V)[F]
    vol = np.bincount(comp, weights=np.einsum(
        "ij,ij->i", T[:, 0], np.cross(T[:, 1], T[:, 2])) / 6.0, minlength=k)
    island = closed & (np.abs(vol) < cell ** 3)
    keep = ~island
    total = int(genus[keep].sum()) if closed.all() else None
    genus = genus[keep]
    return {"surfaces": int(keep.sum()), "genus": total,
            "islands": int(island.sum()), "euler": int(chi.sum()),
            "pinched": pinched,
            "genus_by_surface": sorted(int(g) for g in genus)[-8:]}


def volume(V, F):
    T = np.asarray(V)[np.asarray(F)]
    return float(np.einsum("ij,ij->i", T[:, 0],
                           np.cross(T[:, 1], T[:, 2])).sum() / 6.0)


def pinched_vertices(F):
    """Indices of the vertices where two sheets meet at a point."""
    F = np.asarray(F, dtype=np.int64)
    if len(F) == 0:
        return np.zeros(0, dtype=np.int64)
    fan, _, _, _ = _fans(F)
    vf = np.unique(np.stack([F.ravel(), fan.ravel()], axis=1), axis=0)
    return np.flatnonzero(np.bincount(vf[:, 0]) > 1)


def marks(V, F, cell):
    """Segments ``(n, 2, 3)`` to draw for the defects: every edge used by
    other than two triangles, and a small cross at every pinched vertex."""
    V = np.asarray(V)
    out = [defect_edges(V, F)]
    p = V[pinched_vertices(F)]
    if len(p):
        h = 0.6 * cell
        for axis in np.eye(3):
            out.append(np.stack([p - h * axis, p + h * axis], axis=1))
    return np.concatenate(out) if out else np.zeros((0, 2, 3))


def area(V, F):
    T = np.asarray(V)[np.asarray(F)]
    return float(0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0],
                                               T[:, 2] - T[:, 0]),
                                      axis=1).sum())


def defect_edges(V, F):
    """Segments ``(n, 2, 3)`` of the edges used by other than two
    triangles."""
    F = np.asarray(F, dtype=np.int64)
    if len(F) == 0:
        return np.zeros((0, 2, 3))
    E = _edges(F)
    keys, counts = np.unique(E, axis=0, return_counts=True)
    bad = keys[counts != 2]
    return np.asarray(V)[bad]


def area_samples(T, n, rng):
    area = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0],
                                         T[:, 2] - T[:, 0]), axis=1)
    if area.sum() <= 0:
        return T[:, 0][:0], np.zeros(0, dtype=int)
    pick = rng.choice(len(T), size=n, p=area / area.sum())
    s, r = np.sqrt(rng.random(n)), rng.random(n)
    w = np.stack([1 - s, s * (1 - r), s * r], axis=1)
    return np.einsum("nk,nkd->nd", w, T[pick]), pick


def field_error(node, V, F, cell, samples=300_000, backend="numpy"):
    """``(p50, p99, max)`` of ``|f|`` on the mesh, in cells."""
    T = np.asarray(V)[np.asarray(F)]
    if len(T) == 0:
        return None
    P, _ = area_samples(T, samples, np.random.default_rng(0))
    e = np.abs(np.asarray(evaluate(node, P, backend=backend)).ravel())
    mids = np.concatenate([T.mean(axis=1)] + [0.5 * (T[:, a] + T[:, b])
                          for a, b in ((0, 1), (1, 2), (2, 0))])
    worst = np.abs(np.asarray(evaluate(node, mids,
                                       backend=backend)).ravel()).max()
    return (float(np.percentile(e, 50) / cell),
            float(np.percentile(e, 99) / cell),
            float(max(worst, e.max()) / cell))


def surface_points(node, V, F, n, backend="numpy"):
    """``n`` points on the field's zero set: area samples of a mesh near
    it, moved onto it by Newton steps along the gradient."""
    T = np.asarray(V)[np.asarray(F)]
    P, _ = area_samples(T, n, np.random.default_rng(1))
    for _ in range(3):
        f = np.asarray(evaluate(node, P, backend=backend)).ravel()
        g = np.asarray(gradient(node, P, backend=backend)).reshape(-1, 3)
        g2 = np.maximum((g * g).sum(axis=1), 1e-12)
        P = P - (f / g2)[:, None] * g
    return P


def _point_triangle(P, A, B, C):
    """Distance from each point to its triangle (Ericson, Real-Time
    Collision Detection 5.1.5), vectorised."""
    ab, ac, ap = B - A, C - A, P - A

    def dot(x, y):
        return np.einsum("ij,ij->i", x, y)

    d1, d2 = dot(ab, ap), dot(ac, ap)
    bp = P - B
    d3, d4 = dot(ab, bp), dot(ac, bp)
    cp = P - C
    d5, d6 = dot(ab, cp), dot(ac, cp)
    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    denom = va + vb + vc
    denom = np.where(np.abs(denom) < 1e-300, 1e-300, denom)
    v = vb / denom
    w = vc / denom
    Q = A + ab * v[:, None] + ac * w[:, None]

    def edge(X, Y, t):
        return X + (Y - X) * np.clip(t, 0, 1)[:, None]

    with np.errstate(divide="ignore", invalid="ignore"):
        tab = np.where(d1 - d3 != 0, d1 / (d1 - d3), 0)
        tac = np.where(d2 - d6 != 0, d2 / (d2 - d6), 0)
        tbc = np.where((d4 - d3) + (d5 - d6) != 0,
                       (d4 - d3) / ((d4 - d3) + (d5 - d6)), 0)
    rules = [
        (d1 <= 0) & (d2 <= 0), A,
        (d3 >= 0) & (d4 <= d3), B,
        (d6 >= 0) & (d5 <= d6), C,
        (vc <= 0) & (d1 >= 0) & (d3 <= 0), edge(A, B, tab),
        (vb <= 0) & (d2 >= 0) & (d6 <= 0), edge(A, C, tac),
        (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0), edge(B, C, tbc),
    ]
    out = Q
    done = np.zeros(len(P), dtype=bool)
    for cond, X in zip(rules[0::2], rules[1::2]):
        take = cond & ~done
        out = np.where(take[:, None], X, out)
        done |= take
    return np.linalg.norm(P - out, axis=1)


def distance_to_mesh(P, V, F, cell, k=12):
    """Distance from each point to the mesh: candidates are the triangles
    under the ``k`` nearest of a sampling of the mesh at a quarter cell,
    measured exactly."""
    V = np.asarray(V)
    F = np.asarray(F, dtype=np.int64)
    T = V[F]
    longest = np.max(np.linalg.norm(T - np.roll(T, 1, axis=1), axis=2),
                     axis=1)
    # Every triangle: its centroid; large ones also a lattice of points.
    n = np.clip(np.ceil(longest / (0.25 * cell)), 1, 64).astype(int)
    pts, owner = [T.mean(axis=1)], [np.arange(len(T))]
    for d in np.unique(n[n > 1]):
        sel = np.flatnonzero(n == d)
        i, j = np.meshgrid(np.arange(d + 1), np.arange(d + 1), indexing="ij")
        keep = i + j <= d
        b = np.stack([i[keep], j[keep]], axis=1) / d
        w = np.column_stack([1 - b.sum(axis=1), b])
        for start in range(0, len(sel), 4096):
            s = sel[start:start + 4096]
            pts.append(np.einsum("pk,tkd->tpd", w, T[s]).reshape(-1, 3))
            owner.append(np.repeat(s, len(w)))
    pts = np.concatenate(pts)
    owner = np.concatenate(owner)
    tree = cKDTree(pts)
    k = min(k, len(pts))
    _, idx = tree.query(P, k=k)
    idx = np.atleast_2d(idx).reshape(len(P), k)
    best = np.full(len(P), np.inf)
    for c in range(k):
        tri = F[owner[idx[:, c]]]
        d = _point_triangle(P, V[tri[:, 0]], V[tri[:, 1]], V[tri[:, 2]])
        best = np.minimum(best, d)
    return best


def coverage(points, V, F, cell):
    """``(p99, max, fraction beyond one cell)`` of the distance from true
    surface points to the mesh, in cells."""
    if len(F) == 0 or len(points) == 0:
        return None
    d = distance_to_mesh(points, V, F, cell) / cell
    return (float(np.percentile(d, 99)), float(d.max()),
            float(np.mean(d > 1.0)))
