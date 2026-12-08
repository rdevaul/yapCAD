"""Thumbnails without OpenGL: a depth-buffered point-splat rasteriser.

Every triangle is covered by a lattice of points finer than a pixel of a
2x supersampled image, projected orthographically, and the nearest point
per pixel wins.  Faces are shaded by their normal; a face seen from behind
-- the inside of the part, visible through a hole in the mesh -- is tinted
red.  Edges are drawn faintly where they lie on the visible surface, so a
thumbnail shows the triangle sizes adaptive meshing chose, and defect
edges (used by other than two triangles) are drawn in red over everything.
"""

import numpy as np
from PIL import Image

#: The direction the camera looks *from*.
VIEW = np.array([1.0, -1.35, 0.95])

_BATCH = 1 << 21


def _frame(view=VIEW):
    d = np.asarray(view, dtype=float)
    d /= np.linalg.norm(d)
    right = np.cross(np.array([0.0, 0.0, 1.0]), d)
    right /= np.linalg.norm(right)
    up = np.cross(d, right)
    return d, right, up


def _lattice(n):
    i, j = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing="ij")
    keep = i + j <= n
    b = np.stack([i[keep], j[keep]], axis=1) / n
    w = np.column_stack([1 - b.sum(axis=1), b])
    return np.vstack([w, [[1 / 3, 1 / 3, 1 / 3]]])


def render(V, F, size=320, defects=None, view=VIEW, base=(0.62, 0.70, 0.80),
           edges=True):
    """An RGBA ``PIL.Image`` of the mesh."""
    S = 2 * size
    V = np.asarray(V, dtype=float)
    F = np.asarray(F, dtype=np.int64)
    img = np.zeros((S, S, 4), dtype=float)
    if len(F) == 0:
        return Image.fromarray(img.astype(np.uint8), "RGBA")
    d, right, up = _frame(view)
    X = np.column_stack([V @ right, V @ up, -(V @ d)])
    lo = X[:, :2].min(axis=0)
    hi = X[:, :2].max(axis=0)
    span = max(hi - lo) or 1.0
    scale = 0.9 * S / span
    centre = 0.5 * (lo + hi)
    P = np.empty_like(X)
    P[:, 0] = (X[:, 0] - centre[0]) * scale + S / 2
    P[:, 1] = S / 2 - (X[:, 1] - centre[1]) * scale
    P[:, 2] = X[:, 2] * scale
    T = P[F]

    zbuf = np.full(S * S, np.inf)
    ibuf = np.full(S * S, -1, dtype=np.int64)

    def splat(points, owner):
        x = np.floor(points[:, 0]).astype(np.int64)
        y = np.floor(points[:, 1]).astype(np.int64)
        ok = (x >= 0) & (x < S) & (y >= 0) & (y < S)
        pix = (y * S + x)[ok]
        z = points[ok, 2]
        owner = owner[ok]
        order = np.lexsort((z, pix))
        pix, z, owner = pix[order], z[order], owner[order]
        first = np.ones(len(pix), dtype=bool)
        first[1:] = pix[1:] != pix[:-1]
        pix, z, owner = pix[first], z[first], owner[first]
        win = z < zbuf[pix]
        zbuf[pix[win]] = z[win]
        ibuf[pix[win]] = owner[win]

    longest = np.max(np.linalg.norm(T[:, :, :2] - np.roll(T[:, :, :2], 1,
                                                          axis=1), axis=2),
                     axis=1)
    n = np.clip(np.ceil(longest / 0.6), 1, 1500).astype(int)
    for div in np.unique(n):
        sel = np.flatnonzero(n == div)
        w = _lattice(div)
        step = max(1, _BATCH // len(w))
        for start in range(0, len(sel), step):
            s = sel[start:start + step]
            pts = np.einsum("pk,tkd->tpd", w, T[s]).reshape(-1, 3)
            splat(pts, np.repeat(s, len(w)))

    # Shade.
    N = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    N /= np.maximum(np.linalg.norm(N, axis=1), 1e-300)[:, None]
    light = d + 0.6 * up - 0.35 * right
    light /= np.linalg.norm(light)
    facing = N @ d
    lam = np.abs(N @ light)
    shade = 0.22 + 0.78 * lam
    colour = np.outer(shade, base)
    back = facing < 0
    colour[back] = np.outer(0.35 + 0.5 * lam[back], (0.85, 0.25, 0.22))
    hit = ibuf >= 0
    flat = img.reshape(-1, 4)
    flat[hit, :3] = colour[ibuf[hit]]
    flat[hit, 3] = 1.0

    if edges:
        E = np.unique(np.sort(np.concatenate(
            [F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1), axis=0)
        A, B = P[E[:, 0]], P[E[:, 1]]
        length = np.linalg.norm((B - A)[:, :2], axis=1)
        m = np.clip(np.ceil(length / 0.7), 1, 3000).astype(int)
        mark = np.zeros(S * S, dtype=bool)
        tol = 1.5
        for k in np.unique(m):
            sel = np.flatnonzero(m == k)
            t = (np.arange(k + 1) / k)[None, :, None]
            for start in range(0, len(sel), max(1, _BATCH // (k + 1))):
                s = sel[start:start + max(1, _BATCH // (k + 1))]
                pts = (A[s, None] + (B[s, None] - A[s, None]) * t)
                pts = pts.reshape(-1, 3)
                x = np.floor(pts[:, 0]).astype(np.int64)
                y = np.floor(pts[:, 1]).astype(np.int64)
                ok = (x >= 0) & (x < S) & (y >= 0) & (y < S)
                pix = y[ok] * S + x[ok]
                vis = pts[ok, 2] <= zbuf[pix] + tol
                mark[pix[vis]] = True
        # Fainter where edges crowd, so a fine mesh is not just black.
        density = mark.reshape(S, S).reshape(size, 2, size, 2).mean(
            axis=(1, 3))
        alpha = 0.55 - 0.35 * np.clip(density, 0, 1)
        alpha = np.repeat(np.repeat(alpha, 2, axis=0), 2, axis=1).ravel()
        flat[mark, :3] *= (1 - alpha[mark])[:, None]

    if defects is not None and len(defects):
        D = np.asarray(defects, dtype=float).reshape(-1, 2, 3)
        Dx = np.stack([(D[..., :] @ right - centre[0]) * scale + S / 2,
                       S / 2 - (D @ up - centre[1]) * scale], axis=-1)
        a, b = Dx[:, 0], Dx[:, 1]
        k = int(np.clip(np.ceil(np.linalg.norm(b - a, axis=1).max() / 0.7),
                        1, 4000))
        t = (np.arange(k + 1) / k)[None, :, None]
        pts = (a[:, None] + (b - a)[:, None] * t).reshape(-1, 2)
        for dx in (-2, -1, 0, 1, 2):
            for dy in (-2, -1, 0, 1, 2):
                x = np.floor(pts[:, 0]).astype(np.int64) + dx
                y = np.floor(pts[:, 1]).astype(np.int64) + dy
                ok = (x >= 0) & (x < S) & (y >= 0) & (y < S)
                pix = y[ok] * S + x[ok]
                flat[pix] = (0.9, 0.05, 0.05, 1.0)

    small = img.reshape(size, 2, size, 2, 4).mean(axis=(1, 3))
    # Premultiplied average: undo it so edges of the part are not dark.
    a = small[..., 3:4]
    rgb = np.where(a > 0, small[..., :3] / np.maximum(a, 1e-9), 0)
    out = np.concatenate([rgb, a], axis=-1)
    return Image.fromarray((np.clip(out, 0, 1) * 255).astype(np.uint8),
                           "RGBA")
