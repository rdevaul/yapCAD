"""The menagerie: SDF parts chosen to find where meshing breaks.

Each :class:`Case` builds one field and says how to mesh it, at the quick
tier and at each resolution of the full tier.  Where the true topology is
known -- by hand, or exactly from a voxel set (:func:`voxel_topology`) --
the case states it as ``expect``: the number of closed **surfaces** and
their total **genus**, which is what a mesh can be checked against.  A
solid with a cavity has two surfaces; a solid torus has one, of genus one.

``subcell`` marks a case built to have features smaller than a cell
somewhere, where defects and lost features are the expected outcome and
the interest is in how the mesher degrades, not whether.

Categories:

``fractal-subtract``  Menger sponge, carpet, Cantor dust, drilled blocks
``fractal-union``     sphereflake, trees, Sierpinski tetrahedra, lattices
``thin``              shells, tubes, triply periodic sheets, fins, edges
``degenerate``        tangency, coincident faces, faces on the lattice
``scale``             tiny features on large parts
``distorted``         non-uniform scale, twist, smooth blends, offsets,
                      repeats -- fields that are not distances
``parts``             gears, threads and the parts the benchmarks use
"""

import math
from dataclasses import dataclass, field
from typing import Callable, Optional

import numpy as np

from yapcad import sdf


@dataclass
class Expect:
    """The true topology: closed surfaces, and their total genus (None
    where only the surface count is known)."""
    surfaces: int
    genus: Optional[int] = None
    source: str = "hand"


@dataclass
class Case:
    name: str
    category: str
    build: Callable
    #: dual_contour keywords for the quick tier (resolution or cell_mm),
    #: or None for a case too slow for it, run only in the full tier.
    quick: Optional[dict]
    #: One instance per entry in the full tier.
    full: list
    expect: Optional[Expect] = None
    #: Exact volume, mm^3, where known.
    volume: Optional[float] = None
    subcell: bool = False
    notes: str = ""
    #: Also mesh a copy turned off the lattice axes, in the full tier.
    rotate: bool = True
    tags: tuple = field(default_factory=tuple)

    def expected(self):
        """``expect``, computed on first use where it is a function (the
        voxel oracle takes a moment for a large sponge)."""
        if callable(self.expect):
            self.expect = self.expect()
        return self.expect


CASES = []


def case(name, category, quick, full=None, **kw):
    """Register the decorated builder as a case."""
    def wrap(build):
        CASES.append(Case(name, category, build, quick,
                          list(full) if full else [quick], **kw))
        return build
    return wrap


# ---------------------------------------------------------------------------
# Exact topology of a union of lattice cubes


def voxel_topology(cubes):
    """``Expect`` for the union of the closed unit cubes at integer
    positions ``cubes`` ``(N, 3)``, or None if that union is not a
    manifold (cubes meeting only along an edge or at a corner).

    The Euler characteristic of the union is counted from its cubical
    complex, in doubled coordinates where a cell's parity says its
    dimension; the boundary of a 3-manifold has twice that.  Components
    come from face adjacency."""
    cubes = np.asarray(cubes, dtype=np.int64)
    # A lattice vertex is non-manifold when its eight cubes show two
    # diagonal-only contacts: check every 2x2 face-plane and 2x2x2 pattern.
    lo = cubes.min(axis=0) - 1
    hi = cubes.max(axis=0) + 2
    grid = np.zeros(tuple(hi - lo), dtype=bool)
    idx = cubes - lo
    grid[idx[:, 0], idx[:, 1], idx[:, 2]] = True
    if not _voxel_manifold(grid):
        return None

    d = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1)
                  for c in (-1, 0, 1)], dtype=np.int64)
    cells = (2 * cubes + 1)[:, None, :] + d[None, :, :]
    cells = np.unique(cells.reshape(-1, 3), axis=0)
    dim = (cells % 2).sum(axis=1)
    chi_solid = sum((-1) ** k * int((dim == k).sum()) for k in range(4))

    from scipy import ndimage
    _, components = ndimage.label(grid)
    # chi(boundary) = 2 chi(solid) = sum over surfaces of (2 - 2 g).
    # Each solid component with c cavities has 1 + c surfaces; cavities
    # are complement components not touching the outside.
    labels, outside = ndimage.label(~grid)
    cavities = outside - 1
    surfaces = components + cavities
    genus = (2 * surfaces - 2 * chi_solid) // 2
    return Expect(int(surfaces), int(genus), "voxels")


def _voxel_manifold(grid):
    g = grid
    # Edge-only contact in each plane: a 2x2 checkerboard.
    for a in range(3):
        for b in range(a + 1, 3):
            s = [slice(None)] * 3

            def sl(da, db):
                t = list(s)
                t[a] = slice(da, g.shape[a] - 1 + da)
                t[b] = slice(db, g.shape[b] - 1 + db)
                return g[tuple(t)]
            p, q, r, w = sl(0, 0), sl(1, 0), sl(0, 1), sl(1, 1)
            if np.any(p & w & ~q & ~r) or np.any(q & r & ~p & ~w):
                return False
    # Corner-only contact: two cubes on a 2x2x2 diagonal with nothing
    # joining them face to face.
    n = [s - 1 for s in g.shape]
    o = {}
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                o[dx, dy, dz] = g[dx:dx + n[0], dy:dy + n[1], dz:dz + n[2]]
    for (ax, ay, az) in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        b = (1 - ax, 1 - ay, 1 - az)
        a = (ax, ay, az)
        rest = [o[k] for k in o if k not in (a, b)]
        if np.any(o[a] & o[b] & ~np.logical_or.reduce(rest)):
            return False
    return True


def _menger_cubes(level):
    n = 3 ** level
    i, j, k = np.indices((n, n, n)).reshape(3, -1)
    keep = np.ones(i.shape, dtype=bool)
    for _ in range(level):
        ones = (i % 3 == 1).astype(int) + (j % 3 == 1) + (k % 3 == 1)
        keep &= ones < 2
        i, j, k = i // 3, j // 3, k // 3
    i, j, k = np.indices((n, n, n)).reshape(3, -1)
    return np.stack([i[keep], j[keep], k[keep]], axis=1)


# ---------------------------------------------------------------------------
# Helpers


def _bars(axis, h, pitch, m, side, length):
    """``m x m`` bars of section ``h`` along ``axis``, on a grid of
    ``pitch`` centred in a cube of ``side``."""
    size = [h, h, h]
    size[axis] = length
    c = -side / 2.0 + pitch / 2.0
    start = [c, c, c]
    start[axis] = 0.0
    bar = sdf.translate(sdf.box(size), start)
    if m == 1:
        return bar
    period = [pitch, pitch, pitch]
    period[axis] = 0.0
    count = [m, m, m]
    count[axis] = 1
    return sdf.repeat(bar, tuple(period), tuple(count))


def _menger_cross(level, side):
    h = side / 3 ** level
    pitch = 3 * h
    m = 3 ** (level - 1)
    return [_bars(a, h, pitch, m, side, side + 2.0) for a in range(3)]


def _tetra(vertices, grow=0.0):
    """The tetrahedron on ``vertices``, its faces moved out by ``grow``."""
    v = np.asarray(vertices, dtype=float)
    centre = v.mean(axis=0)
    planes = []
    for skip in range(4):
        a, b, c = [v[t] for t in range(4) if t != skip]
        n = np.cross(b - a, c - a)
        n /= np.linalg.norm(n)
        if np.dot(n, centre - a) > 0:
            n = -n
        planes.append(sdf.half_space(tuple(n), float(np.dot(n, a)) + grow))
    lo = v.min(axis=0) - 3.5 * grow - 1e-3
    hi = v.max(axis=0) + 3.5 * grow + 1e-3
    box = sdf.translate(sdf.box(tuple(hi - lo)), tuple((hi + lo) / 2))
    return sdf.intersect(box, *planes)


def _sierpinski(vertices, level, grow):
    v = np.asarray(vertices, dtype=float)
    if level == 0:
        return _tetra(v, grow)
    parts = []
    for corner in range(4):
        sub = 0.5 * (v + v[corner])
        parts.append(_sierpinski(sub, level - 1, grow))
    return sdf.union(*parts)


_TETRA = 30.0 * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1],
                          [-1, -1, 1]], dtype=float) / (2 * math.sqrt(2))


def _rotation(axis, angle):
    axis = np.asarray(axis, dtype=float)
    axis /= np.linalg.norm(axis)
    x, y, z = axis
    c, s = math.cos(angle), math.sin(angle)
    C = 1 - c
    return np.array([[c + x * x * C, x * y * C - z * s, x * z * C + y * s],
                     [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
                     [z * x * C - y * s, z * y * C + x * s, c + z * z * C]])


def _tree(depth, length=10.0, radius=1.4, branches=3, spread=35.0,
          shrink=0.66):
    """Capsules branching ``branches`` ways at each tip, ``depth`` times;
    returns the capsules grouped by subtree, as nested lists."""
    golden = math.radians(137.5)

    def grow(base, direction, length, radius, level):
        tip = base + direction * length
        cap = sdf.capsule(tuple(base), tuple(tip), radius)
        if level == depth:
            return cap, [cap]
        # A frame round the direction.
        helper = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(helper, direction)) > 0.9:
            helper = np.array([0.0, 1.0, 0.0])
        u = np.cross(direction, helper)
        u /= np.linalg.norm(u)
        w = np.cross(direction, u)
        children = []
        caps = [cap]
        for b in range(branches):
            phi = 2 * math.pi * b / branches + golden * level
            tilt = math.radians(spread)
            d = (math.cos(tilt) * direction
                 + math.sin(tilt) * (math.cos(phi) * u + math.sin(phi) * w))
            node, more = grow(tip, d / np.linalg.norm(d), length * shrink,
                              radius * shrink, level + 1)
            children.append(node)
            caps += more
        return (cap, children), caps

    nested, caps = grow(np.array([0.0, 0.0, -length]),
                        np.array([0.0, 0.0, 1.0]), length, radius, 0)
    return nested, caps


def _hard_tree(nested):
    if not isinstance(nested, tuple):
        return nested
    cap, children = nested
    return sdf.union(cap, *[_hard_tree(c) for c in children])


def _smooth_tree(nested, blend):
    if not isinstance(nested, tuple):
        return nested
    cap, children = nested
    kids = sdf.union(*[_smooth_tree(c, blend * 0.66) for c in children])
    return sdf.smooth_union(cap, kids, blend)


def _fibonacci(n):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    theta = math.pi * (1 + 5 ** 0.5) * k
    return np.stack([np.cos(theta) * np.sin(phi),
                     np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def _star(points, r_out, r_in):
    pts = []
    for i in range(2 * points):
        r = r_out if i % 2 == 0 else r_in
        a = math.pi * i / points
        pts.append((r * math.cos(a), r * math.sin(a)))
    return sdf.polygon(pts, symmetry=points)


# ---------------------------------------------------------------------------
# fractal-subtract


def _menger(level, side=27.0):
    cube = sdf.box((side, side, side))
    tools = []
    for k in range(1, level + 1):
        tools += _menger_cross(k, side)
    return sdf.subtract(cube, sdf.union(*tools))


for _level, _quick, _full in [(1, 64, [64, 128]), (2, 96, [96, 192]),
                              (3, 96, [128, 256]), (4, None, [256, 512])]:
    case(f"menger-{_level}", "fractal-subtract",
         _quick and dict(resolution=_quick),
         [dict(resolution=r) for r in _full],
         expect=lambda _level=_level: voxel_topology(_menger_cubes(_level)),
         volume=20 ** _level * (27.0 / 3 ** _level) ** 3,
         subcell=_level == 4,
         notes=f"Menger sponge, level {_level}, by subtracting repeated "
               "bars from a 27 mm cube.  Smallest hole "
               f"{27 / 3 ** _level:.3g} mm.")(
        lambda _level=_level: _menger(_level))


def _menger_union(level, side=27.0, centre=(0.0, 0.0, 0.0)):
    if level == 0:
        return sdf.translate(sdf.box((side, side, side)), centre)
    s = side / 3
    parts = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                if (i == 0) + (j == 0) + (k == 0) >= 2:
                    continue
                c = (centre[0] + i * s, centre[1] + j * s, centre[2] + k * s)
                parts.append(_menger_union(level - 1, s, c))
    return sdf.union(*parts)


for _level, _quick, _full in [(2, 96, [96, 192]), (3, None, [128, 256])]:
    case(f"menger-union-{_level}", "fractal-union",
         _quick and dict(resolution=_quick),
         [dict(resolution=r) for r in _full],
         expect=lambda _level=_level: voxel_topology(_menger_cubes(_level)),
         volume=20 ** _level * (27.0 / 3 ** _level) ** 3,
         notes="The same sponge built up as a union of 20^n cubes that "
               "share faces exactly: every internal face is a coincident "
               "pair the union has to erase.")(
        lambda _level=_level: _menger_union(_level))


def _carpet(level, side=27.0, thickness=3.0):
    plate = sdf.box((side, side, thickness))
    tools = []
    for k in range(1, level + 1):
        h = side / 3 ** k
        tools.append(_bars(2, h, 3 * h, 3 ** (k - 1), side, thickness + 2))
    return sdf.subtract(plate, sdf.union(*tools))


for _level, _quick in [(2, 96), (3, 160)]:
    case(f"carpet-{_level}", "fractal-subtract", dict(resolution=_quick),
         [dict(resolution=_quick), dict(resolution=2 * _quick)],
         expect=Expect(1, (8 ** _level - 1) // 7),
         volume=(8 / 9) ** _level * 27.0 ** 2 * 3.0,
         notes="Sierpinski carpet cut through a 3 mm plate.")(
        lambda _level=_level: _carpet(_level))


def _cantor(level, side=27.0):
    cube = sdf.box((side, side, side))
    tools = []
    for k in range(1, level + 1):
        pitch = side / 3 ** (k - 1)
        h = pitch / 3
        m = 3 ** (k - 1)
        for axis in range(3):
            size = [side + 2] * 3
            size[axis] = h
            start = [0.0, 0.0, 0.0]
            start[axis] = -side / 2 + pitch / 2
            slab = sdf.translate(sdf.box(tuple(size)), tuple(start))
            if m > 1:
                period = [0.0, 0.0, 0.0]
                period[axis] = pitch
                count = [1, 1, 1]
                count[axis] = m
                slab = sdf.repeat(slab, tuple(period), tuple(count))
            tools.append(slab)
    return sdf.subtract(cube, sdf.union(*tools))


for _level, _quick in [(2, 64), (3, 112)]:
    case(f"cantor-dust-{_level}", "fractal-subtract",
         dict(resolution=_quick),
         [dict(resolution=_quick), dict(resolution=2 * _quick)],
         expect=Expect(8 ** _level, 0),
         volume=(8 / 27) ** _level * 27.0 ** 3,
         notes=f"{8 ** _level} separate cubes: the gaps between them are "
               "as wide as the cubes, and merged cells must not bridge "
               "them.")(lambda _level=_level: _cantor(_level))


@case("drilled-block", "fractal-subtract", None,
      [dict(resolution=128), dict(resolution=256)],
      notes="A block drilled through on three axes by bores on grids of "
            "pitch 10, 3.3 and 1.1 mm: crossing bores, holes in holes.")
def _drilled():
    side = 30.0
    tools = []
    for pitch, radius in [(10.0, 3.0), (10 / 3, 0.9), (10 / 9, 0.3)]:
        m = int(round(side / pitch))
        for axis in range(3):
            rod = sdf.cylinder(radius, side + 2)
            if axis == 0:
                rod = sdf.rotate(rod, (0, 1, 0), 90.0)
            elif axis == 1:
                rod = sdf.rotate(rod, (1, 0, 0), 90.0)
            c = -side / 2 + pitch / 2
            start = [c, c, c]
            start[axis] = 0.0
            period = [pitch] * 3
            period[axis] = 0.0
            count = [m] * 3
            count[axis] = 1
            tools.append(sdf.repeat(sdf.translate(rod, tuple(start)),
                                    tuple(period), tuple(count)))
    return sdf.subtract(sdf.box((side, side, side)), sdf.union(*tools))


@case("swiss-cheese-ball", "fractal-subtract", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      notes="A sphere minus a lattice of smaller spheres that break its "
            "surface and intersect each other.")
def _cheese():
    holes = sdf.repeat(sdf.translate(sdf.sphere(2.2), (-12, -12, -12)),
                       5.0, 6)
    return sdf.subtract(sdf.sphere(13.0), holes)


# ---------------------------------------------------------------------------
# fractal-union


def _sphereflake(depth, radius=12.0, ratio=1 / 3, overlap=0.6):
    dirs = [np.array(d, dtype=float) for d in
            [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1),
             (0, 0, -1)]]

    def grow(centre, r, parent, level):
        node = sdf.translate(sdf.sphere(r), tuple(centre))
        if level == depth:
            return node
        rc = r * ratio
        kids = []
        for d in dirs:
            if parent is not None and np.allclose(d, -parent):
                continue
            kids.append(grow(centre + d * (r + overlap * rc), rc, d,
                             level + 1))
        return sdf.union(node, *kids)

    return grow(np.zeros(3), radius, None, 0)


for _depth, _quick, _full in [(3, 128, [128, 256]), (4, None, [192, 384])]:
    case(f"sphereflake-{_depth}", "fractal-union",
         _quick and dict(resolution=_quick),
         [dict(resolution=r) for r in _full], expect=Expect(1, 0),
         subcell=_depth == 4,
         notes="Spheres a third the size of their parent on five sides, "
               f"{_depth} deep; each overlaps its parent by 40% of its "
               "radius, so the necks shrink with the spheres.")(
        lambda _depth=_depth: _sphereflake(_depth))


@case("sphereflake-tangent", "degenerate", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      subcell=True,
      notes="A sphereflake whose children only touch their parent: the "
            "true solid is pinched at every contact, so any consistent "
            "manifold answer is acceptable.")
def _flake_tangent():
    return _sphereflake(2, overlap=1.0)


def _sierpinski_genus(level):
    """Cycle rank of the contact graph: 4^n pieces, and 4 E + 6 contacts
    for each level of 4 copies."""
    edges = 0
    for _ in range(level):
        edges = 4 * edges + 6
    return edges - 4 ** level + 1


for _level, _quick in [(2, 96), (3, 160), (4, 256)]:
    case(f"sierpinski-fused-{_level}", "fractal-union",
         None if _level == 4 else dict(resolution=_quick),
         [dict(resolution=_quick), dict(resolution=2 * _quick)],
         expect=Expect(1, _sierpinski_genus(_level)),
         notes="Sierpinski tetrahedron whose pieces are grown slightly so "
               "each corner contact becomes a solid neck.  Genus is the "
               "cycle rank of the contact graph.")(
        lambda _level=_level: _sierpinski(
            _TETRA, _level, 0.06 * 30.0 / 2 ** _level))


@case("sierpinski-touching-3", "degenerate", dict(resolution=160),
      [dict(resolution=160), dict(resolution=320)],
      subcell=True,
      notes="Sierpinski tetrahedron, level 3, whose 64 pieces touch only "
            "at corners: a non-manifold true solid.")
def _sierpinski_touch():
    return _sierpinski(_TETRA, 3, 0.0)


@case("capsule-tree", "fractal-union", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      expect=Expect(1, None),
      notes="364 capsules branching three ways, five deep, each 0.66 the "
            "size of its parent; the finest twigs are 0.19 mm thick.")
def _capsule_tree():
    nested, _ = _tree(5)
    return _hard_tree(nested)


@case("smooth-tree", "fractal-union", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      expect=Expect(1, None),
      notes="The same tree with every joint blended by smooth_union.")
def _smooth_tree_case():
    nested, _ = _tree(4)
    return _smooth_tree(nested, 1.2)


@case("sphere-lattice", "fractal-union", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      expect=Expect(1, 3 * 6 * 6 * 5 - 216 + 1),
      notes="6x6x6 repeated spheres overlapping their face neighbours "
            "through 0.56 mm necks: genus 325.")
def _sphere_lattice():
    return sdf.repeat(sdf.sphere(1.6), 3.0, 6)


@case("sphere-grid-disjoint", "fractal-union", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      expect=Expect(216, 0),
      notes="216 repeated spheres with gaps of 0.4 mm between them.")
def _sphere_grid():
    return sdf.repeat(sdf.sphere(1.3), 3.0, 6)


@case("sphere-packing", "fractal-union", dict(resolution=160),
      [dict(resolution=160), dict(resolution=320)],
      expect=Expect(1, None), subcell=True,
      notes="An Apollonian-like packing: spheres of falling size placed "
            "in the gaps, each overlapping the nearest by a third of its "
            "radius.  Spheres that are not neighbours come within a cell "
            "of each other, which dual contouring cannot separate.")
def _packing():
    rng = np.random.default_rng(7)
    centres, radii = [np.zeros(3)], [8.0]
    nodes = [sdf.sphere(8.0)]
    for _ in range(4000):
        if len(nodes) >= 160:
            break
        p = rng.uniform(-14, 14, 3)
        c = np.array(centres)
        gap = np.linalg.norm(c - p, axis=1) - np.array(radii)
        r = gap.min()
        if r < 0.4 or np.linalg.norm(p) + r > 15:
            continue
        # Overlap the nearest sphere by a third of the radius, so the
        # neck is wide enough to resolve.
        r *= 1.35
        centres.append(p)
        radii.append(r)
        nodes.append(sdf.translate(sdf.sphere(float(r)), tuple(p)))
    return sdf.union(*nodes)


# ---------------------------------------------------------------------------
# thin


def _tube_tree(wall):
    nested, _ = _tree(3, length=12.0, radius=2.0, branches=2, spread=40.0,
                      shrink=0.7)
    solid = _smooth_tree(nested, 1.5)
    tube = sdf.shell(solid, wall)
    cut = sdf.translate(sdf.box((60, 60, 60)), (0, 0, 30 - 10.0))
    return sdf.intersect(tube, cut)


for _cells, _tag in [(3.0, "3-cells"), (1.5, "1.5-cells"),
                     (0.7, "0.7-cells")]:
    case(f"branching-tubes-{_tag}", "thin", dict(cell_mm=0.2),
         [dict(cell_mm=0.2), dict(cell_mm=0.1)],
         expect=Expect(1, None), subcell=_cells < 1.0,
         notes=f"Thin-walled branching tubes, walls {_cells} cells thick "
               "at the quick tier, open at the trunk.")(
        lambda _cells=_cells: _tube_tree(_cells * 0.2))


for _t, _tag in [(0.4, "thick"), (0.12, "thin")]:
    case(f"gyroid-cube-{_tag}", "thin", dict(resolution=128),
         [dict(resolution=128), dict(resolution=256)],
         subcell=_tag == "thin",
         notes=f"Gyroid sheet (field thickness {_t}) clipped to a 30 mm "
               "cube.")(
        lambda _t=_t: sdf.intersect(sdf.gyroid(10.0, _t),
                                    sdf.box((30, 30, 30))))


@case("schwarz-p-sphere", "thin", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      notes="Schwarz P surface clipped to a sphere.")
def _schwarz():
    return sdf.intersect(sdf.schwarz_p(8.0, 0.3), sdf.sphere(14.0))


@case("fin-gradient", "thin", dict(cell_mm=0.2),
      [dict(cell_mm=0.2), dict(cell_mm=0.1)],
      expect=Expect(1, 0), subcell=True,
      notes="Fins on a plate, from 4 cells thick down to half a cell.")
def _fins():
    parts = [sdf.box((40, 12, 3))]
    for i, t in enumerate(np.linspace(0.8, 0.1, 15)):
        parts.append(sdf.translate(sdf.box((float(t), 12, 10)),
                                   (-17.5 + 2.5 * i, 0, 6.5)))
    return sdf.union(*parts)


@case("slot-gradient", "thin", dict(cell_mm=0.2),
      [dict(cell_mm=0.2), dict(cell_mm=0.1)],
      expect=Expect(1, 15), subcell=True,
      notes="Through-slots in a plate, from 4 cells wide down to half a "
            "cell.  The true genus is 15; slots narrower than a cell may "
            "close.")
def _slots():
    tools = [sdf.translate(sdf.box((float(t), 8, 6)),
                           (-17.5 + 2.5 * i, 0, 0))
             for i, t in enumerate(np.linspace(0.8, 0.1, 15))]
    return sdf.subtract(sdf.box((40, 12, 3)), sdf.union(*tools))


@case("hole-gradient", "thin", dict(cell_mm=0.2),
      [dict(cell_mm=0.2), dict(cell_mm=0.1)],
      expect=Expect(1, 15), subcell=True,
      notes="Through-holes from 4 cells across down to half a cell.")
def _holes():
    tools = [sdf.translate(sdf.cylinder(float(d) / 2, 6),
                           (-17.5 + 2.5 * i, 0, 0))
             for i, d in enumerate(np.linspace(0.8, 0.1, 15))]
    return sdf.subtract(sdf.box((40, 8, 3)), sdf.union(*tools))


def _wedge(degrees):
    a = math.radians(degrees / 2)
    top = sdf.half_space((0, -math.sin(a), math.cos(a)), 0.0)
    bottom = sdf.half_space((0, -math.sin(a), -math.cos(a)), 0.0)
    return sdf.intersect(sdf.translate(sdf.box((20, 30, 12)), (0, 15, 0)),
                         top, bottom)


for _deg in (20, 5):
    case(f"knife-edge-{_deg}deg", "thin", dict(resolution=96),
         [dict(resolution=96), dict(resolution=192)], expect=Expect(1, 0),
         notes=f"A wedge with a {_deg} degree edge.")(
        lambda _deg=_deg: _wedge(_deg))


@case("needles", "thin", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 0),
      notes="Pointed cones on a plate, half-angles 2 to 30 degrees.")
def _needles():
    parts = [sdf.box((40, 10, 2))]
    for i, deg in enumerate([2, 4, 8, 15, 30]):
        r = 12.0 * math.tan(math.radians(deg))
        parts.append(sdf.translate(sdf.cone(r, 0.0, 12.0),
                                   (-16 + 8 * i, 0, 7)))
    return sdf.union(*parts)


@case("helix-rod", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 0),
      notes="A twisted off-axis rod: a helix, from twist's inexact "
            "field.")
def _helix():
    return sdf.twist(sdf.translate(sdf.cylinder(1.2, 40.0), (5, 0, 0)),
                     0.5)


# ---------------------------------------------------------------------------
# degenerate


for _gap, _tag, _exp in [(1.5, "gap", Expect(2, 0)),
                         (0.5, "gap-half-cell", Expect(2, 0)),
                         (-0.5, "overlap", Expect(1, 0)),
                         (0.0, "tangent", None)]:
    case(f"spheres-{_tag}", "degenerate", dict(cell_mm=0.25),
         [dict(cell_mm=0.25), dict(cell_mm=0.125)], expect=_exp,
         subcell=_exp is None or _gap == 0.5,
         notes="Two spheres of 6 mm "
               + (f"{abs(_gap):g} cells apart" if _gap > 0 else
                  "overlapping by half a cell" if _gap else
                  "exactly tangent") + " (at the quick tier's cell).")(
        lambda _gap=_gap: sdf.union(
            sdf.translate(sdf.sphere(6.0), (-6.0 - _gap * 0.125, 0, 0)),
            sdf.translate(sdf.sphere(6.0), (6.0 + _gap * 0.125, 0, 0))))


@case("coincident-faces", "degenerate", dict(resolution=64),
      [dict(resolution=64), dict(resolution=128)], expect=Expect(1, 0),
      volume=2000.0 + 125.0 + 75.0 + 125.0,
      notes="Boxes whose faces coincide: a shared face, a flush step and "
            "a box sunk flush into another.")
def _coincident():
    return sdf.union(sdf.box((10, 10, 10)),
                     sdf.translate(sdf.box((10, 10, 10)), (10, 3, 2)),
                     sdf.translate(sdf.box((5, 5, 5)), (2.5, 7.5, 0)),
                     sdf.translate(sdf.box((5, 5, 5)), (12.5, 3, 7.5)),
                     sdf.translate(sdf.box((5, 5, 5)), (-7.5, -2.5, 2.5)))


@case("faces-on-lattice", "degenerate", dict(resolution=40),
      [dict(resolution=40), dict(resolution=80)], expect=Expect(1, 1),
      notes="A 10 mm box with a square hole whose faces lie exactly on "
            "lattice planes, where every corner reads f = 0.",
      rotate=False)
def _on_lattice():
    return sdf.subtract(sdf.box((10, 10, 10)), sdf.box((4, 4, 12)))


@case("nested-shells", "degenerate", dict(cell_mm=0.25),
      [dict(cell_mm=0.25), dict(cell_mm=0.125)], expect=Expect(10, 0),
      notes="Five concentric spherical shells 1 mm thick with 1 mm gaps.")
def _nested():
    return sdf.union(*[sdf.shell(sdf.sphere(r), 1.0)
                       for r in (4.5, 6.5, 8.5, 10.5, 12.5)])


@case("nested-shells-tight", "degenerate", dict(cell_mm=0.25),
      [dict(cell_mm=0.25), dict(cell_mm=0.125)], expect=Expect(10, 0),
      subcell=True,
      notes="Five shells 0.5 mm thick with gaps of 1.5, 1, 0.5 and 0.2 "
            "cells.")
def _nested_tight():
    radii, r = [], 6.0
    for gap in (0.375, 0.25, 0.125, 0.05, 0.0):
        radii.append(r)
        r += 0.5 + gap
    return sdf.union(*[sdf.shell(sdf.sphere(r), 0.5) for r in radii[:5]])


@case("thin-bridge", "degenerate", dict(cell_mm=0.25),
      [dict(cell_mm=0.25), dict(cell_mm=0.125)], expect=Expect(1, 0),
      subcell=True,
      notes="Two blocks joined by sheets 2, 1, 0.5 and 0.25 cells thick.")
def _bridge():
    parts = [sdf.translate(sdf.box((6, 20, 6)), (-8, 0, 0)),
             sdf.translate(sdf.box((6, 20, 6)), (8, 0, 0))]
    for i, t in enumerate((0.5, 0.25, 0.125, 0.0625)):
        parts.append(sdf.translate(sdf.box((12, 3, t)),
                                   (0, -7.5 + 5 * i, 0)))
    return sdf.union(*parts)


@case("edge-touching-cubes", "degenerate", dict(resolution=64),
      [dict(resolution=64), dict(resolution=128)],
      subcell=True,
      notes="Two cubes sharing only an edge: non-manifold true solid.")
def _edge_touch():
    return sdf.union(sdf.translate(sdf.box((8, 8, 8)), (-4, -4, 0)),
                     sdf.translate(sdf.box((8, 8, 8)), (4, 4, 0)))


@case("sliver-cut", "degenerate", dict(resolution=96),
      [dict(resolution=96), dict(resolution=192)], expect=Expect(1, 0),
      notes="A block cut by a plane 1 degree off its top face, leaving a "
            "sliver that tapers to nothing.")
def _sliver():
    a = math.radians(1.0)
    return sdf.intersect(sdf.box((30, 20, 10)),
                         sdf.half_space((math.sin(a), 0, math.cos(a)), 4.8))


# ---------------------------------------------------------------------------
# scale


@case("plate-tiny-bosses", "scale", dict(cell_mm=0.25),
      [dict(cell_mm=0.25), dict(cell_mm=0.1)], expect=Expect(1, 0),
      subcell=True,
      notes="A 60 mm plate with 40 bosses from 3 mm down to 0.1 mm "
            "across.")
def _bosses():
    parts = [sdf.box((60, 60, 3))]
    rng = np.random.default_rng(3)
    for i, d in enumerate(np.geomspace(3.0, 0.1, 40)):
        x, y = rng.uniform(-26, 26, 2)
        parts.append(sdf.translate(sdf.cylinder(float(d) / 2, 1.5),
                                   (float(x), float(y), 2.0)))
    return sdf.union(*parts)


@case("fine-fillet-block", "scale", dict(cell_mm=0.1),
      [dict(cell_mm=0.1), dict(cell_mm=0.05)], expect=Expect(1, 0),
      notes="A 20 mm block with 0.4 mm rounds: a big flat part with a "
            "small radius everywhere along its edges.")
def _fine_fillet():
    return sdf.rounded_box((20, 15, 10), 0.4)


@case("pimpled-ball", "scale", dict(resolution=160),
      [dict(resolution=160), dict(resolution=320)], expect=Expect(1, 0),
      notes="A 15 mm sphere with 200 bumps of 0.3 to 0.8 mm.")
def _pimples():
    parts = [sdf.sphere(15.0)]
    radii = np.linspace(0.8, 0.3, 200)
    for d, r in zip(_fibonacci(200), radii):
        parts.append(sdf.translate(sdf.sphere(float(r)),
                                   tuple(d * (15.0 + 0.5 * r))))
    return sdf.union(*parts)


# ---------------------------------------------------------------------------
# distorted


@case("squashed-torus", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 1),
      notes="A torus scaled (1, 2.5, 0.4): a non-uniform scale's field "
            "is not a distance.")
def _squashed():
    return sdf.scale(sdf.torus(8.0, 2.0), (1.0, 2.5, 0.4))


for _rate, _tag in [(0.08, "gentle"), (0.35, "tight")]:
    case(f"twisted-bar-{_tag}", "distorted", dict(resolution=128),
         [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 0),
         notes=f"A 4x12 mm bar twisted {_rate} rad/mm.")(
        lambda _rate=_rate: sdf.twist(sdf.box((4, 12, 40)), _rate))


@case("herringbone-twist", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 0),
      notes="An extruded star twisted up to a fold and back.")
def _herring():
    return sdf.twist(sdf.extrude(_star(8, 9.0, 5.0), 20.0), 0.06,
                     fold_z=0.0)


@case("smooth-blob-chain", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 0),
      notes="Eight spheres along a curve, joined by smooth_union with a "
            "large radius.")
def _blob():
    node = None
    for i in range(8):
        t = i / 7
        p = (20 * t - 10, 6 * math.sin(4 * t), 3 * math.cos(5 * t))
        s = sdf.translate(sdf.sphere(2.0 + 1.5 * math.sin(3 * t) ** 2), p)
        node = s if node is None else sdf.smooth_union(node, s, 3.0)
    return node


@case("smooth-subtract-intersect", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 1),
      notes="A box smoothly intersected with a sphere and smoothly bored "
            "through.")
def _smooth_ops():
    body = sdf.smooth_intersect(sdf.box((20, 20, 20)), sdf.sphere(13.0),
                                1.5)
    bore = sdf.cylinder(4.0, 40.0)
    return sdf.smooth_subtract(body, bore, 2.0)


@case("offset-boolean-out", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 1),
      notes="A bored box grown by 1.5 mm.")
def _off_out():
    return sdf.offset(sdf.subtract(sdf.box((20, 20, 10)),
                                   sdf.cylinder(6.0, 20.0)), 1.5)


@case("offset-boolean-in", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 1),
      notes="A bored box shrunk by 1.5 mm: an inexact field inside the "
            "subtract.")
def _off_in():
    return sdf.offset(sdf.subtract(sdf.box((20, 20, 10)),
                                   sdf.cylinder(6.0, 20.0)), -1.5)


@case("polar-wheel", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 12),
      notes="A rim, a hub and twelve spokes from repeat_polar.")
def _wheel():
    spoke = sdf.capsule((3.5, 0, 0), (13.5, 0, 0), 0.7)
    return sdf.union(sdf.torus(14.0, 1.2), sdf.cylinder(4.0, 4.0),
                     sdf.repeat_polar(spoke, 12))


@case("grooved-vase", "distorted", dict(resolution=160),
      [dict(resolution=160), dict(resolution=320)], expect=Expect(1, 0),
      notes="A revolved profile with fine grooves, reaching the axis.")
def _vase():
    pts = [(0.0, -15.0)]
    for i in range(61):
        z = -15 + 30 * i / 60
        r = 8 + 3 * math.sin(z / 5) + (0.4 if i % 2 else 0.0)
        pts.append((r, z))
    pts.append((0.0, 15.0))
    return sdf.revolve(sdf.polygon(pts))


@case("star-pyramid", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 0),
      notes="apex_extrude of a 12-point star: sharp ridges meeting at a "
            "point.")
def _pyramid():
    return sdf.apex_extrude(_star(12, 12.0, 6.0), 15.0, 0.5, 15.0)


@case("repeat-overlap-clipped", "distorted", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      notes="Endlessly repeated overlapping spheres clipped to a box.")
def _repeat_clip():
    return sdf.intersect(sdf.repeat(sdf.sphere(1.7), 3.0),
                         sdf.box((20, 20, 20)))


# ---------------------------------------------------------------------------
# parts


@case("spur-gear", "parts", dict(resolution=160),
      [dict(resolution=160), dict(resolution=320)], expect=Expect(1, 0))
def _spur():
    return sdf.spur_gear(24, 1.5, 8.0)


@case("herringbone-gear", "parts", dict(resolution=160),
      [dict(resolution=160), dict(resolution=320)], expect=Expect(1, 0))
def _herring_gear():
    return sdf.spur_gear(20, 1.5, 10.0, helix_angle_deg=25.0,
                         herringbone=True)


@case("miter-gear", "parts", None, notes="The stage C benchmark gear.",
      expect=Expect(1, 1))
def _miter():
    from yapcad.gears.bevel import StraightBevelGearSpec
    from yapcad.sdf import gears
    spec = StraightBevelGearSpec(teeth=24, mate_teeth=24,
                                 outer_module_mm=1.5, face_width_mm=8.0,
                                 backlash_mm=0.25, bore_diameter_mm=8.4)
    return gears.straight_bevel_gear(
        spec, flank_samples=gears.DEFAULT_FLANK_SAMPLES)


def _miter_cell():
    from yapcad.gears.bevel import StraightBevelGearSpec
    from yapcad.sdf import gears
    spec = StraightBevelGearSpec(teeth=24, mate_teeth=24,
                                 outer_module_mm=1.5, face_width_mm=8.0,
                                 backlash_mm=0.25, bore_diameter_mm=8.4)
    return gears.tip_land(spec, gears.DEFAULT_FLANK_SAMPLES) / 2.5


@case("bolt-and-nut", "parts", dict(cell_mm=0.08),
      [dict(cell_mm=0.08), dict(cell_mm=0.04)], expect=Expect(2, 1),
      notes="An M6 hex bolt and a separate nut, threads and all.")
def _bolt():
    from yapcad.threadgen import metric_profile
    bolt = sdf.hex_bolt(metric_profile(6.0, 1.0), 10.0, 14.0, 4.0, 10.0)
    nut = sdf.translate(
        sdf.hex_nut(metric_profile(6.0, 1.0, internal=True), 10.0, 5.0),
        (14.0, 0, 0))
    return sdf.union(bolt, nut)


@case("cradle-gussets", "parts", dict(cell_mm=0.5),
      [dict(cell_mm=0.5), dict(cell_mm=0.25)], expect=Expect(2, 0),
      notes="The yapRover cradle gussets from the stage C bench.")
def _cradle():
    def wedge(width, h, cx, y0, z0, direction):
        bounds = sdf.translate(sdf.box((width, h, h)),
                               (cx, y0 + direction * h / 2.0, z0 + h / 2.0))
        cube = sdf.rotate(sdf.box((width + 2.0, 4.0 * h, 4.0 * h)),
                          (1, 0, 0), 45.0)
        keep = sdf.translate(cube, (cx, y0 - direction * 1.41421356 * h,
                                    z0 + h - 1.41421356 * h))
        return sdf.intersect(bounds, keep)

    gusset = wedge(20.0, 12.0, 0.0, -36.0, -11.0, -1.0)
    return sdf.subtract(
        sdf.union(sdf.rotate(gusset, (0, 0, 1), -90.0),
                  sdf.rotate(gusset, (0, 0, 1), 90.0)),
        sdf.translate(sdf.box((120.0, 30.0, 20.0)), (0.0, 0.0, 1.0)))


@case("slotted-plate", "parts", dict(cell_mm=0.1),
      [dict(cell_mm=0.1), dict(cell_mm=0.05)], expect=Expect(1, 0),
      notes="The stage C plate: fifteen 0.4 mm slots.")
def _plate():
    cutters = [sdf.translate(sdf.box([0.4, 3.0, 1.0]), [x, 0.0, 1.6])
               for x in np.arange(-8.0, 8.5, 1.1)]
    return sdf.subtract(sdf.box([20.0, 6.0, 4.0]), sdf.union(*cutters))


@case("block-and-bore", "parts", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 0))
def _block_bore():
    return sdf.subtract(sdf.box([20.0, 20.0, 10.0]),
                        sdf.translate(sdf.sphere(6.0), [0.0, 0.0, 5.0]))


@case("bracket", "parts", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)], expect=Expect(1, 3),
      notes="An L bracket of rounded boxes, bored three times and "
            "smoothly gusseted.")
def _bracket():
    base = sdf.rounded_box((40, 20, 4), 1.0)
    wall = sdf.translate(sdf.rounded_box((4, 20, 24), 1.0), (-18, 0, 10))
    gusset = sdf.translate(sdf.rotate(sdf.box((3, 14, 14)), (0, 1, 0), 45),
                           (-14, 0, 4))
    body = sdf.smooth_union(sdf.union(base, wall), gusset, 1.0)
    bores = [sdf.translate(sdf.cylinder(2.5, 10), (x, 0, 0))
             for x in (0.0, 12.0)]
    bores.append(sdf.translate(sdf.rotate(sdf.cylinder(2.5, 10),
                                          (0, 1, 0), 90), (-18, 0, 14)))
    return sdf.subtract(body, sdf.union(*bores))


@case("sphere", "parts", dict(resolution=64),
      [dict(resolution=64), dict(resolution=256)], expect=Expect(1, 0),
      volume=4 / 3 * math.pi * 6.0 ** 3)
def _sphere():
    return sdf.sphere(6.0)


@case("torus", "parts", dict(resolution=64),
      [dict(resolution=64), dict(resolution=256)], expect=Expect(1, 1),
      volume=2 * math.pi ** 2 * 8.0 * 2.0 ** 2)
def _torus():
    return sdf.torus(8.0, 2.0)


for _c in CASES:
    if _c.name == "miter-gear":
        _c.quick = {"cell_mm": None}
        _c.full = [{"cell_mm": None}, {"cell_mm": "half"}]


def resolve_kw(c, kw):
    """``kw`` with the miter gear's cells computed (they need its spec)."""
    kw = dict(kw)
    if c.name == "miter-gear":
        cell = _miter_cell()
        kw["cell_mm"] = cell / 2 if kw.get("cell_mm") == "half" else cell
    return kw


# ---------------------------------------------------------------------------
# Instances


ROTATION = ((1.0, 2.0, 3.0), 31.7)


@dataclass
class Instance:
    case: Case
    name: str
    kw: dict
    rotated: bool = False

    def node(self):
        node = self.case.build()
        if self.rotated:
            node = sdf.rotate(node, *ROTATION)
        return node


def _label(kw):
    if kw.get("cell_mm") not in (None, "half") and "resolution" not in kw:
        return f"c{kw['cell_mm']:g}"
    if "resolution" in kw:
        return f"r{kw['resolution']}"
    return "half" if kw.get("cell_mm") == "half" else ""


def instances(tier):
    """Every instance of every case at ``tier`` ("quick" or "full")."""
    out = []
    for c in CASES:
        if tier == "quick":
            if c.quick is not None:
                out.append(Instance(c, c.name, c.quick))
            continue
        for i, kw in enumerate(c.full):
            label = _label(kw)
            out.append(Instance(c, f"{c.name}@{label}" if label and i
                                else c.name, kw))
        if c.rotate:
            out.append(Instance(c, f"{c.name}@rot", c.full[0], True))
    return out
