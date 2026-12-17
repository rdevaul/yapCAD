"""Degeneracy is a question of shape, asked in one place (#85), and dual
contouring does not leave the slivers and near-coincident vertices that
break float32 consumers (#121)."""

import collections
import io
import struct
import sys
import warnings

import numpy as np
import pytest

from yapcad import sdf
from yapcad.geom import point
from yapcad.geom3d import issolidclosed, solid, surface, translatesolid
from yapcad.geometry_utils import (
    degenerate_faces,
    triangle_is_degenerate,
    triangle_normal,
)
from yapcad.io.stl import write_stl


def _equilateral(scale, offset=(0.0, 0.0, 0.0)):
    ox, oy, oz = offset
    return [(ox, oy, oz), (ox + scale, oy, oz),
            (ox + 0.5 * scale, oy + 0.8660254 * scale, oz)]


@pytest.mark.parametrize("scale", [1e-6, 1e-3, 1.0, 1e3, 1e6])
def test_a_healthy_triangle_has_a_normal_at_any_scale(scale):
    assert triangle_normal(*_equilateral(scale)) is not None
    assert not triangle_is_degenerate(*_equilateral(scale))


@pytest.mark.parametrize("scale", [1e-3, 1.0, 1e3])
def test_a_collinear_triangle_is_degenerate_at_any_scale(scale):
    tri = [(0.0, 0.0, 0.0), (scale, 0.0, 0.0), (0.3 * scale, 1e-12 * scale, 0.0)]
    assert triangle_normal(*tri) is None
    assert triangle_is_degenerate(*tri)


def test_the_floor_follows_the_coordinates_not_the_size():
    # A 0.01 mm triangle that is exactly collinear in exact arithmetic,
    # stored 100 m from the origin: only the representation floor catches
    # the noise its cross product carries.
    rng = np.random.default_rng(3)
    caught = 0
    for _ in range(50):
        d = rng.normal(size=3)
        d /= np.linalg.norm(d)
        base = np.array([1e5, -7e4, 3e4])
        tri = [tuple(base), tuple(base + 0.01 * d), tuple(base + 0.004 * d)]
        caught += triangle_normal(*tri) is None
    assert caught == 50
    # A healthy triangle there still has its normal.
    assert triangle_normal(*_equilateral(0.01, (1e5, -7e4, 3e4))) is not None


def test_vectorised_and_scalar_tests_agree():
    rng = np.random.default_rng(7)
    V = rng.normal(size=(40, 3)) * 10.0
    V[5] = V[4] + 1e-13 * (V[6] - V[4])           # nearly on edge 4-6
    V[9] = 0.5 * (V[8] + V[10])                    # exactly collinear
    faces = [[i, i + 1, i + 2] for i in range(0, 37)]
    mask = degenerate_faces([tuple(v) for v in V], faces)
    expected = [triangle_normal(*(tuple(V[k]) for k in f)) is None for f in faces]
    assert mask.tolist() == expected
    assert sum(expected) >= 2


def test_a_solid_closed_only_by_zero_area_faces_is_not_closed():
    # A tetrahedron with one face split at a point on an edge, giving a
    # zero-area face that keeps the index topology closed.
    pts = [point(0, 0, 0), point(1, 0, 0), point(0, 1, 0), point(0, 0, 1),
           point(0.5, 0, 0)]
    good = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]]
    assert issolidclosed(solid([surface(pts[:4], [[0, 0, 1, 0]] * 4, good)], [], []))
    # Replace face [0, 1, 3] by [0, 4, 3] + [4, 1, 3], and [0, 2, 1] by
    # [0, 2, 4] + [4, 2, 1]: still closed, nothing degenerate.
    split = [[0, 2, 4], [4, 2, 1], [0, 4, 3], [4, 1, 3], [1, 2, 3], [0, 3, 2]]
    assert issolidclosed(solid([surface(pts, [[0, 0, 1, 0]] * 5, split)], [], []))
    # Instead close the split edge with a zero-area sliver [0, 4, 1]: the
    # index topology is closed, but no consumer can use the sliver.
    sliver = [[0, 2, 1], [0, 4, 3], [4, 1, 3], [1, 4, 0], [1, 2, 3], [0, 3, 2]]
    faces_closed = collections.Counter(
        tuple(sorted((f[k], f[(k + 1) % 3]))) for f in sliver for k in range(3))
    assert all(c == 2 for c in faces_closed.values())
    assert not issolidclosed(solid([surface(pts, [[0, 0, 1, 0]] * 5, sliver)], [], []))


# ---------------------------------------------------------------------------
# dual contouring
# ---------------------------------------------------------------------------

BLOCK = sdf.subtract(sdf.box([60, 40, 20]),
                     sdf.translate(sdf.cylinder(6, 30), [10, 5, 0]),
                     sdf.translate(sdf.cylinder(4, 30), [-17, -9, 0]))


def _stl_defects(obj):
    buf = io.BytesIO()
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        write_stl(obj, buf)
    data = buf.getvalue()
    n = struct.unpack("<I", data[80:84])[0]
    index, faces = {}, []
    for i in range(n):
        v = struct.unpack("<12f", data[84 + 50 * i: 84 + 50 * i + 48])[3:]
        faces.append([index.setdefault(v[k:k + 3], len(index)) for k in (0, 3, 6)])
    edges = collections.Counter(
        tuple(sorted((f[k], f[(k + 1) % 3]))) for f in faces for k in range(3))
    return (sum(len(set(f)) < 3 for f in faces),
            sum(c != 2 for c in edges.values()))


def test_no_sub_micron_edges_in_a_lattice_clamped_mesh():
    mesh = sdf.dual_contour(BLOCK, cell_mm=0.5)
    V, F = np.asarray(mesh.vertices), np.asarray(mesh.triangles)
    T = V[F]
    shortest = min(np.linalg.norm(T[:, i] - T[:, j], axis=1).min()
                   for i, j in ((0, 1), (1, 2), (2, 0)))
    assert shortest > 1e-3
    assert not any(sdf.manifold_defects(mesh).values())


@pytest.mark.parametrize("offset", [0.0, 600.0, 5000.0])
def test_a_field_mesh_stays_closed_in_float32_stl_away_from_the_origin(offset):
    solid_ = sdf.to_solid(BLOCK, cell_mm=0.5, refine=False)
    assert _stl_defects(translatesolid(solid_, [offset, 0.0, 0.0])) == (0, 0)


def test_write_stl_warns_when_float32_collapses_an_edge():
    far = 1000.0
    pts = [point(far, 0, 0), point(far + 1e-5, 0, 0), point(far, 1, 0)]
    tri = solid([surface(pts, [[0, 0, 1, 0]] * 3, [[0, 1, 2]])], [], [])
    with pytest.warns(RuntimeWarning, match="float32"):
        write_stl(tri, io.BytesIO())


def _cylinder_on_y(y0, y1, r):
    """A cylinder on the Y axis through (0, *, 270), from y0 to y1."""
    c = sdf.rotate(sdf.cylinder(r, y1 - y0), [1, 0, 0], 90.0)
    return sdf.translate(c, [0.0, (y0 + y1) / 2, 270.0])


#: A hub (r 30) with a boss (r 8) on one end and a bore (r 4.2) through
#: both, reduced from a printed robot-arm part (#143).
HUB = sdf.subtract(
    sdf.union(_cylinder_on_y(-30, 15, 30), _cylinder_on_y(-45, -30, 8)),
    _cylinder_on_y(-60, 60, 4.2))


@pytest.mark.parametrize("adaptive", [False, True])
def test_vertices_clamped_beside_a_seam_leave_no_micrometre_edges(adaptive):
    # Cells either side of the lattice plane next to the seam where the
    # boss meets the hub both clamp their vertices onto it, a few
    # micrometres apart, on the bore wall.  At resolution 90 that left 4
    # such edges (2 with adaptive); they are collapsed.
    mesh = sdf.dual_contour(HUB, resolution=90, adaptive=adaptive)
    V, F = np.asarray(mesh.vertices), np.asarray(mesh.triangles)
    lo, hi = (np.asarray(b) for b in HUB.bounds)
    cell = (hi - lo).max() / 90
    T = V[F]
    shortest = min(np.linalg.norm(T[:, i] - T[:, j], axis=1).min()
                   for i, j in ((0, 1), (1, 2), (2, 0)))
    assert shortest > 1e-3 * cell
    assert not any(sdf.manifold_defects(mesh).values())
    assert len(np.unique(F)) == len(V)


def test_the_hub_stays_closed_in_float32_stl_wherever_it_sits():
    # #143 as reported: two pads far from the hub set the bounds, and so
    # where the lattice falls.  Its 3.5e-6 mm edges run along x, so 300 mm
    # along x rounded them away -- 6 degenerate triangles -- and the
    # simplified solid kept them.
    pads = [sdf.translate(sdf.box([2, 2, 2]), p)
            for p in ([-79, -44, 191], [149, 44, 349])]
    part = sdf.simplify_solid(sdf.to_solid(sdf.union(HUB, *pads),
                                           cell_mm=0.8))
    for offset in (0.0, 300.0):
        assert _stl_defects(translatesolid(part, [offset, 0.0, 0.0])) \
            == (0, 0)


def test_a_short_edge_that_cannot_be_collapsed_safely_is_kept():
    # Collapsing any edge of a tetrahedron leaves two triangles on the same
    # three vertices, which is not a surface: the edge stays.
    from yapcad.sdf.contour import _collapse_short
    V = np.array([[0.0, 0.0, 0.0], [1e-7, 0.0, 0.0], [0.0, 1.0, 0.0],
                  [0.0, 0.0, 1.0]])
    F = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    tris, removed = _collapse_short(V, F, 1e-3)
    assert not removed.any()
    np.testing.assert_array_equal(tris, F)


def test_the_field_miter_gear_has_no_degenerate_faces():
    from yapcad.gears.bevel import (StraightBevelGearSpec,
                                    make_straight_bevel_gear_sdf)
    spec = StraightBevelGearSpec(teeth=24, mate_teeth=24, outer_module_mm=1.5,
                                 face_width_mm=8.0, backlash_mm=0.25,
                                 bore_diameter_mm=8.4)
    for simplify in (False, True):
        gear = make_straight_bevel_gear_sdf(spec, simplify=simplify)
        surf = gear[1][0]
        assert not degenerate_faces(surf[1], surf[3]).any()
        assert issolidclosed(gear)


def test_strokes_thinner_than_a_few_cells_mesh_without_coincident_vertices():
    # Engraved block text at the resolutions #94 reported refused.
    from yapcad.text3d import _text_to_polygons_block
    cutters = []
    for row, text in enumerate(["YAPCAD FIELD TEST", "ENGRAVED PLATE 42"]):
        polys = _text_to_polygons_block(text, 3.0, 1.0)
        width = max(p[1][0] for p in polys)
        for p in polys:
            x0, y0, x1, y1 = p[0][0], p[0][1], p[2][0], p[2][1]
            cutters.append(sdf.translate(
                sdf.box([x1 - x0, y1 - y0, 1.0]),
                [(x0 + x1) / 2 - width / 2, (y0 + y1) / 2 + 3 - row * 6, 2.0]))
    plate = sdf.subtract(sdf.box([70, 20, 4]), sdf.union(*cutters))
    for resolution in (350, 490):
        mesh = sdf.dual_contour(plate, resolution=resolution)
        assert sdf.manifold_defects(mesh) == {
            "boundary": 0, "nonmanifold": 0, "coincident": 0, "degenerate": 0,
            "pinched": 0,
        }, resolution


def _fused_tetrahedra():
    """Four tetrahedra at the corners of a larger one, grown so each pair
    overlaps at the corner they share.  Their outer tips are sharper than
    a cell, and each is sampled as a lone inside corner welded to the body
    at a single vertex."""
    v = 30.0 * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1],
                         [-1, -1, 1]], dtype=float) / (2 * np.sqrt(2))
    parts = []
    for corner in range(4):
        w = 0.5 * (v + v[corner])
        centre = w.mean(axis=0)
        planes = []
        for skip in range(4):
            a, b, c = [w[t] for t in range(4) if t != skip]
            n = np.cross(b - a, c - a)
            n /= np.linalg.norm(n)
            if np.dot(n, centre - a) > 0:
                n = -n
            planes.append(sdf.half_space(tuple(n), float(np.dot(n, a)) + 0.9))
        lo, hi = w.min(axis=0) - 3.5, w.max(axis=0) + 3.5
        box = sdf.translate(sdf.box(tuple(hi - lo)), tuple((hi + lo) / 2))
        parts.append(sdf.intersect(box, *planes))
    return sdf.union(*parts)


@pytest.mark.parametrize("adaptive", [False, True])
def test_sheets_meeting_at_a_vertex_are_parted(adaptive):
    # Every edge is used twice, so no edge count saw these: 4 pinched
    # vertices, one at each tip (the SDF menagerie's fused Sierpinski
    # tetrahedron).
    mesh = sdf.dual_contour(_fused_tetrahedra(), resolution=48,
                            adaptive=adaptive)
    assert not any(sdf.manifold_defects(mesh).values())
    assert _fans_per_vertex(mesh.triangles).max() == 1
    assert solid_closed_by_position(mesh)


def _fans_per_vertex(triangles):
    """How many fans of faces -- joined through edges at the vertex -- each
    vertex has, counted independently of the mesher's own code."""
    around = collections.defaultdict(list)
    for t, tri in enumerate(np.asarray(triangles).tolist()):
        for v in tri:
            around[v].append(t)
    tris = np.asarray(triangles).tolist()
    out = np.zeros(max(around) + 1, dtype=int)
    for v, faces in around.items():
        parent = {f: f for f in faces}

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x
        by_edge = collections.defaultdict(list)
        for f in faces:
            for w in tris[f]:
                if w != v:
                    by_edge[w].append(f)
        for fs in by_edge.values():
            for g in fs[1:]:
                parent[find(g)] = find(fs[0])
        out[v] = len({find(f) for f in faces})
    return out


def test_sheets_stacked_in_one_plane_are_parted_apart():
    # Fins standing on a plate, sharing its top face on a lattice plane:
    # the remnant of that internal wall pinches where two flat sheets lie
    # on each other.  Stepping each copy towards the middle of its fan
    # moved both the same way and left 82 coincident pairs; against each
    # fan's own normal parts them.
    parts = [sdf.box((40, 12, 3))]
    for i, t in enumerate(np.linspace(0.8, 0.1, 15)):
        parts.append(sdf.translate(sdf.box((float(t), 12, 10)),
                                   (-17.5 + 2.5 * i, 0, 6.5)))
    mesh = sdf.dual_contour(sdf.union(*parts), cell_mm=0.2)
    defects = sdf.manifold_defects(mesh)
    assert defects["coincident"] == 0
    assert defects["pinched"] == 0


def test_manifold_defects_counts_a_pinched_vertex():
    # Two tetrahedra sharing one vertex and nothing else.
    V = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
                  [-1, 0, 0], [0, -1, 0], [0, 0, -1]], dtype=float)
    F = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3],
                  [0, 4, 5], [0, 6, 4], [0, 5, 6], [4, 6, 5]])
    mesh = sdf.Mesh(V, np.zeros_like(V), F)
    defects = sdf.manifold_defects(mesh)
    assert defects["pinched"] == 1
    assert defects["boundary"] == defects["nonmanifold"] == 0


def solid_closed_by_position(mesh):
    from yapcad.sdf.convert import mesh_to_surface
    surf = mesh_to_surface(mesh)
    return issolidclosed(solid([surf]))


def _capsule_tree(depth=5, length=10.0, radius=1.4):
    """Capsules branching three ways at each tip, each 0.66 the size of
    its parent: the SDF menagerie's capsule tree."""
    import math
    golden = math.radians(137.5)
    caps = []

    def grow(base, direction, length, radius, level):
        tip = base + direction * length
        caps.append(sdf.capsule(tuple(base), tuple(tip), radius))
        if level == depth:
            return
        helper = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(helper, direction)) > 0.9:
            helper = np.array([0.0, 1.0, 0.0])
        u = np.cross(direction, helper)
        u /= np.linalg.norm(u)
        w = np.cross(direction, u)
        tilt = math.radians(35.0)
        for b in range(3):
            phi = 2 * math.pi * b / 3 + golden * level
            d = (math.cos(tilt) * direction
                 + math.sin(tilt) * (math.cos(phi) * u + math.sin(phi) * w))
            grow(tip, d / np.linalg.norm(d), length * 0.66, radius * 0.66,
                 level + 1)

    grow(np.array([0.0, 0.0, -length]), np.array([0.0, 0.0, 1.0]), length,
         radius, 0)
    return sdf.union(*caps)


def test_a_collinear_triangle_whose_flip_is_blocked_is_collapsed():
    # Three collinear vertices, where flipping the long edge would
    # duplicate an edge that already exists: the flip pass left these (3 at
    # resolution 80).  The middle vertex is merged into the nearer end of
    # the long edge instead.
    mesh = sdf.dual_contour(_capsule_tree(), resolution=80)
    assert not any(sdf.manifold_defects(mesh).values())
    V, F = np.asarray(mesh.vertices), np.asarray(mesh.triangles)
    # No vertex is left without a triangle.
    assert len(np.unique(F)) == len(V)


def _star_pyramid():
    """A 12-point star coned to a point: its ridges are sharp enough that
    two components of one cell pinch at a cell corner."""
    import math
    pts = []
    for i in range(24):
        r = 12.0 if i % 2 == 0 else 6.0
        a = math.pi * i / 12
        pts.append((r * math.cos(a), r * math.sin(a)))
    return sdf.apex_extrude(sdf.polygon(pts, symmetry=12), 15.0, 0.5, 15.0)


@pytest.mark.parametrize("adaptive", [False, True])
@pytest.mark.parametrize("resolution", [48, 96])
def test_a_pinch_at_a_cell_corner_leaves_no_coincident_vertices(
        resolution, adaptive):
    # Two components of one cell that pinch at a point cannot be merged and
    # are moved apart instead.  Both vertices sat on a corner of the cell;
    # clipping them back inside it after the step put both on the same
    # inset point (the SDF menagerie's star pyramid, 8 pairs at 48).
    mesh = sdf.dual_contour(_star_pyramid(), resolution=resolution,
                            adaptive=adaptive)
    assert sdf.manifold_defects(mesh)["coincident"] == 0


def _surfaces(mesh):
    """Edge-connected pieces of a mesh."""
    from yapcad.sdf.contour import _components
    F = np.asarray(mesh.triangles)
    labels = _components(len(mesh.vertices),
                         np.concatenate([F[:, 0], F[:, 1], F[:, 2]]),
                         np.concatenate([F[:, 1], F[:, 2], F[:, 0]]))
    return len(np.unique(labels[np.unique(F)]))


@pytest.mark.parametrize("adaptive", [False, True])
@pytest.mark.parametrize("thickness", [1.0, 0.6, 0.3])
def test_a_fin_standing_on_a_plate_stays_attached(thickness, adaptive):
    # The fin's foot and the plate's top share the plane z = 1, which lands
    # on a lattice plane; the union of exact distances is zero all across
    # the foot, and read as outside that was a sheet of outside between
    # them.  The fin came out as a separate closed surface, with no defect
    # to show for it (the SDF menagerie's fin gradient).
    plate = sdf.box((10.0, 6.0, 2.0))
    fin = sdf.translate(sdf.box((thickness, 6.0, 4.0)), (0.0, 0.0, 3.0))
    mesh = sdf.dual_contour(sdf.union(plate, fin), cell_mm=0.5,
                            adaptive=adaptive)
    assert not any(sdf.manifold_defects(mesh).values())
    assert _surfaces(mesh) == 1
    V, F = np.asarray(mesh.vertices), np.asarray(mesh.triangles)
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    volume = np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0
    assert volume == pytest.approx(120.0 + 24.0 * thickness, rel=1e-9)


def test_a_face_on_a_lattice_plane_is_still_a_surface():
    # Only a zero with material on both sides is settled inside: a cube
    # whose faces all land on lattice planes keeps them.
    mesh = sdf.dual_contour(sdf.box(4.0), cell_mm=0.5)
    V = np.asarray(mesh.vertices)
    assert np.isclose(np.abs(V).max(), 2.0)
    assert _surfaces(mesh) == 1


def test_parts_sharing_a_face_mesh_without_an_internal_wall():
    # A union of exact distances is 0 across the shared face, which used to
    # mesh as two coincident sheets kept apart by one position quantum.
    left = sdf.box((10.0, 10.0, 10.0))
    right = sdf.translate(sdf.box((10.0, 10.0, 10.0)), (10.0, 0.0, 0.0))
    mesh = sdf.dual_contour(sdf.union(left, right), resolution=20)
    V, F = np.asarray(mesh.vertices), np.asarray(mesh.triangles)
    assert not np.isclose(V[F][:, :, 0], 5.0).all(axis=1).any()
    assert not any(sdf.manifold_defects(mesh).values())
    solid_ = sdf.to_solid(sdf.union(left, right), resolution=20)
    from yapcad.geom3d import volumeof
    assert volumeof(solid_) == pytest.approx(2000.0, rel=1e-9)
    assert _stl_defects(translatesolid(solid_, [5000.0, 0.0, 0.0])) == (0, 0)


def _flanged_tube():
    # #128, reduced from a printed robot-arm forearm: a disc unioned onto
    # the closed end of a box tube, its front face exactly on the cavity
    # floor at x = 482.5.  At a 0.5 mm cell a lattice plane lands on that
    # face, and where the disc's rim crosses the cavity's edge two vertices
    # met at one point with two zero-area triangles between them.
    shell = sdf.rounded_box([126.0, 66.0, 54.0], 4.0)
    cavity = sdf.box([127.5, 58.0, 46.0])
    tube = sdf.subtract(sdf.translate(shell, [543.0, -1.0, 250.0]),
                        sdf.translate(cavity, [546.25, -1.0, 250.0]))
    disc = sdf.translate(
        sdf.rotate(sdf.translate(sdf.cylinder(25.0, 8.0), [0, 0, 4.0]),
                   [0, 1, 0], 90.0),
        [474.5, 0.0, 250.0])
    return sdf.union(disc, tube)


@pytest.mark.parametrize("adaptive", [False, True])
def test_a_face_on_a_cavity_floor_meshes_closed(adaptive):
    part = _flanged_tube()
    mesh = sdf.dual_contour(part, cell_mm=0.5, adaptive=adaptive)
    assert not any(sdf.manifold_defects(mesh).values())
    assert _surfaces(mesh) == 1
    # The same part a hair finer, where no lattice plane holds the face.
    near = sdf.dual_contour(part, cell_mm=0.49, adaptive=adaptive)

    def volume(m):
        V, F = np.asarray(m.vertices), np.asarray(m.triangles)
        a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
        return np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0

    assert volume(mesh) == pytest.approx(volume(near), rel=1e-3)
