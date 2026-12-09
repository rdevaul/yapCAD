"""Adaptive dual contouring, stage B of docs/sdf-adaptive-contouring.md:
finest cells merged upward where the surface allows, meshed from the
finest quads with their corners mapped to leaves."""

import json
import math
import pathlib

import numpy as np
import pytest

from yapcad import sdf
from yapcad.construction import get_construction
from yapcad.geom3d import issolidclosed, volumeof
from yapcad.sdf import contour, octree
from yapcad.sdf.convert import adaptive_from_plan
from yapcad.sdf.node import SdfError, meshing_from_construction
from yapcad.sdf.simplify import simplify_finished


def _plate():
    cutters = [sdf.translate(sdf.box([0.4, 3.0, 1.0]), [x, 0.0, 1.6])
               for x in np.arange(-8.0, 8.5, 1.1)]
    return sdf.subtract(sdf.box([20.0, 6.0, 4.0]), sdf.union(*cutters))


def _volume(mesh):
    T = mesh.vertices[mesh.triangles]
    return float(np.einsum("ij,ij->i", T[:, 0],
                           np.cross(T[:, 1], T[:, 2])).sum() / 6.0)


# name: (node, lattice, exact volume or None, volume tolerance at 0.1)
FIXTURES = {
    "box on lattice": (sdf.box([8.0, 8.0, 8.0]), dict(cell_mm=0.5),
                       512.0, 1e-9),
    "box off lattice": (sdf.translate(sdf.box([10.3, 7.1, 4.9]),
                                      [0.37, -0.21, 0.13]),
                        dict(resolution=40), 10.3 * 7.1 * 4.9, 2e-3),
    "sphere": (sdf.sphere(6.0), dict(resolution=48),
               4.0 / 3.0 * math.pi * 216.0, 1e-2),
    "torus": (sdf.torus(8.0, 2.0), dict(resolution=56),
              2.0 * math.pi ** 2 * 8.0 * 4.0, 1e-2),
    "gyroid slab": (sdf.intersect(sdf.gyroid(6.0, 0.8),
                                  sdf.box([20.0, 20.0, 4.0])),
                    dict(resolution=90), None, 5e-3),
    "wall 1.5 cells": (sdf.box([10.0, 10.0, 0.375]), dict(cell_mm=0.25),
                       37.5, 1e-9),
    "pocket": (sdf.subtract(sdf.box([20.0, 20.0, 6.0]),
                            sdf.translate(sdf.box([0.5, 8.0, 3.0]),
                                          [0.0, 0.0, 1.6])),
               dict(cell_mm=0.2), 2400.0 - 0.5 * 8.0 * 2.9, 1e-3),
    "corner pinch": (sdf.union(sdf.box([4.0, 4.0, 4.0]),
                               sdf.translate(sdf.box([4.0, 4.0, 4.0]),
                                             [4.0, 4.0, 0.0])),
                     # Not exact any more: the cubes share an edge, whose
                     # pinched vertices are parted by a thousandth of a cell.
                     dict(resolution=32), 128.0, 1e-4),
    "nested shells": (sdf.union(sdf.shell(sdf.sphere(8.0), 0.6),
                                sdf.sphere(4.0)),
                      dict(resolution=64), None, 1e-2),
    "engraved plate": (_plate(), dict(cell_mm=0.1), None, 1e-3),
}

CLEAN = {"boundary": 0, "nonmanifold": 0, "coincident": 0, "degenerate": 0,
         "pinched": 0}


@pytest.mark.parametrize("name", sorted(FIXTURES))
@pytest.mark.parametrize("tolerance", [0.2, 0.1, 0.05])
def test_fixtures_mesh_closed_and_clean(name, tolerance):
    node, kw, exact, _ = FIXTURES[name]
    mesh = sdf.dual_contour(node, adaptive=True, tolerance=tolerance, **kw)
    assert len(mesh.triangles) > 0
    assert sdf.manifold_defects(mesh) == CLEAN


@pytest.mark.parametrize("name", sorted(FIXTURES))
def test_fixtures_keep_their_volume(name):
    node, kw, exact, rel = FIXTURES[name]
    uniform = sdf.dual_contour(node, **kw)
    mesh = sdf.dual_contour(node, adaptive=True, **kw)
    reference = _volume(uniform) if exact is None else exact
    assert _volume(mesh) == pytest.approx(reference, rel=rel)
    assert len(mesh.triangles) <= len(uniform.triangles)


def test_flat_faces_merge_to_large_leaves():
    node, kw, _, _ = FIXTURES["pocket"]
    uniform = sdf.dual_contour(node, **kw)
    mesh = sdf.dual_contour(node, adaptive=True, **kw)
    assert len(mesh.triangles) < len(uniform.triangles) / 50


def test_thin_features_are_kept():
    # The 0.4 mm strokes are two to four finest cells wide: every one of
    # them must still be cut, to the uniform mesh's depth.
    node, kw, _, _ = FIXTURES["engraved plate"]
    uniform = sdf.dual_contour(node, **kw)
    mesh = sdf.dual_contour(node, adaptive=True, **kw)
    assert _volume(mesh) == pytest.approx(_volume(uniform), rel=1e-4)
    assert len(mesh.triangles) < len(uniform.triangles) / 10
    floor = mesh.vertices[np.isclose(mesh.vertices[:, 2], 1.1, atol=1e-6)]
    for x in np.arange(-8.0, 8.5, 1.1):
        assert np.any(np.abs(floor[:, 0] - x) <= 0.2 + 1e-6), x


def test_no_merging_is_the_uniform_mesh_byte_for_byte():
    node, kw, _, _ = FIXTURES["engraved plate"]
    uniform = sdf.dual_contour(node, **kw)
    mesh = sdf.dual_contour(node, adaptive=True, levels=0, **kw)
    for a, b in zip(uniform, mesh):
        assert a.dtype == b.dtype and a.tobytes() == b.tobytes()


def test_it_is_deterministic():
    node, kw, _, _ = FIXTURES["torus"]
    first = sdf.dual_contour(node, adaptive=True, sampling="octree", **kw)
    second = sdf.dual_contour(node, adaptive=True, **kw)
    for a, b in zip(first, second):
        assert a.tobytes() == b.tobytes()


def test_a_tighter_tolerance_keeps_more_triangles():
    node, kw, _, _ = FIXTURES["torus"]
    counts = [len(sdf.dual_contour(node, adaptive=True, tolerance=t,
                                   **kw).triangles)
              for t in (0.2, 0.1, 0.05)]
    assert counts == sorted(counts) and counts[0] < counts[-1]


@pytest.mark.parametrize("name", ["sphere", "torus", "nested shells"])
@pytest.mark.parametrize("tolerance", [0.05, 0.1, 0.2])
def test_no_triangle_strays_further_than_the_tolerance(name, tolerance):
    # Measured as simplify_mesh measures its own tolerance: |f| sampled
    # across each triangle.  These parts have no sharp edges, so no
    # triangle is exempt.
    from yapcad.sdf.simplify import _max_error
    node, kw, _, _ = FIXTURES[name]
    _, spacing, _ = contour._resolve_region(node, None, kw["resolution"],
                                            None)
    mesh = sdf.dual_contour(node, adaptive=True, tolerance=tolerance, **kw)
    error = _max_error(node, mesh.vertices[mesh.triangles], spacing)
    assert error.max() <= tolerance * spacing


def test_a_triangle_across_a_sharp_edge_is_not_split_for_it(monkeypatch):
    # The pocket's rims are rounded at every cell size; holding them to
    # the tolerance would only cost cells.
    node, kw, _, _ = FIXTURES["pocket"]
    exempt = sdf.dual_contour(node, adaptive=True, tolerance=0.1, **kw)
    monkeypatch.setattr(contour, "_SHARP_EDGE_COSINE", -2.0)
    held = sdf.dual_contour(node, adaptive=True, tolerance=0.1, **kw)
    assert sdf.manifold_defects(held) == CLEAN
    assert len(exempt.triangles) < len(held.triangles)


def test_balance_keeps_neighbouring_leaves_within_a_level(monkeypatch):
    node, kw, _, _ = FIXTURES["engraved plate"]
    seen = {}
    real = octree.merge_cells

    def spy(*args, **kwargs):
        seen["leaves"] = real(*args, **kwargs)
        return seen["leaves"]

    monkeypatch.setattr(octree, "merge_cells", spy)
    sdf.dual_contour(node, adaptive=True, **kw)
    leaves = seen["leaves"]
    # Every pair of leaves whose boxes touch differ by at most one level.
    lo = np.round((leaves.cell_lo - leaves.cell_lo.min(axis=0))
                  / (leaves.size.min())).astype(np.int64)
    span = np.round(leaves.size / leaves.size.min()).astype(np.int64)
    order = np.argsort(-span)
    big = order[: min(200, len(order))]
    for i in big:
        touching = np.all((lo <= lo[i] + span[i])
                          & (lo + span[:, None] >= lo[i]), axis=1)
        assert np.all(leaves.level[i] - leaves.level[touching] <= 1)


def test_topology_test_refuses_a_hidden_bubble():
    # A parent whose only inside point is its centre: the eight children
    # see the bubble, the parent's corners do not.
    values = np.ones((3, 3, 3))
    values[1, 1, 1] = -1.0
    lo = np.zeros((1, 3), dtype=np.int64)
    assert not octree._topology_safe(values, lo, 1)[0]
    values[1, 1, 1] = 1.0
    values[0, 0, 0] = -1.0
    assert octree._topology_safe(values, lo, 1)[0]


def test_collapsed_quads_keep_their_winding():
    quads = np.array([[0, 1, 2, 3], [0, 0, 2, 3], [5, 6, 7, 5],
                      [1, 1, 2, 2], [4, 4, 4, 4]])
    keep, tri = contour._collapse_quads(quads)
    assert keep.tolist() == [[0, 1, 2, 3]]
    assert tri.tolist() == [[0, 2, 3], [5, 6, 7]]


# ---------------------------------------------------------------------------
# to_solid, the record, deferral and simplification
# ---------------------------------------------------------------------------

PART = sdf.subtract(sdf.box([20.0, 20.0, 10.0]),
                    sdf.translate(sdf.sphere(6.0), [0.0, 0.0, 5.0]))


def _record(solid):
    return meshing_from_construction(get_construction(solid))


def test_to_solid_records_the_plan_in_cells():
    solid = sdf.to_solid(PART, resolution=64, adaptive=True,
                         backend="numpy")
    assert issolidclosed(solid)
    assert _record(solid)["adaptive"] == {"coarsest": 2.0,
                                          "tolerance": 0.05}
    uniform = sdf.to_solid(PART, resolution=64, backend="numpy")
    assert "adaptive" not in _record(uniform)
    assert volumeof(solid) == pytest.approx(volumeof(uniform), rel=5e-3)
    assert len(solid[1][0][3]) < len(uniform[1][0][3]) / 5


def test_the_record_regenerates_the_mesh():
    solid = sdf.to_solid(PART, resolution=64, adaptive=True, levels=3,
                         tolerance=0.05, backend="numpy")
    plan = _record(solid)
    again = sdf.to_solid(PART, resolution=plan["resolution"],
                         backend="numpy", **adaptive_from_plan(plan))
    assert again[1][0][1] == solid[1][0][1]
    assert again[1][0][3] == solid[1][0][3]


def test_a_deferred_adaptive_solid_realizes_to_the_same_mesh():
    eager = sdf.to_solid(PART, resolution=64, adaptive=True,
                         backend="numpy")
    deferred = sdf.to_solid(PART, resolution=64, adaptive=True, defer=True)
    assert _record(deferred)["adaptive"] == _record(eager)["adaptive"]
    sdf.realize(deferred, backend="numpy")
    assert deferred[1][0][3] == eager[1][0][3]


def test_a_finished_adaptive_part_is_simplified_by_default(monkeypatch):
    monkeypatch.delenv("YAPCAD_SDF_SIMPLIFY", raising=False)
    solid = sdf.to_solid(PART, resolution=48, adaptive=True)
    simplified = simplify_finished(solid)
    assert simplified is not solid
    assert len(simplified[1][0][3]) < len(solid[1][0][3])
    assert _record(simplified)["adaptive"] == _record(solid)["adaptive"]
    assert simplify_finished(solid, False) is solid
    monkeypatch.setenv("YAPCAD_SDF_SIMPLIFY", "0")
    assert simplify_finished(solid) is solid
    monkeypatch.delenv("YAPCAD_SDF_SIMPLIFY")
    deferred = sdf.to_solid(PART, resolution=48, adaptive=True, defer=True)
    sdf.realize_all([deferred])
    assert "simplify" in _record(deferred)


def test_a_record_that_is_not_a_power_of_two_is_refused():
    with pytest.raises(SdfError, match="power of two"):
        adaptive_from_plan({"resolution": 64,
                            "adaptive": {"coarsest": 3.0, "tolerance": 0.1}})
    assert adaptive_from_plan({"resolution": 64}) == {}


def test_the_plan_survives_a_geometry_document():
    from yapcad.io.geometry_json import geometry_from_json, geometry_to_json
    solid = sdf.to_solid(PART, resolution=24, adaptive=True, levels=2)
    doc = geometry_to_json([solid])
    entry = next(e for e in doc["entities"] if e["type"] == "solid")
    assert entry["representations"]["mesh"]["adaptive"] == {
        "coarsest": 6.0, "tolerance": 0.05}
    jsonschema = pytest.importorskip("jsonschema")
    schema = json.loads((pathlib.Path(__file__).parent.parent / "docs"
                         / "schemas"
                         / "yapcad-geometry-json-v0.3.schema.json"
                         ).read_text())
    jsonschema.validate(json.loads(json.dumps(doc)), schema)
    back = [g for g in geometry_from_json(doc) if g and g[0] == "solid"][0]
    assert _record(back)["adaptive"] == {"coarsest": 6.0,
                                         "tolerance": 0.05}


def test_bad_arguments_are_refused():
    with pytest.raises(SdfError, match="levels"):
        sdf.dual_contour(PART, adaptive=True, levels=-1)
    with pytest.raises(SdfError, match="tolerance"):
        sdf.dual_contour(PART, adaptive=True, tolerance=-0.1)
