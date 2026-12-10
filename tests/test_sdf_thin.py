"""Walls and gaps thinner than a cell, which the corner lattice missed.

A wall thinner than a cell can pass between lattice corners without either
landing inside it, so dual contouring meshes it full of holes, or not at
all; a gap thinner than a cell is closed over, fusing what it separated.
Either way the mesh is closed and manifold, so the manifold check passes
it.  :mod:`yapcad.sdf.thin` finds them in the field, and ``to_solid``'s
``thin`` option warns about them or meshes finer until they are found.

The SDF mesher menagerie (``tools/sdf_menagerie``) found the cases: thin
branching tubes in 233 pieces, nested shells fused across their gaps, a
slot closed over, two spheres half a cell apart meshed as one.
"""

import math
import warnings

import numpy as np
import pytest

from yapcad import sdf
from yapcad.construction import get_construction
from yapcad.sdf import contour
from yapcad.sdf.lattice import DenseLattice
from yapcad.sdf.octree import sample_band
from yapcad.sdf.thin import missed_features


def spheres(gap):
    """Two spheres of radius 5, ``gap`` apart."""
    return sdf.union(sdf.translate(sdf.sphere(5.0), (-5.0 - gap / 2, 0, 0)),
                     sdf.translate(sdf.sphere(5.0), (5.0 + gap / 2, 0, 0)))


#: A plate 0.4 thick, turned off the lattice axes.
PLATE = sdf.rotate(sdf.box((16.0, 16.0, 0.4)), (1, 1, 0), 20.0)

#: A tube with a wall 0.4 thick.
TUBE = sdf.subtract(sdf.cylinder(4.0, 16.0), sdf.cylinder(3.6, 18.0))

_S, _C = math.sin(math.radians(10.0)), math.cos(math.radians(10.0))

#: A 20 degree knife edge: past the last corner inside it, every sharp
#: edge hides a sliver thinner than a cell, at any cell size.
WEDGE = sdf.intersect(sdf.box(20.0), sdf.half_space((_S, _C, 0), 5 * _S),
                      sdf.half_space((_S, -_C, 0), 5 * _S))

#: A cube turned off the lattice axes: sharp edges and corners.
CUBE = sdf.rotate(sdf.box(10.0), (1, 2, 3), 31.7)


def missed(node, resolution, **kw):
    found = {}
    sdf.dual_contour(node, resolution=resolution, diagnostics=found, **kw)
    return found["missed"]


def meshing_of(solid):
    return sdf.meshing_from_construction(get_construction(solid))


# ---------------------------------------------------------------------------
# Finding them
# ---------------------------------------------------------------------------


class TestWhatIsFound:

    def test_a_gap_thinner_than_a_cell_is_found(self):
        # Half a millimetre between the spheres, at a cell of about one:
        # the lattice joins them.
        m = missed(spheres(0.5), 20)
        assert m.checked
        assert m.walls == 0 and m.gaps > 0
        # Where the spheres nearly touch.
        assert np.abs(m.points[:, 0]).max() < 1.0

    def test_the_same_gap_is_not_found_once_the_cell_is_finer(self):
        assert missed(spheres(0.5), 80).gaps == 0

    @pytest.mark.parametrize("part", [PLATE, TUBE], ids=["plate", "tube"])
    def test_a_wall_thinner_than_a_cell_is_found(self, part):
        m = missed(part, 16)
        assert m.walls > 0 and m.gaps == 0
        assert len(m.points) == m.walls

    @pytest.mark.parametrize("part", [PLATE, TUBE], ids=["plate", "tube"])
    def test_a_wall_is_found_until_the_cell_is_thinner_than_it(self, part):
        # 0.4 thick: a cell of about half a millimetre still misses it.
        assert missed(part, 34).walls > 0
        assert missed(part, 68).walls == 0

    @pytest.mark.parametrize("part,resolution", [
        (WEDGE, 40), (WEDGE, 80), (CUBE, 16), (CUBE, 32),
        (sdf.sphere(5.0), 10)], ids=["wedge-40", "wedge-80", "cube-16",
                                     "cube-32", "sphere"])
    def test_the_rounding_of_a_sharp_edge_is_not_counted(self, part,
                                                         resolution):
        # A sharp edge hides a sliver past its last inside corner; a short
        # walk around the tip joins the corners either side, so it is not a
        # wall.
        m = missed(part, resolution)
        assert (m.walls, m.gaps) == (0, 0)

    def test_a_face_two_parts_share_is_not_a_gap(self):
        # The union of exact distances is zero all across the shared face,
        # and probes along it find exactly zero.  Zero is not the other
        # sign from inside: read as a gap, this reported 256 edges, and an
        # M6 bolt's shank, built from parts that share faces, 7952.
        left = sdf.box((10.0, 10.0, 10.0))
        right = sdf.translate(sdf.box((10.0, 10.0, 10.0)), (10.0, 0.0, 0.0))
        m = missed(sdf.union(left, right), 33)
        assert (m.walls, m.gaps) == (0, 0)

    def test_dense_and_sparse_lattices_find_the_same(self):
        origin, spacing, counts = contour._resolve_region(
            TUBE, None, 32, None)
        dense = DenseLattice(contour.sample_corners(TUBE, origin, spacing,
                                                    counts))
        sparse = sample_band(TUBE, origin, spacing, counts)
        a = missed_features(TUBE, dense, origin, spacing)
        b = missed_features(TUBE, sparse, origin, spacing)
        assert a.walls > 0
        assert (a.walls, a.gaps) == (b.walls, b.gaps)
        np.testing.assert_array_equal(a.points, b.points)

    def test_a_field_with_no_usable_lipschitz_bound_is_not_looked_at(
            self, monkeypatch):
        part = spheres(0.5)
        monkeypatch.setattr(type(part), "lipschitz",
                            property(lambda self: math.inf))
        origin, spacing, counts = contour._resolve_region(
            part, None, 20, None)
        lattice = DenseLattice(contour.sample_corners(
            part, origin, spacing, counts, prune=False))
        m = missed_features(part, lattice, origin, spacing)
        assert not m.checked and (m.walls, m.gaps) == (0, 0)


class TestTheMeshIsUnchanged:

    @pytest.mark.parametrize("adaptive", [False, True])
    @pytest.mark.parametrize("sampling", ["chunks", "octree"])
    def test_looking_does_not_change_the_mesh(self, adaptive, sampling):
        plain = sdf.dual_contour(TUBE, resolution=32, adaptive=adaptive,
                                 sampling=sampling)
        found = {}
        looked = sdf.dual_contour(TUBE, resolution=32, adaptive=adaptive,
                                  sampling=sampling, diagnostics=found)
        assert found["missed"].walls > 0
        for a, b in zip(plain, looked):
            np.testing.assert_array_equal(a, b)


# ---------------------------------------------------------------------------
# to_solid's thin option
# ---------------------------------------------------------------------------


class TestToSolid:

    def test_by_default_it_does_not_look(self, monkeypatch):
        import yapcad.sdf.thin as thin

        def fail(*args, **kwargs):
            raise AssertionError("looked for thin features")

        monkeypatch.setattr(thin, "missed_features", fail)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            sdf.to_solid(spheres(0.5), resolution=20)

    def test_warn_warns_and_keeps_the_cell(self):
        with pytest.warns(RuntimeWarning, match="gaps thinner than a cell"):
            part = sdf.to_solid(spheres(0.5), resolution=20, thin="warn")
        assert meshing_of(part)["resolution"] == 20

    def test_the_warning_says_where_and_what_to_pass(self):
        with pytest.warns(RuntimeWarning) as caught:
            sdf.to_solid(spheres(0.5), resolution=20, thin="warn")
        message = str(caught[0].message)
        assert "thin='refine'" in message and "cell_mm=" in message
        assert "between (" in message

    def test_refine_meshes_finer_until_nothing_is_missed(self):
        with pytest.warns(RuntimeWarning, match="so it refined") as caught:
            part = sdf.to_solid(TUBE, resolution=16, thin="refine")
        assert meshing_of(part)["resolution"] == 64
        # Refined, and nothing left to warn about.
        assert len(caught) == 1
        assert missed(TUBE, 64).walls == 0

    def test_refine_keeps_the_finest_mesh_if_the_limit_comes_first(self):
        with pytest.warns(RuntimeWarning) as caught:
            part = sdf.to_solid(TUBE, resolution=16, thin="refine",
                                refine_limit=32)
        assert meshing_of(part)["resolution"] == 32
        assert part[1]          # a mesh, not a refusal
        assert "raise refine_limit above 32" in str(caught[-1].message)

    def test_refine_false_only_warns(self):
        with pytest.warns(RuntimeWarning, match="pass refine=True"):
            part = sdf.to_solid(TUBE, resolution=16, thin="refine",
                                refine=False)
        assert meshing_of(part)["resolution"] == 16

    def test_a_part_with_nothing_thin_does_not_refine(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            part = sdf.to_solid(CUBE, resolution=16, thin="refine")
        assert meshing_of(part)["resolution"] == 16

    def test_a_compound_refines_for_any_of_its_bodies(self):
        both = sdf.compound(sdf.translate(CUBE, (-20.0, 0.0, 0.0)),
                            sdf.translate(TUBE, (20.0, 0.0, 0.0)))
        with pytest.warns(RuntimeWarning, match="so it refined"):
            part = sdf.to_solid(both, resolution=40, thin="refine")
        assert meshing_of(part)["resolution"] > 40

    def test_anything_else_is_refused(self):
        with pytest.raises(sdf.SdfError, match="thin must be"):
            sdf.to_solid(CUBE, resolution=16, thin="yes")

    def test_a_deferred_plan_carries_it_and_realize_uses_it(self):
        lazy = sdf.to_solid(TUBE, resolution=16, thin="refine", defer=True)
        assert sdf.deferred_plan(lazy)["thin"] == "refine"
        with pytest.warns(RuntimeWarning, match="so it refined"):
            sdf.realize(lazy)
        assert meshing_of(lazy)["resolution"] == 64
        # A finished mesh records the resolution, which is enough.
        assert "thin" not in meshing_of(lazy)

    def test_a_plan_without_it_records_nothing(self):
        lazy = sdf.to_solid(TUBE, resolution=16, defer=True)
        assert "thin" not in sdf.deferred_plan(lazy)

    def test_the_plan_survives_geometry_json(self):
        from yapcad.io.geometry_json import (geometry_from_json,
                                             geometry_to_json)
        lazy = sdf.to_solid(TUBE, resolution=16, thin="warn", defer=True)
        back = geometry_from_json(geometry_to_json([lazy]))[0]
        assert sdf.deferred_plan(back)["thin"] == "warn"
