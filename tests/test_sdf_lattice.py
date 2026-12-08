"""The sparse band (stage B2 of docs/sdf-adaptive-contouring.md): octree
sampling held in bricks, so memory follows the surface, and the same mesh
byte for byte."""

import math
import tracemalloc

import numpy as np
import pytest

from yapcad import sdf
from yapcad.sdf import contour, octree
from yapcad.sdf.lattice import BrickIndex, DenseLattice, SparseLattice


def _region(node, resolution):
    return contour._resolve_region(node, None, resolution, None)


TORUS = sdf.torus(8.0, 2.0)


def test_brick_slots_are_unique_and_round_trip():
    index = BrickIndex((20, 9, 33))
    rng = np.random.default_rng(1)
    ijk = [rng.integers(0, n, 500) for n in (20, 9, 33)]
    assert np.all(index.slots(*ijk) < 0)
    slot = index.slots(*ijk, allocate=True)
    assert np.all(slot >= 0) and len(index) % BrickIndex.SLOTS == 0
    back = index.points(slot)
    for a in range(3):
        assert np.array_equal(back[a], ijk[a])
    flat = (ijk[0] * 9 + ijk[1]) * 33 + ijk[2]
    assert len(np.unique(slot)) == len(np.unique(flat))
    # Asking again allocates nothing.
    before = len(index)
    assert np.array_equal(index.slots(*ijk, allocate=True), slot)
    assert len(index) == before


def test_the_band_holds_the_samples_the_dense_octree_takes():
    origin, spacing, counts = _region(TORUS, 56)
    dense = octree.sample_corners_octree(TORUS, origin, spacing, counts)
    band = octree.sample_band(TORUS, origin, spacing, counts)
    assert isinstance(band, SparseLattice)
    assert band.band_evaluations == dense.corner_evaluations
    held = np.flatnonzero(~np.isnan(band.values))
    ijk = band.index.points(held)
    assert np.array_equal(band.values[held], dense.values[ijk])


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_the_band_finds_every_crossing_in_order(axis):
    origin, spacing, counts = _region(TORUS, 56)
    dense = DenseLattice(contour.sample_corners(TORUS, origin, spacing,
                                                counts, prune=False))
    band = octree.sample_band(TORUS, origin, spacing, counts)
    for a, b in zip(dense.crossings(axis), band.crossings(axis)):
        assert np.array_equal(a, b)


def test_a_corner_outside_the_band_is_evaluated_with_its_sign():
    origin, spacing, counts = _region(TORUS, 56)
    dense = contour.sample_corners(TORUS, origin, spacing, counts,
                                   prune=False)
    band = octree.sample_band(TORUS, origin, spacing, counts)
    rng = np.random.default_rng(2)
    ijk = [rng.integers(0, c + 1, 2000) for c in counts]
    got = band.at(*ijk)
    assert band.late_evaluations > 0
    assert np.array_equal(got, dense[tuple(ijk)])
    # Held now: asking again evaluates nothing more.
    late = band.late_evaluations
    assert np.array_equal(band.at(*ijk), got)
    assert band.late_evaluations == late


def test_a_large_empty_box_costs_almost_nothing():
    # A dense lattice of this region is 401 ** 3 corners, half a gigabyte.
    node = sdf.sphere(2.0)
    bounds = [[-50.0, -50.0, -50.0], [50.0, 50.0, 50.0]]
    tracemalloc.start()
    try:
        mesh = sdf.dual_contour(node, bounds=bounds, resolution=400,
                                sampling="octree", backend="numpy")
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert sdf.manifold_defects(mesh)["boundary"] == 0
    assert peak < 50 * 2 ** 20
    uniform = sdf.dual_contour(node, bounds=bounds, resolution=400,
                               backend="numpy")
    for a, b in zip(uniform, mesh):
        assert a.tobytes() == b.tobytes()


def test_auto_uses_the_band_for_a_large_lattice(monkeypatch):
    node, kw = TORUS, dict(resolution=40)
    chunks = sdf.dual_contour(node, sampling="chunks", **kw)
    used = []
    real = octree.sample_band

    def spy(*args, **kwargs):
        used.append(True)
        return real(*args, **kwargs)

    monkeypatch.setattr(octree, "sample_band", spy)
    small = sdf.dual_contour(node, **kw)
    assert not used
    monkeypatch.setattr(contour, "SPARSE_SAMPLING_CORNERS", 1000)
    large = sdf.dual_contour(node, **kw)
    assert used
    for mesh in (small, large):
        for a, b in zip(chunks, mesh):
            assert a.tobytes() == b.tobytes()


def test_adaptive_meshes_are_the_same_from_the_band():
    node = sdf.subtract(sdf.box([20.0, 20.0, 10.0]),
                        sdf.translate(sdf.sphere(6.0), [0.0, 0.0, 5.0]))
    a = sdf.dual_contour(node, resolution=64, adaptive=True,
                         sampling="chunks")
    b = sdf.dual_contour(node, resolution=64, adaptive=True,
                         sampling="octree")
    assert len(a.triangles) > 0
    for x, y in zip(a, b):
        assert x.tobytes() == y.tobytes()


def test_a_field_with_no_bound_gets_a_dense_lattice(monkeypatch):
    monkeypatch.setattr(octree, "_usable_lipschitz", lambda node: False)
    origin, spacing, counts = _region(TORUS, 24)
    lattice = octree.sample_band(TORUS, origin, spacing, counts)
    assert isinstance(lattice, DenseLattice)
    assert lattice.shape == tuple(c + 1 for c in counts)
    assert math.prod(lattice.shape) == lattice.values.size
