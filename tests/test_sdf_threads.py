"""Helical threads and hex nuts as fields.

The swept-mesh nut from ``metric_hex_nut`` is not a closed solid, so it
cannot be measured or combined reliably.  The field nut is the same part --
same thread profile, from ``threadgen``'s own definition -- as a closed,
SDF-authoritative solid.
"""

import json
import math

import numpy as np
import pytest

from yapcad import sdf
from yapcad.fasteners import metric_hex_nut
from yapcad.fasteners.builders import _make_profile_from_catalog
from yapcad.fasteners.catalog import get_nut_data
from yapcad.geom3d import issolidclosed, volumeof
from yapcad.metadata import get_solid_metadata
from yapcad.threadgen import ThreadProfile

M8 = get_nut_data("metric_coarse", "M8", "6H")
M8_THREAD = _make_profile_from_catalog(M8["thread"], internal=True)
WF, T = M8["body"]["width_across_flats"], M8["body"]["thickness"]


def run_out(radius, z, z0, z1, lead, r0, r1):
    """A thread's radius where it runs out, as
    :func:`yapcad.threadgen.sample_thread_profile` has it: over a fifth of
    a lead at each end it moves in a straight line to ``r0`` or ``r1``."""
    run = 0.2 * lead
    blend = np.clip(np.minimum((z - z0) / run, (z1 - z) / run), 0.0, 1.0)
    toward = np.where(z < 0.5 * (z0 + z1), r0, r1)
    return blend * radius + (1.0 - blend) * toward


def countersunk(radius, z, spec, t):
    """A nut's bore: at each face it opens to a thread depth beyond the
    major radius."""
    beyond = spec.D_nominal / 2.0 + spec.thread_depth_ratio * spec.P_pitch
    return run_out(radius, z, 0.0, t, spec.P_pitch * spec.starts,
                   beyond, beyond)


def in_nut(q, spec, wf, hand=1.0, taper=None):
    """Independent point classification: inside the hexagon, outside the
    helical hole r < R(u).  ``taper`` is the nut's thickness when its
    thread runs out at the faces."""
    prof = np.array(sdf.thread_profile(spec))
    pitch = spec.P_pitch
    lead = pitch * spec.starts
    r = np.hypot(q[:, 0], q[:, 1])
    theta = np.arctan2(q[:, 1], q[:, 0])
    u = np.mod(q[:, 2] - hand * lead * theta / (2 * math.pi), pitch)
    flats = np.max([q[:, 0] * math.cos(k * math.pi / 3)
                    + q[:, 1] * math.sin(k * math.pi / 3)
                    for k in range(6)], axis=0)
    radius = np.interp(u, prof[:, 0], prof[:, 1])
    if taper is not None:
        radius = countersunk(radius, q[:, 2], spec, taper)
    return (flats <= wf / 2) & (r > radius)


def analytic_volume(spec, wf, t):
    """Hexagon prism less the hole, whose section at each height has area
    pi mean(R^2) over a pitch."""
    prof = np.array(sdf.thread_profile(spec))
    u = np.linspace(0, spec.P_pitch, 2001)
    z = (np.arange(4000) + 0.5) * t / 4000
    radius = countersunk(np.interp(u, prof[:, 0], prof[:, 1])[None, :],
                         z[:, None], spec, t)
    hole = math.pi * t * np.mean(radius ** 2)
    return 2 * math.sqrt(3) * (wf / 2) ** 2 * t - hole


def sample(n, seed=0):
    rng = np.random.default_rng(seed)
    return rng.uniform([-WF * 0.6, -WF * 0.6, 0.0], [WF * 0.6, WF * 0.6, T],
                       (n, 3))


def test_thread_profile_matches_threadgen():
    from yapcad.threadgen import _radius_at
    prof = np.array(sdf.thread_profile(M8_THREAD))
    for u in np.linspace(0, M8_THREAD.P_pitch, 97):
        assert np.interp(u, prof[:, 0], prof[:, 1]) == pytest.approx(
            _radius_at(M8_THREAD, u, u), abs=1e-12)


@pytest.mark.parametrize("ends", ["taper", "square"])
@pytest.mark.parametrize("hand,starts", [("right", 1), ("left", 1),
                                         ("right", 2)])
def test_nut_field_classifies_every_point_correctly(hand, starts, ends):
    spec = ThreadProfile(D_nominal=M8_THREAD.D_nominal,
                         P_pitch=M8_THREAD.P_pitch,
                         crest_flat_ratio=M8_THREAD.crest_flat_ratio,
                         root_flat_ratio=M8_THREAD.root_flat_ratio,
                         thread_depth_ratio=M8_THREAD.thread_depth_ratio,
                         handedness=hand, starts=starts, internal=True)
    node = sdf.hex_nut(spec, WF, T, thread_ends=ends)
    q = sample(100000)
    expected = in_nut(q, spec, WF, 1.0 if hand == "right" else -1.0,
                      taper=T if ends == "taper" else None)
    assert np.array_equal(sdf.evaluate(node, q) < 0, expected)


def test_the_axis_is_inside_the_hole():
    """The guard-radius blend once had its sign flipped, putting a thin
    spurious cylinder of material along the axis."""
    node = sdf.hex_nut(M8_THREAD, WF, T)
    axis = np.column_stack([np.zeros(50), np.zeros(50),
                            np.linspace(0.1, T - 0.1, 50)])
    assert np.all(sdf.evaluate(node, axis) > 3.0)       # well outside


def test_the_lipschitz_bound_holds():
    node = sdf.hex_nut(M8_THREAD, WF, T)
    a = sample(20000, seed=1)
    b = a + np.random.default_rng(2).normal(scale=0.05, size=a.shape)
    ratio = np.abs(sdf.evaluate(node, a) - sdf.evaluate(node, b)) / \
        np.linalg.norm(a - b, axis=1)
    assert ratio.max() <= node.lipschitz


def test_sdf_nut_is_closed_and_has_the_analytic_volume():
    nut = metric_hex_nut("M8", representation="sdf")
    assert issolidclosed(nut)
    assert sdf.is_sdf_solid(nut)
    assert volumeof(nut) == pytest.approx(analytic_volume(M8_THREAD, WF, T),
                                          rel=1e-3)
    meta = get_solid_metadata(nut)
    assert "hex_nut" in meta.get("tags", []) and meta["hex_nut"]["pitch"]


def test_the_nut_tree_is_small_and_round_trips():
    node = sdf.hex_nut(M8_THREAD, WF, T)
    doc = sdf.tree_to_json(node)
    assert len(json.dumps(doc)) < 1000
    assert sdf.tree_from_json(doc) == node


def test_mesh_remains_the_default_and_bad_choices_are_refused():
    assert not sdf.is_sdf_solid(metric_hex_nut("M8"))
    with pytest.raises(ValueError, match="representation"):
        metric_hex_nut("M8", representation="voxels")


def test_thread_validation():
    good = sdf.thread_profile(M8_THREAD)
    with pytest.raises(sdf.SdfError, match="pitch"):
        sdf.thread(good, 0.0)
    with pytest.raises(sdf.SdfError, match="u = pitch"):
        sdf.thread(good, 2.0)
    with pytest.raises(sdf.SdfError, match="hand"):
        sdf.thread(good, M8_THREAD.P_pitch, hand="up")
    with pytest.raises(sdf.SdfError, match="wider"):
        sdf.hex_nut(M8_THREAD, 7.0, T)


# ---------------------------------------------------------------------------
# hex bolt
# ---------------------------------------------------------------------------


def bolt_node(length=20.0, thread_ends="taper"):
    from yapcad.fasteners.catalog import get_bolt_data
    data = get_bolt_data("metric_coarse", "M8", "6g")
    spec = _make_profile_from_catalog(data["thread"], internal=False)
    head = data["head"]
    node = sdf.hex_bolt(spec, 14.0, length, head["head_height"],
                        head["width_across_flats"],
                        washer_thickness=head.get("washer_face_thickness",
                                                  0.5),
                        washer_diameter=head.get("washer_face_diameter"),
                        thread_ends=thread_ends)
    return node, spec


def in_bolt(q, node, spec):
    p = node.p
    prof = np.array(sdf.thread_profile(spec))
    r = np.hypot(q[:, 0], q[:, 1])
    theta = np.arctan2(q[:, 1], q[:, 0])
    z = q[:, 2]
    u = np.mod(z - spec.P_pitch * theta / (2 * math.pi), spec.P_pitch)
    lt, ls = p["thread_length"], p["shank_length"]
    top = ls + p["washer_thickness"]
    flats = np.max([q[:, 0] * math.cos(k * math.pi / 3)
                    + q[:, 1] * math.sin(k * math.pi / 3)
                    for k in range(6)], axis=0)
    radius = np.interp(u, prof[:, 0], prof[:, 1])
    if p.get("thread_ends") == "taper":
        # Down to the root at the tip, up to the crest at the shank.
        radius = run_out(radius, z, 0.0, lt, spec.P_pitch, prof[:, 1].min(),
                         prof[:, 1].max())
    threaded = (z >= 0) & (z <= lt) & (r < radius)
    shank = (z > lt) & (z <= ls) & (r < p["shank_diameter"] / 2)
    washer = (z > ls) & (z <= top) & (r < p["washer_diameter"] / 2)
    head = (z > top) & (z <= top + p["head_height"]) & \
        (flats <= p["head_flat"] / 2)
    return threaded | shank | washer | head


@pytest.mark.parametrize("ends", ["taper", "square"])
def test_bolt_field_classifies_every_point_correctly(ends):
    node, spec = bolt_node(thread_ends=ends)
    lo, hi = node.bounds
    q = np.random.default_rng(7).uniform(lo, hi, (100000, 3))
    assert np.array_equal(sdf.evaluate(node, q) < 0, in_bolt(q, node, spec))


def test_sdf_bolt_is_closed_with_the_analytic_volume():
    from yapcad.fasteners import metric_hex_bolt
    from yapcad.construction import get_construction
    _, spec = bolt_node()
    bolt = metric_hex_bolt("M8", 20.0, thread_length=14.0,
                           representation="sdf")
    assert issolidclosed(bolt)
    node = sdf.from_construction(get_construction(bolt))
    assert node.kind == "hex_bolt"
    p = node.p
    prof = np.array(sdf.thread_profile(spec))
    u = np.linspace(0, spec.P_pitch, 200001)
    thread = math.pi * np.mean(np.interp(u, prof[:, 0], prof[:, 1]) ** 2) \
        * p["thread_length"]
    shank = math.pi * (p["shank_diameter"] / 2) ** 2 * \
        (p["shank_length"] - p["thread_length"])
    washer = math.pi * (p["washer_diameter"] / 2) ** 2 * p["washer_thickness"]
    head = 2 * math.sqrt(3) * (p["head_flat"] / 2) ** 2 * p["head_height"]
    assert volumeof(bolt) == pytest.approx(thread + shank + washer + head,
                                           rel=2e-3)


def test_bolt_validation():
    _, spec = bolt_node()
    with pytest.raises(sdf.SdfError, match="longer"):
        sdf.hex_bolt(spec, 30.0, 20.0, 5.3, 13.0)
    with pytest.raises(sdf.SdfError, match="positive"):
        sdf.hex_bolt(spec, 10.0, 20.0, 0.0, 13.0)
