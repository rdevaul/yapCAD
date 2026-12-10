"""Thread fit: where a catalog thread sits in its tolerance class, and the
clearance a fabrication process needs on top of it.

The fasteners used to be modelled with flanks of 28.7 degrees on the bolt
and 33.3 on the nut, both at their maximum material limits and from a
tolerance table that was not ISO 965's.  A bolt and its nut were 7 to 10
microns apart at the closest point: correct on paper, and unusable from any
printer.  These tests pin the profile to the standard and the clearance
parameter to what it says it does.
"""

import math

import numpy as np
import pytest

from yapcad.fasteners import (
    default_clearance,
    get_bolt_data,
    get_nut_data,
    metric_hex_bolt,
    metric_hex_nut,
    thread_limits,
)
from yapcad.fasteners.builders import _make_profile_from_catalog

#: Published ISO 965-2 limits of size, mm: 6g major (max, min), 6g pitch
#: (max, min), 6H pitch (min, max), 6H minor (min, max).
ISO_965 = {
    "M3": ((2.980, 2.874), (2.655, 2.580), (2.675, 2.775), (2.459, 2.599)),
    "M4": ((3.978, 3.838), (3.523, 3.433), (3.545, 3.663), (3.242, 3.422)),
    "M5": ((4.976, 4.826), (4.456, 4.361), (4.480, 4.605), (4.134, 4.334)),
    "M6": ((5.974, 5.794), (5.324, 5.212), (5.350, 5.500), (4.917, 5.153)),
    "M8": ((7.972, 7.760), (7.160, 7.042), (7.188, 7.348), (6.647, 6.912)),
    "M10": ((9.968, 9.732), (8.994, 8.862), (9.026, 9.206), (8.376, 8.676)),
    "M12": ((11.966, 11.701), (10.829, 10.679), (10.863, 11.063),
            (10.106, 10.441)),
    "M14": ((13.962, 13.682), (12.663, 12.503), (12.701, 12.913),
            (11.835, 12.210)),
    "M16": ((15.962, 15.682), (14.663, 14.503), (14.701, 14.913),
            (13.835, 14.210)),
    "M18": ((17.958, 17.623), (16.334, 16.164), (16.376, 16.600),
            (15.294, 15.744)),
    "M20": ((19.958, 19.623), (18.334, 18.164), (18.376, 18.600),
            (17.294, 17.744)),
    "M22": ((21.958, 21.623), (20.334, 20.164), (20.376, 20.600),
            (19.294, 19.744)),
    "M24": ((23.952, 23.577), (22.003, 21.803), (22.051, 22.316),
            (20.752, 21.252)),
}


def bolt_thread(size):
    return get_bolt_data("metric_coarse", size, "6g")["thread"]


def nut_thread(size):
    return get_nut_data("metric_coarse", size, "6H")["thread"]


@pytest.fixture(autouse=True)
def no_ambient_clearance(monkeypatch):
    monkeypatch.delenv("YAPCAD_FASTENER_CLEARANCE", raising=False)


# -- the tolerance class ------------------------------------------------------

@pytest.mark.parametrize("size", sorted(ISO_965))
def test_the_two_ends_of_the_class_are_the_published_limits(size):
    major, pitch, nut_pitch, nut_minor = ISO_965[size]
    for position, end in ((0.0, 0), (1.0, 1)):
        bolt = thread_limits(bolt_thread(size), False, position, 0.0)
        nut = thread_limits(nut_thread(size), True, position, 0.0)
        assert bolt["major"] == pytest.approx(major[end], abs=1.1e-3)
        assert bolt["pitch"] == pytest.approx(pitch[end], abs=1.1e-3)
        assert nut["pitch"] == pytest.approx(nut_pitch[end], abs=1.1e-3)
        assert nut["minor"] == pytest.approx(nut_minor[end], abs=1.1e-3)


@pytest.mark.parametrize("size", sorted(ISO_965))
@pytest.mark.parametrize("position", [0.0, 0.25, 0.5, 0.75, 1.0])
def test_every_position_is_within_the_class(size, position):
    major, pitch, nut_pitch, nut_minor = ISO_965[size]
    bolt = thread_limits(bolt_thread(size), False, position, 0.0)
    nut = thread_limits(nut_thread(size), True, position, 0.0)
    slack = 1.1e-3
    assert major[1] - slack <= bolt["major"] <= major[0] + slack
    assert pitch[1] - slack <= bolt["pitch"] <= pitch[0] + slack
    assert nut_pitch[0] - slack <= nut["pitch"] <= nut_pitch[1] + slack
    assert nut_minor[0] - slack <= nut["minor"] <= nut_minor[1] + slack
    # The nut's major diameter has only a lower limit: the nominal size.
    assert nut["major"] >= float(size[1:]) - slack


def test_the_default_is_the_middle_of_the_class():
    major, pitch, _, _ = ISO_965["M10"]
    bolt = thread_limits(bolt_thread("M10"))
    assert bolt["tolerance_position"] == 0.5
    assert bolt["pitch"] == pytest.approx(sum(pitch) / 2.0, abs=1e-3)
    assert bolt["major"] == pytest.approx(sum(major) / 2.0, abs=1e-3)


@pytest.mark.parametrize("position", [-0.1, 1.5])
def test_a_position_outside_the_class_is_refused(position):
    with pytest.raises(ValueError, match="tolerance_position"):
        thread_limits(bolt_thread("M8"), False, position)


# -- the profile --------------------------------------------------------------

@pytest.mark.parametrize("size", ["M4", "M8", "M20"])
@pytest.mark.parametrize("internal", [False, True])
@pytest.mark.parametrize("clearance", [0.0, 0.1])
def test_flanks_are_sixty_degrees(size, internal, clearance):
    """The old profile's flanks were 28.7 degrees on the bolt and 33.3 on
    the nut, so the two met on a line and not on a face."""
    data = nut_thread(size) if internal else bolt_thread(size)
    profile = _make_profile_from_catalog(data, internal=internal,
                                         clearance=clearance)
    pitch = profile.P_pitch
    run = (1.0 - profile.crest_flat_ratio - profile.root_flat_ratio) \
        * pitch / 2.0
    depth = profile.thread_depth_ratio * pitch
    assert math.degrees(math.atan(run / depth)) == pytest.approx(30.0)


def test_the_maximum_material_profile_is_the_basic_profile():
    """ISO 68-1: crest flat P/8 and root flat P/4 on the bolt; the nut's
    thread groove is P/8 wide at the major diameter and leaves a P/4 land
    at the minor."""
    pitch = 1.25
    bolt = _make_profile_from_catalog(
        dict(bolt_thread("M8"), tolerances={}), tolerance_position=0.0)
    nut = _make_profile_from_catalog(nut_thread("M8"), internal=True,
                                     tolerance_position=0.0)
    for profile in (bolt, nut):
        assert profile.crest_flat_ratio == pytest.approx(1 / 8, abs=2e-4)
        assert profile.root_flat_ratio == pytest.approx(1 / 4, abs=2e-4)
        assert profile.thread_depth_ratio * pitch == pytest.approx(
            0.625 * math.sqrt(3) / 2 * pitch, abs=2e-4)


# -- the clearance ------------------------------------------------------------

@pytest.mark.parametrize("clearance", [0.05, 0.1, 0.2])
def test_clearance_moves_every_radius_by_that_much(clearance):
    for internal, data in ((False, bolt_thread("M10")),
                           (True, nut_thread("M10"))):
        tight = thread_limits(data, internal, 0.5, 0.0)
        loose = thread_limits(data, internal, 0.5, clearance)
        sign = 1.0 if internal else -1.0
        for diameter in ("major", "pitch", "minor"):
            assert loose[diameter] - tight[diameter] == pytest.approx(
                sign * 2.0 * clearance)
        assert loose["clearance"] == clearance


def test_the_environment_sets_the_default_and_an_argument_overrides_it(
        monkeypatch):
    assert default_clearance() == 0.0
    plain = thread_limits(bolt_thread("M8"))
    monkeypatch.setenv("YAPCAD_FASTENER_CLEARANCE", "0.12")
    assert default_clearance() == 0.12
    ambient = thread_limits(bolt_thread("M8"))
    assert plain["major"] - ambient["major"] == pytest.approx(0.24)
    explicit = thread_limits(bolt_thread("M8"), clearance=0.0)
    assert explicit["major"] == pytest.approx(plain["major"])
    monkeypatch.setenv("YAPCAD_FASTENER_CLEARANCE", "loose")
    with pytest.raises(ValueError, match="YAPCAD_FASTENER_CLEARANCE"):
        default_clearance()


def test_a_clearance_that_uses_up_the_thread_says_so():
    """An M4 has 0.38 mm of radial thread overlap in all."""
    with pytest.warns(RuntimeWarning, match="radial thread overlap"):
        _make_profile_from_catalog(bolt_thread("M4"), clearance=0.2)
    with pytest.warns(RuntimeWarning, match="radial thread overlap"):
        _make_profile_from_catalog(nut_thread("M4"), internal=True,
                                   clearance=0.2)


def test_a_modest_clearance_is_not_called_out(recwarn):
    _make_profile_from_catalog(bolt_thread("M4"), clearance=0.1)
    _make_profile_from_catalog(nut_thread("M10"), internal=True,
                               clearance=0.2)
    assert not [w for w in recwarn if "overlap" in str(w.message)]


def test_a_clearance_that_leaves_no_thread_is_refused():
    with pytest.raises(ValueError, match="leaves no thread"):
        thread_limits(bolt_thread("M4"), clearance=5.0)


def test_the_unified_allowance_is_applied():
    """The unified catalog gives the allowance as a positive number under
    its own name; it used to be read as zero."""
    data = get_bolt_data("unified_coarse", "1/4-20", "2A")["thread"]
    allowance = data["tolerances"]["allowance"]
    assert allowance > 0.0
    tightest = thread_limits(data, False, 0.0, 0.0)
    assert tightest["major"] == pytest.approx(
        data["nominal_diameter"] - allowance)


# -- a bolt in its nut --------------------------------------------------------

def _fields(size, **kwargs):
    from yapcad.construction import get_construction
    from yapcad.sdf.node import from_construction
    diameter = float(size[1:])
    bolt = metric_hex_bolt(size, 4.0 * diameter, representation="sdf",
                           simplify=False, **kwargs)
    nut = metric_hex_nut(size, representation="sdf", simplify=False,
                         **kwargs)
    return (from_construction(get_construction(bolt)),
            from_construction(get_construction(nut)), bolt, nut)


def _gap(size, pitch, **kwargs):
    """The narrowest and the typical distance between a bolt's thread and
    its nut's, with the nut threaded on, from the two fields."""
    from yapcad.sdf.evaluate import evaluate
    bolt, nut, _, _ = _fields(size, **kwargs)
    diameter = float(size[1:])
    rng = np.random.default_rng(0)
    count = 200000
    r = rng.uniform(0.5 * diameter - 1.2 * pitch,
                    0.5 * diameter + 0.4 * pitch, count)
    theta = rng.uniform(0.0, 2.0 * math.pi, count)
    z = rng.uniform(1.0, 0.6 * diameter, count)
    points = np.column_stack([r * np.cos(theta), r * np.sin(theta), z])
    in_bolt, in_nut = evaluate(bolt, points), evaluate(nut, points)
    assert not np.any((in_bolt < 0.0) & (in_nut < 0.0)), \
        "the bolt and the nut occupy the same space"
    free = (in_bolt > 0.0) & (in_nut > 0.0)
    across = (in_bolt + in_nut)[free]
    return float(across.min()), float(np.median(across))


def test_a_default_bolt_has_room_in_its_nut():
    """7 microns at the closest point before; a few hundredths now."""
    narrowest, _ = _gap("M6", 1.0)
    assert narrowest > 0.025


def test_clearance_opens_the_fit_by_what_it_says():
    """Each part gives ``c`` radially, so the pair gains ``2 c`` across the
    crests and ``c`` square to the 30 degree flanks."""
    tight, _ = _gap("M6", 1.0, clearance=0.0)
    loose, _ = _gap("M6", 1.0, clearance=0.1)
    assert loose - tight == pytest.approx(0.1, abs=0.02)


def test_a_fastener_says_how_its_thread_was_sized():
    from yapcad.metadata import get_solid_metadata
    _, _, bolt, nut = _fields("M6", clearance=0.1, tolerance_position=0.25)
    for solid, key in ((bolt, "hex_cap_screw"), (nut, "hex_nut")):
        fit = get_solid_metadata(solid)[key]["thread_fit"]
        assert fit["clearance"] == 0.1
        assert fit["tolerance_position"] == 0.25
        assert fit["minor_diameter"] < fit["major_diameter"]
    assert get_solid_metadata(bolt)["hex_cap_screw"]["thread_fit"][
        "tolerance_class"] == "6g"


def test_the_dsl_builtins_take_a_clearance():
    from yapcad.dsl import compile_and_run
    from yapcad.metadata import get_solid_metadata
    source = '''module f
command PLAIN() -> solid:
    emit metric_hex_nut("M6")

command LOOSE() -> solid:
    emit metric_hex_nut("M6", 0.15)

command NAMED() -> solid:
    emit metric_hex_bolt("M6", 20.0, clearance=0.15)
'''
    expected = {"PLAIN": ("hex_nut", 0.0), "LOOSE": ("hex_nut", 0.15),
                "NAMED": ("hex_cap_screw", 0.15)}
    for command, (key, clearance) in expected.items():
        result = compile_and_run(source, command, {}, representation="sdf",
                                 sdf_simplify=False)
        assert result.success, result.error_message
        fit = get_solid_metadata(result.geometry)[key]["thread_fit"]
        assert fit["clearance"] == clearance
