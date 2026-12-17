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
    list_available_sizes,
    metric_hex_bolt,
    metric_hex_nut,
    thread_limits,
    unified_hex_bolt,
    unified_hex_nut,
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
    bolt = thread_limits(bolt_thread("M10"), clearance=0.0)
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


# -- unified threads ----------------------------------------------------------

# Published ASME B1.1 UNC limits of size, in inches.
# 2A / 3A: (major max, major min, pitch max, pitch min)
# 2B / 3B: (minor min, minor max, pitch min, pitch max)
ASME_B1_1 = {
 "#4-40":  {"2A":(0.1112,0.1061,0.0950,0.0925),"2B":(0.0849,0.0939,0.0958,0.0991),"3A":(0.1120,0.1069,0.0958,0.0939),"3B":(0.0849,0.0939,0.0958,0.0982)},
 "#6-32":  {"2A":(0.1372,0.1312,0.1169,0.1141),"2B":(0.1040,0.1140,0.1177,0.1214),"3A":(0.1380,0.1320,0.1177,0.1156),"3B":(0.1040,0.1140,0.1177,0.1204)},
 "#8-32":  {"2A":(0.1631,0.1571,0.1428,0.1399),"2B":(0.1300,0.1390,0.1437,0.1475),"3A":(0.1640,0.1580,0.1437,0.1415),"3B":(0.1300,0.1389,0.1437,0.1465)},
 "#10-24": {"2A":(0.1890,0.1818,0.1619,0.1586),"2B":(0.1450,0.1560,0.1629,0.1672),"3A":(0.1900,0.1828,0.1629,0.1604),"3B":(0.1450,0.1555,0.1629,0.1661)},
 # 3B for #12-24 was not found published; computed from the ASME B1.1
 # formulas, which reproduce the published 3B values of the other sizes.
 "#12-24": {"2A":(0.2150,0.2078,0.1879,0.1845),"2B":(0.1710,0.1810,0.1889,0.1933),"3A":(0.2160,0.2088,0.1889,0.1863),"3B":(0.1710,0.1807,0.1889,0.1922)},
 "1/4-20": {"2A":(0.2489,0.2408,0.2164,0.2127),"2B":(0.1960,0.2070,0.2175,0.2224),"3A":(0.2500,0.2419,0.2175,0.2147),"3B":(0.1960,0.2067,0.2175,0.2211)},
 "5/16-18":{"2A":(0.3113,0.3026,0.2752,0.2712),"2B":(0.2520,0.2650,0.2764,0.2817),"3A":(0.3125,0.3038,0.2764,0.2734),"3B":(0.2520,0.2630,0.2764,0.2803)},
 "3/8-16": {"2A":(0.3737,0.3643,0.3331,0.3287),"2B":(0.3070,0.3210,0.3344,0.3401),"3A":(0.3750,0.3656,0.3344,0.3311),"3B":(0.3070,0.3182,0.3344,0.3387)},
 "7/16-14":{"2A":(0.4361,0.4258,0.3897,0.3850),"2B":(0.3600,0.3760,0.3911,0.3972),"3A":(0.4375,0.4272,0.3911,0.3876),"3B":(0.3600,0.3717,0.3911,0.3957)},
 "1/2-13": {"2A":(0.4985,0.4876,0.4485,0.4435),"2B":(0.4170,0.4340,0.4500,0.4565),"3A":(0.5000,0.4891,0.4500,0.4463),"3B":(0.4170,0.4284,0.4500,0.4548)},
 "9/16-12":{"2A":(0.5609,0.5495,0.5068,0.5016),"2B":(0.4720,0.4900,0.5084,0.5152),"3A":(0.5625,0.5511,0.5084,0.5045),"3B":(0.4720,0.4843,0.5084,0.5135)},
 "5/8-11": {"2A":(0.6234,0.6113,0.5644,0.5589),"2B":(0.5270,0.5460,0.5660,0.5732),"3A":(0.6250,0.6129,0.5660,0.5619),"3B":(0.5270,0.5391,0.5660,0.5714)},
 "3/4-10": {"2A":(0.7482,0.7353,0.6832,0.6773),"2B":(0.6420,0.6630,0.6850,0.6927),"3A":(0.7500,0.7371,0.6850,0.6806),"3B":(0.6420,0.6545,0.6850,0.6907)},
 "7/8-9":  {"2A":(0.8731,0.8592,0.8009,0.7946),"2B":(0.7550,0.7780,0.8028,0.8110),"3A":(0.8750,0.8611,0.8028,0.7981),"3B":(0.7550,0.7681,0.8028,0.8089)},
 "1-8":    {"2A":(0.9980,0.9830,0.9168,0.9100),"2B":(0.8650,0.8900,0.9188,0.9276),"3A":(1.0000,0.9850,0.9188,0.9137),"3B":(0.8650,0.8797,0.9188,0.9254)},
}


@pytest.mark.parametrize("size", sorted(ASME_B1_1))
@pytest.mark.parametrize("cls", ["2A", "3A", "2B", "3B"])
def test_unified_classes_reproduce_the_published_limits(size, cls):
    internal = cls.endswith("B")
    data = (get_nut_data if internal else get_bolt_data)(
        "unified_coarse", size, cls)["thread"]
    first = thread_limits(data, internal, 0.0, 0.0)
    last = thread_limits(data, internal, 1.0, 0.0)
    crest = "minor" if internal else "major"
    published = [25.4 * value for value in ASME_B1_1[size][cls]]
    modelled = [first[crest], last[crest], first["pitch"], last["pitch"]]
    # The catalog is in millimetres to 0.001 and the standard in inches to
    # 0.0001, so each of a limit's terms can be half a step off.
    assert modelled == pytest.approx(published, abs=3.5e-3)


@pytest.mark.parametrize("size", sorted(ASME_B1_1))
def test_a_unified_bolt_never_interferes_with_its_nut(size):
    bolt = thread_limits(
        get_bolt_data("unified_coarse", size, "2A")["thread"], False, 0.0, 0.0)
    nut = thread_limits(
        get_nut_data("unified_coarse", size, "2B")["thread"], True, 0.0, 0.0)
    assert nut["pitch"] > bolt["pitch"]
    assert nut["major"] > bolt["major"]
    assert nut["minor"] > bolt["minor"]


# Class 1A and 1B UNC limits of size, in inches, laid out as ASME_B1_1
# above.  These are what the ASME B1.1 formulas give, rounded to 0.0001" as
# the standard's tables are; they have not been checked against a published
# table.  The same formulas reproduce every published 2A, 2B, 3A and 3B
# value above.  The minor diameter of 1B is the 2B one.
B1_1_FORMULA_CLASS_1 = {
 "1/4-20": {"1A":(0.2489,0.2367,0.2164,0.2108),"1B":(0.1960,0.2070,0.2175,0.2248)},
 "3/8-16": {"1A":(0.3737,0.3595,0.3331,0.3266),"1B":(0.3070,0.3210,0.3344,0.3429)},
 "1/2-13": {"1A":(0.4985,0.4822,0.4485,0.4411),"1B":(0.4170,0.4340,0.4500,0.4597)},
}


def _limits(size, cls):
    internal = cls.endswith("B")
    data = (get_nut_data if internal else get_bolt_data)(
        "unified_coarse", size, cls)["thread"]
    return (thread_limits(data, internal, 0.0, 0.0),
            thread_limits(data, internal, 1.0, 0.0))


@pytest.mark.parametrize("size", sorted(B1_1_FORMULA_CLASS_1))
@pytest.mark.parametrize("cls", ["1A", "1B"])
def test_unified_class_1_gives_the_b1_1_formula_limits(size, cls):
    first, last = _limits(size, cls)
    crest = "minor" if cls == "1B" else "major"
    expected = [25.4 * value for value in B1_1_FORMULA_CLASS_1[size][cls]]
    modelled = [first[crest], last[crest], first["pitch"], last["pitch"]]
    assert modelled == pytest.approx(expected, abs=3.5e-3)


@pytest.mark.parametrize("size", sorted(ASME_B1_1))
def test_unified_class_1_is_class_2_loosened_by_half(size):
    # ASME B1.1: 1A has the 2A allowance and 1.5 times its pitch and major
    # diameter tolerances; 1B has no allowance, 1.5 times the 2B pitch
    # diameter tolerance and the 2B minor diameter.  Each catalog value is
    # rounded to 0.001 mm from limits rounded to 0.0001", hence the slack.
    one_a, two_a = _limits(size, "1A"), _limits(size, "2A")
    assert one_a[0]["major"] == pytest.approx(two_a[0]["major"], abs=1e-9)
    assert one_a[0]["pitch"] == pytest.approx(two_a[0]["pitch"], abs=1e-9)
    for d in ("major", "pitch"):
        assert one_a[0][d] - one_a[1][d] == pytest.approx(
            1.5 * (two_a[0][d] - two_a[1][d]), abs=8e-3)
    one_b, two_b = _limits(size, "1B"), _limits(size, "2B")
    assert one_b[0]["pitch"] == pytest.approx(two_b[0]["pitch"], abs=1e-9)
    assert one_b[1]["pitch"] - one_b[0]["pitch"] == pytest.approx(
        1.5 * (two_b[1]["pitch"] - two_b[0]["pitch"]), abs=8e-3)
    for end in (0, 1):
        assert one_b[end]["minor"] == pytest.approx(two_b[end]["minor"],
                                                    abs=1e-9)
    # The loose classes still never interfere.
    assert one_b[0]["pitch"] > one_a[0]["pitch"]


def test_the_unified_builders_take_class_1():
    from yapcad.metadata import get_solid_metadata
    bolt = unified_hex_bolt("1/4-20", 0.5, tolerance_class="1A",
                            thread_arc_samples=24, thread_samples_per_pitch=2)
    nut = unified_hex_nut("1/4-20", tolerance_class="1B",
                          thread_arc_samples=24, thread_samples_per_pitch=2)
    for solid, key, cls in ((bolt, "hex_cap_screw", "1A"),
                            (nut, "hex_nut", "1B")):
        assert get_solid_metadata(solid)[key]["thread_fit"][
            "tolerance_class"] == cls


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
    assert default_clearance() == 0.1
    exact = thread_limits(bolt_thread("M8"), clearance=0.0)
    plain = thread_limits(bolt_thread("M8"))
    assert plain["clearance"] == 0.1
    assert exact["major"] - plain["major"] == pytest.approx(0.2)
    monkeypatch.setenv("YAPCAD_FASTENER_CLEARANCE", "0.12")
    assert default_clearance() == 0.12
    ambient = thread_limits(bolt_thread("M8"))
    assert exact["major"] - ambient["major"] == pytest.approx(0.24)
    explicit = thread_limits(bolt_thread("M8"), clearance=0.0)
    assert explicit["major"] == pytest.approx(exact["major"])
    # Zero from the environment is a machined thread, not "unset".
    monkeypatch.setenv("YAPCAD_FASTENER_CLEARANCE", "0")
    assert thread_limits(bolt_thread("M8"))["major"] == pytest.approx(
        exact["major"])
    monkeypatch.setenv("YAPCAD_FASTENER_CLEARANCE", "loose")
    with pytest.raises(ValueError, match="YAPCAD_FASTENER_CLEARANCE"):
        default_clearance()


@pytest.mark.parametrize("size, expected", [
    ("M3", 0.05), ("M4", 0.07), ("M5", 0.08), ("M6", 0.1), ("M24", 0.1)])
def test_the_default_clearance_is_less_on_a_fine_thread(size, expected):
    # 0.1 mm on each part would leave an M3 pair no overlap at all.
    assert thread_limits(bolt_thread(size))["clearance"] == pytest.approx(
        expected)
    assert thread_limits(nut_thread(size), True)["clearance"] == \
        pytest.approx(expected)


@pytest.mark.parametrize("series, size", [
    (series, size) for series in ("metric_coarse", "unified_coarse")
    for size in list_available_sizes(series)])
def test_the_default_clearance_leaves_every_size_a_thread(recwarn, series,
                                                          size):
    classes = ("6g", "6H") if series == "metric_coarse" else ("2A", "2B")
    bolt_data = get_bolt_data(series, size, classes[0])["thread"]
    bolt = thread_limits(bolt_data)
    nut = thread_limits(get_nut_data(series, size, classes[1])["thread"],
                        True)
    overlap = (bolt["major"] - nut["minor"]) / 2.0
    assert overlap > 0.3 * 0.625 * 0.866025 * bolt_data["pitch"]
    assert not [w for w in recwarn if "clearance" in str(w.message)]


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
    """7 microns at the closest point before; a few hundredths to the
    class alone, and the default clearance on top of that."""
    to_the_class, _ = _gap("M6", 1.0, clearance=0.0)
    assert to_the_class > 0.025
    narrowest, _ = _gap("M6", 1.0)
    assert narrowest > 0.12


def test_clearance_opens_the_fit_by_what_it_says():
    """Each part gives ``c`` radially, so the pair gains ``2 c`` across the
    crests and ``c`` square to the 30 degree flanks."""
    tight, _ = _gap("M6", 1.0, clearance=0.0)
    loose, _ = _gap("M6", 1.0, clearance=0.1)
    assert loose - tight == pytest.approx(0.1, abs=0.02)


# -- one part in either representation ----------------------------------------

def _mesh_surface_against_field(monkeypatch, build):
    """Points on the mesh builders' surface, and the field builders' field
    at them: zero where the two describe the same part."""
    from yapcad.fasteners import builders
    from yapcad.sdf.evaluate import evaluate

    seen = {}
    mesh_fastener = builders._mesh_fastener

    def keep(node, cell):
        seen["node"] = node
        return mesh_fastener(node, cell)

    monkeypatch.setattr(builders, "_mesh_fastener", keep)
    build(representation="sdf", simplify=False)
    centres = []
    for surface in build(representation="mesh")[1]:
        vertices = np.array([v[:3] for v in surface[1]], dtype=float)
        centres.append(vertices[np.array(surface[3])].mean(axis=1))
    centres = np.vstack(centres)
    return centres, np.abs(evaluate(seen["node"], centres))


@pytest.mark.parametrize("build, pitch", [
    (lambda **kw: metric_hex_bolt("M6", 20.0, **kw), 1.0),
    (lambda **kw: metric_hex_nut("M6", **kw), 1.0),
    (lambda **kw: unified_hex_nut("1/4-20", **kw), 1.27),
], ids=["M6 bolt", "M6 nut", "1/4-20 nut"])
def test_mesh_and_field_fasteners_are_the_same_part(monkeypatch, build,
                                                    pitch):
    centres, off = _mesh_surface_against_field(monkeypatch, build)
    # Away from the ends, the mesh's facets cut a few microns inside the
    # true surface.
    assert np.percentile(off, 90) < 5e-3
    # Where the threads run out the mesh has only a few samples across a
    # steep cone, and its facets leave the surface the field follows.
    assert off.max() < 0.25 * pitch
    assert (off > 0.05).mean() < 0.02


def test_a_field_thread_runs_out_as_the_mesh_thread_does(monkeypatch):
    # Ended square, the field bolt's thread stands a fifth of a millimetre
    # proud of the mesh bolt's at the tip.
    from yapcad.sdf.evaluate import evaluate
    from yapcad.sdf.threads import hex_bolt, thread_profile
    data = get_bolt_data("metric_coarse", "M8", "6g")["thread"]
    spec = _make_profile_from_catalog(data, internal=False)
    args = (spec, 20.0, 30.0, 5.3, 13.0)
    crest = spec.D_nominal / 2.0
    root = min(r for _, r in thread_profile(spec))
    # At the very tip the tapered thread has sunk to its root everywhere.
    ring = np.array([[np.cos(a), np.sin(a), 0.0]
                     for a in np.linspace(0.0, 6.2, 40)])
    point_at = 0.5 * (root + crest) * ring + [0.0, 0.0, 1e-3]
    assert (evaluate(hex_bolt(*args), point_at) > 0.0).all()
    square = evaluate(hex_bolt(*args, thread_ends="square"), point_at)
    assert (square < 0.0).any()
    # A node recorded before the run-out existed has no such key.
    assert "thread_ends" not in hex_bolt(*args, thread_ends="square").p
    assert hex_bolt(*args).p["thread_ends"] == "taper"


@pytest.mark.parametrize("size", ["#8-32", "1/4-20", "5/8-11"])
def test_a_nut_the_first_lattice_leaves_open_still_closes(size):
    # At these sizes the first lattice leaves the mesh open at the hex's
    # corners; a neighbouring one does not.
    from yapcad.geom3d import issolidclosed
    nut = unified_hex_nut(size, representation="sdf", simplify=False)
    assert issolidclosed(nut)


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
    expected = {"PLAIN": ("hex_nut", 0.1), "LOOSE": ("hex_nut", 0.15),
                "NAMED": ("hex_cap_screw", 0.15)}
    for command, (key, clearance) in expected.items():
        result = compile_and_run(source, command, {}, representation="sdf",
                                 sdf_simplify=False)
        assert result.success, result.error_message
        fit = get_solid_metadata(result.geometry)[key]["thread_fit"]
        assert fit["clearance"] == clearance
