"""Fastener construction using catalog data.

This module builds fasteners using dimensions from YAML catalogs,
delegating to the core thread generation in yapcad.threadgen.
"""

from __future__ import annotations

import math
import os
import warnings
from dataclasses import replace
from pathlib import Path
from typing import Optional

from yapcad.geom import epsilon
from yapcad.threadgen import ThreadProfile, metric_profile, unified_profile

from .catalog import get_bolt_data, get_nut_data

__all__ = [
    "build_hex_bolt_from_catalog",
    "build_hex_nut_from_catalog",
    "thread_limits",
    "default_clearance",
    "DEFAULT_CLEARANCE",
    "DEFAULT_TOLERANCE_POSITION",
]


#: tan of the flank half-angle of a 60 degree thread.
_TAN_FLANK = math.tan(math.radians(30.0))

#: Height of the fundamental triangle over the pitch (ISO 68-1, ASME B1.1).
_H = math.sqrt(3.0) / 2.0

#: Where in its class's tolerance zone a thread is made: 0 is the maximum
#: material limit (the tightest part the class allows), 1 the minimum
#: material limit.  The middle is what a part made to the class looks like.
DEFAULT_TOLERANCE_POSITION = 0.5

#: Remaining radial overlap of mating threads, as a fraction of the basic
#: overlap, below which a clearance is called out as leaving little thread.
_THIN_ENGAGEMENT = 0.5


#: The clearance threads are built with when none is given and
#: ``YAPCAD_FASTENER_CLEARANCE`` is not set, in millimetres: room for a
#: process that adds material to every surface, as printing does.  A
#: machined thread wants a clearance of 0.
DEFAULT_CLEARANCE = 0.1

#: The default clearance is never more than this share of the pitch, so it
#: does not use up a fine thread: an M3 pair has 0.2 mm of radial overlap
#: before any clearance, and 0.1 mm on each part would leave none.
_DEFAULT_CLEARANCE_OF_PITCH = 0.1


def default_clearance(pitch: Optional[float] = None) -> float:
    """The clearance a thread is built with when none is given.

    ``YAPCAD_FASTENER_CLEARANCE`` in millimetres if that is set, used as
    it stands.  Otherwise :data:`DEFAULT_CLEARANCE`, 0.1 mm, or a tenth of
    ``pitch`` where that is less -- threads finer than 1 mm.  That suits a
    printed part; build a part to be machined with ``clearance=0``.
    """
    value = os.environ.get("YAPCAD_FASTENER_CLEARANCE", "").strip()
    if not value:
        if pitch is None:
            return DEFAULT_CLEARANCE
        return min(DEFAULT_CLEARANCE,
                   _DEFAULT_CLEARANCE_OF_PITCH * float(pitch))
    try:
        return float(value)
    except ValueError:
        raise ValueError(
            f"YAPCAD_FASTENER_CLEARANCE must be a number of millimetres, "
            f"got {value!r}") from None


def thread_limits(thread_data: dict, internal: bool = False,
                  tolerance_position: float = DEFAULT_TOLERANCE_POSITION,
                  clearance: Optional[float] = None) -> dict:
    """The diameters a catalog thread is modelled at, in millimetres.

    :param thread_data: a catalog thread record (``get_bolt_data(...)
        ["thread"]``): nominal diameter, pitch and the tolerance class's
        deviations.
    :param tolerance_position: where in the class's tolerance zone, from 0
        (maximum material: the largest bolt, the smallest nut) to 1
        (minimum material).  Every value in between is within the class.
    :param clearance: extra radial clearance for the fabrication process,
        on top of the class: every radius of an external thread is reduced
        by it and every radius of an internal thread increased.  ``None``
        is :func:`default_clearance`: 0.1 mm, less on threads finer than
        1 mm, unless ``YAPCAD_FASTENER_CLEARANCE`` says otherwise.  Pass 0
        for a thread that will be machined.  A bolt and a nut each built
        with clearance ``c`` have ``2 c`` more radial room between them and
        ``c`` more measured square to the flanks.
    :returns: ``major``, ``pitch`` and ``minor`` diameters, the
        ``crest_flat`` and ``root_flat`` widths of the thread ridge, and the
        ``clearance`` and ``tolerance_position`` used.

    The flanks keep the basic 60 degree profile and are placed by the pitch
    diameter.  An external thread's crest is cut back to its own major
    diameter tolerance, which widens the crest flat; an internal thread's
    crest (its minor diameter) likewise.  Roots follow the flanks.
    """
    t = float(tolerance_position)
    if not 0.0 <= t <= 1.0:
        raise ValueError(
            f"tolerance_position must be between 0 and 1, got {t}")
    nominal = float(thread_data["nominal_diameter"])
    pitch = float(thread_data["pitch"])
    c = default_clearance(pitch) if clearance is None else float(clearance)
    if not math.isfinite(c):
        raise ValueError("clearance must be a finite number of millimetres")
    basic_pitch = thread_data.get("basic_pitch_diameter")
    basic_minor = thread_data.get("basic_minor_diameter")
    # 3H/8 and 5H/8 below the major diameter, per side.
    if basic_pitch is None:
        basic_pitch = nominal - 0.75 * _H * pitch
    if basic_minor is None:
        basic_minor = nominal - 1.25 * _H * pitch
    tol = thread_data.get("tolerances") or {}

    if internal:
        low = float(tol.get("EI", 0.0))
        pitch_tol = float(tol.get("TD2", 0.0))
        crest_tol = float(tol.get("TD1", pitch_tol))
        pitch_d = basic_pitch + low + t * pitch_tol + 2.0 * c
        # The standard may round the minor diameter's lower limit, so a
        # catalog can give it its own deviation (EI1).
        minor_low = float(tol.get("EI1", low))
        minor = basic_minor + minor_low + t * crest_tol + 2.0 * c
        # The root of an internal thread -- its major diameter -- has no
        # upper limit; it follows the flanks, keeping the basic P/8 flat.
        major = pitch_d + (nominal - basic_pitch)
    else:
        # ISO gives the upper deviation ``es`` (zero or negative); the
        # unified catalog gives the same thing as a positive ``allowance``.
        high = float(tol.get("es", -float(tol.get("allowance", 0.0))))
        pitch_tol = float(tol.get("Td2", 0.0))
        crest_tol = float(tol.get("Td", pitch_tol))
        pitch_d = basic_pitch + high - t * pitch_tol - 2.0 * c
        major = nominal + high - t * crest_tol - 2.0 * c
        # The root follows the flanks, keeping the basic P/4 flat.
        minor = pitch_d - (basic_pitch - basic_minor)

    def ridge_width(diameter):
        # The solid thread ridge is P/2 wide at the pitch diameter and
        # narrows outward along 30 degree flanks.  For an internal thread
        # this is the ridge of the *hole*, which is what gets modelled.
        return pitch / 2.0 - (diameter - pitch_d) * _TAN_FLANK

    crest_flat = ridge_width(major)
    root_flat = pitch - ridge_width(minor)
    if minor <= 0.0 or crest_flat <= 0.0 or root_flat <= 0.0 \
            or major <= minor:
        raise ValueError(
            f"a clearance of {c} mm leaves no thread on a {nominal:g} mm "
            f"thread of pitch {pitch:g} mm")
    return {"major": major, "pitch": pitch_d, "minor": minor,
            "crest_flat": crest_flat, "root_flat": root_flat,
            "clearance": c, "tolerance_position": t}


def _warn_thin_engagement(thread_data: dict, limits: dict,
                          internal: bool) -> None:
    """Say so when a clearance has used up most of the thread.

    Mating threads overlap radially by 5H/8 at most.  A radial clearance
    comes straight out of that, and on a small thread it does not take much:
    an M4 has 0.38 mm of overlap in all.
    """
    if limits["clearance"] <= 0.0:
        return
    pitch = float(thread_data["pitch"])
    basic = 0.625 * _H * pitch
    nominal = float(thread_data["nominal_diameter"])
    basic_minor = thread_data.get("basic_minor_diameter") \
        or nominal - 1.25 * _H * pitch
    # Against a mating part made to the basic profile.
    if internal:
        left = (nominal - limits["minor"]) / 2.0
    else:
        left = (limits["major"] - basic_minor) / 2.0
    if left < _THIN_ENGAGEMENT * basic:
        warnings.warn(
            f"a clearance of {limits['clearance']:g} mm leaves "
            f"{max(left, 0.0):.2f} mm of the {basic:.2f} mm of radial thread "
            f"overlap a {nominal:g} mm thread of pitch {pitch:g} mm has; "
            f"the thread will be weak or will not hold. Use a smaller "
            f"clearance or a coarser thread.",
            RuntimeWarning, stacklevel=4)


def _make_profile_from_catalog(
    thread_data: dict,
    internal: bool = False,
    handedness: str = "right",
    starts: int = 1,
    tolerance_position: float = DEFAULT_TOLERANCE_POSITION,
    clearance: Optional[float] = None,
) -> ThreadProfile:
    """Create a ThreadProfile from catalog thread data.

    The profile is the basic ISO 68-1 / ASME B1.1 one -- 60 degree flanks,
    crest and root flats -- at the diameters :func:`thread_limits` gives for
    the tolerance class, position and clearance.

    A :class:`~yapcad.threadgen.ThreadProfile` describes a solid ridge: the
    bolt's thread, or for an internal thread the ridge of the hole that is
    cut from the nut.  Either way ``D_nominal`` is the ridge's crest
    diameter, which is the major diameter.
    """
    limits = thread_limits(thread_data, internal, tolerance_position,
                           clearance)
    _warn_thin_engagement(thread_data, limits, internal)
    pitch = float(thread_data["pitch"])
    return ThreadProfile(
        D_nominal=limits["major"],
        P_pitch=pitch,
        thread_angle=60.0,
        crest_flat_ratio=limits["crest_flat"] / pitch,
        root_flat_ratio=limits["root_flat"] / pitch,
        thread_depth_ratio=(limits["major"] - limits["minor"]) / 2.0 / pitch,
        handedness=handedness,
        starts=starts,
        internal=internal,
    )


def _fit_metadata(thread_data: dict, profile: ThreadProfile,
                  tolerance_position: float,
                  clearance: Optional[float]) -> dict:
    """What a fastener's metadata says about how its thread was sized."""
    return {
        "tolerance_class": thread_data.get("tolerance_class"),
        "tolerance_position": float(tolerance_position),
        "clearance": (default_clearance(profile.P_pitch)
                      if clearance is None else float(clearance)),
        "major_diameter": profile.D_nominal,
        "minor_diameter": profile.D_nominal
        - 2.0 * profile.thread_depth_ratio * profile.P_pitch,
    }


def _default_thread_length(shank_length: float, diameter: float) -> float:
    """Calculate default thread length per ISO 4014 / ASME B18.2.1.

    For bolts up to 125mm: thread_length = 2*d + 6mm
    For bolts 125-200mm: thread_length = 2*d + 12mm
    For bolts over 200mm: thread_length = 2*d + 25mm

    But never more than shank_length.
    """
    if shank_length <= 125:
        tl = 2 * diameter + 6
    elif shank_length <= 200:
        tl = 2 * diameter + 12
    else:
        tl = 2 * diameter + 25

    # Thread length can't exceed shank length
    return min(tl, shank_length)


def build_hex_bolt_from_catalog(
    thread_series: str,
    size: str,
    length: float,
    tolerance_class: str = "6g",
    thread_length: Optional[float] = None,
    starts: int = 1,
    thread_arc_samples: int = 180,
    thread_samples_per_pitch: int = 6,
    catalog_path: Optional[Path] = None,
    representation: str = "mesh",
    simplify: Optional[bool] = None,
    tolerance_position: float = DEFAULT_TOLERANCE_POSITION,
    clearance: Optional[float] = None,
):
    """Build a hex bolt using catalog dimensions.

    Args:
        thread_series: "metric_coarse", "unified_coarse", etc.
        size: Size designation from catalog
        length: Shank length in mm
        tolerance_class: Thread tolerance class
        thread_length: Thread length in mm (or computed if None)
        starts: Number of thread starts
        thread_arc_samples: Angular samples for thread surface
        thread_samples_per_pitch: Profile samples per pitch
        catalog_path: Optional custom catalog path
        tolerance_position: Where in the tolerance class the thread is
            made, 0 (largest bolt) to 1 (smallest); see
            :func:`thread_limits`
        clearance: Extra radial clearance in mm for the fabrication
            process; ``None`` follows ``YAPCAD_FASTENER_CLEARANCE``

    Returns:
        yapCAD solid representing the bolt
    """
    # Import here to avoid circular dependency
    from yapcad.fasteners_legacy import (
        HexCapScrewSpec,
        build_hex_cap_screw,
    )

    # Get catalog data
    bolt_data = get_bolt_data(thread_series, size, tolerance_class, catalog_path)
    thread_data = bolt_data["thread"]
    head_data = bolt_data["head"]

    # Create thread profile from catalog data
    profile = _make_profile_from_catalog(
        thread_data,
        internal=False,
        handedness="right",
        starts=starts,
        tolerance_position=tolerance_position,
        clearance=clearance,
    )
    fit = _fit_metadata(thread_data, profile, tolerance_position, clearance)

    # Calculate thread length
    nominal_d = thread_data["nominal_diameter"]
    if thread_length is None:
        thread_length = _default_thread_length(length, nominal_d)
    thread_length = min(max(thread_length, epsilon), length)

    # Build spec for legacy builder
    spec = HexCapScrewSpec(
        diameter=nominal_d,
        thread_length=thread_length,
        shank_length=length,
        head_height=head_data["head_height"],
        head_flat_diameter=head_data["width_across_flats"],
        washer_thickness=head_data.get("washer_face_thickness", 0.5),
        washer_diameter=head_data.get("washer_face_diameter"),
        shank_diameter=nominal_d,  # Could be slightly larger in reality
        starts=starts,
        thread_arc_samples=thread_arc_samples,
        thread_samples_per_pitch=thread_samples_per_pitch,
    )

    if representation == "sdf":
        bolt = _build_hex_bolt_sdf(profile, spec, simplify)
    elif representation != "mesh":
        raise ValueError(
            f"representation must be 'mesh' or 'sdf', got {representation!r}"
        )
    else:
        bolt = build_hex_cap_screw(profile, spec)
    _record_fit(bolt, "hex_cap_screw", fit)
    return bolt


def _record_fit(fastener, key, fit):
    """Write how the thread was sized into the fastener's metadata, so a
    part says what clearance it was made with."""
    from yapcad.metadata import get_solid_metadata
    meta = get_solid_metadata(fastener, create=True)
    meta.setdefault(key, {})["thread_fit"] = fit


def _fastener_cell(thread_spec):
    """A cell size the thread's narrowest flat survives dual contouring at.

    Never finer than a flat of P/16: a clearance can leave a crest narrower
    than that, and chasing it would cost a great deal of mesh for a sliver
    no process reproduces.
    """
    narrowest = max(min(thread_spec.crest_flat_ratio,
                        thread_spec.root_flat_ratio), 1.0 / 16.0)
    return 0.9 * narrowest * thread_spec.P_pitch


def _mesh_fastener(node, cell):
    import math

    from yapcad.sdf.convert import NonManifoldMeshError, to_solid
    lo, hi = node.bounds
    longest = max(hi[i] - lo[i] for i in range(3))
    resolution = max(16, math.ceil(longest / cell))
    # Some lattices leave the mesh open at the hex's corners, where a
    # vertical edge meets a face.  That depends on how the lattice falls
    # on the corner, not on how fine it is, so try the neighbouring
    # lattices before leaving it to refinement.
    for cells in range(resolution, resolution + 4):
        try:
            return to_solid(node, resolution=cells, refine=False)
        except NonManifoldMeshError:
            continue
    return to_solid(node, resolution=resolution)


def _build_hex_bolt_sdf(profile, spec, simplify=None):
    """The bolt as a field (:func:`yapcad.sdf.threads.hex_bolt`)."""
    from yapcad.metadata import add_tags, get_solid_metadata, set_layer
    from yapcad.sdf.threads import hex_bolt

    thread_spec = replace(profile, internal=False, starts=spec.starts)
    node = hex_bolt(thread_spec, spec.thread_length, spec.shank_length,
                    spec.head_height, spec.head_flat_diameter,
                    washer_thickness=spec.washer_thickness,
                    washer_diameter=spec.washer_diameter,
                    shank_diameter=spec.shank_diameter)
    bolt = _mesh_fastener(node, _fastener_cell(thread_spec))
    meta = get_solid_metadata(bolt, create=True)
    add_tags(meta, ["fastener", "hex_cap_screw"])
    set_layer(meta, "hardware")
    meta["hex_cap_screw"] = {
        "diameter": spec.diameter,
        "thread_length": spec.thread_length,
        "shank_length": spec.shank_length,
        "head_height": spec.head_height,
        "head_flat": spec.head_flat_diameter,
        "washer_thickness": spec.washer_thickness,
        "washer_diameter": spec.washer_diameter or spec.head_flat_diameter,
    }
    from yapcad.sdf.simplify import simplify_finished
    return simplify_finished(bolt, simplify)


def build_hex_nut_from_catalog(
    thread_series: str,
    size: str,
    tolerance_class: str = "6H",
    handedness: str = "right",
    starts: int = 1,
    thread_arc_samples: int = 180,
    thread_samples_per_pitch: int = 6,
    catalog_path: Optional[Path] = None,
    representation: str = "mesh",
    simplify: Optional[bool] = None,
    tolerance_position: float = DEFAULT_TOLERANCE_POSITION,
    clearance: Optional[float] = None,
):
    """Build a hex nut using catalog dimensions.

    Args:
        thread_series: "metric_coarse", "unified_coarse", etc.
        size: Size designation from catalog
        tolerance_class: Thread tolerance class
        handedness: "right" or "left"
        starts: Number of thread starts
        thread_arc_samples: Angular samples for thread surface
        thread_samples_per_pitch: Profile samples per pitch
        catalog_path: Optional custom catalog path
        tolerance_position: Where in the tolerance class the thread is
            made, 0 (smallest hole) to 1 (largest); see
            :func:`thread_limits`
        clearance: Extra radial clearance in mm for the fabrication
            process; ``None`` follows ``YAPCAD_FASTENER_CLEARANCE``

    Returns:
        yapCAD solid representing the nut
    """
    # Import here to avoid circular dependency
    from yapcad.fasteners_legacy import (
        HexNutSpec,
        build_hex_nut,
    )

    # Get catalog data
    nut_data = get_nut_data(thread_series, size, tolerance_class, catalog_path)
    thread_data = nut_data["thread"]
    body_data = nut_data["body"]

    # Create thread profile from catalog data
    profile = _make_profile_from_catalog(
        thread_data,
        internal=True,
        handedness=handedness,
        starts=starts,
        tolerance_position=tolerance_position,
        clearance=clearance,
    )
    fit = _fit_metadata(thread_data, profile, tolerance_position, clearance)

    # Build spec for legacy builder
    spec = HexNutSpec(
        diameter=thread_data["nominal_diameter"],
        pitch=thread_data["pitch"],
        width_flat=body_data["width_across_flats"],
        thickness=body_data["thickness"],
        handedness=handedness,
        starts=starts,
        thread_arc_samples=thread_arc_samples,
        thread_samples_per_pitch=thread_samples_per_pitch,
    )

    if representation == "sdf":
        nut = _build_hex_nut_sdf(profile, spec, simplify)
    elif representation != "mesh":
        raise ValueError(
            f"representation must be 'mesh' or 'sdf', got {representation!r}"
        )
    else:
        nut = build_hex_nut(profile, spec)
    _record_fit(nut, "hex_nut", fit)
    return nut


def _build_hex_nut_sdf(profile, spec, simplify=None):
    """The nut as a field (:func:`yapcad.sdf.threads.hex_nut`), meshed at
    a cell size its thread's narrowest flat can survive."""
    from yapcad.metadata import add_tags, get_solid_metadata, set_layer
    from yapcad.sdf.threads import hex_nut

    thread_spec = replace(profile, internal=True, handedness=spec.handedness,
                          starts=spec.starts)
    node = hex_nut(thread_spec, spec.width_flat, spec.thickness)
    nut = _mesh_fastener(node, _fastener_cell(thread_spec))
    meta = get_solid_metadata(nut, create=True)
    add_tags(meta, ["fastener", "hex_nut"])
    set_layer(meta, "hardware")
    meta["hex_nut"] = {
        "diameter": spec.diameter,
        "pitch": spec.pitch,
        "width_flat": spec.width_flat,
        "thickness": spec.thickness,
        "starts": spec.starts,
        "handedness": spec.handedness,
    }
    from yapcad.sdf.simplify import simplify_finished
    return simplify_finished(nut, simplify)
