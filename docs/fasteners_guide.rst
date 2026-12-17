.. _fasteners-guide:

=========================
Threaded Fasteners Guide
=========================

:mod:`yapcad.fasteners` builds hex bolts and hex nuts with real helical
threads, sized from bundled catalogs of standard dimensions. A thread is
the basic 60 degree profile of ISO 68-1 (metric) or ASME B1.1 (unified),
placed within a tolerance class from ISO 965 or ASME B1.1. An allowance for
the fabrication process is added on top.

The DSL has the same four builders, documented in :doc:`dsl_reference`
(the fastener builtins, with their clearance argument). This page covers
the Python API.

Quick start
===========

.. code-block:: python

    from yapcad.fasteners import metric_hex_bolt, metric_hex_nut
    from yapcad.geom3d import solidbbox
    from yapcad.metadata import get_solid_metadata

    bolt = metric_hex_bolt("M8", 25.0)         # 25 mm shank, class 6g
    nut = metric_hex_nut("M8", clearance=0)    # class 6H, no process allowance

    solidbbox(bolt)   # tip at z = 0, head on top: z from 0 to 30.7
    get_solid_metadata(nut)["hex_nut"]["thread_fit"]
    # {'tolerance_class': '6H', 'tolerance_position': 0.5, 'clearance': 0.0,
    #  'major_diameter': 8.08, 'minor_diameter': 6.7795}

The builders
============

.. code-block:: python

    metric_hex_bolt(size, length, *, tolerance_class="6g", ...)
    metric_hex_nut(size, *, tolerance_class="6H", handedness="right", ...)
    unified_hex_bolt(size, length, *, tolerance_class="2A", ...)
    unified_hex_nut(size, *, tolerance_class="2B", handedness="right", ...)

``size`` is a catalog designation, such as ``"M8"``, ``"1/4-20"`` or
``"#10-24"``. ``length`` is the shank length. It is in **millimetres** for
metric bolts and in **inches** for unified bolts, which convert it to
millimetres internally. Every other argument is keyword-only:

``tolerance_class``
    The thread class (see `Tolerance classes`_).
``tolerance_position``
    Where in the class's tolerance zone the thread is made. 0 is maximum
    material (the largest bolt and smallest nut the class allows) and 1 is
    minimum material. The default 0.5 is the middle of the class.
``clearance``
    Extra radial room for the process, in millimetres (see `Clearance`_).
``thread_length`` (bolts)
    Overrides the default threaded length. The default follows ISO 4014 /
    ASME B18.2.1: ``2d + 6`` mm up to 125 mm long, ``2d + 12`` up to 200,
    ``2d + 25`` beyond, and never more than the shank. Unified bolts take
    it in inches.
``handedness`` (nuts only)
    ``"right"`` or ``"left"``.
``starts``
    The number of thread starts (default 1).
``representation``
    ``"mesh"`` (default) builds a swept thread mesh. ``"sdf"`` builds an
    SDF-authored part: a closed mesh of an exact-dimension field, which
    combines in field booleans (see :doc:`sdf_guide`).
``simplify``
    With ``representation="sdf"``, whether to simplify the mesh against
    the field. By default it does, unless ``YAPCAD_SDF_SIMPLIFY=0``.
``thread_arc_samples``, ``thread_samples_per_pitch``
    The mesh thread's resolution: 180 samples per turn and 6 per pitch by
    default.
``catalog_path``
    An explicit catalog YAML file, used instead of the search below.

Placement: a bolt stands with its tip at z = 0 and its head up. A nut sits
with its base at z = 0. Both are centred on the z axis. Each solid's
metadata (``hex_cap_screw`` or ``hex_nut``) records its dimensions and a
``thread_fit`` entry with the class, position, clearance and modelled
diameters.

Tolerance classes
=================

``list_tolerance_classes(series)`` names the classes a catalog defines.
Not every class has data for every size.

* **Metric** (``metric_coarse``): ``6g``, ``4g6g`` and ``8g`` for bolts;
  ``6H``, ``5H`` and ``7H`` for nuts. Only **6g and 6H** are derived from
  the published ISO 965-2 limits of size. The catalog notes that the
  other classes have not been checked against the standard.
* **Unified** (``unified_coarse``): ``1A``, ``2A`` and ``3A`` for bolts;
  ``1B``, ``2B`` and ``3B`` for nuts, for every size from #4-40 to 1-8.
  2A, 3A, 2B and 3B are derived from published ASME B1.1 limits. 1A and 1B
  are computed from the ASME B1.1 formulas: 1A has the 2A allowance and 1.5
  times the 2A pitch and major diameter tolerances; 1B has no allowance,
  1.5 times the 2B pitch diameter tolerance and the 2B minor diameter
  limits.

The flanks keep the basic 60 degree profile and are placed by the pitch
diameter. The crest is cut back to the class's major diameter (bolt) or
minor diameter (nut), and the root follows the flanks.
:func:`~yapcad.fasteners.thread_limits` returns the diameters a thread is
modelled at:

.. code-block:: python

    from yapcad.fasteners import get_bolt_data, get_nut_data, thread_limits

    bolt_thread = get_bolt_data("metric_coarse", "M8")["thread"]
    thread_limits(bolt_thread)
    # {'major': 7.666, 'pitch': 6.901, 'minor': 6.36, 'crest_flat': 0.1833,
    #  'root_flat': 0.3127, 'clearance': 0.1, 'tolerance_position': 0.5}

    nut_thread = get_nut_data("metric_coarse", "M8")["thread"]
    thread_limits(nut_thread, internal=True, clearance=0)["major"]   # 8.08

Clearance
=========

By default a thread is built **0.1 mm smaller in radius (bolt) or larger
(nut)** than its class calls for. This is room for a process that adds
material to every surface, as 3D printing does. On threads finer than 1 mm the default is
a tenth of the pitch instead. For example, an M3 (pitch 0.5) gets 0.05 mm,
because its pair has only about 0.2 mm of radial overlap to begin with.

* **For a part that will be machined, pass** ``clearance=0``. The thread is
  then exactly the standard's.
* ``YAPCAD_FASTENER_CLEARANCE`` (millimetres) replaces the default
  everywhere, as it stands (it is not capped by the pitch rule). Set it to
  ``0`` to make every default fastener a machined one.
* ``default_clearance(pitch=None)`` returns the clearance that would be
  used, and ``DEFAULT_CLEARANCE`` is the 0.1 mm constant.

A bolt and a nut each built with clearance ``c`` have ``2c`` more radial
room between them. Clearance comes out of the thread's depth. If it
leaves less than half the basic radial overlap, the builder issues a
``RuntimeWarning``. If it leaves no thread at all, ``thread_limits``
raises ``ValueError``.

Catalogs
========

Two catalogs ship with yapCAD:

* ``metric_coarse``: M3, M4, M5, M6, M8, M10, M12, M14, M16, M18, M20, M22
  and M24 (ISO 262 / ISO 965-1 / ISO 4014 bolts / ISO 4032 nuts).
* ``unified_coarse``: #4-40 to #12-24 and 1/4-20 to 1-8 (ASME B1.1 /
  B18.2.1 / B18.2.2), stored in millimetres.

``metric_fine`` and ``unified_fine`` are recognised series names, but **no
data ships for them**, so loading one raises ``FileNotFoundError``. The
four builders always use the coarse series.

.. code-block:: python

    from yapcad.fasteners import list_available_sizes, list_tolerance_classes

    list_available_sizes("metric_coarse")     # ['M10', 'M12', ..., 'M8']
    list_tolerance_classes("unified_coarse")  # ['1A', '1B', '2A', '2B', '3A', '3B']

A catalog is looked up as ``<series>.yaml`` in, in order:

1. the directories in ``YAPCAD_FASTENER_DATA`` (separated by ``:``, or
   ``;`` on Windows);
2. ``~/.config/yapcad/fasteners/``;
3. the bundled ``yapcad/fasteners/data/``.

The first file found is used whole. It replaces the bundled catalog rather
than merging with it, so copy ``src/yapcad/fasteners/data/metric_coarse.yaml``
as the starting point for a custom one. A catalog needs a
``schema_version`` of ``"1.x"`` and a ``sizes`` section. Each size gives
``nominal_diameter``, ``pitch``, the basic pitch and minor diameters,
per-class ``tolerances`` (``es``/``Td2``/``Td`` external,
``EI``/``TD2``/``TD1`` internal; unified external threads give a positive
``allowance``), and ``hex_bolt`` and ``hex_nut`` dimensions.
``clear_cache()`` drops loaded catalogs after you edit a file.

Cost
====

Threads are not cheap. Measured on one Apple-silicon laptop, with
manifold3d installed:

* an M8 x 25 mesh bolt takes about 12 s, and an M3 x 10 about 10 s (the
  head-to-shank union falls back to the slower native mesh engine, with a
  warning);
* a mesh nut takes well under a second;
* with ``representation="sdf"``, an M8 x 25 bolt takes about 25 s with
  the default simplification and about 2 s with ``simplify=False``.

For quick drafts, lower ``thread_arc_samples``: at 48 the M8 x 25 bolt
takes about 2.5 s. Build each size once and transform copies rather than
rebuilding it.

Legacy API
==========

The earlier spec-based builders remain for backward compatibility:
``metric_hex_cap_screw(size, length, ...)``,
``unified_hex_cap_screw(size, length_in, ...)`` and the lower-level
``build_hex_cap_screw(profile, HexCapScrewSpec(...))`` and
``build_hex_nut(profile, HexNutSpec(...))``, with the small
``metric_hex_cap_catalog()`` (M6, M8, M10) and friends. They take no
tolerance class or clearance. Prefer the catalog builders above.

``yapcad.fasteners.builders`` and ``yapcad.fasteners.catalog`` are covered
in the API reference.
