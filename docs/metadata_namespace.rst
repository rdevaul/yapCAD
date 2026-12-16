yapCAD Metadata Namespace Specification
=======================================


**Version:** ``metadata-namespace-v1.1``
**Status:** Stable – v1.0 sections since yapCAD 1.0; ``assembly`` and ``operation`` added in v1.1  
**Scope:** Metadata dictionaries attached to solids, surfaces, geometry collections, assemblies, and exported artefacts.



1. Overview
-----------

yapCAD embeds metadata alongside geometry objects using dictionary slots (see ``src/yapcad/metadata.py``). This namespace specification formalises those dictionaries so that materials, manufacturing intent, design provenance, and constraints can be shared between authoring tools, automation agents, and downstream exporters.

Every metadata dictionary MUST include:

.. list-table::
   :header-rows: 1

   * - key
     - type
     - description
   * - ``schema``
     - string
     - Version identifier; ``yapcad.metadata`` writes ``metadata-namespace-v1.1``.
   * - ``entityId``
     - string
     - Stable UUID for the geometry entity (use ``ensure_*_id``).
   * - ``timestamp``
     - string
     - Optional ISO 8601 timestamp of last update.
   * - ``tags``
     - string[]
     - Free-form labels (e.g. ``["prototype", "revision-A"]``).
   * - ``layer``
     - string
     - Logical drawing layer for the entity (``"default"`` if unspecified).

Additional sections are nested dictionaries keyed by namespace names described below. Implementations MAY omit an entire section; consumers must treat unknown sections as opaque extension points.



2. Material Namespace (`material`)
----------------------------------

``material`` takes one of two forms:

- a **string**: the id of an entry in the package's ``materials`` table
  (:doc:`material_schema_spec`), e.g. ``"material": "aluminum_6061"``.  This
  is what ``@meta(material="PETG")`` writes;
- an **object** with the keys below, as written by
  ``yapcad.metadata.set_material``.  When a package is built, the object is
  registered in the ``materials`` table under a deterministic id and the
  solid's metadata references that id.

Object form:


.. list-table::
   :header-rows: 1

   * - key
     - type
     - notes
   * - ``name``
     - string
     - Human-readable descriptor (``"6061 Aluminum"``, ``"PLA"``).
   * - ``standard``
     - string
     - Reference to published spec (``"ASTM B209-14"``).
   * - ``grade``
     - string
     - Alloy/temper or plastic grade (``"6061-T6"``).
   * - ``density_kg_m3``
     - number
     - Density if known.
   * - ``source``
     - string
     - Supplier, stock number.



3. Manufacturing Namespace (`manufacturing`)
--------------------------------------------


.. list-table::
   :header-rows: 1

   * - key
     - type
     - notes
   * - ``process``
     - string
     - Primary process (``"waterjet"``, ``"SLA"``, ``"3-axis CNC"``).
   * - ``instructions``
     - string
     - Operator notes or setup text.
   * - ``fixtures``
     - string[]
     - Fixture/tooling identifiers.
   * - ``layers``
     - object
     - Optional map relating drawing layers or geometry subsets to process directives.
   * - ``postprocessing``
     - string[]
     - e.g. ``["deburr", "anodise-clear"]``.



4. Design History Namespace (`designHistory`)
---------------------------------------------


.. list-table::
   :header-rows: 1

   * - key
     - type
     - notes
   * - ``author``
     - string
     - Person or agent responsible.
   * - ``source``
     - string
     - ``"prompt"``, ``"script"``, ``"import"`` etc.
   * - ``context``
     - string
     - Prompt text, script path, or design brief summary.
   * - ``tools``
     - string[]
     - Tools/agents used.
   * - ``iterations``
     - object[]
     - Chronological entries.



5. Constraint Namespace (`constraints`)
---------------------------------------


.. list-table::
   :header-rows: 1

   * - key
     - type
     - notes
   * - ``mass``
     - object
     - ``{ "max_kg": 5.0, "target_kg": 4.2 }``.
   * - ``envelope``
     - object
     - Bounding box or volume limits.
   * - ``performance``
     - object[]
     - Domain-specific constraints (e.g. load, stiffness).
   * - ``compliance``
     - string[]
     - Required certifications (``["ASME Y14.5-2018"]``).



6. Analysis Namespace (``analysis``)
------------------------------------

Captures analysis intent, solver information, and result references for the entity.

.. list-table::
   :header-rows: 1

   * - key
     - type
     - notes
   * - ``plans``
     - string[]
     - IDs referencing ``manifest.validation.plans`` entries executed against this entity.
   * - ``loadcases``
     - object[]
     - Load cases with fields such as ``id``, ``description``, ``loads``, and ``boundaryConditions``.
   * - ``materials``
     - object
     - Overrides mapping entity regions to material records.
   * - ``results``
     - object[]
     - Normalised summaries referencing ``validation/results`` artefacts.
   * - ``safetyFactors``
     - object
     - Calculated safety factors per load case, e.g. ``{"axial-load": 1.8}``.
   * - ``backendHints``
     - object
     - Optional hints for solver adapters.
   * - ``notes``
     - string
     - Free-form context for analysts.



6a. Assembly Namespace (``assembly``) — v1.1
---------------------------------------------

Describes how a part joins an assembly.  Helpers: ``set_assembly``,
``add_bolt_pattern``, ``add_datum``, ``add_surface``, ``add_keepout``
(``yapcad.metadata``); in the DSL, ``@meta(assembly.<field>=...)``.

.. list-table::
   :header-rows: 1

   * - key
     - type
     - notes
   * - ``joint_kind``
     - string
     - ``"axial"``, ``"radial"``, ``"mixed"`` or ``"none"``.
   * - ``no_cut``
     - boolean
     - Flag recorded for downstream tools; yapCAD does not act on it.
   * - ``bolt_patterns``
     - object[]
     - ``id``, ``ring`` (``"axial"``/``"radial"``), ``count`` and an optional
       ``fastener`` (``designation``, ``thread``, ``head``).
   * - ``datums``
     - object[]
     - ``id``, ``kind`` (``bolt_circle``, ``axis``, ``plane``, ``point``,
       ``edge``) and placement; datums become assembly mate references.
   * - ``surfaces``
     - object[]
     - ``id``, ``kind`` (``mating``, ``bearing``, ``sealing``, ``datum``,
       ``wear``), optional ``finish``.
   * - ``keepouts``
     - object[]
     - ``id``, ``kind`` (``volume``, ``axis``, ``ring``), optional ``shape``
       and ``reason``.

6b. Operation Namespace (``operation``) — v1.1
----------------------------------------------

Marks a part as a tool applied to other parts rather than a part itself
(``set_operation``; ``@meta(operation.<field>=...)``): ``kind``
(``"subtract"``, ``"intersect"``, ``"union"``), ``target_filter``,
``priority``, ``through``, ``consume``, ``policy`` (``"strict"``, ``"warn"``,
``"ignore"``), ``feature_id``, ``feature_kind`` and ``stage``.

6c. Product Namespaces (``component``, ``procurement``, ``pmi``)
----------------------------------------------------------------

Set from the DSL (``@meta(component.id=..., procurement.mpn=...)``) and
copied into the component definitions of a ``ycpkg-spec-v0.2`` package; see
:doc:`ycpkg_product_definition`, section 7.  ``component`` takes ``id``,
``name``, ``description``, ``disposition``, ``part_number``, ``revision``,
``quantity`` and ``unit``; ``procurement`` and ``pmi`` are passed through
unvalidated.

6d. Generated Sections
----------------------

Some sections are written by yapCAD rather than authored:

- ``compound.children``: on a solid made by the DSL ``compound``, one entry
  per child with ``index``, ``surfaces`` (the ``[start, end)`` range of
  surfaces it contributed), ``source_id`` and any of the child's ``name``,
  ``material``, ``layer``, ``tags``, ``magnet``, ``manufacturing`` and
  ``assembly``.
- ``hex_cap_screw`` / ``hex_nut``: on catalog fasteners, the fastener's
  parameters, including ``thread_fit`` (``tolerance_class``,
  ``tolerance_position``, ``clearance``, ``major_diameter``,
  ``minor_diameter``).

The full ``@meta`` syntax, including the ``magnet`` section below, is in the
:doc:`dsl_reference`.

6e. Magnet Namespace (`magnet`)
-------------------------------

Marks a permanent magnet, so viewers can draw its magnetization and
electromagnetic tools can pick it up.  yapCAD has no magnet primitive; any
solid may carry this section.

.. list-table::
   :header-rows: 1

   * - Key
     - Type
     - Description
   * - ``M``
     - array[3] of number
     - Magnetization direction in the part's own frame.  Consumers normalise it.
   * - ``Br_T``
     - number
     - Remanence in tesla.
   * - ``Hcj_kA_m``
     - number, optional
     - Intrinsic coercivity in kA/m.
   * - ``grade``
     - string, optional
     - Grade name, e.g. ``"N52"``.
   * - ``pattern``
     - string, optional
     - ``"axial"`` (default), ``"diametric"`` or ``"radial"``.  With ``"radial"``, ``M`` is ignored and the field points away from the part's axis.

The direction is in the part's frame, so it turns with the part when an
assembly places it.

7. Custom Extensions
--------------------


- Extension namespaces MUST be top-level keys using reverse-domain or organisation prefixes, e.g. ``"com.example.additive": {...}``.
- Extension content MUST NOT overwrite standard namespaces.



8. Usage Guidelines
-------------------


1. Call ``ensure_*_id`` before populating metadata to guarantee ``entityId``.
2. When updating metadata, bump ``timestamp`` and keep prior entries in ``designHistory.iterations``.
3. Serialisers SHOULD preserve unknown keys to allow forward compatibility.
4. Exporters SHOULD include the metadata dictionary (or a digest reference) in their manifest entries.



9. Future Work
--------------


- Define JSON Schema files for programmatic validation.
- Add localisation support for human-readable strings (multiple languages).
- Align metadata namespace with the ``.ycpkg`` manifest structure.
