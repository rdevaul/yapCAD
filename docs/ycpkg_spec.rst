yapCAD Package (`.ycpkg`) Specification
=======================================


**Version:** ``ycpkg-spec-v0.1``
**Status:** Stable



1. Goals
--------


The ``.ycpkg`` package provides a portable container for yapCAD projects, bundling geometry, metadata, validation artefacts, and exports. It is designed to:

- Preserve provenance and traceability (aligns with ``metadata-namespace-v1.1``).
- Enable reproducible automation (LLM agents, CI pipelines).
- Support incremental evolution (versioned manifests, optional extensions).

A package is a directory tree.  Zipped packages are planned (see section 7).

Packages built from a DSL assembly use ``ycpkg-spec-v0.2``, which adds
components, instances, an assembly graph and a BOM; see
:doc:`ycpkg_product_definition`.



2. Directory Layout
-------------------


.. code-block:: text

    my_design.ycpkg/
    ├── manifest.yaml
    ├── geometry/
    │   ├── primary.json          # native yapCAD geometry (yapcad-geometry-json-v0.3)
    │   ├── entities/             # v0.2: one canonical geometry file per component
    │   └── derived/…             # optional imported/derived files (add_geometry_file)
    ├── instances/                # created empty; reserved
    ├── metadata/
    │   ├── assembly.json         # v0.2: native assembly graph
    │   ├── bom.json              # v0.2: derived engineering BOM
    │   ├── requirements.yaml     # reserved: not yet emitted
    │   └── history.log           # reserved: not yet emitted
    ├── src/                      # reserved: not yet emitted
    ├── scripts/                  # reserved: not yet emitted
    ├── validation/
    │   ├── plans/…               # analysis/validation plans (YAML)
    │   └── results/<plan_id>/    # summary.json plus solver artefacts
    ├── exports/
    │   ├── components/<id>/…     # v0.2 component-local STL/STEP (see :doc:`ycpkg_manufacturing`)
    │   └── …                     # files written by tools/ycpkg_export.py
    ├── attachments/
    │   ├── source.dsl            # DSL source, when built with ``python -m yapcad.dsl run --package``
    │   └── …                     # arbitrary supporting files
    ├── signatures/               # present once signed (see :doc:`signing_spec`)
    └── README.md                 # human guidance (optional)

Package creation makes ``geometry/``, ``geometry/entities/``, ``instances/``,
``metadata/``, ``validation/plans/``, ``validation/results/``, ``exports/`` and
``attachments/``.  Entries marked *reserved* are part of the format but no
yapCAD tool writes them yet.

All file references recorded in the manifest must use relative paths within the package.



3. Manifest (`manifest.yaml`)
-----------------------------


High-level structure:

.. code-block:: yaml

    schema: ycpkg-spec-v0.1
    id: d7d0f8b5-…
    name: Rocket Bulkhead
    version: 0.1.0
    description: >
      Parametric bulkhead design produced via yapCAD.
    created:
      timestamp: 2024-10-12T18:04:00Z
      author: rdevaul
    generator:
      tool: yapCAD            # "yapCAD-DSL" when built by ``python -m yapcad.dsl run --package``
      version: 1.2.0
      # DSL-built packages also record a ``dsl`` block: module, command,
      # parameters and ``source_signature`` (sha256 of the source).
    units: mm
    tags: [prototype, waterjet]

    geometry:
      primary:
        path: geometry/primary.json
        hash: sha256:…
        schema: yapcad-geometry-json-v0.3
        entities: ["solid-main", "surface-top"]
        # Each entity's metadata.layer encodes the logical drawing layer (default "default").
        # Sketch entries now capture both sampled polylines and ``primitives``
        # (line/arc/circle/catmullrom/nurbs/polyline records) so round-tripping
        # preserves parametric fidelity for downstream exporters.
      derived:
        - path: geometry/derived/offset.json
          purpose: "shell offset for analysis"
          hash: sha256:…
        - path: geometry/derived/external_gear.step
          purpose: "imported downstream component"
          format: step
          source:
            kind: import
            original: /workspace/library/gear.step
          hash: sha256:…

    # Reserved (not yet emitted): v0.1 entity instancing.  v0.2 packages use
    # a different ``instances`` form ({id, component, transform}); see
    # ycpkg_product_definition.
    instances:
      - id: gear_a
        entity: geometry/entities/gear_primary.json
        count: 4
        transforms:
          - instances/gear_a_1.json
          - instances/gear_a_2.json
      - id: bolt_m10
        entity: geometry/entities/bolt_m10.json
        count: 100

    # Reserved (not yet emitted): DSL sources are currently stored as the
    # ``dsl-source`` attachment shown below.
    source:
      modules:
        - id: involute_gear
          path: src/involute_gear.dsl
          language: yapdsl-v0.1
          hash: sha256:…
          exports: [INVOLUTE_SPUR, INVOLUTE_SPUR2D]
        - id: metric_fasteners
          path: src/metric_fasteners.dsl
          language: yapdsl-v0.1
      runtime:
        python:
          helpers:
            - path: scripts/custom_helpers.py
              hash: sha256:…

    metadata:                 # reserved (not yet emitted)
      requirements: metadata/requirements.yaml
      history: metadata/history.log

    validation:
      plans:
        - id: bulkhead-fea
          kind: fea
          backend: calculix
          path: validation/plans/bulkhead_fea.yaml
          geometry:
            source: geometry/primary.json
            entities: ["solid-main"]
          execution:
            mode: local
            command: ccx
            env:
              OMP_NUM_THREADS: "8"
          acceptance:
            stress.von_mises.max:
              limit: 1.5e8
              comparison: "<="
        - id: bulkhead-comsol
          kind: multiphysics
          backend: comsol
          path: validation/plans/bulkhead_comsol.yaml
          execution:
            mode: remote
            transport: ssh
            host: fea-cluster.example.com
            options:
              queue: premium
              licenseTokens: 1
      results:
        - plan: bulkhead-fea
          path: validation/results/bulkhead-fea/summary.json
          status: passed
          timestamp: 2025-10-27T12:42:00Z
          metrics:
            stress.von_mises.max: 1.2e8
          artifacts:
            - kind: solver-input
              path: validation/results/bulkhead-fea/model.inp
            - kind: log
              path: validation/results/bulkhead-fea/run.log
        - plan: bulkhead-comsol
          path: validation/results/bulkhead-comsol/summary.json
          status: pending
          timestamp: 2025-10-28T09:15:00Z
          statusDetail: "Remote solver job queued"

    exports:
      - id: step-main
        kind: step
        path: exports/model.step
        hash: sha256:…
        sourceEntities: ["solid-main"]
      - id: stl-main
        kind: stl
        path: exports/model.stl
        hash: sha256:…

    attachments:
      - id: dsl-source          # written by python -m yapcad.dsl run --package
        path: attachments/source.dsl
        hash: sha256:…
        format: dsl
        purpose: DSL source code for BUILD command
      - id: prompt
        path: attachments/design_prompt.txt
        description: "LLM prompt that generated initial geometry"
        hash: sha256:…

    provenance:               # reserved (not yet emitted)
      parent: null
      revisions:
        - version: 0.0.1
          timestamp: 2024-09-29T12:00:00Z
          notes: Initial concept import
          author: assistant

    extensions:
      # Optional vendor-specific data
      com.example.workflow:
        state: approved


Key notes:

- ``hash`` values are ``sha256:<hex>`` (see section 6).
- ``geometry.primary.entities`` lists IDs found in the JSON geometry file to speed lookup.
- ``materials`` (when present) is the material table described in
  :doc:`material_schema_spec`; ``validation`` is written by
  ``tools/ycpkg_analyze.py``; ``signatures`` by the signing API
  (:doc:`signing_spec`).
- ``extensions`` is the sanctioned namespace for custom data.
- Sketch entities persist a ``primitives`` array alongside their sampled
  ``polylines``.  Each primitive keeps the parametric definition (``line``,
  ``circle``, ``arc``, ``catmullrom``, ``nurbs`` or ``polyline``), so
  ``tools/ycpkg_export.py`` can write native DXF entities instead of short
  segments.


3.1 Validation Plan Files
~~~~~~~~~~~~~~~~~~~~~~~~~

Validation plans capture the instructions for structural analysis, CFD, or other
design checks. Plans live under ``validation/plans/`` and are authored in YAML.
Every plan MUST include an ``id``, ``kind`` (e.g. ``fea``, ``multiphysics``), and
``backend`` identifier. The remaining sections are backend agnostic and may be
ignored by adapters that do not need them.

.. code-block:: yaml

   id: bulkhead-fea
   kind: fea
   backend: calculix
   description: Static structural analysis for bulkhead load case A
   geometry:
     source: geometry/primary.json
     outer_radius_mm: 152.4
     inner_radius_mm: 50.8
   backendOptions:
     outer_radius_mm: 152.4
     inner_radius_mm: 50.8
     thickness_mm: 12.0
     thrust_n: 2224.0
     radial_divisions: 32
     thickness_divisions: 3
     entities: ["solid-main"]
     mesh:
       format: inp
       elementType: C3D10
   materials:
     default: metadata/materials/al6061.yaml
   loads:
     - id: axial-load
       type: pressure
       magnitude_pa: 2.0e5
       surfaces: ["surface-top"]
   boundaryConditions:
     - id: base-fixed
       type: fixed
       surfaces: ["surface-bottom"]
   acceptance:
     stress.von_mises.max:
       limit: 1.5e8
       comparison: "<="
     displacement.max:
       limit_mm: 2.0
   execution:
     mode: local
     command: ccx
     env:
       CCX_NPROC_SMP: "16"
   attachments:
     - path: validation/supporting_docs/load_case_A.pdf
       kind: reference

Execution ``mode`` values:

``local``
  Run the solver on the same machine as the yapCAD agent. ``command`` should
  point to the solver executable (e.g. ``ccx``). Environment variables, working
  directory, and auxiliary options may be supplied.

``remote``
  Submit jobs to a licensed solver farm (e.g. COMSOL, Abaqus). Use the
  ``transport`` block to describe how to connect (``ssh``, REST endpoint) and
  specify queue, license token requirements, or project identifiers via
  ``options``. Adapters are responsible for staging inputs, monitoring remote
  execution, and retrieving artefacts into ``validation/results/<plan_id>/``.

Adapters SHOULD record a summary file ``summary.json`` in the plan's results
folder, alongside any solver-native artefacts (logs, meshes, field data).
Manifest ``validation.results`` entries then reference that summary and include
high-value metrics to make the outcome machine readable.



4. Command-Line Tools
---------------------

yapCAD installs no ``yapcad`` command.  Packages are built with the DSL
runner and inspected with the scripts in ``tools/``.  Run them with
``src/`` on ``PYTHONPATH`` (or with yapCAD installed).

4.1 Package Creation
~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   python -m yapcad.dsl run design.dsl MAKE_PART -p width=40 \
       --package build/part.ycpkg --name part --version 0.1.0 --force

``--package`` runs the command and packages its result instead of writing a
raw STEP/STL/DXF file.  ``--name``, ``--version`` and ``--description`` fill
the manifest; ``-f``/``--force`` replaces an existing package directory.  The
DSL source is copied to ``attachments/source.dsl`` and the command, parameters
and source hash are recorded under ``generator.dsl``.  A command that emits an
assembly compound produces a ``ycpkg-spec-v0.2`` package; anything else
produces ``ycpkg-spec-v0.1``.  ``--component-export stl|step`` (repeatable)
writes component-local manufacturing models for v0.2 packages; see
:doc:`ycpkg_manufacturing`.

From Python, use ``yapcad.dsl.package_from_dsl(...)`` or the package API in
section 5.

4.2 Validation
~~~~~~~~~~~~~~

.. code-block:: bash

   python tools/ycpkg_validate.py build/part.ycpkg [--strict]

Checks the manifest schema, that every referenced file (primary and derived
geometry, exports, attachments, and for v0.2 component geometry, the assembly
record and the BOM) exists and matches its hash, that geometry JSON loads, the
``materials`` table, and the v0.2 product-definition invariants.  ``--strict``
adds warnings (missing hashes on exports/attachments, materials without
properties, make components without revision or manufacturing metadata, buy
components without procurement metadata).  Exit status is 0 when the package
is valid and 1 otherwise.  Validation does not check signatures; use
``verify_package`` (see :doc:`signing_spec`).

4.3 Analysis
~~~~~~~~~~~~

.. code-block:: bash

   python tools/ycpkg_analyze.py build/part.ycpkg --plan validation/plans/volume-check.yaml

Steps:

1. Load the manifest and the plan (path relative to the package root), adding
   the plan to ``manifest.validation.plans`` if it is not already listed.
2. Prepare ``validation/results/<plan_id>/``.
3. Run the registered backend adapter (``yapcad``, ``calculix`` and, when
   FEniCSx is installed, ``fenics``; more can register via
   ``register_backend``).  If no adapter is registered for the plan's
   backend, only the plan metadata is recorded, with the status given by
   ``--status`` (default ``pending``).
4. Write ``summary.json`` and update ``manifest.validation.results``.

The ``calculix`` backend generates an axisymmetric plate approximation,
writes a CalculiX ``.inp`` file, runs ``ccx`` when present (recording
deflection metrics), and marks the plan ``skipped`` if the solver cannot be
found.  Plans and results are described in :doc:`validation_schema`.
Automation should run validation first, then analysis plans.  One plan runs
per invocation.

4.4 Export
~~~~~~~~~~

.. code-block:: bash

   python tools/ycpkg_export.py build/part.ycpkg --format step --format stl [--output DIR] [--overwrite]

Formats are ``step``, ``step-analytic`` (native BREP for analytic surfaces
when available), ``stl``, ``dxf`` (sketches) and ``all``.  Files go to
``exports/`` unless ``--output`` is given.  The tool does **not** add the
files to the manifest; register them yourself if they should be hashed and
validated.

4.5 Viewer
~~~~~~~~~~

.. code-block:: bash

   python tools/ycpkg_viewer.py build/part.ycpkg [--strict]

Launches the interactive viewer (needs the ``viewer`` extra, pyglet 1.5).
``--strict`` runs strict validation first.

**3D Viewer Controls:**

- **Navigation**: Left-drag to rotate (perspective view), right-drag to pan, scroll to zoom
- **View modes**: ``V`` cycles through Quad/Perspective/Front/Top/Side; ``Tab`` cycles single views
- **Layers**: ``1-9`` toggle individual layers, ``0`` resets all to visible
- **Shading**: ``L`` cycles solid → solid+wireframe → wireframe
- **Clipping planes**: ``X``/``Y``/``Z`` cycle each axis through off → + → − (clips at bbox center); ``C`` clears all clips
- **Help**: ``H`` or ``F1`` toggles help overlay; ``ESC`` closes viewer

Clipping planes are essential for inspecting interior geometry such as threaded fastener fit,
internal features, and assembly clearances. The positive (+) setting keeps geometry where the
coordinate exceeds the bounding box center; negative (−) keeps geometry below center.

**2D Sketch Viewer:**

- Same layer toggles (``1-9``, ``0``), pan/zoom, and help overlay (``H``/``F1``)

4.6 Planned (not implemented)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- A single ``yapcad package`` command (create, validate, analyze, annotate,
  export).
- Metadata annotation in place (``--material``), rewriting
  ``geometry/primary.json`` and refreshing hashes.
- Export refresh that updates the manifest.
- DSL module compilation into ``geometry/entities/`` with ``source.modules``
  records, and DSL-invocation assembly into v0.1 ``instances``.
- Running every plan in a package in one call.


5. API Surface
--------------

``yapcad.package`` exports:

- ``PackageManifest`` – ``PackageManifest.load(path)``, ``save()``,
  ``recompute_hashes()``, ``geometry_primary_path()``, ``get_materials()``,
  and for v0.2 ``get_component(id)``, ``load_component_geometry(id)``,
  ``load_assembly_record()``, ``load_bom()``.
- ``create_package_from_entities(entities, target_dir, *, name, version, ...)``
  – writes a v0.1 package.
- ``create_package_from_assembly(assembly, target_dir, *, name, version, ...)``
  – writes a v0.2 product-definition package.
- ``load_geometry(manifest)`` – returns the list of yapCAD entities in
  ``geometry/primary.json``.
- ``add_geometry_file(manifest, source_path, ...)`` – copies an external
  STEP/STL/etc. into ``geometry/derived/`` (or ``attachments/``) and records it
  with hash and provenance.  It does not save the manifest; call
  ``manifest.save()``.
- ``validate_package(path, strict=False)`` – returns ``(ok, messages)``.
- ``analyze_package(path, plan_path, status="pending")``,
  ``load_analysis_plan``, ``register_backend``, ``available_backends``.
- ``export_component_artifacts(assembly, manifest, ...)`` – see
  :doc:`ycpkg_manufacturing`.
- ``sign_package``, ``verify_package``, ``list_signatures`` – see
  :doc:`signing_spec`.
- ``view_package(path)`` – the interactive viewer.

.. code-block:: python

   from yapcad.geom3d_util import prism
   from yapcad.package import create_package_from_entities, validate_package

   create_package_from_entities([prism(10, 10, 10)], "cube.ycpkg",
                                name="cube", version="0.1.0")
   ok, messages = validate_package("cube.ycpkg")


6. Hashing Rules
----------------

- Hashes are SHA-256 over the file's raw bytes, stored as ``sha256:<hex>``.
- When a file changes, its manifest hash must be rewritten
  (``PackageManifest.recompute_hashes()``).
- The ``hash_algorithm`` argument of the create functions accepts other
  ``hashlib`` names, but the validator always recomputes SHA-256, so a
  package hashed otherwise fails validation.  Other algorithms (e.g.
  ``blake3``) are planned (not implemented).


7. Zipped Packages
------------------

Planned (not implemented).  The intent: a ``.ycpkg`` may be zipped
(``zip -r my_design.ycpkg.zip my_design.ycpkg/``), tools accept the ``.zip``
by unpacking it to a temporary directory, and the manifest records
``packageFormat: directory|zip``.  Today every tool needs the directory form.


8. Future Enhancements
----------------------

The assembly-aware product definition, mixed make/buy BOM, and future PMI
model are specified separately in :doc:`ycpkg_product_definition`.  The v0.2
implementation is additive: entity-only packages remain v0.1 while packages
created from retained DSL assemblies use the component/instance contract.
Manifest signatures are implemented; see :doc:`signing_spec`.

- Layer-aware viewer interactions (already implemented) may evolve into annotated layer libraries.
- DSL compilation pipeline will eventually support signed modules and hashed invocation metadata per entity.
- Signatures referencing a PKI chain (today's signatures use individual GPG/SSH keys).
- Delta packages storing overrides against a base ``.ycpkg``.
- Python fallback blocks inside DSL modules stored under ``scripts/`` and listed under ``source.runtime``.
