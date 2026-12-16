================================
yapCAD Validation Test Schema
================================

**Version:** ``validation-schema-v1.0``
**Status:** Implemented in part (see the per-kind notes below)

Code implementation: ``yapcad.package.analysis.schema`` (plan and result
checking: ``validate_plan``, ``validate_plan_file``, ``validate_result``,
``validate_result_file``) and the backends in ``yapcad.package.analysis``.
``ValidationReport.schema_version`` currently reports
``validation-schema-v0.1``.

This document defines the schema for validation tests that can be stored in
yapCAD packages (``.ycpkg``). Validation tests allow automated verification
of design requirements against geometry, simulation results, or computed
properties.

Overview
========

Validation tests are stored as YAML files under ``validation/plans/`` in a
package. Each test file defines:

1. **Identity**: Unique ID, kind, and human-readable description
2. **Inputs**: What geometry/data the test operates on
3. **Acceptance Criteria**: Pass/fail conditions
4. **Execution**: How to run the test (local/remote, tool configuration)
5. **Results**: Captured outputs stored under ``validation/results/``

Test Kinds
==========

Validation tests are categorized by ``kind``.  The schema checker accepts
all the kinds and ``check.property`` values below; the notes say which ones a
backend actually evaluates.

Geometric Tests (``geometric``)
-------------------------------

Tests that verify geometric properties of shapes without simulation
(``yapcad`` backend).

- **volume**: Check solid volume against limits
- **area**: Check surface area
- **bbox**: Check bounding box dimensions
- **centroid**: Check center of mass location
- **distance**, **clearance**: Planned (not implemented); ``clearance``
  currently ends the plan with status ``error``

Measurement Tests (``measurement``)
-----------------------------------

Tests that verify computed measurements or derived values (``yapcad``
backend).

- **mass**: Check mass given density
- **centroid**: Check center of mass location
- **dimension**, **moment**: Planned (not implemented)

Simulation Tests (``structural``, ``thermal``, ``cfd``, ``multiphysics``)
-------------------------------------------------------------------------

Tests that invoke external solvers for physical simulation.

- **structural**: FEA stress/deflection analysis (backends: ``fenics``,
  ``calculix``)
- **thermal**, **cfd**, **multiphysics**: no built-in backend.  A plan for a
  backend that is not registered (e.g. ``comsol``, ``abaqus``) is recorded
  with the status given to ``ycpkg_analyze.py --status`` (default
  ``pending``) so an external runner can pick it up.

Assembly Tests (``assembly``)
-----------------------------

Tests that verify assembly constraints and relationships.  Planned (not
implemented): **interference**, **fit**, **alignment**, **clearance**.

Metric Names (``yapcad`` backend)
---------------------------------

Acceptance keys must name a metric the backend produces.  The ``yapcad``
backend produces:

- ``volume``: ``volume``, ``volume_<units>`` (default ``volume_mm3``),
  ``part_count``, and ``volume.part_<i>`` for several solids
- ``area``: ``area``, ``area_<units>`` (default ``area_mm2``), ``part_count``,
  ``area.part_<i>``
- ``bbox``: ``bbox.xmin`` … ``bbox.zmax``, ``bbox.width``, ``bbox.depth``,
  ``bbox.height``, ``bbox.diagonal``, ``part_count``, and
  ``bbox.x_<units>`` / ``bbox.y_<units>`` / ``bbox.z_<units>`` (default units
  ``mm``) for the requested ``axis`` (``x``, ``y``, ``z`` or ``all``)
- ``mass``: ``mass_kg``, ``mass_g``, ``volume_mm3``, ``volume_m3``,
  ``density_kgm3``, ``part_count``, ``mass_kg.part_<i>``
- ``centroid``: ``centroid.x``, ``centroid.y``, ``centroid.z``,
  ``part_count``, ``centroid.part_<i>.x`` …

Evaluating Acceptance Criteria
------------------------------

One evaluator (``yapcad.package.analysis.base.evaluate_acceptance``) serves
every backend, so all the comparisons, including ``==`` and ``~=`` (both
``abs(value - limit) <= tolerance``, default tolerance 0), work on all of them.
``limit_mm`` is accepted in place of ``limit``.

A criterion's name is matched to a metric by trying, in order:

- ``yapcad``: the exact name, then dots as underscores, then underscores as
  dots;
- ``calculix``: the exact name, then ``<name>_mm``;
- ``fenics``: the exact name, then ``<name>_mm``, then dots as underscores.

A criterion that cannot be evaluated (no metric of that name, no ``limit``,
an unknown ``comparison``, or a value that is not a number) makes the plan's
status ``error``, even if another criterion failed.  ``statusDetail`` and the
result file's ``notes`` name the criterion and list the available metrics.

The ``yapcad`` backend evaluates every solid in ``geometry/primary.json``;
``geometry.entities`` is not yet used to select entities.

Schema Definition
=================

Common Fields
-------------

All validation tests share these fields:

.. code-block:: yaml

   # Required
   id: string              # Unique identifier (e.g., "volume-check-001")
   kind: string            # Test category (see above)
   backend: string         # Tool/method for evaluation

   # Optional but recommended
   name: string            # Human-readable name
   description: string     # Detailed description

   # Input specification
   geometry:
     source: path          # Path to geometry file (relative to package)
     entities: list<str>   # Entity IDs to test (empty = all)

   # Pass/fail criteria
   acceptance:
     <metric_name>:
       limit: number       # Threshold value
       comparison: string  # "<=", ">=", "<", ">", "==", "~=" (approximate)
       tolerance: number   # For "~=" comparison (optional)
       units: string       # Units for documentation
       description: string # Human-readable explanation

   # Execution context
   execution:
     mode: string          # "local" or "remote"
     command: string       # Solver command (optional)
     env: map<str,str>     # Environment variables
     timeout_s: number     # Maximum execution time

   # Metadata
   metadata:
     author: string
     created: string       # ISO 8601 date
     revision: number
     tags: list<str>


Geometric Test Schema
---------------------

For ``kind: geometric``:

.. code-block:: yaml

   id: volume-check
   kind: geometric
   backend: yapcad          # Native yapCAD computation

   geometry:
     source: geometry/primary.json
     entities: ["solid-main"]

   check:
     property: volume       # volume, area, bbox, centroid
     units: mm3

   acceptance:
     volume:
       limit: 50000.0
       comparison: ">="
       description: "Minimum material volume for strength"

   # For bounding box checks
   # check:
   #   property: bbox
   #   axis: x              # x, y, z, or "all"
   #
   # acceptance:
   #   bbox.x_mm:
   #     limit: 100.0
   #     comparison: "<="


Measurement Test Schema
-----------------------

For ``kind: measurement``:

.. code-block:: yaml

   id: mass-check
   kind: measurement
   backend: yapcad

   geometry:
     source: geometry/primary.json
     entities: ["solid-main"]

   check:
     property: mass
     density_kgm3: 2700     # Material density (default 2700)

   acceptance:
     mass_kg:
       limit: 0.5
       comparison: "<="
       description: "Maximum mass for weight budget"


Structural Analysis Schema
--------------------------

For ``kind: structural`` (FEA):

.. code-block:: yaml

   id: thrust-fea
   kind: structural
   backend: fenics          # or calculix

   name: "Thrust Plate Static Analysis"
   description: |
     Linear elastic analysis under max thrust.

   geometry:
     source: geometry/primary.json
     entities: ["solid-main"]

   materials:
     default:
       name: "6061-T6 Aluminum"
       youngs_modulus_pa: 68.9e9
       poisson_ratio: 0.33
       density_kgm3: 2700

   loads:
     - id: thrust_pressure
       type: pressure           # the fenics backend applies pressure loads
       strategy: motor_mount    # see Surface Selection Strategies
       magnitude_pa: 2.61e6

   boundaryConditions:
     - id: fixed_base
       type: fixed
       strategy: z_min

   acceptance:
     displacement.max_mm:
       limit: 10.0
       comparison: "<="
     stress.von_mises.max:        # Pa; also stress.von_mises.max_mpa
       limit: 180e6
       comparison: "<="

   backendOptions:
     mesh:
       element_size: 5.0
       element_order: 1
     solver:
       type: linear

   execution:
     mode: local
     timeout_s: 600

The schema checker accepts load types ``pressure``, ``force``, ``moment``,
``gravity``, ``thermal`` and ``displacement`` and boundary-condition types
``fixed``, ``pinned``, ``roller``, ``spring``, ``symmetry`` and ``thermal``;
what a backend applies is narrower (the ``fenics`` backend applies a pressure
load and fixed supports).


Assembly Test Schema
--------------------

For ``kind: assembly`` (planned, not implemented; the ``yapcad`` backend
currently reports status ``error``):

.. code-block:: yaml

   id: clearance-check
   kind: assembly
   backend: yapcad

   geometry:
     source: geometry/primary.json
     entities: ["part_a", "part_b"]

   check:
     property: clearance
     between:
       - entity: part_a
         surface: outer
       - entity: part_b
         surface: inner

   acceptance:
     min_clearance_mm:
       limit: 0.5
       comparison: ">="
       description: "Sliding fit clearance"


Surface Selection Strategies
============================

The ``fenics`` backend selects the surfaces for loads and boundary conditions
with a ``strategy`` field.  Named ``surfaces`` entries are skipped with a
warning (only integer face indices are used), and the ``calculix`` backend
builds its own axisymmetric plate model and does not use strategies.

Load strategies (``loads[].strategy``):

- ``z_max`` (default) - Top surface (maximum Z coordinate)
- ``z_min`` - Bottom surface (minimum Z coordinate)
- ``z_max_ring`` - Top surface excluding the central region (ring/annular loads)
- ``motor_mount`` - Central cylindrical region (diameter from
  ``motor_mount_diameter_mm``, default 101.6)

Boundary-condition strategies (``boundaryConditions[].strategy``):

- ``z_min`` (default) - Fix the bottom surface
- ``z_max`` - Fix the top surface
- ``stringer_notches`` - Edge notch regions at specified angles
- ``outer_edge`` - Outer radial edge

Face Naming Rules
-----------------

The schema checker accepts a ``faceNaming`` section for custom surface
selection rules, but no backend reads it yet (planned).  The Python face
selectors in ``yapcad.package.analysis`` (``FaceNamer``, ``ByNormalSelector``,
``ByAreaSelector``, ``ByPositionSelector``, ``top_faces`` …) can be used
directly.

.. code-block:: yaml

   faceNaming:
     strategy: geometric
     rules:
       - name: motor_mount_inner
         selector:
           type: cylindrical
           axis: [0, 0, 1]
           radius: 50.8
           tolerance: 1.0


Result Schema
=============

After execution, ``tools/ycpkg_analyze.py`` writes
``validation/results/<plan_id>/summary.json`` and adds an entry for it to
``manifest.validation.results``.  The file passes ``validate_result_file``:

.. code-block:: json

   {
     "plan_id": "volume-check",
     "status": "failed",
     "timestamp": "2025-12-30T15:30:00+00:00",
     "backend": "yapcad",
     "metrics": {
       "volume": 1000.0,
       "volume_mm3": 1000.0,
       "part_count": 1
     },
     "acceptance_results": {
       "volume": {
         "value": 1000.0,
         "limit": 50000.0,
         "comparison": ">=",
         "passed": false
       }
     },
     "artifacts": [
       {"kind": "summary", "path": "summary.json"}
     ],
     "notes": "Acceptance criteria violated"
   }

Fields (each present only when it has content, except ``plan_id`` and
``status``):

- ``plan_id``, ``status``, ``timestamp``, ``backend``
- ``metrics`` - every metric the backend computed
- ``acceptance_results`` - per criterion: ``value``, ``limit``,
  ``comparison`` and ``passed``.  A criterion that could not be evaluated has
  ``passed: null`` and an ``error`` reason; ``metric`` names the metric used
  when it matched under another name
- ``artifacts`` - files written alongside (solver inputs, logs, fields)
- ``errors`` - one line per unevaluated criterion, and any execution error
- ``notes`` - the one-line ``statusDetail``

Execution details, solver output, ``statusDetail`` and ``failed_criteria``
are kept in the manifest entry's ``validation.results[].summary``, not in the
file.  Per-criterion ``margin`` and ``margin_pct`` are planned (not
implemented).

Status Values
-------------

- ``passed`` - All acceptance criteria met (or no criteria, with metrics recorded)
- ``failed`` - One or more criteria not met
- ``error`` - Execution error (solver crash, missing files, etc.), or a
  criterion that could not be evaluated; takes precedence over ``failed``
- ``skipped`` - Plan skipped (solver or its dependencies not installed)
- ``pending`` - No criteria and no metrics, or a plan recorded for an
  unregistered backend (e.g. queued for remote execution)


Backend Registration
====================

Backends are registered in yapCAD via the adapter framework:

.. code-block:: python

   from yapcad.package.analysis.base import (
       AnalysisAdapter, AnalysisPlan, AnalysisResult,
       register_backend
   )

   class MyAdapter(AnalysisAdapter):
       name = "my-solver"

       def run(self, manifest, plan: AnalysisPlan,
               workspace: Path, **kwargs) -> AnalysisResult:
           # Implement solver invocation
           ...
           return AnalysisResult(
               plan_id=plan.plan_id,
               status="passed",
               metrics={...}
           )

   register_backend("my-solver", MyAdapter)


Built-in Backends
-----------------

- **yapcad** (alias ``yapcad-native``): Native geometric/measurement checks
  (always available)
- **fenics** (aliases ``fenics-dolfinx``, ``dolfinx``): FEniCSx-based FEA
  (``skipped`` when DOLFINx or Gmsh is not installed)
- **calculix**: CalculiX solver (``skipped`` when the ``ccx`` binary is not
  found)


Example: Complete Package
=========================

.. code-block:: text

   my_design.ycpkg/
   ├── manifest.yaml
   ├── geometry/
   │   └── primary.json
   ├── validation/
   │   ├── plans/
   │   │   ├── volume-check.yaml      # Geometric test
   │   │   ├── mass-budget.yaml       # Measurement test
   │   │   └── structural-fea.yaml    # Simulation test
   │   └── results/
   │       ├── volume-check/
   │       │   └── summary.json
   │       ├── mass-budget/
   │       │   └── summary.json
   │       └── structural-fea/
   │           ├── summary.json
   │           ├── mesh.msh
   │           └── displacement.pvd
   └── exports/
       └── model.step


CLI Usage
=========

.. code-block:: bash

   # Run one validation plan (path relative to the package root)
   python tools/ycpkg_analyze.py my_design.ycpkg/ --plan validation/plans/volume-check.yaml

   # Record a plan for an unregistered backend with a given status
   python tools/ycpkg_analyze.py my_design.ycpkg/ --plan validation/plans/comsol.yaml --status pending

Running every plan in one call and HTML reports are planned (not
implemented).  To check plan files without running them:

.. code-block:: python

   from yapcad.package.analysis import validate_plan_file
   print(validate_plan_file("my_design.ycpkg/validation/plans/volume-check.yaml"))


Future Extensions
=================

- **JSON Schema files**: Formal JSON Schema documents for automated validation
- **DSL-based tests**: Define tests directly in DSL files
- **Parametric sweeps**: Run tests across parameter ranges
- **CI/CD integration**: GitHub Actions workflow templates
- **Result visualization**: Interactive result viewers
