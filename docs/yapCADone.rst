yapCAD Requirements & Roadmap
=============================


Vision
------

Deliver a requirements-driven, provenance-aware design platform where yapCAD projects encapsulate specifications, parametric sources, validation workflows, and exportable geometry within a unified, verifiable package ready for collaboration with CAD/FEA/simulation ecosystems.

Guiding Principles
------------------

- Traceability: every geometry artefact links back to requirements, parametric sources, tests, and toolchain versions.
- Modularity: separate geometry core, viewers, exporters, and validation tooling.
- Openness: use documented schemas and standard formats (STEP, STL, JSON/YAML manifests) for interoperability.
- Automation friendly: support LLM-driven design loops and continuous validation pipelines.

Status at 1.2.0
---------------

**Implemented:**

- ``.ycpkg`` packaging with manifest schema, geometry JSON (v0.3, carrying
  field trees and construction provenance) and CLI tooling
  (``tools/ycpkg_validate.py``, ``tools/ycpkg_export.py``,
  ``tools/ycpkg_analyze.py``)
- Three solid representations (see :doc:`representations`): triangle
  meshes with closed, volume-correct booleans (native engine or
  manifold3d); signed distance fields (``yapcad.sdf``) with exact
  booleans, fillets, blends, offsets, shells and lattices, meshed by
  dual contouring and simplified against the field; and optional
  OpenCASCADE BREPs
- A pure-Python core: everything except BREP solids, STEP import and
  analytic STEP export works on a plain ``pip install`` (see
  :doc:`installation`)
- The DSL: lexer, parser, type checker and interpreter; the
  ``python -m yapcad.dsl`` CLI with ``check``, ``run`` and ``list``; whole
  designs built as fields with ``representation="sdf"``, or deferred
  without meshing
- Export: STL, DXF, STEP (faceted always; analytic with OCC); import: STL,
  and STEP with OCC
- Threaded fasteners to ISO 68-1 / ISO 965 and ASME B1.1, and involute,
  helical, herringbone and bevel gears, as meshes or fields
- Assemblies with datums, mates, kinematic chains and collision checks;
  range-of-motion sweeps (``yapcad.rom``); headless field rendering
  (``yapcad.render``)
- Validation schemas (``yapcad.package.analysis.schema``: ``validate_plan``,
  ``validate_result``) and analysis adapters (``AnalysisAdapter``, with
  CalculiX, FEniCSx and native backends)
- Package signing with GPG and SSH keys (``sign_package``,
  ``verify_package``, ``list_signatures``; see :doc:`signing_spec`)

**Not yet implemented:**

- STEP interchange and BREP modelling without conda (Phase 7 below)
- Native mesh boolean performance on a par with manifold3d (Phase 7 below)
- Multi-signature approval workflows, delegation and authority chains,
  revocation lists, and full audit trails
- Migration tooling for 0.x projects
- Import of IGES, OBJ or 3MF

Functional Requirements
-----------------------

1. **Project Packaging**
   - Define a ``.ycpkg`` package (directory or archive) containing manifest, requirements, design sources, validation definitions, results, exports, metadata.
   - Manifest must include identifiers, versioning, dependency hashes, optional signatures.
2. **Specification Management**
   - Structured requirement documents with schemas describing functional, geometric, material, and testing constraints.
   - Revision history and linkage to design iterations.
3. **Parametric Design Representation**
   - Introduce a declarative DSL that compiles into trusted yapCAD macros plus metadata. The DSL covers common parametric features (profiles, sweeps, threads, hole patterns) and can be statically validated.
   - Provide an escape hatch to full Python for advanced cases; mark such sources as "untrusted" unless signed/approved, and capture warnings in project metadata.
   - Track dependencies between parametric parameters and resulting geometry artefacts.
4. **Validation Framework**
   - Test definition language capturing procedures (simulation scripts, unit tests, analysis configs).
   - Run manager recording tool versions, inputs, outputs, and pass/fail criteria; results stored in package.
5. **Export Pipelines**
   - STEP (tessellated and, where possible, analytic BREP) and STL exporters integrated into project workflow.
   - CLI/API to generate exports using project metadata, record references in manifest.
6. **Import Pipelines**
   - Ability to ingest STEP/STL (and future formats) mapping geometry and metadata into project structures.
   - Validate imported data against schemas and mark areas requiring manual confirmation.
7. **Metadata & Provenance**
   - Unique IDs for all geometry entities, change tracking, optional cryptographic signatures.
   - Capture toolchain details (yapCAD version, key libraries, simulation tool versions).
   - Support for author attribution, approvals, and audit trails.
8. **Viewer Decoupling**
   - Repackage the Pyglet viewer (and other visualization utilities) to operate on packaged projects without residing in core geometry modules.
9. **Automation Interfaces**
   - APIs for LLM agents to read/write specs, propose design variants, trigger validation, and compare outcomes.
   - Hooks for CI/CD style workflows (batch validation, export refresh).

Non-Functional Requirements
---------------------------

- **Backward compatibility:** provide migration tools from 0.x projects; maintain 0.x runtime for legacy designs.
- **Performance:** metadata tracking should not significantly degrade geometry operations; exporters must scale to moderately complex assemblies.
- **Security:** hashing/signature features optional but easy to enable; documentation on best practices.
- **Extensibility:** manifest schema versioned; allow third-party extensions (custom validators, exporters).

Roadmap & Milestones
--------------------

**Phases 1-6 [COMPLETE]** -- shared mesh/metadata foundations, ``.ycpkg``
packaging, the DSL and validation layer, STEP/STL export and import with the
OCC BREP kernel, provisional package signing, and the 1.0 release candidates
(1.0.0rc1 in December 2025, rc2 in January 2026), followed by 1.1.0 in July
2026. The planning documents for these
phases are kept in ``docs/historical/``.

**Phase 7 - Dependency independence and native-engine performance [PLANNED]**

Both items below are about what ``pip install yapCAD`` alone can do.

*BREP without conda.*

Exact BREP solids, analytic STEP export, STEP import and BREP fillets all
require ``pythonocc-core``, which is published through conda-forge and is not
reliably pip-installable across platforms. That makes conda the only route to
a full-featured yapCAD, even though many uses need only to *interchange* BREP
rather than model with it. Two halves, worth separating because they differ
enormously in difficulty:

- **Interchange** -- reading and writing STEP (and possibly IGES). This needs
  a file-format implementation, not a geometry kernel, and covers the larger
  share of real use: getting geometry in and out of other CAD systems. This
  is the half to settle first.
- **Modelling** -- exact booleans, fillets of BREPs, analytic surfaces. This
  needs a kernel, and is the harder and less urgent half.

Candidates to evaluate, in rough order of effort: a pip-installable
OpenCASCADE wheel, should one become dependable on all three platforms; a
NumPy STEP reader/writer for interchange only; a Rust or C++ kernel with
maintained Python wheels. yapCAD already degrades gracefully when OCC is
absent (``has_brep()``, guarded imports throughout ``yapcad.brep``), so any
of these is additive rather than a migration.

*Native mesh boolean performance.*

The rewritten native engine (``yapcad.boolean.csg``) is as **correct** as
manifold3d. Measured across 14 analytic cases, 21 hard shapes and 750
randomised operations, both engines returned closed, manifold results, with
no volume disagreement above 1e-6 relative and no volume-identity failures on
either side.

Its deficit is triangle economy, and that is what makes it slow. On identical
inputs it emits 1.15x the triangles in aggregate -- median 1.00x, but up to 8x
on individual results -- and in a boolean *chain* those extra triangles
compound into the next operation. On the ``examples/performance`` perforated
plate without OCC, 18 holes cost the native engine 16.6 s and 20,758
triangles against manifold3d's 0.07 s and 4,620; at 60 holes it exceeded a
180 s cap where manifold3d took 0.24 s.

So the work is, in order:

- retriangulation economy: merge coplanar fragments and stop introducing
  vertices that the result does not need;
- a batched entry point equivalent to ``Manifold.batch_boolean``, so that
  accumulating DSL booleans stop re-walking a mesh that grows with every
  operation.

``yapcad.boolean.selection.DEFAULT_PREFERENCE`` is the one place the default
engine is chosen. Closing the gap is a one-line change there, plus the
benchmark to justify it.

Dependencies & Tooling
----------------------

**Required:** numpy, ezdxf, mpmath, mapbox-earcut and PyYAML, all from PyPI.

**Optional:**

- pythonocc-core (conda-forge only): BREP solids, OCC booleans and fillets
  on any edge, STEP import, analytic STEP export
- manifold3d (``manifold`` extra): the preferred mesh boolean engine
- numba (``fast`` extra): the compiled field backend for meshing and
  previews; wgpu (``gpu`` extra): experimental GPU previews
- trimesh and pymeshfix (``meshcheck`` extra): mesh checks and repair
- pyglet (``viewer`` extra): the interactive viewer
- FEniCSx and Gmsh: finite-element analysis (``environment-full.yml``)

Risks & Mitigations
-------------------

- **Complex migration:** provide automated conversion scripts and dual-loading support during transition.
- **Metadata proliferation:** keep schemas lean, allow opt-in extensions rather than mandatory fields.
- **External tool dependencies:** isolate behind adapters, provide graceful degradation when unavailable.
- **OCC dependency:** keep BREP optional; ``has_brep()`` and the one-time
  ``YapcadBrepUnavailableWarning`` say when it is missing, and fields cover
  solid modelling without it.

Open Questions
--------------

- ✅ Signature trust model - **resolved**: GPG/SSH PKI; advanced workflows not yet implemented
- ✅ Validation test definition language specification - **resolved**: see ``docs/validation_schema.rst``
- ✅ Headless pipelines - **resolved** for images: ``yapcad.render`` renders fields with no display or GPU
