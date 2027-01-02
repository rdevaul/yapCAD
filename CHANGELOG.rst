=========
Changelog
=========

Unreleased
==========

- **A command no longer succeeds when a command it calls fails a
  ``require``.** A nested call ran the callee in its own context and never
  copied its failures back, so the caller emitted geometry built from
  arguments the callee had rejected. The callee's failures now count
  against the caller. A ``require`` failure is also reported in words: the
  ``dsl run`` command printed ``Error: None``, and a ``require`` with a
  message recorded the parser's node in place of the text.
- **Extruding a small or finely sampled polygon gives a closed solid.**
  ``poly2surfaceXY`` dropped every triangle under an absolute area of
  0.0001, whatever the size of the part, and kept boundary points that the
  triangulator merges as duplicates, so the caps either had holes or did
  not share edges with the side walls. A 40-tooth, module 0.1 involute
  gear failed ``issolidclosed`` for the first reason; a 22-tooth, module
  0.2 gear at a 27.58 degree pressure angle for the second. ``minarea``
  now defaults to 0, and the boundary is merged the way the triangles are.
- A union whose face lies exactly on a cavity face of the other operand
  meshes closed again (#128).  Where a lattice plane carried the shared
  face and the other part's edge crossed it, two vertices landed on one
  point with two zero-area triangles between them, and a third vertex
  joined to both; that fails the link condition the weld collapses
  under, so the pair was nudged apart and the triangles folded back over
  the seam, leaving it open: a disc unioned onto the closed end of a box
  tube failed to mesh at 0.5 mm with 8 boundary edges, where it had
  meshed before 1.2.0's vertex weld.  The weld now merges such a pair
  and drops the triangles between them -- they have no area, so the
  surface does not move -- when every edge at the merged vertex is then
  used once in each direction.
- **A ``return`` statement no longer crashes ``dsl check``.** The checker read
  an attribute that ``ReturnStatement`` does not have, so any program
  containing ``return`` failed with an internal ``AttributeError`` instead of
  a diagnostic. ``return`` outside a ``python { ... }`` block is now error
  ``E231``, which says to use ``emit``, the way a DSL command returns its
  value. A ``return`` inside a Python block is part of that block's source and
  is not affected. (#157)
- **The DSL has ``float``, ``int`` and ``bool`` conversions.** The checker
  accepted a call to any type name as a constructor and gave it that type,
  but the runtime had no such built-ins, so ``float(2)`` passed ``dsl check``
  and then failed with "Unknown built-in function: float". The three
  conversions are now built-ins in both the checker and the runtime: each
  takes one int, float, bool or string, ``int`` truncates toward zero, and
  text must spell a number (or ``"true"``/``"false"`` for ``bool``). A call to
  any other type name, such as ``string(3)`` or ``solid(x)``, is now checker
  error ``E270`` instead of failing when the program runs. (#156)
Upgrading
---------

1. **``text_on_surface`` changes geometry for every caller: the text now
   stands on the face instead of being centred on it.** Pass
   ``margin=-depth / 2`` to get the old geometry back. Code that used the
   documented workaround, ``margin=depth / 2``, should drop it, or its text
   now floats half the depth above the face.

Fixes
-----

- ``text_on_surface`` places the back of the text ``margin`` from the
  surface, as documented (#154). It used to centre the text on the surface
  in depth, so with the default ``margin=0`` half the depth was below the
  face and raised text unioned onto a part stood only half as proud as
  asked: ``depth=2`` on a face at ``z = 0`` gave text from ``z = -1`` to
  ``1``. It now runs from ``0`` to ``2``. The DSL's ``text_on_surface``
  calls the same function and changes with it.
- Unified thread classes 1A and 1B now work. ``unified_hex_bolt`` and
  ``unified_hex_nut`` documented them, but the catalog had no data for
  them and asking for either raised ``KeyError``. They are now computed for
  every size from #4-40 to 1-8 from the ASME B1.1 formulas: 1A has the 2A
  allowance and 1.5 times the 2A pitch and major diameter tolerances, and
  1B has no allowance, 1.5 times the 2B pitch diameter tolerance and the 2B
  minor diameter limits. Those formulas reproduce every published 2A, 2B,
  3A and 3B limit in the catalog; the 1A and 1B values have not been checked
  against a published table.
  The catalog's 2B entry also no longer claims an allowance: internal
  unified threads have none.
Rendering or sectioning with ``backend="wgpu"`` no longer fails outright
when the scene holds a node kind the GPU tape cannot express, such as
``spur_gear``. A single such part used to raise ``TapeUnsupported`` and
stop the whole call, though the default backend handled the scene. Now the
part that cannot run on the GPU is traced with ``auto`` (numba where the tape
applies, numpy otherwise), the rest of the scene stays on the GPU, and a
``RuntimeWarning`` names each unsupported node kind once along with the
backend used instead. A section falls back as a whole.
The VTK viewer now reads the file ``KinematicChain.export_json`` writes.
``VTKViewer.load_from_json`` used to treat every top-level key of a
positions file as a part name, so a chain export, which nests its parts
under ``"parts"`` with a ``world_transform`` each, positioned nothing. It
now recognises that format and places each part by its world transform,
and the viewer's flat ``transform_matrix`` format works as before.
``load_from_json`` takes a new ``stl_files`` mapping (part name to STL) and
an ``stl_dir`` override, because chain parts usually record no STL; a
part's ``stl_path`` and ``color`` are used when set. A chain exported
without world transforms raises ``ValueError`` instead of loading nothing.
The parsing lives in the new ``yapcad.viewer.positions`` module, which
needs no VTK. Workflow step 8 of the assembly guide now shows the direct
hand-off (issue #147).
Fixed
-----

The ``yapcad.render`` package imported its ``shade`` and ``section``
functions from submodules of the same names, so the package attributes
``render.shade`` and ``render.section`` named the functions while
``yapcad.render.shade`` and ``yapcad.render.section`` also named modules.
Attribute access such as ``render.shade.edges`` failed, ``mock.patch`` on
those dotted paths behaved surprisingly, and the documentation build warned
about duplicate object descriptions for both names. The submodules are now
``yapcad.render.shading`` and ``yapcad.render.sections``. The public API is
unchanged: ``render.shade``, ``render.section``, ``render.section_image``,
``render.Section`` and every other name in ``render.__all__`` are the same
objects as before. Code that imported from the old module paths, as in
``from yapcad.render.shade import edges``, must import from
``yapcad.render.shading`` or ``yapcad.render.sections`` instead, or from
``yapcad.render`` itself. The documentation now builds without warnings.

Version 1.2.0 (2026-12-16)
==========================

This release makes **signed distance functions** a first-class solid
representation. Fields are an immutable, serialisable node DAG that meshes
into ordinary yapCAD solids with sharp edges preserved, replays into
OpenCASCADE for exact BREP where the tree allows it, and gives yapCAD a
complete solid modeller that needs no OCC at all: fields combine exactly,
``fillet`` and ``chamfer`` work on field primitives, fasteners, gears and
text have field versions, and an existing DSL design builds as fields with
``representation="sdf"``.

A design can be built without meshing it, and two things then work on the
fields directly: ``yapcad.render`` draws engineering images headlessly, and
``yapcad.rom`` sweeps an assembly's joints and measures clearance. Dual
contouring adapts its cell to the field and to a tolerance, and its meshes
are closed and manifold in cases that used to open or pinch.

The mesh boolean engine is rewritten and now returns closed, volume-correct
solids, with a new manifold3d-backed engine that becomes the default when it
is installed. Geometry JSON moves to v0.3 to carry fields and construction
provenance. Fastener threads follow ISO 68-1, ISO 965 and ASME B1.1. The DSL
gains cross-file imports, typed lists built in loops and the field
operations, and its checker now agrees with its runtime. Package signatures
are now actually verified.

Upgrading
---------

Fifteen changes alter existing behaviour. Items 1, 9, 10 and 11 change
geometry silently.

1. **The DSL's ``sphere(radius)`` now produces a sphere twice the size it
   did.** It was passing its argument to ``geom3d_util.sphere``, which takes
   a diameter, so it had been making spheres of half the documented radius.
   Halve the argument to keep the old geometry. No DSL source in this
   repository or in yapRover calls it. The Python API's
   ``geom3d_util.sphere`` is unchanged and still takes a diameter.

2. **``dsl run -o FILE`` exits non-zero whenever it writes no file.** Three
   cases warned and exited ``0`` before, so a script could believe an export
   had succeeded when nothing was written. Runs that produce a file are
   unaffected, as is every run without ``-o``.

3. **manifold3d is the default mesh boolean engine when installed**, ahead of
   ``native``. ``YAPCAD_MESH_BOOLEAN_ENGINE=native`` restores the old
   default. Note that manifold3d is not available on conda-forge, so a conda
   environment gets ``native`` unless it is pip-installed.

4. **Finished SDF parts are simplified against their fields by default.** It
   costs about twenty times the meshing and typically keeps a few per cent of
   the triangles. Turn it off with ``simplify=False`` / ``sdf_simplify=False``,
   ``--no-simplify``, or ``YAPCAD_SDF_SIMPLIFY=0``.

5. **Writers emit ``yapcad-geometry-json-v0.3``.** v0.1 and v0.2 documents
   still read, but a reader that checks the schema ID strictly must be
   updated to accept v0.3.

6. **Python 3.10 is retired**; yapCAD requires 3.11 or newer, ahead of 3.10's
   October 2026 end-of-life.

7. **A centred scale gives different, correct results.** ``geom.scale`` and
   ``geom3d.scalesurface`` scaled about ``-cent`` rather than ``cent``. Code
   that passed a non-origin ``cent`` changes.

8. **pyglet is no longer installed by ``pip install yapCAD``.** It moved to
   the ``viewer`` extra; see Packaging below.

9. **Every catalog fastener changes shape.** Threads now have the standard
   profile at the middle of their tolerance class, and bolts and nuts carry
   a radial ``clearance`` of **0.1 mm by default** (a tenth of the pitch on
   threads finer than 1 mm), which suits printed parts. **Pass
   ``clearance=0`` for a part that will be machined**, or set
   ``YAPCAD_FASTENER_CLEARANCE``. Bolts come out 0.03 to 0.2 mm smaller on
   diameter and nuts larger. See Fasteners below.

10. **``engrave_text`` cuts to the depth asked for.** It cut half of it, so
    an engraving made with ``depth=0.5`` was 0.25 deep. Halve ``depth`` to
    keep the old geometry.

11. **Block text has squarer corners.** Block glyphs are now one closed solid
    each, and the cells added to close corner-only contacts change the look
    of A, B, D, O and others.

12. **DSL ``centroid()`` returns the volume centroid**, not the average of
    the mesh vertices, so asymmetric parts give different (correct)
    numbers; ``vertex_centroid()`` gives the old estimate. Solid queries on
    a deferred solid raise ``DeferredMeshError``.

13. **``dsl check`` rejects programs it used to accept** that could only
    fail at run time: method-call syntax such as ``s.translate(...)``
    (error E280; use ``translate(s, ...)``) and built-ins that were
    declared but never implemented. A DSL command called again with the
    same arguments now returns the *same* solid, so Python code that edits
    one result in place edits every instance; ``YAPCAD_DSL_MEMOIZE=0``
    turns this off.

14. **Package signature verification gives different answers.** A package
    changed after signing is now ``INVALID`` (it was ``VALID_UNTRUSTED``),
    a GPG signature whose key is unknown is ``ERROR``, an
    ``allowed_signers`` entry restricted to ``namespaces="git"`` no longer
    vouches for packages, and a trusted result names the principal whose key
    signed rather than the signer the manifest claims.

15. **A validation plan whose criterion names a metric the backend did not
    produce now has status ``error``**; it used to pass. ``ycpkg_analyze``
    writes ``summary.json`` in the documented result format (``plan_id``,
    ``acceptance_results``); the backend's full summary stays in the
    manifest.

Signed distance functions
-------------------------

- New ``yapcad.sdf`` package: signed distance functions as a peer solid
  representation (see ``docs/SDF-DESIGN.md``). Fields are an immutable,
  serialisable node DAG of analytic primitives, hard and smooth booleans,
  offsets, shells, transforms and gyroid/Schwarz-P lattices, evaluated by a
  vectorised numpy backend that tracks each field's exactness and Lipschitz
  bound. ``sdf.to_solid`` dual-contours a field into an ordinary yapCAD solid
  that the rest of yapCAD can consume, deterministically and with sharp edges
  preserved; ``to_solid(..., brep=True)`` replays CSG-expressible trees
  through OpenCASCADE for an exact BREP and analytic STEP export. The package
  needs only numpy; OCC replay is optional. ``examples/sdf_demo.py`` meshes a
  gallery of models to STL, PNG and (with ``--step``) STEP.

- Booleans between two SDF-authored solids now combine their fields instead
  of their meshes: ``geom3d.solid_boolean`` -- and so the DSL's ``union``,
  ``difference`` and ``intersection`` -- returns an exact, closed,
  SDF-authoritative result in well under a second, where the mesh engine
  returned an open mesh, took tens of seconds, or failed. The result is
  meshed no coarser than either operand. An explicit ``engine=`` or
  ``YAPCAD_BOOLEAN_ENGINE`` still takes precedence, and ``engine="sdf"``
  selects the field path. Mixed SDF/mesh or SDF/BREP operands are unchanged.

- ``fillet`` works on SDF-authored solids without OCC. ``sdf.fillet``
  rounds every edge exactly for the analytic primitives -- a box becomes a
  ``rounded_box``, a cylinder the new exact ``rounded_cylinder`` -- through
  similarity transforms and across the bodies of a compound, and the result
  still replays to analytic STEP. The DSL's ``fillet`` uses it for any
  SDF-authored solid. Fillets of combined fields, through non-uniform
  scales, and of mesh-only solids are refused with an explanation; the plan
  for them is in ``docs/SDF-DESIGN.md`` §10.5.

- ``compound`` keeps the fields of SDF-authored operands, as a new
  ``sdf.compound`` node: a union for booleans, separate bodies for meshing
  and OCC replay. Booleans against a compound no longer fall back to the
  mesh engine.

- Straight bevel and miter gears build without OCC. The new
  ``straight_bevel_gear`` field stores the gear spec and evaluates as the
  BREP generator's own construction, the outer tooth section carried to
  the pitch apex; it still replays to that generator's exact BREP. The DSL's
  ``miter_gear`` and ``straight_bevel_gear`` use it when OCC is absent, and
  ``gears.make_straight_bevel_gear_sdf`` exposes it directly. New planar
  field kinds back it: ``polygon`` (exact, with a symmetry fold),
  ``extrude`` and ``apex_extrude``.

- Spur, helical and herringbone gears as fields: ``sdf.spur_gear`` (the
  ``figgear`` profile, extruded, and twisted by the new ``sdf.twist``
  operator) and ``gears.make_involute_gear_sdf``. The DSL's
  ``herringbone_gear`` uses it when OCC is absent.

- ``metric_hex_nut`` and ``unified_hex_nut`` take ``representation="sdf"``
  for a closed, SDF-authoritative nut with a helical ``thread`` field whose
  profile is ``threadgen``'s own. The swept mesh, which is not closed,
  remains the default.

- ``metric_hex_bolt`` and ``unified_hex_bolt`` take ``representation="sdf"``
  for a closed bolt with an external ``thread`` field (``sdf.hex_bolt``).

- DSL designs can be built as SDF fields: ``compile_and_run`` and
  ``package_from_dsl`` take ``representation="sdf"`` (also
  ``yapcad.dsl run --representation sdf`` and
  ``YAPCAD_DSL_REPRESENTATION=sdf``). The solid primitives, fasteners and
  gears then produce SDF-authored solids placed as their mesh versions are,
  so an existing design builds as fields, without OCC, unchanged.

- ``sdf.simplify_solid`` simplifies a meshed field by quadric edge collapse,
  checking every collapse against the field: a closed manifold result, no
  flipped triangles, and the field's value on every changed triangle within
  the tolerance, or no worse than the uniform mesh already was. At 0.01 mm
  a threaded M8 nut keeps 4% of its triangles and a miter gear 6%, both
  with lower 99th-percentile error than the uniform mesh. The tolerance is
  recorded with the meshing parameters.

- Finished SDF parts are simplified against their fields by default: the
  field fastener and gear builders, the solids a field-mode DSL call
  returns, and the parts of a packaged field-mode assembly. The default
  tolerance is a twentieth of the cell the part was meshed at. A threaded
  M8 nut drops from about 97,000 triangles to 3,500 and the field-built
  yapRover chassis from 757,000 to 8,000, each closed and no less accurate
  than its uniform mesh. It costs about twenty times the meshing, so
  intermediate booleans are left alone. Turn it off with
  ``simplify=False`` / ``sdf_simplify=False``, ``--no-simplify`` on the DSL
  command line, or ``YAPCAD_SDF_SIMPLIFY=0``. Simplification now keeps a
  solid's metadata, and ``sdf.simplify_solid``'s tolerance is optional.

- Dual contouring places one vertex per surface component of a cell
  (Manifold Dual Contouring), so acute edges -- helical gear tips, lattice
  walls -- no longer mesh non-manifold. Ordinary meshes are unchanged.

- ``sdf.to_solid`` raises ``sdf.NonManifoldMeshError`` (an ``SdfError``
  subclass) when it refuses a mesh, so callers can catch that case alone.

- ``geom3d`` solid transforms now carry an SDF-authored solid's tree along
  with its mesh; previously ``translatesolid`` and friends moved the mesh and
  left the defining tree where it was.

- Field-checked simplification no longer emits slivers. A collapse was
  accepted on any non-zero area, so it could leave a face with three
  distinct but collinear vertices -- about 1e-13 in doubled area -- which
  costs nothing in field error and so passed every other check. Such a face
  has no normal at ``triangle_normal``'s default tolerance and is dropped or
  rejected by mesh tools, slicers and STL importers. The orientation test now
  needs a cross product clear of ``epsilon``. Closed meshes cost 1 to 5 per
  cent more triangles: a field-built M8 hex nut goes from 4,456 faces to
  4,680, still down from 96,988 (#78).

- ``chamfer`` works on SDF-authored solids, so a design finished with
  bevels rather than rounds -- which is every supportless FDM design, since
  a 45 degree chamfer prints over thin air and a fillet's tangent does not
  -- now builds in field mode. It used to stop at the first call with
  "chamfer requires a solid with BREP data". ``sdf.chamfer(node, d)``
  bevels every edge, the meaning of OCC's chamfer-all-edges, by
  substituting two new exact-CSG primitives: ``chamfered_box``, which is a
  box grown by an octahedron, including the triangular face OCC puts across
  each corner, and ``chamfered_cylinder``, which is its profile revolved.
  Both replay through OCC, so a chamfered part still exports analytic STEP,
  and both match OCC's own measured volume to 1e-16 relative over the whole
  range of valid bevels. ``chamfered_cylinder`` is an exact distance field,
  because the distance to a solid of revolution is the distance to its
  profile; ``chamfered_box`` is an intersection of four exact fields, so
  like all hard CSG it is exact inside and on the surface and a Lipschitz-1
  lower bound outside, within 7% of the true distance at worst against
  OCC's own point-to-solid measurement. ``sdf.chamfer`` passes through
  similarity transforms and compounds and leaves edgeless primitives alone,
  as ``sdf.fillet`` does, and refuses combined fields, non-uniform scales
  and cones rather than approximating them. ``sdf.chamfer_solid`` re-meshes
  no coarser than its input, and the DSL's ``chamfer`` takes this path for
  any SDF-authored solid, with no OCC needed.

- A design can now be built **without meshing it**. Meshing is the expensive
  half of field authoring -- about seven eighths of the time to build a part
  -- and a great deal of what a design does afterwards never needs the
  triangles: a datum mate transforms the tree, a range-of-motion sweep
  measures clearance against the tree, and ``yapcad.render`` traces the tree.
  ``compile_and_run(..., sdf_mesh=False)``, or ``with sdf.deferring():``
  around any field code, builds the fields and defers every mesh.  A
  105-node bracket went from 10.6 s to 0.09 s that way, and deferring then
  realizing the one part that mattered took 5.2 s in total -- less than
  building eagerly, because a design meshes every intermediate boolean on the
  way through and throws those meshes away.  The result is bit-identical.
  ``sdf.realize(solid)`` builds the mesh in place, so the assembly and the
  caller holding the same list both get it; ``sdf.realize_all(value)`` walks a
  result, a list, a mapping or an assembly and simplifies as the eager path
  does.  What is carried is a *plan* rather than a record of work done, in
  cells across the longest axis, so it survives a transform: a placed part is
  still the same number of cells across.

  Deferral is safe because nothing answers from an absent mesh.  An empty
  surface list is already legal in yapCAD -- it is what an empty CSG result
  looks like -- so the code that consumes solids answers it rather than
  refusing: ``issolidclosed`` calls an empty solid closed, ``volumeof`` calls
  it zero, ``solid_contains_point`` puts every point outside, and a package
  fingerprint hashed only triangles, so every mesh-free part would have
  hashed alike.  Those are reasonable answers about nothing at all and wrong
  about a part whose mesh has not been built.  Now ``solidbbox`` (and so
  ``center`` and ``bbox``) answers from the tree's bounds; ``solid_contains_point``
  and ``solids_intersect`` answer from the field, which is exact where ray
  casting against triangles has to pick a tolerance; the fingerprint folds in
  the field's digest; and ``volumeof``, ``issolidclosed``, ``solid_shells``
  and ``mesh_view`` raise ``DeferredMeshError`` naming ``sdf.realize``.
  ``mesh_view`` is where almost every triangle consumer passes, so saying it
  there says it for STL, STEP, the mesh booleans and the viewers at once.  A
  genuinely empty solid is unaffected.

- ``sdf.repeat(part, period, count=None)``: a part copied on a rectilinear
  lattice -- a row, a sheet or a block, counted or without end.  It is a
  domain operator, so a sheet of ten thousand copies evaluates as fast as
  one of nine and its tree is a few hundred bytes.  The copies may overlap
  their neighbours' cells: the child's bounds decide how many neighbouring
  copies each point is tested against, and the field is capped by the
  distance to the bounding boxes of the ones that are not, so the result is
  the same solid as the union of the copies and never reports a distance
  greater than the true one.  That is the multi-cell form
  ``docs/SDF-DESIGN.md`` asked for in place of the naive ``mod``.

- ``sdf.revolve(profile)`` sweeps a planar profile all the way round the z
  axis, and ``sdf.repeat_polar(part, count)`` spaces copies of a part evenly
  round it.  A hull, a nozzle or a knob is one profile; its fins, spokes,
  bolt holes or portholes are one part and a count.  ``repeat_polar`` is the
  polar form of ``repeat``: a query point is folded into its sector, the
  part's angular width decides how many neighbouring copies it is tested
  against, and the field is capped by a lower bound on the distance to the
  rest, so the result is the union of the copies, never overestimates
  distance, and is continuous from sector to sector.  A part that reaches
  the axis has every copy tested.  In the DSL these are
  ``revolve_field(profile)`` and ``repeat_polar(s, count)``.

Field meshing
-------------

- Unions skip children that cannot change the result. Evaluating every child
  at every point cost a great deal on unions with many operands -- engraved
  lettering reaches a couple of hundred -- while any one point is near only a
  few of them. A child whose bounds lie farther from the sample points than
  the smallest value found so far cannot win the ``min``, and a batch spread
  across a whole part is split until its parts are local enough for that test
  to bite. Values are unchanged bit for bit, since ``min`` is exact and
  order-independent. Meshing and simplifying a 70 x 30 mm plate with three
  engraved lines goes from 674 s to 198 s, and simplifying one engraved line
  from 20 s to 6.4 s.

- Simplification samples a whole round's triangles in one field evaluation.
  It grouped them by subdivision count and evaluated each group separately,
  two dozen calls to a round, and the field costs far less per point on a
  large batch than a small one. Values are unchanged. Simplifying an engraved
  line goes from 6.2 s to 5.1 s, and the three-line plate from 193 s to 142 s.

- Symmetric ``polygon`` fields evaluate three times faster.

- A field whose surface the cell cannot find is meshed finer instead of
  lost. A boolean can leave a feature thinner than anything either operand
  had -- a cut that leaves a 2 mm remnant of a 12 mm gusset -- and the rule
  for the result's cell reads the operands, so it cannot know. Dual
  contouring then returned an empty mesh, and the empty mesh reached
  ``geom3d.surface`` as an empty vertex list, where it raised
  ``ValueError: bad arguments to surface``: a part silently lost, reported
  as a type error. ``to_solid`` now halves the cell and meshes again, up to
  256 cells across, and warns with the cell that worked and the ``cell_mm``
  to pass to skip the extra pass next time; the resolution it records is the
  one it meshed at, so a later boolean starts from that cell. An unclosed
  mesh refines the same way, which replaces the retry ``combine_all`` used
  to do for itself. A region the Lipschitz bound proves holds nothing is not
  refined: it meshes to the empty solid yapCAD already allows for an empty
  CSG result, so an empty boolean still costs one pass.
  ``yapcad.sdf.contour.proves_empty`` is that test. ``to_solid``,
  ``dual_contour`` and ``combine_all`` take a ``cell_mm`` hint, in model
  units, rounded down to a whole number of cells across the longest axis;
  an explicit one is not capped, since the cap exists to stop a derived
  resolution running away. ``refine=False`` restores the old refusal.

- A lattice or shell whose detail is finer than the mesh can carry now says
  so.  ``gyroid_lattice``, ``schwarz_p_lattice`` and ``shell_solid`` ask for
  cells fine enough for their own walls; past the 256-cell limit the request
  was dropped silently, so a 2 mm gyroid in a 200 mm box was sampled at 2.5
  cells a period.  ``sdf.derive_solid`` now warns with the cell it needed
  and the cell it got.

- Simplifying a field-authored part is about three times faster, and
  meshing one about a third faster, with byte-identical results.  Measured
  on a 95-node part of the ivy vine (53,236 triangles to 4,914, four
  cores): simplifying went from 116 s to 36 s, meshing from 2.7 s to 1.9 s.

  The simplifier spent nearly all its time sampling the field across the
  triangles each candidate collapse would create, including candidates
  that had already failed.  It now skips those, and gives the rest a quick
  look at a few of their sample points first; the few are among the full
  set, so a collapse they reject would have been rejected anyway.  That
  alone is 116 s to 68 s on one thread.

  Field evaluation is spread over threads: large batches are split, and
  the mesher's chunks are evaluated side by side.  A point's value does
  not depend on its batch, so the arrays are the same.
  ``YAPCAD_SDF_THREADS`` sets the count (default: the CPUs available, up
  to eight); ``1`` turns it off.

- Fixed: a small field-authored part was not simplified at all.  The
  simplifier refuses a collapse that leaves a sliver, and judged slivers
  against an absolute floor of 5e-4 on the triangle's cross product.  A
  1 mm cube meshed at the default 64 cells has triangles of 2.4e-4 to begin
  with, so every collapse was refused and the cube kept all 47,628
  triangles where a 20 mm one drops to 56.  The floor is now the lower of
  the absolute one and a tenth of a typical triangle of the mesh in hand,
  so nothing changes for a mesh coarser than about 0.07 units a cell, and
  the 1 mm cube comes out at 58 triangles.

- Previews are about ten times faster on a large part, with numba
  installed (``pip install "yapcad[fast]"``).  A render is nearly all field
  evaluation, and the numpy backend walks the tree node by node, so its
  cost grows with the node count.  ``yapcad.sdf.tape`` flattens a field to
  a *tape* -- opcodes, registers and parameters -- that one fixed kernel
  runs for every point; nothing is compiled per design.  On four cores a
  508-node helix draws in 0.5 s instead of 5.5 s (4-up: 1.8 s instead of
  22 s) and the 15-part ivy vine in 1.5 s instead of 3.8 s (4-up: 6.3 s
  instead of 29 s), the same image in every pixel.

  ``yapcad.render`` uses it by default where it applies
  (``backend="auto"``, ``--backend``, ``YAPCAD_RENDER_BACKEND``) and falls
  back to numpy, part by part, without numba or for a part that uses a node
  kind the tape does not cover yet: ``polygon``, ``extrude``,
  ``apex_extrude``, threads, hex fasteners and gears.  Everything else in
  yapCAD still evaluates with numpy: the tape agrees with it to about one
  part in 1e13, not bit for bit, and meshes are signed and compared.
  ``evaluate``, ``gradient`` and ``normal`` take ``backend="numba"`` for
  anyone who wants it elsewhere.

  ``backend="wgpu"`` runs the same tape on a GPU through WebGPU -- Metal on
  Apple silicon, Vulkan or Direct3D elsewhere (``pip install
  "yapcad[gpu]"``).  It is experimental and never chosen automatically: it
  computes in single precision, and it has been checked for correctness on
  a software adapter only, not timed on real hardware.
  ``tools/bench_field_backends.py`` times every backend a machine has.

- Meshing and simplifying a field use the compiled backend when numba is
  installed.  On the 95-node ivy part, on four cores, meshing goes from
  2.0 s to 0.8 s and simplifying from 35 s to 13 s; on an 18-thread Apple
  M5 Max a 500-node part meshes in 0.19 s instead of 2.3 s.

  The compiled backend makes the same triangles as numpy, with vertices
  that agree to about 1e-10, but not the same bytes; and a collapse that
  sits right on the simplifier's tolerance can fall either way, so a
  simplified part can differ by a percent or so in triangle count while
  staying within the same bounds.  Because yapCAD signs packages, a mesh
  now says what made it: the meshing record, and the geometry document's
  mesh representation, carry ``"backend": "numba"``, and the simplify
  record does the same.  An absent key means numpy, so documents meshed
  with the reference backend are unchanged.

  ``YAPCAD_SDF_BACKEND=numpy`` forces the reference backend, for a mesh
  whose bytes must match one made elsewhere; ``to_solid``,
  ``simplify_solid`` and ``simplify_mesh`` take ``backend=`` too.  A part
  that uses a node kind the tape does not cover is meshed with numpy as
  before.  The GPU backend is refused for meshing: it is single precision.

- The GPU backend marches rays on the GPU.  ``backend="wgpu"`` used to
  evaluate the field on the GPU and march on the CPU, going back once per
  step with the rays still in flight; on an Apple M5 Max and an NVIDIA GB10
  the field was 8 to 16 times faster than numba but a frame only 2 to 3
  times, because those round trips were most of it.  The march -- every
  step of every ray, and the normal where it lands -- is now one dispatch
  (``yapcad.sdf.tape_wgpu.march``).  The image is unchanged: the same
  pixels differ from numpy's as before.  Still opt-in, still previews only.

- ``write_stl`` warns when rounding to float32 for binary STL would merge a
  triangle's corners, instead of writing a file that is silently not
  closed.

- A triangle is degenerate by shape, not size (#85).
  ``geometry_utils.triangle_normal`` used to call a triangle degenerate when
  twice its area was at most ``epsilon``, so a healthy triangle in a
  unit-sized model had no normal while the same triangle scaled by ten did.
  It now compares twice the area against its longest edge squared
  (``DEGENERATE_ASPECT = 1e-9``), with a floor computed from the size of
  the coordinates, below which the cross product is rounding noise.  An
  explicit ``tol`` keeps the old absolute test; mesh transport still passes
  ``tol=0``.

  ``issolidclosed`` now ignores degenerate faces when it counts edges, so
  it agrees with what renderers, slicers and STL readers can use.  This is
  stricter on purpose: a mesh held closed only by zero-area faces reports
  open.  ``sdf.manifold_defects`` counts ``"degenerate"`` triangles, and
  ``to_solid``'s check refuses them.

- Dual contouring merges vertices instead of nudging them apart.  Where two
  neighbouring cells clamped their vertices onto the face they share, the
  mesher used to pull them 40 nm apart, leaving an edge that float32 cannot
  hold more than 512 mm from the origin: a part written in its assembled
  pose came out of binary STL with zero-area triangles and open edges
  although the solid in memory was closed (#121).  Such vertices are now
  merged by an edge collapse that keeps the surface a manifold, and the
  zero-area triangles on that edge are dropped; nothing moves.  Each quad is
  also split along whichever diagonal shapes its triangles better, and a
  triangle that still has no area, along a sharp edge that runs down a
  lattice line, has its longest edge flipped.  The field-built miter gear
  loses its 12 collinear triangles, and engraved text at resolutions 350 and
  490 no longer refuses on coincident vertices (#94).  Two parts that share
  a face used to mesh with a zero-thickness double wall across it, since a
  union of exact distances is 0 there; that wall is now dropped and the
  seam it leaves zipped closed, so the union meshes as one body.  Two
  components of one cell that pinch at a point are still nudged apart by
  one position quantum, as before.

- Stage A of adaptive dual contouring (#94): ``dual_contour`` and
  ``to_solid`` take ``sampling="octree"``, which subdivides the corner
  lattice with the Lipschitz bound and samples only the corners within about
  a cell of the surface (``yapcad.sdf.octree``).  The mesh is byte-identical
  to the default ``sampling="chunks"``.  It pays where a field sample is
  expensive (an engraved block meshes its corners 6.5 times faster on numba)
  and costs time on primitive fields, so it is opt-in.  The design note
  ``docs/sdf-adaptive-contouring.md`` now builds the adaptive tree
  bottom-up: sample this band, then merge cells upward under a topology
  and an error test, so nothing the uniform mesher finds is lost.

- Adaptive dual contouring (#94, stage B1 of
  ``docs/sdf-adaptive-contouring.md``): ``dual_contour`` and ``to_solid``
  take ``adaptive=True``, which merges finest cells upward where the
  surface's topology allows and the merged vertex stays within
  ``tolerance`` (a fraction of the finest cell, 0.1 by default) of the
  surface planes, up to ``2 ** levels`` cells across (32 by default).  The
  finest cell, and so every feature the uniform mesh finds, is unchanged.
  The engraved plate of the tests meshes to 7,844 triangles instead of
  180,242, in a tenth of the time meshing and simplifying took.  The
  meshing record gains ``adaptive: {coarsest, tolerance}``, in cells, and
  ``simplify_finished`` leaves adaptive parts alone unless asked.  Opt-in.

- The sparse band (#94, stage B2 of ``docs/sdf-adaptive-contouring.md``):
  octree sampling now keeps only the corners it evaluates, in bricks of
  8x8x8 (``yapcad.sdf.lattice``), and the mesher's per-cell index arrays
  are held the same way, so dual contouring's memory follows the surface
  rather than the bounding box.  A sphere at resolution 512 peaks at 1.3 GB
  instead of 5.8 GB; a small part in a large box at 2 MB instead of
  634 MB.  ``sampling`` now defaults to ``"auto"``, which uses the band
  for lattices of more than 2^25 corners.  Meshes are byte-identical to
  before.

- Stage C of adaptive dual contouring (#94): ``tolerance`` now bounds the
  error of the triangles, measured as ``simplify_mesh`` measures its own
  (``|f|`` sampled across each triangle), and not only of the vertices:
  leaves whose triangles stray further are split.  At the default 0.1 the
  sphere's worst error falls from 0.18 cells to 0.085.  Triangles across a
  sharp edge, which dual contouring rounds at any cell size, are exempt.
  ``tools/bench_adaptive_contouring.py`` measures triangle count against
  error; the results, in ``docs/sdf-adaptive-contouring.md``, show
  adaptive meshing then simplifying matches the simplifier's count at its
  error for up to 5 times less work, where adaptive alone is 5 to 16
  times the count on flat, feature-rich parts.  So finished adaptive parts
  are now simplified by default, like uniform ones, and the adaptive
  ``tolerance`` defaults to 0.05 (a twentieth of a cell, the simplifier's
  own) instead of 0.1.

- Dual contouring no longer leaves coincident vertices where two surface
  components of one cell pinch at a cell corner.  Such a pair can't be
  merged, so it is moved apart.  The move clipped each vertex back into
  its cell after stepping it, which put both vertices of a corner pair on
  the same inset point.  Now the vertices are inset first, then stepped
  apart along the difference of their mass points.  Found by the SDF
  mesher menagerie: 32 pairs on a 12-point star pyramid and 18 on a
  sphere drilled by a lattice of spheres.

- Dual contouring removes zero-area triangles that flipping can't: three
  collinear vertices, where flipping the long edge would duplicate an edge
  that already exists.  The middle vertex is merged into the nearer end
  of the long edge.  This is an edge collapse that keeps the mesh a
  manifold and turns no triangle over.  The SDF mesher menagerie found
  these on branching capsule trees, uniform and adaptive.  Sheets thinner
  than a cell can still leave a few, where any collapse would fold the
  surface.

- ``manifold_defects`` now also counts **pinched** vertices: two sheets of
  the surface meeting at a single vertex, where every edge is used twice,
  so no edge count saw them.  The result dict gains a ``"pinched"`` key.
  Dual contouring now parts them itself: each fan of faces round a
  pinched vertex gets its own vertex, moved a thousandth of a cell into
  its own material, against the fan's outward normal.  That is far inside
  the mesher's own error, and far enough apart to survive float32.  The
  SDF mesher menagerie found pinches at needle tips thinner than a cell
  (sampled as a lone corner and welded to the body at one vertex), at
  tangencies, and where small spheres graze a larger one.

- Dual contouring no longer parts two unioned bodies that share a face on
  a lattice plane, such as a fin standing on a plate.  The union of exact
  distances is zero all across the shared face, and a zero sample counts
  as outside, so a lattice plane landing on that face read as a sheet of
  outside between the two.  The fin came out as a separate closed surface
  with no defect to show for it, or, where it was narrower than the
  existing seam repair could handle, left an open slit.  A corner whose
  value is exactly zero now counts as inside when the field is negative a
  millionth of a cell to either side of it along some axis.  A corner on a
  real surface has material on one side only, so it's unaffected.  A
  settled corner's value isn't a distance, so a crossing on an edge that
  ends at one is found by bisection rather than interpolation.  Found
  by the SDF mesher menagerie's fin gradient, which now meshes as one
  surface with no defects, and at 0.1 mm to its exact volume.

- ``to_solid(thin=...)`` finds walls and gaps thinner than a cell that the
  lattice passed over (``yapcad.sdf.thin``).  Such a wall comes out full
  of holes, a thin tube in pieces, and parts either side of a narrow gap
  fused, and the mesh is still closed and manifold, so the manifold check
  never saw it.  ``"warn"`` warns, saying where, and ``"refine"`` halves
  the cell and meshes again until nothing is missed or ``refine_limit`` is
  reached.  The default, ``"ignore"``, doesn't look.  Every edge whose ends
  share a sign but are close enough to zero for the Lipschitz bound to
  allow a crossing is probed by bisection.  A hidden crossing only counts
  if no short walk on the lattice joins the edge's two ends, so the
  rounding every sharp edge gets isn't reported.  ``dual_contour`` takes a
  ``diagnostics`` dict to report the same without refining.  The SDF
  mesher menagerie found the cases: thin branching tubes in 233 pieces,
  nested shells fused across their gaps, a slot closed over, two spheres
  half a cell apart meshed as one.  It now reports what each lattice
  missed and meshes those parts again with ``thin="refine"``.

- Dual contouring collapses edges shorter than a thousandth of a cell
  (#143).  Two cells either side of a lattice plane could both clamp
  their vertices onto it a few micrometres apart, next to a crease just
  outside the cell such as the seam where two unioned parts meet.  The
  triangles on that edge were sound, so neither the weld nor the
  degenerate-triangle repair touched them, and ``simplify_solid`` kept
  them; but written as float32 STL far enough from the origin, the two
  vertices rounded to one and the file was not closed.  A hub written
  300 mm along x lost 6 triangles this way.  The collapse is made only
  where the mesh stays a manifold, as the other collapses are, and moves
  the surface by less than the edge.  Meshing takes 3 to 5 percent longer.

Rendering and range of motion
-----------------------------

- ``yapcad.render``: engineering images from fields, headlessly, with no
  mesh, no GPU and no new dependency. Agentic CAD work is gated by whether
  the tool can see what it built, and until now a picture meant meshing the
  part or generating BREP surfaces and handing the result to an external
  viewer. ``render.image``, ``render.four_up`` and ``render.section_view``
  sphere-trace the field in numpy and write a PNG -- about 0.1 s for a
  five-node part at 512x512 and 2.8 s for a hundred-node one -- and
  ``python -m yapcad.render design.dsl PART --view 4up`` does it from a DSL
  design. The march is the Lipschitz step rule the mesher already relies on:
  hard CSG gives a conservative lower bound on distance, so ``exact=False``
  costs iterations and never correctness. Rays are clipped to the field's
  bounding box and only the rays still in flight are evaluated each
  iteration, together worth 43x. A planar section is not marched at all --
  it is one ``evaluate`` call over a plane, so it is the cheapest view and
  the only one that shows clearance outside the material and wall thickness
  inside it. Parts are traced individually into a depth-and-normal
  ``PartBuffer`` and composited by nearest depth, so a scene costs what its
  parts cost rather than what one combined tree would; that compositing seam
  is where a triangle rasteriser for tessellated BREP or imported mesh parts
  joins later. Nearest-wins uses a tolerance rather than an exact
  comparison, so datum-mated parts sharing a face read as a drawn boundary
  line instead of speckle. Views are orthographic by default, with a scale
  bar, a labelled axis triad, the model's bounding box and a legend drawn
  into the frame, because a reader that is a program cannot measure a pixel.
  Fields are the only thing it can trace: a STEP import or a mesh-only part
  has no field until Phase 4 promotion lands. See ``docs/render_guide.rst``.

- Range-of-motion sweeps: ``yapcad.rom`` drives an assembly's joints
  through their declared limits and measures how close the parts come to
  each other at every pose, on their signed distance fields -- no meshing,
  no boolean kernel. The kinematics are the design's own: joints, limits
  and placement come from ``@meta(assembly.datums=...)``,
  ``add_named_mate``, ``set_mate_limits`` and ``solve_assembly``, and poses
  come from the assembly solver, so a sweep cannot disagree with the
  design it was built from. ``RomModel.from_result(result)`` reads the
  assembly a command retained with ``emit assembly_compound(...)``, which
  is the same object the package builder uses; parts must be authored as
  fields, so the design is built with ``representation="sdf"``.
  ``sweep_rom`` measures, by default, every pair of parts the swept joints
  move relative to one another -- including pairs that share no mate,
  which is where interference usually is, and excluding pairs a rigid mate
  holds still. Clearance is measured by sampling one part at a stated
  pitch and evaluating the other's field, so each result carries the bound
  on its own sampling error; a result whose fields are not exact distances
  -- any hard CSG combination -- is flagged conservative, meaning the
  magnitude is closer to zero than the truth and a gap is never
  overstated. Pairs whose bounding boxes are far enough apart are resolved
  from the bounds instead of sampled. A pair that cannot be
  measured is an error rather than a silent omission, joint values outside
  the declared limits are refused rather than clamped, and a sweep that
  measured nothing says so.

- ``examples/ivy_vine``: a print-in-place articulated ivy vine, fifteen
  parts and fourteen hinges from one DSL file. A command that calls itself
  twice grows the branching stem; leaf outlines are smooth unions of lobes; a
  hinge's running clearance is ``offset_solid`` of its mating part; and the
  declared joint limits are the ranges a ``yapcad.rom`` sweep measured clear.
  Its driver builds the design deferred, checks clearances and sweeps the
  joints on the fields, and meshes only to write the STL.

Mesh booleans
-------------

- The mesh boolean engine is chosen in one place,
  ``yapcad.boolean.selection``. ``geom3d.solid_boolean`` and the DSL's
  batched fast path each encoded the default separately -- the DSL repeating
  it inline as ``os.environ.get(..., "manifold")`` -- so the default took two
  edits to change, and the DSL path could take the manifold3d batch route
  for operands whose engine a caller had chosen otherwise.
  ``preferred_mesh_engine()`` now answers that question for both, and
  ``DEFAULT_PREFERENCE`` is the single knob. Selection behaviour is
  unchanged: manifold3d still leads when installed,
  ``YAPCAD_MESH_BOOLEAN_ENGINE`` still names the mesh engine,
  ``YAPCAD_BOOLEAN_ENGINE`` still overrides the field and OCC paths as well,
  and a named engine still fails loudly where the default falls back with a
  warning. ``YAPCAD_MESH_BOOLEAN_ENGINE=native`` now reaches DSL booleans,
  which it did not before.

- The native mesh boolean engine is rewritten (``yapcad.boolean.csg``) and
  now returns closed, volume-correct solids: 24 of 24 benchmark cases (was
  8) and 1,800 randomised boxes/spheres/cylinders/icosahedra cases against a
  manifold3d reference, where the old engine left holes, dropped slivers or
  timed out. Triangles are split by the planes of the triangles they cross,
  fragments are classified by generalized winding number (coplanar faces by
  orientation), each kept triangle is re-triangulated without losing a
  vertex, and the result is welded and T-junction-repaired into a
  conforming mesh. It is pure numpy and deterministic; a 10k-triangle sphere
  union takes about two seconds. ``native.solid_boolean`` keeps its
  signature; ``tol`` and ``stitch`` are accepted and ignored.

- The native engine no longer shatters triangles. Cuts now require a real
  triangle-triangle overlap (the Moller interval test), are confined to the
  pieces the intersection segment touches, and pass-through vertices on a
  triangle's own edges are dropped when its fragments are merged. Two
  coaxial ~800-triangle cylinders unioned into 32,608 triangles in 20 s;
  they now give 3,904 in about a second, and a full yapRover build with
  the native engine completes.

- New ``manifold`` boolean engine (``yapcad.boolean.manifold_engine``) that
  calls manifold3d directly, without trimesh, in float64. Install it with
  ``pip install 'yapCAD[manifold]'``. When manifold3d is installed it is now
  the default mesh boolean engine, ahead of ``native``: on a 24-case
  benchmark it returned 24 closed, correct results where the old ``native``
  engine managed 8, and it is faster than the rewritten one.
  ``YAPCAD_MESH_BOOLEAN_ENGINE=native`` restores the old default. An
  operand that is not a closed 2-manifold is refused with
  ``NotManifoldError`` when the engine is named explicitly, and falls back
  to ``native`` with a warning otherwise.

- DSL mesh booleans use native Manifold batches and retain intermediate bodies
  across operations and transforms, materializing ordinary mesh lists at
  public execution boundaries. Explicit engine selection, BREP/SDF dispatch,
  and invalid-input fallback are preserved.

The DSL
-------

- The DSL text_solid(text, height, depth) builtin uses the default spacing
  accepted by the checker instead of requiring a fourth runtime argument. The
  duplicate four-parameter registration in ``dsl/symbols.py`` that caused
  this -- ``_register_builtin`` assigns into a dict, so the later
  three-parameter registration silently won while the runtime implemented
  four -- is removed, and ``spacing`` is left at its default (#91).

- Register the checker-advertised empty_solid() builtin at runtime so empty
  solids can seed union accumulators.

- DSL helper commands return runtime Values rather than nested EmitResult
  wrappers, fixing boolean helpers used in expressions.

- DSL emit statements exit their command immediately, including inside nested
  conditionals and loops.

- Repeated untyped DSL assignments update existing bindings in the same or
  enclosing scope. Assignment type checks and typed local shadowing remain
  intact.

- ``dsl run -o out.dxf`` now refuses a solid up front, naming STEP and STL
  and suggesting a planar section, instead of passing it to the 2D exporter
  and reporting ``bad argument to Drawable.draw(): solid``. Exporting 2D
  geometry to DXF is unchanged (#79).

- **Behaviour change:** ``dsl run -o FILE`` now exits non-zero whenever it
  writes no file. Asking for DXF from geometry that is not 2D, for STEP or
  STL without a solid, and for an extension nothing handles each warned and
  exited ``0`` before, so a script could believe an export had succeeded
  when nothing had been written. They are errors now, and the unknown-format
  message lists the extensions that are understood. Runs that produce a file
  are unaffected, as is every run without ``-o``.

- Cross-file ``use`` imports work. The statement parsed and reached
  ``module.uses``, and nothing ever read it, so a design could not be split
  across files. Every import now has a namespace -- the alias, or the last
  component of the module path -- so ``use shapes`` offers that module's
  commands as both ``CUBE(...)`` and ``shapes.CUBE(...)``, while
  ``use shapes as s`` offers only ``s.CUBE(...)``. Calls between an imported
  module's own commands resolve inside that module, so a library whose
  commands call each other keeps working however it is imported and never
  reaches a same-named command somewhere else -- silently binding it to one
  was returning the wrong solid with no diagnostic at all. A bare name two
  imports both offer is left unbound, and calling *that name* is an error
  naming the qualified alternatives; every other command of both modules
  stays callable, so importing two libraries that share one command name
  costs nothing until the name is used ambiguously. A command the importing
  module defines itself wins over an imported one, with a ``W290`` warning.
  The same module arriving twice by different routes is still fine, since a
  command's defining file decides, not the import that reached it. Imports
  resolve as files relative to the importing one and may not escape that
  directory, cycles and unreadable modules are reported by ``dsl check`` as
  well as ``dsl run``, and ``package_from_dsl`` takes ``source_path`` so
  that a design with imports can be packaged. Resolution lives in
  ``yapcad.dsl.modules``, which both the checker and the interpreter use;
  the per-file cache reloads a module when it changes on disk, where before
  a long-lived process kept rebuilding from the first version it saw.
  ``export use`` is still unimplemented and now says so.

- Changed: DSL ``centroid()`` returns the **volume centroid** -- the centre of
  mass at uniform density -- from the new ``geom3d.centroidof``, which uses
  the same divergence-theorem construction as ``volumeof``.  It used to
  average the mesh vertices, which is biased toward densely tessellated
  regions (a cone's came out under an eighth of the way up instead of a
  quarter) and moves with mesh resolution.  Designs that call ``centroid()``
  on asymmetric parts will see different, correct numbers;
  ``vertex_centroid()`` keeps the old estimate for reproducing them.

  Fixed at the same time: ``centroid()`` reported the **origin** for a solid
  with no surfaces, so a deferred part at x=100 had its centroid at 0.  Every
  solid query now refuses a deferred solid with ``DeferredMeshError``, as
  ``volumeof`` already did, and ``centroid()`` raises for an empty, open or
  zero-volume solid, none of which has a centroid.

- Fixed: the DSL solid queries.  ``volume()`` and ``surface_area()``
  imported ``geom3d`` functions that had never been written, and
  ``is_empty()`` type-checked but had no runtime, so all three compiled and
  then crashed.  ``geom3d`` gains ``surface_area`` (a surface, or a solid
  with void shells included), ``surface_center`` and ``surface_normal``
  (area-weighted, from triangle winding), and ``volume()`` now uses
  ``volumeof``.

- Fixed: a call that ended an ``if``, ``elif``, ``else`` or ``for`` body was
  silently skipped. The parser lifts a block's trailing bare expression into
  the block's ``final_expression`` and the interpreter ran only its
  ``statements``, so ``add_part(...)`` as the last line of a loop, or a
  recursive command as the last line of an ``if``, never ran -- no error, the
  part was simply missing. The interpreter now runs the whole block.

- DSL: ``str(...)`` joins the text of its arguments. The DSL has no string
  operators, so a loop or a recursive command had no way to give each part
  and mate it added a name of its own.

- DSL: the operations only fields have are builtins. ``capsule`` and
  ``torus``; ``smooth_union``, ``smooth_difference`` and
  ``smooth_intersection``; ``offset_solid``, ``shell_solid`` and
  ``twist_solid``; ``gyroid_lattice`` and ``schwarz_p_lattice``. Until now a
  design reached ``yapcad.sdf``'s blends, offsets and lattices only through a
  ``native python`` block, which gives up the DSL's static verifiability to
  call one function. The primitives are SDF-authored in either
  representation; the operations take SDF-authored solids, keep the first
  operand's metadata, and refuse a mesh or BREP operand with an error naming
  the operand and the setting to change. ``twist_solid`` takes degrees per
  unit of z, like the DSL's other geometry angles; the lattices take the part
  to fill, because a DSL solid is meshed and an infinite sheet cannot be.
  ``sdf.derive_solid(solids, build)`` is the helper underneath: mesh a tree
  built from the trees of SDF-authored solids, no coarser than any operand.

- DSL: a command called again with the same arguments is answered from the
  first call. A command's result depends only on its arguments, so a
  recursive design that asks for ``LINK(1, true)`` nine times builds it once
  -- and the repeats are the *same* solid rather than equal copies, so an
  assembly meshes and simplifies each distinct part once. On a
  fourteen-link recursive assembly with eight distinct links that is 213
  calls answered from the cache and nine solids to mesh instead of fifteen.
  Only calls whose arguments are all numbers, booleans and strings are
  cached, which leaves out every command handed an assembly to add to; a
  result that is an assembly is never shared; and a call that printed, ran a
  native function or ran a python block is not cached, since repeating it
  is not known to be the same as reusing its result. A command that emits
  another's cached solid and carries ``@meta`` of its own annotates a copy.
  ``YAPCAD_DSL_MEMOIZE=0`` turns it off.

  Two things follow from repeats being one solid.  Python code downstream
  of ``compile_and_run`` that edits a part in place -- tags it, sets its
  material -- now edits every instance of that part; copy the solid first to
  change one.  And the instances share an entity id, so ``geometry_to_json``
  now gives any entity whose id an earlier one already used a fresh id in
  the document (the solids themselves are untouched).  That also covers a
  transformed copy, which has always kept its source's id.  The results of
  a run are held until it ends, so a design that calls one command with
  very many different arguments uses more memory than it did.

- The DSL can build a typed list in a loop (#80).  An empty list literal
  takes the element type of the list it is assigned to, so
  ``parts: list<solid> = []`` type-checks, and the new
  ``append(list<T>, T) -> list<T>`` adds one item, refusing one of the wrong
  type.  ``concat`` onto an empty seed keeps the other operand's type.
  The list is tagged at run time with
  what it was declared to hold: an empty literal used to be a list of int
  whatever its declaration said.

- DSL: ``repeat_solid(s, px, py, pz, nx, ny, nz)`` is a counted lattice of a
  part and ``repeat_fill(pattern, region, px, py, pz)`` is the endless one
  cut to a region, the two forms a bounded solid allows.
  ``extrude_field(profile, height)`` extrudes a ``region2d`` -- a polygon, a
  region with holes, a closed spline -- as a field, placed as ``extrude``
  places its solid, so an outline drawn as a curve can be filled, blended
  and cut like any other field.  ``examples/knit_swatch.dsl`` uses all
  three: one knit stitch of two capsules, repeated and cut to an outline,
  with a motif in purl stitches from a knitting chart.

- DSL: ``text_solid`` builds its text as a field with
  ``--representation sdf``, placed as the mesh text is.  Text could be
  engraved into a field part but not used as one; now a letter can be
  intersected with a curved wall to set it flush, or cut away as its own
  body for a second colour.

- The DSL type checker now agrees with the runtime about the built-ins.
  The thirteen edge-selection functions (``select_vertical_edges`` through
  ``fillet_edges`` and ``chamfer_edges``) existed at run time but were
  rejected by ``check`` as unknown, so they could not be used; they now
  check, return ``list<edge>``, and take their tolerances as optional
  arguments as the runtime does.  ``empty_region``, ``join``, ``path``,
  ``planar_surface``, ``cylindrical_surface``, ``loft_surface`` and
  ``planet_gear_with_hub`` passed ``check`` but had no implementation, so a
  program using them failed only when it ran; ``check`` now reports them as
  unknown functions.  ``split_solid`` is typed ``list<solid>``, which is
  what it returns, where it was typed as a single solid.  ``min`` and
  ``max`` accept one or more arguments, as at run time, and give an ``int``
  when every argument is one.  ``text_on_surface`` accepts its optional ``margin`` and ``font``.
  ``@meta(magnet=...)`` no longer warns of an unknown root field.

  Method-call syntax on a value, such as ``s.translate(...)`` or
  ``a.union(b)``, is not supported: the checker accepted it but the runtime
  has no methods, so every such call failed when the program ran.  The
  checker now reports it as error E280 and names the function form, such
  as ``translate(s, ...)``, and the introspection API no longer lists
  methods.  A namespaced call to an imported command, ``lib.PART(...)``, is
  unaffected.  A new test fails if a built-in is added to one of the
  checker and the runtime but not the other.

Fasteners, text and assemblies
------------------------------

- Fixed: a positioned part in an assembly dropped its field.
  ``Assembly.get_part_geometry(positioned=True)`` transformed the surfaces by
  hand and never gave the SDF tree the chance to follow, so a placed
  field-authored part carried a mesh in its placed position and a tree still
  at the origin -- and ``compound_geometry`` builds on it.  Range-of-motion
  sweeps were unaffected, because they read unpositioned geometry and pose it
  themselves.  It now goes through the same ``_follow_sdf`` hook the
  ``geom3d`` transforms use.

- Fixed: ``FaceNamer`` (``yapcad.package.analysis``) could not be
  constructed -- it imported four ``geom3d`` helpers that did not exist.
  It now recovers faces from the mesh itself: a face is a maximal patch of
  triangles joined across edges no sharper than ``crease_deg`` (default
  30), found across the whole solid.  A box therefore has six faces whether
  it came from ``prism`` (six surfaces) or from a mesh boolean or SDF part
  (one surface), and a smooth cylinder wall is one face.  Each ``FaceInfo``
  carries an area-weighted centroid and normal and the triangles it covers;
  a patch facing every way at once, such as a whole cylinder wall, has a
  zero normal instead of a made-up one.  Failures now raise instead of
  being replaced with placeholder geometry, and deferred solids are refused.

- Fixed: ``text3d.text_on_surface`` rotated its text by rewriting vertex
  lists and copied the unrotated solid's construction record (and dropped
  its material and metadata) onto the result, so the record described the
  text before the rotation.  Text carries a ``procedure`` record today, so
  nothing could observe it yet; a field-authored or BREP-backed text solid
  would have been put back where it started.  New ``geom3d.transformsolid``
  applies a rigid 4x4 to a solid and keeps the mesh, the OCC and native BREP
  and the SDF tree in step, and ``text_on_surface`` now uses it.

- Fixed: the solid ``assembly_compound`` emits in field mode kept its parts'
  uniform meshes. The compound is positioned when the builtin is called and
  the finished parts are simplified afterwards, so the assembly held the
  simplified parts while the emitted solid -- what ``--output part.stl``
  writes -- did not: a fifteen-part assembly exported 1.6 million triangles
  where its parts held a tenth of that. The compound is now positioned again
  from the simplified parts.

- Fixed: an assembly compound that was transformed before it was emitted
  kept its unsimplified meshes, and one emitted by a command carrying
  ``@meta`` lost that metadata.  The compound used to be positioned from the
  uniform parts and positioned again after they were simplified, which could
  only reach a compound emitted exactly as ``assembly_compound`` built it,
  and replaced the annotated solid with a bare one.  ``assembly_compound``
  now simplifies the parts first, so the compound is right from the start:
  ``translate(assembly_compound(a), ...)`` exported 86,776 triangles where
  the parts held 9,412.

- ``engrave_text`` engraves a field-authored part as a field.  On a part
  whose mesh is deferred -- anything built with ``--representation sdf`` --
  it used to print a warning and return the part uncut, while the run
  reported success.  The text is now built as a field
  (``text3d.text_field``) and subtracted, so the part stays a field and
  meshes once.  A boolean that fails now raises instead of returning the
  target unchanged.

- ``engrave_text`` cuts to the depth asked for.  It used to place the text
  only half the depth into the face, so ``depth=0.5`` cut 0.25.

- Engraved block text is watertight (#82).  ``text_solid`` used to extrude
  each stroke of a block glyph as its own box, so a glyph was a pile of
  boxes that overlap and touch, and the cut ``engrave_text`` made with it
  had non-manifold edges: 15 on the four-letter repro in #82.  Block glyphs
  are now meshed on the font lattice as one closed solid each, and the font
  no longer has strokes that meet only at a corner -- a cut through such a
  contact is a pinch no mesh consumer accepts.  The 96 cells that close
  those contacts give the corners of A, B, D, O and the rest a squarer look.

- ``fix_part(asm, name)`` keeps a part at the pose it was added in when the
  assembly is solved (``Assembly.fix_part`` in Python).  A part built in
  place no longer needs a mate to the root to join an assembly and its BOM;
  parts mated to a fixed part are placed from it.  The "Disconnected or
  unreachable parts" error now says so.

- Fastener threads are modelled to the standard, and can be given a
  clearance for the process that makes them.  A printed M4 to M10 bolt
  would barely enter its nut, and the model was why: the bolt's flanks
  were at 28.7 degrees and the nut's at 33.3, both parts sat at the
  maximum material limit of their class, and the 6g and 6H tolerances in
  the metric catalog were not ISO 965's.  A bolt and its nut were 7 to 10
  microns apart at the closest point.

  Threads now have the ISO 68-1 basic profile -- 60 degree flanks, crest
  and root flats -- at diameters taken from the tolerance class.
  ``tolerance_position`` says where in the class, from 0 (maximum
  material) to 1 (minimum); the default 0.5 is the middle, which is what a
  part made to the class looks like.  The catalog's 6g and 6H tolerances
  are corrected against the published ISO 965-2 limits of size, which the
  two ends of the range now reproduce for M3 to M24.

  The unified catalog's tolerances were not ASME B1.1's either: its 2A
  allowances were about twice the standard's, its pitch diameter
  tolerances about one and a half times, and its nuts' minor diameter
  tolerances about six tenths, while the allowance itself was being read
  as zero.  The 2A, 3A, 2B and 3B entries are corrected against the
  published limits of size, which the two ends of the range now reproduce
  for #4-40 to 1-8, and the allowance is applied.

  The ``#8-32``, ``1/4-20`` and ``5/8-11`` nuts could not be built with
  ``representation="sdf"``: on some lattices the mesh came back open at
  the hex's corners.  The fastener builders now try the neighbouring
  lattices, and every catalog nut meshes closed.

  A fastener is now the same part in either representation.  The mesh
  builders run a thread out over the last fifth of a lead at each end --
  a bolt's thread sinks to its root at the tip, a nut's bore opens to a
  countersink at each face -- and the fields ended theirs square, so the
  two differed by up to 0.2 mm there.  ``yapcad.sdf.threads.thread`` takes
  the run-out as ``ends``, and ``hex_nut`` and ``hex_bolt`` use it unless
  given ``thread_ends="square"``.  A node recorded before this still
  means a square end.

  ``clearance`` (``metric_hex_bolt``, ``metric_hex_nut``, the unified pair,
  and the same four DSL builtins) adds radial room for the process on top
  of the class: a bolt's thread is made that much smaller in radius and a
  nut's that much larger.  **It defaults to 0.1 mm**, or a tenth of the
  pitch on threads finer than 1 mm, which suits a printed part; **pass
  ``clearance=0`` for a part that will be machined.**
  ``YAPCAD_FASTENER_CLEARANCE`` replaces the default for everything built
  without one.  An M6 pair is 0.04 mm apart at the
  closest point with no clearance and 0.14 mm with the default.  A clearance
  that uses up more than half a thread's depth draws a
  warning.  ``yapcad.fasteners.thread_limits`` reports the diameters a
  thread will be made at, and a fastener's metadata records them.

  **Every catalog fastener changes shape.**  Bolts are a little smaller
  and nuts a little larger than before, by 0.03 to 0.2 mm on diameter for
  M4 to M10 depending on which diameter.

Geometry, provenance and serialisation
--------------------------------------

- Geometry JSON is now ``yapcad-geometry-json-v0.3``. It adds ``"sdf"`` as an
  ``authoritative`` representation, with the tree stored in
  ``representations.sdf`` and an optional BREP marked ``role: "derived"``.
  v0.1 and v0.2 documents still read; writers emit v0.3, so a reader that
  checks the schema ID strictly must be updated to accept it.

- Solid construction provenance (``['procedure', call]``,
  ``['boolean', operation]``, ``['sdf', tree]``) now survives geometry
  JSON as an optional ``construction`` field. The new ``yapcad.construction``
  module defines the record format and provides accessors, normalisation and
  the JSON round-trip.

- New ``yapcad.geom3d.solid_shells``
  groups a solid's surfaces into connected shells by shared edges and
  classifies each as outer or void by the sign of its volume. yapCAD mesh
  solids carry cavities as inward-wound shells in the surface list -- a hollow
  cube already reports the correct ``volumeof`` -- so the partition is derived
  on demand rather than stored in a slot that could drift out of sync with the
  geometry.

- Mesh views and STL exports preserve small nonzero-area triangles instead of
  discarding them using the global geometry epsilon. Only exactly degenerate
  faces are skipped; default geometric-predicate tolerances are unchanged.

- Fixed three latent bugs in the solid machinery, each of the kind that
  returns a plausible answer rather than an error, which is why none of them
  had been reported.

  ``solid()`` documented an empty solid and raised instead. ``args`` is a
  tuple, so the ``args == []`` test was always false and the no-argument call
  fell through to ``ValueError: bad arguments to solid``. ``solid([])``
  worked, which is why the documented spelling was never missed.

  ``Geometry.center`` reported the centre of a solid's **first surface**
  rather than of the solid. For a one-surface solid that is the same answer;
  for a multi-body solid it is the centre of an arbitrary piece. It is now
  the midpoint of the bounding box the same method already computes, which
  is what ``geom3d.center`` has always returned.

  ``write_stl`` wrote a file for an object that produced no triangles. A
  zero-facet STL is a valid file describing nothing, which is worse than a
  refusal; ``write_step`` already refused, and the two now agree.

- A ``magnet`` metadata section is documented (``M``, ``Br_T`` and optional
  ``Hcj_kA_m``, ``grade``, ``pattern``) for viewers and EM tools, in
  ``docs/metadata_namespace.rst`` and the DSL reference.

- ``compound`` keeps each child's identity.  Every child's surfaces carry
  its material, and the compound's metadata lists the children under
  ``compound.children``, each with the range of surfaces it contributed and
  its name, material, layer, tags, magnet, manufacturing and assembly
  sections.

- A simplified field solid stays simplified through geometry JSON.  The
  ``simplify`` record ``simplify_solid`` writes -- its method, tolerance
  and backend -- was dropped on the way out, so a part reloaded from a
  geometry document or package was simplified again, and its meshing
  record did not say how the preview was made.  The schema (v0.3) gains
  the ``simplify`` key.

Packages, signing and validation
--------------------------------

- **Security: a signed package changed after signing no longer verifies.**
  SSH verification returned ``VALID_UNTRUSTED`` without checking the
  signature when no ``allowed_signers`` file was given, and turned most
  failures into ``VALID_UNTRUSTED`` when one was, so a tampered package
  was never ``INVALID``; with a git-style ``allowed_signers`` file, even an
  intact package signed by a listed key came back untrusted.  The
  signature is now always checked against the manifest (``ssh-keygen -Y
  check-novalidate``), and trust is looked up by key (``find-principals``)
  and checked as that principal, so an entry restricted to
  ``namespaces="git"`` does not vouch for packages.  GPG verification
  reads gpg's status lines instead of its messages; a signature whose key
  is not in the keyring is now ``ERROR``, not ``VALID_UNTRUSTED``, since
  nothing was checked, and a ``keyring`` passed to ``verify_package`` is
  now actually used.  A trusted result reports the principal whose key
  signed, not the signer the manifest claims.

- A solid whose ``material`` is an object can be packaged.  The metadata
  namespace describes a material as an object (name, grade, standard,
  ...), and ``set_material`` builds one, but the package builder took
  ``material`` to be an id into the manifest's ``materials`` table, and
  ``create_package_from_entities`` failed with ``unhashable type:
  'dict'``; so did a DSL ``@meta(material={...})``.  Both forms are now
  accepted.  A string is still an id.  An object is entered in the
  ``materials`` table under an id from its name and grade
  (``6061-T6``, ``PLA-black``), and the solid's entry in the packaged
  geometry refers to that id, so the viewer, the validator and an
  assembly's components see an id either way.  Identical objects share
  one entry; a different object that would take an id already in use
  gets a suffix from a hash of its content.  The object's fields are
  mapped onto the material schema -- ``standard`` and ``grade`` to
  ``source.standard``, a supplier to ``source.vendor``,
  ``density_kg_m3`` to ``properties.density`` -- and any others are
  kept.  The solid in memory is not changed.

- A validation plan no longer passes when an acceptance criterion names a
  metric the backend did not produce.  The criterion was skipped, so a
  plan checking ``bbox.x`` -- the native backend reports ``bbox.x_mm``
  and ``bbox.width`` -- passed for any part.  Such a plan's status is now
  ``error``, and its ``statusDetail`` names the criterion and lists the
  metrics that were produced; a criterion with no ``limit`` or an unknown
  ``comparison`` is treated the same way.  The yapCAD, CalculiX and
  FEniCSx backends share one evaluation, so ``==`` and ``~=`` now work
  with all three.  ``ycpkg_analyze`` also writes ``summary.json`` in the
  documented result format, with ``plan_id`` and ``acceptance_results``,
  so ``validate_result_file`` accepts it; the backend's full summary,
  including execution and solver details, stays in the manifest's
  ``validation.results`` entry.

Fixes
-----

- Fix ``xform.Rotation`` raising ``AttributeError`` for any rotation axis
  that is not already unit length. The normalising branch called
  ``geom.geom.scale3``, a name that does not exist, so
  ``rotatesolid(s, 30, axis=point(1, 1, 0))`` -- an ordinary thing to write
  -- failed outright, while ``axis=point(0, 0, 1)`` worked. Every axis in
  the test suite happened to be unit length, which is why nothing caught
  it. Rotation about a non-unit axis now matches rotation about the same
  axis normalised by hand.

- Fix the DSL's ``sphere(radius)`` making a sphere of half the documented
  radius: it passed its argument to ``geom3d_util.sphere``, which takes a
  diameter. **Designs that call ``sphere`` in the DSL now get spheres twice
  the size they did**; halve the argument to keep the old geometry. No DSL
  source in this repository or in yapRover calls it. The Python API's
  ``geom3d_util.sphere`` is unchanged and still takes a diameter.

- Fix ``geom3d.solid()`` filing the construction record in the material
  slot. It assigned its list arguments by an emptiness test rather than by
  position, so the near-universal ``solid(surfaces, [], construction)``
  idiom stored the record as material and left construction empty; every
  ``geom3d_util`` procedure record and boolean engine record was affected,
  and serialised solids gained a spurious ``"voids": [[], []]``.

- Fix ``geometry_from_json`` writing a document's void surfaces into the
  solid's material slot (``yapcad.geometry._retessellate_brep_solid`` and
  ``service/core/tessellator`` shared the misreading). Void surfaces now
  rejoin the shell list, where mesh solids keep cavities, and the
  interchange-level ``voids`` field is computed from ``solid_shells`` on
  write.

- Fix scaling about a centre point. ``geom.scale`` and ``geom3d.scalesurface``
  composed the transform in the wrong order and scaled about ``-cent`` rather
  than ``cent``; both BREP representations already scaled about ``cent``, so a
  centred scale of a BREP solid left its mesh and BREP disagreeing. Code that
  passed a non-origin ``cent`` gets different (correct) results.

- ``geom3d.scalesolid`` now drops a solid's BREP after a non-uniform scale,
  which the BREP cannot follow. It previously stayed attached and unscaled,
  and was then written out and exported as the solid's authoritative
  geometry.

- ``Geometry.mirror`` and ``Geometry.scale`` on solids now delegate to
  ``geom3d.mirrorsolid`` / ``scalesolid``, as ``translate`` and ``rotate``
  already did. ``mirror`` previously did nothing to a mesh-only solid,
  ``scale`` produced an invalid one, and on BREP solids both discarded the
  solid's metadata.

Packaging, testing and documentation
------------------------------------

- Test the pure-Python package on Python 3.11 and 3.14, the supported-version
  endpoints, and require Python 3.11 or newer. Python 3.10 support is retired
  ahead of its October 2026 end-of-life.

- ``jsonschema`` joins the ``tests`` extra, so schema validation runs by
  default, and the conda environment files request the ``tests`` extra by
  its correct name.

- Add ``docs/SDF-DESIGN.md``, planning native signed-distance-function support:
  node-DAG representation, Lipschitz-bound tracking, dual-contouring meshing,
  CSG-tree replay into OCC for exact BREP, and mixed-authority booleans.

- ``docs/sdf-meshing-and-simplifier-performance.md`` records where field
  meshing and simplification spend their time, and sketches the
  feature-size responsive dual contouring that would remove most of what
  remains.

- pyglet moved from a hard requirement to the new ``viewer`` extra.
  ``yapcad.pyglet_drawable`` and ``yapcad.package.viewer`` are the only
  modules that import it and both are loaded on demand, so a headless
  install no longer pulls in a GL windowing toolkit or a pin below
  pyglet 2. Install ``'yapCAD[viewer]'`` for ``view_package()`` and
  ``pygletDraw``; the ``tests`` and ``full`` extras include it.

- Docs: the DSL reference says that ``solve_assembly`` solves with every
  joint at zero (so limits that exclude zero are set after posing) and that
  datums do not follow a transform applied to their solid.

- The SDF mesher menagerie, ``tools/sdf_menagerie``: 73 SDF parts built to
  find where meshing breaks:

  - fractals made by subtraction and by union (Menger sponges, Sierpinski
    tetrahedra, sphereflakes, Cantor dust);
  - thin walls and branching tubes;
  - tangencies and coincident faces;
  - tiny features on large parts;
  - fields that are not distances;
  - real parts.

  Each is meshed uniformly, adaptively, and adaptively then simplified, and
  checked for manifold defects (including pinched vertices), for topology
  against a known answer, for ``|f|`` and for lost features.
  ``python tools/sdf_menagerie`` writes a report with a thumbnail of every
  mesh and an interactive viewer. It isn't a routine test, so it doesn't
  run in CI. The first run's findings are in
  ``docs/sdf-adaptive-contouring.md`` section 8.

Version 1.1.0 (2026-07-05)
==========================

This release introduces the **metadata v1.1** system — declarative ``@meta`` /
``@ui`` decorators, an assembly/operation metadata namespace, and a mechatron
assembly-integration pipeline — alongside a formalized **pure-python core /
BREP optional-dependency** packaging split.

what's new:
-----------

  - **@meta / @ui decorators**: DSL commands can now carry declarative metadata
    via ``@meta(...)`` (design/assembly/operation namespaces) and presentation
    hints via ``@ui(...)``. Metadata is validated at check time and normalized
    into the emitted solid's metadata dict.

  - **@meta checker warnings (W310 / W311 / W312)**: The DSL checker now emits
    structured warnings for unknown or malformed ``@meta`` keys, so metadata
    typos are caught before execution.

  - **AST-level MetadataTransform**: ``@meta`` decorators are validated and
    normalised at the AST/transform layer, giving consistent metadata semantics
    across the interpreter and exporters.

  - **.meta.yaml sidecar exporter**: A new ``yapcad.io.meta_yaml`` module emits a
    ``.meta.yaml`` sidecar next to exported geometry, capturing the full
    metadata namespace (including applied assembly operations) for downstream
    tools. Exporter hooks write it automatically.

  - **Assembly resolver registry**: New ``yapcad.assembly.resolver`` provides
    ``BasicResolver`` and ``StagedResolver`` plus a resolver registry, which
    apply ``operation.kind="subtract"`` (and related) cutters against target
    parts in priority order during assembly resolution — letting a DSL declare
    process-aware cutters that are applied at assembly load rather than baked
    into each part.

  - **Mechatron assembly integration (Phases 2-4)**: New process-aware mechatron
    export path and assembly builtins bridge yapCAD assemblies to a mechatron
    ``graph.json`` canonical model. This includes off-axis (non-±Z) feature
    datums so radial joints carry correct per-hole bolt-axis orientation.

  - **Assembly load cases + bolt patterns**: ``yapcad.assembly.load_case`` adds
    ``LoadCase`` / ``LoadAttach`` / ``BoltPattern`` dataclasses, and
    ``Assembly`` gains ``add_load_case`` / ``get_load_case`` and
    ``add_bolt_pattern`` / ``get_bolt_pattern`` registries.

  - **FEA setup bridge**: New ``yapcad.package.analysis.mechatron_fea_setup``
    reads bolt patterns and load cases from a mechatron ``graph.json`` and
    produces structured FEA inputs — per-bolt world coordinates, bolt-spring
    stiffness lookup, and resolved load-attach descriptors — with a
    per-hole-datum kinematic path plus a legacy PCD/access-direction fallback.

  - **Pure-python core / BREP optional-dependency split**: yapCAD's core is now
    formally pure Python and installs from PyPI with **no compiled
    dependencies**. Solid-modeling (BREP) features remain optional and layer on
    top of OpenCASCADE via ``pythonocc-core`` (distributed through conda-forge,
    not pip). New ``[project.optional-dependencies]`` extras ``brep`` and
    ``full`` document the OCC requirement; ``yapcad.has_brep()`` reports whether
    OCC is available so downstream code can branch cleanly; and every
    ``yapcad.brep`` OCC import degrades gracefully when OCC is absent. A
    ``requires_occ`` pytest marker lets the pure-python test lane run via
    ``pytest -m "not requires_occ"``.

  - **First PyPI release of the pure-Python core**: yapCAD is now published to
    PyPI (``pip install yapcad``) as a pure-Python wheel with no compiled
    dependencies. BREP/boolean/STEP features still require ``pythonocc-core``
    from conda-forge. To make the limitation obvious, importing yapCAD without
    OCC present now emits a one-time, suppressible
    ``YapcadBrepUnavailableWarning`` describing the reduced-functionality state
    and the conda upgrade path.

Version 1.0.1 (never released; these changes shipped in 1.1.0)
===============================================================

what's new:
-----------

  - **Assembly, Kinematics, Collision, and Viewer Packages**: Added
    ``yapcad.assembly``, ``yapcad.kinematics``, ``yapcad.collision``, and
    ``yapcad.viewer`` modules for datum-driven multi-body assemblies:

    - Datum and mate abstractions for feature-based part placement
    - Constraint validation and mate solving for common mechanical joints
    - Kinematic chain support for articulated assemblies
    - Collision checks with interface volumes for designed overlaps
    - Optional VTK viewer and API server for assembly inspection

  - **Manufacturing Post-Processing**: New ``yapcad.manufacturing`` package for
    splitting swept structures into manufacturable segments:

    - Beam segmentation at specified or computed cut points
    - Interior connector specifications and mating relationships
    - STEP export support for individual segments
    - Assembly manifest generation for segmented designs

  - **Watertight Revolution Solids**: ``makeRevolutionSolid()`` now adds disc caps
    for closed profile revolutions, improving watertightness for downstream mesh
    validation and export.

  - **3D Text Support**: New ``yapcad.text3d`` module provides 3D text generation for
    labeling parts and creating extruded or engraved text:

    - ``text_solid()`` - Creates extruded 3D text as a solid
    - ``engrave_text()`` - Cuts text into a solid surface using boolean difference
    - ``text_to_polygons()`` - Converts text to 2D polygons for custom workflows
    - Supports TrueType/OpenType fonts (via freetype-py) or built-in block font
    - Auto-detects Arial font or falls back to simple printable block characters

  - **Fillet and Chamfer Operations**: New BREP edge operations in ``yapcad.brep``
    for rounding and beveling edges (requires pythonocc-core):

    - ``fillet_all_edges()`` - Apply rounded fillets to all edges of a solid
    - ``chamfer_all_edges()`` - Apply beveled chamfers to all edges of a solid
    - ``fillet_edges()`` - Apply fillets to specific selected edges
    - ``chamfer_edges()`` - Apply chamfers to specific selected edges
    - Integrates with DSL via ``fillet()``, ``chamfer()``, ``fillet_edges()``,
      and ``chamfer_edges()`` builtins

  - **Edge Selection Predicates**: New ``yapcad.brep_edge_select`` module provides
    sophisticated edge selection for selective fillet/chamfer operations:

    - ``select_vertical_edges()`` - Select edges parallel to the Z axis
    - ``select_horizontal_edges()`` - Select edges perpendicular to the Z axis
    - ``select_edges_by_direction()`` - Select edges parallel to an arbitrary direction
    - ``select_edges_by_length()`` - Select edges within a length range
    - ``select_edges_at_z()`` - Select edges at a specific Z height
    - ``select_edges_in_z_range()`` - Select edges within a Z coordinate range
    - ``select_edges_crossing_z()`` - Select vertical edges spanning a Z value
    - ``select_top_edges()`` - Select edges at the maximum Z height
    - ``select_bottom_edges()`` - Select edges at the minimum Z height
    - ``select_edges_near_point()`` - Select edges near a target point
    - ``select_edges_in_cylinder()`` - Select edges within a cylindrical region
    - ``filter_linear_edges()`` - Filter to keep only straight edges
    - ``filter_curved_edges()`` - Filter to keep only curved edges
    - Set operations: ``union_edges()``, ``intersect_edges()``, ``subtract_edges()`` for combining selections
    - ``edge_info()`` - Query detailed geometric properties of edges
    - DSL bindings currently expose direction, length, Z-position, set-operation,
      and selective fillet/chamfer helpers.

  - **Helical Extrusion**: New ``helical_extrude()`` function in ``yapcad.geom3d_util``
    creates smooth helical/twisted extrusions using high-resolution lofting. Ideal for
    helical gears, twisted columns, and spiral features. Requires pythonocc-core.

  - **Pattern Functions**: New pattern generation functions for creating arrays of geometry:

    - ``radial_pattern()`` in ``yapcad.geom_util`` - Creates circular patterns of 2D geometry
    - ``linear_pattern()`` in ``yapcad.geom_util`` - Creates linear arrays of 2D geometry
    - ``radial_pattern_solid()`` in ``yapcad.geom3d_util`` - Creates circular patterns of 3D solids
    - ``linear_pattern_solid()`` in ``yapcad.geom3d_util`` - Creates linear arrays of 3D solids
    - ``radial_pattern_surface()`` in ``yapcad.geom3d_util`` - Creates circular patterns of surfaces
    - ``linear_pattern_surface()`` in ``yapcad.geom3d_util`` - Creates linear arrays of surfaces

  - **OCC Helix Helper**: New ``make_occ_helix()`` function creates mathematically exact
    helix curves using OpenCascade's 2D parametric curve on cylindrical surface technique.
    Used internally by ``helical_extrude()`` but also available for advanced users.

  - **Bezier Curve Support**: New Bezier curve primitives in ``yapcad.geom`` and
    ``yapcad.spline`` modules for creating smooth parametric curves:

    - ``bezier()`` - Constructor for Bezier curves of any degree (linear, quadratic, cubic, etc.)
    - ``bezier_point()`` - Evaluate Bezier curve at parameter t using De Casteljau's algorithm
    - ``bezier_tangent()`` - Compute tangent vector at any point on the curve
    - ``bezier_curve()`` - Sample Bezier curve as a polyline for rendering
    - ``isbezier()`` - Type predicate for Bezier curve objects
    - Full integration with ``sample()``, ``length()``, ``center()``, and ``bbox()`` functions

  - **B-spline Curve Support**: New B-spline curve primitives for complex smooth curves
    with local control in ``yapcad.geom`` and ``yapcad.spline`` modules:

    - ``bspline()`` - Constructor for open or closed B-spline curves with configurable degree
    - ``bspline_point()`` - Evaluate B-spline curve at parameter t
    - ``bspline_tangent()`` - Compute tangent vector using numerical differentiation
    - ``bspline_curve()`` - Sample B-spline curve as a polyline
    - ``isbspline()`` - Type predicate for B-spline curve objects
    - Support for both open and closed curves via ``closed=True`` parameter
    - Full integration with yapCAD geometry functions (``sample()``, ``length()``, ``center()``, ``bbox()``)

  - **Curve-based 3D Operations**: New functions in ``yapcad.geom3d_util`` for creating
    solids from curved paths:

    - ``loft()`` - Create smooth solids by transitioning between 2D profiles at different Z heights
    - ``sweep_along_path()`` - Extrude 2D profiles along Bezier or B-spline path curves
    - Support for organic shapes, tapered forms, and complex swept geometries

  - **Expanded DSL Builtins**: Added DSL access for hollow primitives
    (``tube()``, ``conic_tube()``, ``spherical_shell()``), ``dodecahedron()``,
    path utilities, text placement helpers, advanced gear helpers, and pattern
    generation.

  - **Documentation Improvements**: All new functions include comprehensive docstrings
    with parameter descriptions, return values, usage examples, and notes following
    Sphinx documentation standards.

chore:
------

  - Removed internal project files from ``projects/`` so private robot, hanger,
    and jig designs can live in separate internal repositories.

Version 1.0.0rc2 (2026-01-04)
=============================

- DSL static verifiability: ``while`` loops are removed and execution has
  resource limits, so a program cannot run without bound.
- Emacs major mode for the DSL, a fastener catalog system, and a DSL
  fastener example.
- Documentation and roadmap updates for the 1.0.0 release candidates.

Version 1.0.0rc1 (2025-12-30)
=============================

**First release candidate for yapCAD 1.0**

This release represents the culmination of the yapCAD 1.0 roadmap, delivering a
requirements-driven, provenance-aware design platform with full solid modeling,
packaging, and validation capabilities.

what's new:
-----------

  - **Validation Schema Implementation**: Complete validation test schema with
    ``yapcad.package.analysis.schema`` module providing ``ValidationKind``,
    ``ResultStatus``, ``ComparisonOp`` enums and ``validate_plan()``,
    ``validate_result()`` APIs. Supports geometric, measurement, structural,
    thermal, CFD, multiphysics, and assembly test kinds.

  - **Package Signing**: Provisional package signing with GPG and SSH keys.
    ``sign_package()``, ``verify_package()``, ``list_signatures()`` APIs for
    cryptographic verification of package integrity and authorship.

  - **DSL Enhancements**: Conditional expressions (``value if cond else other``),
    nested list comprehensions (``[f(x,y) for x in xs for y in ys if cond]``),
    and functional combinators (``union_all``, ``difference_all``, ``sum``,
    ``product``, ``min_of``, ``max_of``, ``any_true``, ``all_true``).

  - **Documentation Reorganization**: Historical planning documents moved to
    ``docs/historical/``. All specification documents updated to v1.0 status.

  - **Test Suite**: 584 passing tests covering geometry, DSL, import/export,
    packaging, validation schema, and fasteners.

specifications finalized:
-------------------------

  - ``ycpkg-spec-v1.0`` - Package format specification
  - ``metadata-namespace-v1.0`` - Metadata dictionary specification
  - ``validation-schema-v1.0`` - Validation test schema
  - ``ycpkg-signing-v1.0`` - Package signing specification
  - ``yapcad-geometry-json-v1.0`` - Geometry JSON schema
  - Material schema specification v1.0

deferred to 1.1:
----------------

  - Multi-signature approval workflows
  - Delegation and authority chains
  - Revocation lists
  - Full audit trails
  - Solver adapter framework (generalized FEA/simulation integration)

Version 0.6.3 (2025-12-17)
==========================

what's new:
-----------

  - **DSL 2D Geometry Features**: New curve types (ellipse, catmull-rom splines,
    NURBS), 2D regions (polygon, disk), and 2D boolean operations (union2d,
    difference2d, intersection2d) with proper hole accumulation for chained
    operations.
  - **DXF Export**: 2D geometry can now be exported to DXF format via
    ``--output foo.dxf`` for visualization in CAD programs. Supports lines,
    arcs, ellipses, splines, polylines, and regions.
  - **Curve Operations**: New ``sample_curve()`` and ``curve_length()`` builtins
    for sampling points along curves and measuring arc length.
  - **OCC BREP Kernel Complete**: Full bidirectional conversion between native
    yapCAD BREP representation and OpenCascade shapes. Box, cylinder, sphere,
    and cone primitives achieve 100% volume fidelity in round-trip testing.
    All seven development phases documented in ``docs/BREP_integration_strategy.md``
    are now complete.
  - **Adaptive Sweep Operations**: ``sweep_adaptive()`` and ``sweep_adaptive_hollow()``
    with tangent-tracking profile orientation and ruled lofting.
  - **Materials & Fasteners**: Added material property schema (``docs/material_schema_spec.md``)
    supporting density, color, finish, and physical properties. Complete metric and
    unified fastener catalogs with proper thread geometry.
  - **Documentation Accuracy**: Updated ``docs/yapCADone.rst`` roadmap to clearly
    separate implemented features from planned work.
  - **Viewer Clipping Planes**: Added X/Y/Z clipping plane toggles to the package
    viewer for inspecting interior geometry. Press X, Y, or Z to cycle through
    off/+/- states; press C to clear all planes. Essential for examining screw/nut
    fit and internal features.

bug fixes:
----------

  - Fixed ``difference2d`` to properly accumulate holes in chained operations.
    Previously, subtracting multiple holes would lose earlier holes due to
    structure flattening.
  - Fixed ``isinsideXY`` corner case workaround in 2D booleans where test rays
    passing through polygon vertices caused incorrect inside/outside detection.
  - Removed unsupported SOLID entities from DXF output by using ``setup=False``
    in ezdxf initialization, improving FreeCAD compatibility.

Known problems
--------------

- Analytic STEP export preserves BREP data but complex surfaces may tessellate.

Version 0.6.1 (2025-10-30)
==========================

what's new:
-----------

  - **Documentation Polish**: Converted packaging/DSL/BREP specifications to
    reStructuredText, added the roadmap snapshot to the Sphinx toctree, and
    rebased all release references on the refreshed docs set. Sphinx builds
    now complete without missing toctree warnings.
  - **Analysis Planning**: Documented validation plan schema, expanded the
    metadata namespace for analysis annotations, and introduced the
    ``ycpkg_analyze`` CLI plus plan-loading APIs. The bundled CalculiX backend
    now generates an axisymmetric plate approximation, invokes ``ccx`` when
    available, and records maximum axial deflection for acceptance checks.
  - **Viewer Performance**: Layered triangle meshes are cached as pyglet vertex
    lists, eliminating per-frame immediate-mode uploads and noticeably improving
    pan/rotate responsiveness in the four-view window.

Known problems
--------------

- Analytic STEP export and full BREP kernel support remain in planning (`docs/yapBREP.rst`).
- DSL compiler/validator tooling tracked in `docs/dsl_spec.rst` remains under development.

Version 0.6.0 (2025-10-28)
==========================

what's new:
-----------

  - **Package Format**: `.ycpkg` manifests now capture canonical entities, reusable
    instances, metadata layers, and JSON geometry version `0.6.0` for reliable
    round-tripping between authoring, export, and viewer tooling.
  - **Involute Gear Toolkit**: Vendored the MIT-licensed `figgear` generator
    (`yapcad.contrib.figgear`) so gear examples and tests no longer require external
    clones. Canonical gear packages embed both 2D profiles and extruded solids with
    provenance metadata.
  - **Viewer Enhancements**: Added four-view layout updates (grids, lighting,
    layer toggles, help overlay) and fixed revolution solid cap normals along with
    trackpad gesture support.
  - **DXF / Spline Upgrades**: Native exporter writes analytic `CIRCLE`/`ARC`
    elements, spline loops remain watertight, and extrusion tests cover spline-based
    perimeters and holes.
  - **Documentation Refresh**: Roadmap snapshot (`docs/yapCADone.rst`), BREP plan
    (`docs/yapBREP.rst`), and README/Sphinx front matter updated for the 0.6 series.

Known problems
--------------

- Analytic STEP export and full BREP kernel support remain in planning (`docs/yapBREP.rst`).
- DSL compiler/validator tooling tracked in `docs/dsl_spec.rst` remains under development.

Version 0.5.1 (2025-10-14)
==========================

what's new:
-----------

  - **3D Boolean Operations Fixes**: Complete overhaul of solid boolean operations
    with robust normal orientation and interior triangle filtering.

    - Fixed sphere union normal orientation issues by filtering interior overlap triangles
    - Added quality-based filtering for degenerate sliver triangles (aspect ratio checks)
    - Implemented containment-based filtering to remove artifacts in overlap regions
    - All primitive tests now pass with correct watertight geometry

  - **2D Boolean Operations Fixes**: Resolved crash when performing boolean operations
    on ``Circle`` and other single-geometry primitives.

    - Fixed geometry wrapping in ``Boolean._prepare_geom()`` to handle unwrapped arc format
    - Added comprehensive regression tests for 2D boolean operations

  - **Primitive Improvements**: Enhanced reliability of 3D geometric primitives.

    - Fixed ``conic()`` primitive to generate proper watertight solids
    - Fixed ``tube()`` primitive normal orientation and end cap connectivity
    - All 9 core primitives (box, sphere, cylinder, cone, tube, etc.) validated as watertight

  - **Modular Boolean Engine Architecture**: Separated boolean operations into
    ``yapcad.boolean.native`` module for better maintainability.

    - Support for multiple boolean engine backends (native, trimesh:manifold, trimesh:blender)
    - Engine selection via ``solid_boolean(..., engine='native')`` parameter
    - Environment variable support (``YAPCAD_BOOLEAN_ENGINE``, ``YAPCAD_TRIMESH_BACKEND``)

  - **Test Suite Improvements**: Enhanced test coverage and reliability.

    - 106 tests passing (up from 99 in v0.5.0)
    - Added boolean regression test suite
    - Improved solid topology tests with better error reporting

Known problems
--------------

- Incomplete documentation for some advanced 3D features.
- STEP export currently supports tessellated geometry; analytical BREP support planned for 1.0.

Version 0.5.0 (2024-09-30)
==========================

what's new:
-----------

  - Adds shared geometry utilities and metadata helpers.
  - Introduces STL export (`yapcad.io.stl`) plus tests.
  - Provides `examples/rocket_demo.py` showing a full 3D workflow.
  - Updates documentation with 3D-focused imagery and instructions.

Known problems
--------------

- Incomplete documentation, though this is improving.

Version 0.4.0 (Development)
============================

what's new:
-----------

- **Testing Infrastructure Overhaul**: Completely redesigned test execution system
  to properly support both automated and interactive visual tests.

  - Added comprehensive pytest markers: ``@pytest.mark.visual`` for interactive tests
  - Created ``run_visual_tests.py`` and ``run_visual_tests_venv.sh`` for isolated
    visual test execution using subprocess isolation
  - Enhanced test discovery using AST parsing to automatically find decorated visual tests
  - Fixed visual test termination issues that were causing pytest to exit prematurely
  - Updated all test documentation with clear separation between non-visual and visual testing

- **3D Geometry Enhancements**: Merged advanced 3D surface representation and
  geometry system improvements from development branch, including enhanced
  ``Geometry`` class architecture and improved computational geometry operations.

Known problems
--------------

- Incomplete documentation, especially outside the ``yapcad.geom`` module.
- Occasional problems with complex boolean operations.
- Incomplete functionality around 3D modeling.

Version 0.3.1
=============

what's new:
-----------

- Added Read the Docs configuration and ``docs/requirements.txt`` so hosted
  builds use a consistent environment.
- Updated README instructions for building documentation and running tests.
- Follow-up to 0.3.0 (no functional code changes).

Known problems
--------------

- Incomplete documentation, especially outside the ``yapcad.geom`` module.
- Occasional problems with complex boolean operations.
- Incomplete functionality around 3D modeling.

Version 0.3.0
=============

what's new:
-----------

- Require Python 3.10+ and align dependency metadata with current
  interpreter and library versions.
- Pin pyglet to 1.x rendering backend and add fallback
  guards to every OpenGL-enabled example so they degrade gracefully on
  systems without a working pyglet/Cocoa stack.
- Sphinx documentation now builds even when optional themes are
  missing, and `sphinx-apidoc` no longer depends on ``pkg_resources``.

Known problems
--------------

- Incomplete documentation, especially outside the ``yapcad.geom`` module.
- Occasional problems with complex boolean operations.
- Incomplete functionality around 3D modeling.

Version 0.2.0
=============

what's new:
-----------

- First announced version of **yapCAD**. Yay!

- Added new ``boxcut`` example, showing a fully worked (if simple)
  parametric design system.

- Additional documentation updates and minor bugfixes.

Known problems
--------------

- Our `yapCAD readthedocs`_ documentation is missing the expanded
  documentation from submodules, which is a problem since much of
  **yapCAD**'s documentation is in the form of docstrings in the
  source.  I'm working on getting this sorted out.  In the mean time,
  you may want to build a local copy of the documentation as described
  in the main ``README`` file.   Or, checkout and read the source.

- Incomplete documentation, especially outside the ``yapcad.geom`` module.

- Occasional problems with complex boolean operations.  A bug in the
  ``intersectXY`` method of the ``Boolean`` class.

- Incomplete functionality around 3D modeling

- Inconsistent inclusion of licensing boilerplate, other minor
  formatting issues.

Version 0.1.5
=============

what's new:
-----------

- Pre-release, heading towards V0.2.x

- Restructuring for package release

- Lots more documentation (still incomplete)

- Fixes to package configuration

Known problems
--------------

- Incomplete documentation, especially outside the ``yapcad.geom`` module.

- Occasional problems with complex boolean operations

- Incomplete functionality around 3D modeling

- Inconsistent inclusion of licensing boilerplate

.. _yapCAD readthedocs: https://yapcad.readthedocs.io/en/latest/index.html
