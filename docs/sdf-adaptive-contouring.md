# Adaptive dual contouring: implementation design

Status: stages A (octree sampling), B (merging and meshing mixed-size
leaves, `adaptive=True`, over a sparse band) and C (the tolerance,
measured and made a bound on triangle error) are implemented in
`yapcad/sdf/octree.py`, `lattice.py` and `contour.py`; adaptive output is
opt-in. Stage D, and decision 4 in the light of C, remain (#94). §3 builds the tree bottom-up (§7,
decision 6).

`sdf-meshing-and-simplifier-performance.md` ("Fix two") makes the case for
feature-size responsive meshing and names the literature. `SDF-DESIGN.md` §5.1
chose dual contouring on an adaptive octree from the start. This note is the
next step down: the data structure, the refinement tests, how the result
plugs into what `to_solid` already does, a staged plan in which each stage is
checkable on its own, and the decisions that need an owner before work
starts.

## 1. Where the uniform mesher stands

Some of what the earlier notes list as missing has since landed:

- **One vertex per surface component.** `dual_contour` already places a
  vertex per connected component of a cell's sign configuration (032da42),
  the vertex-splitting half of Manifold Dual Contouring.
- **Refinement on failure.** `to_solid` halves the cell when it finds no
  surface or cannot close the mesh (dc11976), up to `MAX_RESOLUTION = 256`
  cells across.
- **Clean output.** Coincident vertices are merged by edge collapse, flat
  zero-thickness walls dropped and their seams zipped, quads split along the
  better diagonal, and zero-area triangles flipped away (#121, #122). Uniform
  meshes come out with no degenerate faces and no near-coincident vertices.
  Since the menagerie (§8): collinear zero-area triangles are collapsed,
  pinched vertices are split, exact zeros between material are settled as
  inside, and edges shorter than a thousandth of a cell are collapsed
  (#143).
- **Speed.** Sampling is Lipschitz-pruned by chunk. The mesh backends are
  numpy and numba (`auto` picks); numba runs the compiled tape of
  `yapcad/sdf/tape.py`. The wgpu tape is single precision and for previews
  only; `mesh_backend` refuses it. Measured on the engraved plate of
  `tests/test_mesh_degeneracy.py` (70 x 20 x 4 mm, two rows of block text,
  numba, resolution 490, so a 0.143 mm cell): the padded lattice is
  494 x 145 x 32 = 2,292,160 cells, 180,708 of them active (7.9%), and the
  mesh has 360,856 triangles, built in 2.2 s. #94's own plate is
  70 x 30 x 4 mm with text the issue does not give, so its figures (512,000
  triangles, 8,784 after simplification) are not reproduced here.

What remains is structural: every emitted cell is the same size.

1. **Thin features set the cell for the whole part.** A 0.43 mm stroke on a
   70 mm plate needs a cell near 0.14 mm everywhere. About 8% of the plate's
   cells carry surface (above), and most of those are on flat faces that a
   2 mm cell would represent exactly.
2. **What the corner signs cannot see, the mesher cannot mesh.** A feature
   that fits between two lattice corners without changing either one's sign
   is skipped silently. Today's guard is global (refine the whole lattice
   when the mesh comes out empty or open), and it cannot catch a feature
   that is lost while the rest of the part meshes fine. The design below
   does not change this: it finds what the uniform mesher at `cell_min`
   finds, at a lower triangle count, so `cell_min` can be set finer
   than is affordable today. A local guard is separate work. *Since
   built:* `to_solid(thin=...)` (`yapcad.sdf.thin`) now detects such
   features and can refine for them, but refinement is still global.
3. **The simplifier is on the critical path.** Uniform meshes are 20 to 30
   times denser than they need to be, and simplifying them costs more than
   meshing them.

## 2. Data structure

A **pointer-free octree over the existing corner lattice.** A leaf at depth
`d` covers `2^(D-d)` finest cells per axis, where `D` is the depth of the
finest cell allowed. Leaves are keyed by `(d, i, j, k)` at their own depth.
Corner samples are keyed by finest-lattice integer coordinates, so a corner
shared by leaves of different sizes is sampled once and has one value.

Per leaf: its key, its corner values (eight floats, looked up rather than
stored), its sign configuration, and one QEF accumulator per surface
component, as the uniform mesher keeps today. As built (B1), leaves are
held per finest-cell vertex: the leaf each vertex belongs to and the
leaf's level, with the box following from the vertex's cell and the
level. The band of `cell_min` cells R1 leaves is held in bricks of
8×8×8 corners (B2, `yapcad/sdf/lattice.py`): a dense directory of bricks,
512 times smaller than the lattice, names the bricks in use, so finding a
corner is two array lookups and memory follows the surface. The active
cells and the balance test's per-block levels are held the same way.

The root is **cubic**: `2^D` finest cells across, with
`D = ceil(log2(n))` for `n` the largest per-axis cell count of the padded
lattice `_resolve_region` builds today. Blocks that start past the lattice
are dropped, and blocks that overhang it are clipped, so the lattice keeps
its per-axis counts and its padding (two finest cells) means what it means
today. On the plate, `D = 9`: a 512-cell root over a 494 x 145 x 32
lattice, and R1 prunes the slack in one or two levels.

The tree is **2:1 balanced**: neighbouring leaves differ by at most one
level. The draft wanted this so that a dual traversal would only meet a few
mixed-depth cases; the clustering of §4 needs no such cases, so balance is
kept for triangle quality instead (§3), at a cost of 10 to 30% more
triangles.

`NTree` (and the 2020 `yapcad/octtree.py` it builds on) stays an element
index. `sdf-meshing-and-simplifier-performance.md` suggested building on it;
this note does not, because the octree's payload, keys and traversal are all
field-specific, and a pointer-free tree walked a level at a time in key
order vectorises in numpy where an object tree does not. The new module is
`sdf/octree.py`; the similar name is unfortunate but the package keeps them
apart.

## 3. Refinement: sample fine, merge upward

The tree is built bottom-up, as in Ju et al. (2002): sample the band around
the surface at `cell_min`, then merge cells upward wherever the merge keeps
the surface's topology and stays within tolerance (§7, decision 6). Every
decision is made from finest-cell data, so the adaptive mesh never loses a
feature the uniform mesher at `cell_min` would find. Features thinner than
`cell_min` are lost exactly as they are by the uniform mesher, and
`to_solid`'s refine-on-failure loop, or `thin="refine"`, answers them.

**R1. Occupancy (stage A, built).** For a block of half-diagonal `r` around
centre `c`, `|f(c)| > L * (r + h)`, with `L` the node's Lipschitz bound
from `analyze()` and `h = cell_min`, proves there is no surface within a
cell of the block's corners. Such blocks are filled with `f(c)`, which has
the right sign, and never refined. Everything else is refined to `cell_min`
and its corners sampled exactly, so the band is all that is ever sampled.
R1 costs one sample per tested block, at its centre; for an unclipped block
of two or more cells that centre is a lattice corner, which a later stage
can reuse instead of sampling twice.

**Merging.** Working up one level at a time, the up to eight children of a
parent cell merge into it when both tests below pass. Children R1 proved
empty carry no surface and pass trivially. A merged cell's QEF is the sum of
its children's accumulators (`ATA`, `ATb`, mass point and tally all add
exactly), so a merge needs no new samples and no new gradients. The error
test also needs each QEF's constant term, `Σ d²`; it is accumulated about
the lattice origin rather than the model origin, so it does not cancel away
for a part far from the origin.

A parent must lie wholly inside the lattice. The surface sits two cells
inside the lattice's far faces, so the adaptive lattice is extended on its
far side to a whole number of the largest leaves (the origin does not move,
so the finest lattice points are unchanged). Without that, a box's +x, +y
and +z faces stopped merging at the first or second level: 6,904 triangles
on the test block instead of 884. The largest leaf is also kept to a
quarter of the longest axis, so a small part does not grow a lattice
several times its size.

**R3. Topology safety.** The test of Ju et al. (2002, after Gerstner and
Pajarola), on the 27 corner signs of the eight children:

- each child is itself a single leaf with at most one surface component;
- the sign at the middle of each of the parent's 12 edges matches at
  least one of that edge's ends;
- the sign at the middle of each of its 6 faces matches at least one of
  that face's corners;
- the sign at its centre matches at least one of its 8 corners;
- the parent's own sign configuration has at most one component.

At the first level the 27 points are exactly the `cell_min` corners inside
the parent, so a feature the uniform mesher would find has an inside
corner among them and fails the test; at higher levels each child already
passed it, which is why checking the 27 points at each level is enough.
Cells with several components keep the per-component vertices of the
uniform mesher and do not merge.

**R4. Geometric error.** The merged cell's QEF is solved as today and the
vertex clipped to the merged cell. The merge is refused if the QEF at the
clipped vertex, divided by the tally, exceeds `tol²`: the root-mean-square
distance from the vertex to the surface planes it gathers. Measuring at the
clipped point covers both conditions of the earlier draft (a large residual,
and a vertex that wants to leave its cell). This is what lets flat faces
merge to `cell_max` while curved ones stop at the tolerance.

**Balance.** A merge that would leave a leaf more than one level coarser
than a neighbour is refused. Merges are decided for a whole level at once,
from the state at the start of that level, so the result does not depend
on order (§7, decision 3).

Balance is not needed for correctness here (§4 meshes from the finest
edges, so mixed depths cannot crack), but it matters for quality: without
it the engraved plate's worst deviation from the field nearly triples (0.31
to 0.86 cells), and its share of triangles under 5° rises from 2.9% to
4.1%, for 22% fewer triangles. It is on by default (`balance=True`).

Merging stops at `cell_max`.

**Defects split their leaves.** The merge tests are local, and a merge can
still leave a defect the uniform mesh does not have: on the engraved plate,
two zero-area triangles where a merged vertex landed on a sharp edge that
its finer neighbours also lie on, so the fan between them was flat and no
edge flip could help. After meshing, every merged leaf with a vertex on a
defect (boundary, non-manifold or degenerate triangle, coincident vertex) is
capped one level below where it was, and the merge runs again. Each pass
only lowers caps, so this ends, at worst, at the uniform mesh: the adaptive
mesh is never less clean than the uniform one at `cell_min`.

*Why there is no R2.* An earlier draft split leaves top-down and guarded
thin features with a hidden-crossing test on each leaf edge,
`|a| + |b| <= L h`. That bound is valid but fires next to every surface: an
edge parallel to a plane at distance `d` fires whenever `d <= L h / 2`, and
near a sphere of radius `r` an edge with closest approach `r + δ` fires when
`2δ + h²/4r <= L h`, which holds more easily as `h` shrinks. So it would
have sent every surface leaf to `cell_min`. Bisecting the edges fixes that,
but a feature inside a leaf that touches none of its edges is still lost.
Sampling fine and merging upward avoids both problems. What it gives up is
a reduction in sampling below stage A's band; what it gains is triangle
count, and with it the simplifier pass, which is what adaptive meshing is
for (§7, decision 4).

## 4. Polygonization

Not by octree traversal. Ju et al. (2002) find the minimal edges of a
collapsed octree with `cellProc`, `faceProc` and `edgeProc`; this
implementation instead keeps the finest lattice's quads, one per crossing
finest edge as the uniform mesher emits them, and maps each corner to the
leaf its finest cell now belongs to (vertex clustering). Around an edge the
four cells are consecutive, and leaves are boxes, so two corners in one
leaf are always neighbours in the cycle:

- four distinct leaves: a quad, split along the better diagonal as today;
- three: a triangle, with the repeated corner dropped and the cyclic order,
  and so the winding, kept;
- one or two: nothing; the edge is inside a leaf or on a face between two.

The result is the octree dual contour Ju et al. describe, with no
T-junctions or cracks at any depth difference, and no mixed-depth case
analysis to get wrong. The topology test of §3 is what keeps it manifold:
it guarantees the finest mesh inside a merged leaf is a disk, so collapsing
it to one vertex cannot pinch the surface. The post-processing stays as it
is (weld, flip, defect check), with the weld's clamping box the leaf's
bounds instead of the uniform cell.

## 5. Integration

- `dual_contour(node, ..., adaptive=False, levels=5, tolerance=0.05,
  balance=True)`, and `to_solid` with the same `adaptive`, `levels` and
  `tolerance`. `resolution` or `cell_mm` sets the finest cell, as it does
  today; `levels` is how many times a cell may double (the largest leaf is
  `2 ** levels` finest cells across); `tolerance` is a fraction of the
  finest cell. With `adaptive=False` nothing changes, byte for byte.
- The meshing record gains `"adaptive": {"coarsest": ..., "tolerance": ...}`
  beside `resolution`, in cells rather than model units, which replaces the
  `adaptiveDepth` that `SDF-DESIGN.md` §8.2 used to reserve (§7, decision 5).
- The refine-on-failure loop in `to_solid` applies unchanged: the adaptive
  mesh finds what the uniform mesh at `cell_min` finds, no more.
- `simplify_finished` runs on finished adaptive parts as on uniform ones
  (§7, decision 4, revised after stage C).
- Backends: corner sampling becomes a gather over integer keys per level,
  evaluated in one call per level, so numpy, numba and wgpu all apply
  unchanged. The gradient samples `_edge_normals` takes at each crossing
  are a second gather, once the crossings are known.

## 6. Staged plan

Each stage is independently useful and ends with tests that a later stage
must keep passing.

**A. Octree sampling, uniform output (built).** R1 subdivides the lattice
from a cubic root, and every leaf it cannot prove empty is refined to
`cell_min`, so no leaf stays coarse and nothing is left unmeshed. Proved
blocks fill their corners with the centre value, which has the right sign;
the remaining corners are sampled exactly. The corner lattice and
everything after it are the uniform mesher's, in its C order, so the
*invariant* -- output byte-identical to `dual_contour` at that cell -- holds
by construction. `tests/test_sdf_octree.py` checks it on the stage B
fixtures below, on numpy and numba. Stage A is also the first half of §3:
the band it samples is what stage B merges.

Measured, sampling alone (`sample_corners` against `sample_corners_octree`,
default leaf of 2 cells):

| case | lattice | chunks | octree | evaluations, chunks / octree |
|---|---|---|---|---|
| thick engraved block, 70 x 20 x 20 mm, res 350, numba | 3.9 M | 2.66 s | 0.41 s | 3.6 M / 1.4 M |
| same, numpy | 3.9 M | 18.4 s | 7.3 s | 3.6 M / 1.4 M |
| engraved plate above, res 490, numba | 2.4 M | 0.89 s | 0.52 s | 2.4 M / 1.5 M |
| sphere r = 50, res 400, numba | 66 M | 0.51 s | 1.02 s | 27 M / 5.4 M |
| box minus cylinder, res 400, numba | 32 M | 0.40 s | 0.83 s | 21 M / 6.3 M |

It wins where a sample is expensive -- the many-cutter text fields that
#94 is about -- and loses on primitive fields, where scattering writes into
a dense lattice costs more than the samples saved. So it is opt-in
(`dual_contour(..., sampling="octree")`, also accepted by `to_solid`), and
it does not change memory: the lattice is still dense. Stage B removes the
dense lattice, which is what makes both costs go away. (Superseded by B2,
below: `sampling="auto"` is now the default, and the band is sparse.)

**B1. Merging and mixed-size meshing (built).** Merge upward with R3 and
R4 (§3) and mesh by clustering (§4), still on the dense lattice.
*Invariant:* with merging switched off (`levels=0`), the output is
byte-identical to `dual_contour` at `cell_min`, as in stage A; with
`adaptive=False` the uniform mesher is byte-identical to before, on numpy
and numba. `tests/test_sdf_adaptive.py` checks both, and the fixture below.

Measured at the then-default tolerance (0.1 cell; 0.05 since stage C), numba, against the uniform
mesh at the same finest cell simplified at its default (a twentieth of a
cell). Deviation is `|f|` at triangle centroids and edge midpoints, in
finest cells.

| part | uniform | simplified | adaptive | simplify time / adaptive time | deviation max / rms, simplified vs adaptive |
|---|---|---|---|---|---|
| sphere r 6, res 64 | 38,460 | 4,590 | 2,040 | 1.1 s / 0.10 s | 0.05 / 0.03 vs 0.17 / 0.05 |
| torus 8, 2, res 64 | 18,000 | 3,894 | 3,680 | 0.7 s / 0.04 s | 0.05 / 0.03 vs 0.14 / 0.04 |
| block with bore, res 128 | 85,460 | 362 | 884 | 3.0 s / 0.21 s | 0.11 / 0.02 vs 0.21 / 0.05 |
| engraved plate, res 350 | 180,242 | 3,876 | 7,844 | 15.7 s / 1.4 s | 0.17 / 0.04 vs 0.31 / 0.03 |

The simplify time excludes the uniform meshing it starts from. Adaptive
meshing lands within 1.5 times the simplified count on the curved parts
and at 2 to 2.5 times on the plate and the block, at about a tenth of the
time; its worst deviation is about twice the simplifier's, at similar
root-mean-square error. What holds the plate back is the strokes: two to
four cells wide, they cannot merge past their width. A wall thinner than a
leaf cannot merge at all (one vertex cannot stand for both faces), so the
1.5-cell wall of the fixture meshes exactly as the uniform mesher does.

**B2. Sparse band (built).** The band R1 leaves is held in bricks rather
than as a dense lattice (`octree.sample_band`, `lattice.SparseLattice`), so
memory and the stage A scatter cost follow the surface instead of the
bounding box. The mesher reads a lattice only through two questions -- the
value at given corners, and the edges that cross -- which a dense and a
sparse lattice both answer, so one code path serves both. A corner outside
the band is evaluated when first asked for (the 27-point topology test
reaches up to `2 ** levels` cells from the surface); such a corner lies in
a proved block, so its exact value has the sign the dense lattice gives it,
and only its sign is read. Sorted keys with binary search were tried
first and were slower than the dense lattice; bricks are as fast or faster.
`sampling="auto"`, now the default, uses the band above 2^25 corners
(`contour.SPARSE_SAMPLING_CORNERS`) and chunks below it, where they are as
fast with the compiled backend and the band is a large part of a small
lattice anyway. Every mesh is byte-identical to before, on numpy and numba.

Measured with numba, peak traced memory and time, before and after B2
(interleaved runs; times vary by about 20% between runs on this machine):

| part | before | after, chunks | after, band |
|---|---|---|---|
| sphere r 20, res 512, uniform | 5.8 GB, 6.4–7.8 s | 2.2 GB, 5.9 s | 1.3 GB, 6.5 s |
| sphere r 20, res 512, adaptive | 6.6 GB, 10.6–11.6 s | 2.3 GB, 8.1 s | 1.6 GB, 7.1–7.3 s |
| engraved plate, cell 0.03, uniform | 1.2 GB, 2.8–4.0 s | 0.7 GB, 2.7 s | 0.6 GB, 3.4 s |
| sphere r 2 in a 100 mm box, res 400, numpy | 634 MB, 0.5 s | -- | 2 MB, 0.02 s |

Most of the gain on the chunked path is the per-cell index arrays
(eight bytes a cell each, three of them) that the bricks replace. The
adaptive sphere at resolution 1024, which before would have needed over
40 GB, now meshes clean in 26 s at a 6.1 GB peak; what remains is
proportional to the surface (crossings, quads and QEFs).
*Conformance fixture*, from the start: a box landing on and off lattice
planes, a sphere, a torus, a gyroid slab, a thin wall at 1.5 cells, corner
pinches, nested shells, a 0.5 mm pocket in a slab, and #94's engraved plate.
Each must be closed and edge-manifold, with no degenerate faces or
coincident vertices, at tolerances of 0.2, 0.1 and 0.05 of the finest cell,
and within a stated volume tolerance of the exact value (or of the uniform
mesh's, where there is no closed form). The gyroid slab is meshed at
resolution 90: at 60 the uniform mesh itself is open.

**C. The tolerance knob (R4), measured (built).** Measured with
`tools/bench_adaptive_contouring.py` on the plate, the miter gear and the
yapRover cradle's gussets (the cradle itself is not in this repository;
its 2 mm remnant is in `tests/test_sdf_refine.py`), and B1's three curved
and mixed parts. Each cell gives triangles, time and error: `|f|`,
sampled uniformly by area, at the 99th percentile and the worst, in
finest cells. "Simplify" is `simplify_mesh` at `simplify_finished`'s
default, a twentieth of the cell; its time includes the meshing it starts
from. numba, one run at a time.

| part | uniform + simplify | adaptive 0.1 | adaptive 0.05 + simplify | adaptive 0.1 + simplify |
|---|---|---|---|---|
| engraved plate, cell 0.1 | 298 · 11.1 s · 0.000 / 0.00 | 2,360 · 1.9 s · 0.000 / 0.00 | 300 · 2.1 s · 0.000 / 0.00 | 300 · 2.1 s · 0.000 / 0.00 |
| miter gear, z24 | 4,582 · 48.1 s · 0.049 / 0.39 | 26,114 · 2.8 s · 0.099 / 0.49 | 3,940 · 18.9 s · 0.049 / 0.51 | 4,580 · 12.8 s · 0.067 / 0.52 |
| cradle gussets, cell 0.5 | 44 · 0.52 s · 0 / 0 | 696 · 0.10 s · 0 / 0 | 24 · 0.24 s · 0 / 0 | 24 · 0.24 s · 0 / 0 |
| block with bore, res 128 | 2,752 · 5.1 s · 0.042 / 0.05 | 3,174 · 0.45 s · 0.046 / 0.10 | 2,402 · 0.94 s · 0.040 / 0.06 | 1,942 · 0.83 s · 0.047 / 0.10 |
| sphere r 6, res 64 | 4,590 · 1.2 s · 0.047 / 0.05 | 3,690 · 0.14 s · 0.071 / 0.08 | 3,954 · 0.50 s · 0.048 / 0.05 | 2,964 · 0.26 s · 0.071 / 0.08 |
| torus 8, 2, res 64 | 3,894 · 0.75 s · 0.046 / 0.05 | 6,528 · 0.10 s · 0.063 / 0.10 | 3,894 · 0.71 s · 0.046 / 0.05 | 3,904 · 0.49 s · 0.063 / 0.10 |

*The worst case, narrowed.* B1's error test bounds how far each merged
vertex sits from the planes it gathers, not the chord a triangle cuts
between vertices across a curve, so at a tolerance of 0.1 the sphere's
worst error was 0.18 cells. The defect loop now also splits the leaves of
any triangle whose `|f|`, sampled across it as the simplifier samples it,
exceeds the tolerance. So `tolerance` means what the simplifier's
tolerance means, and the worst error is within it: 0.085 on the sphere,
0.097 on the torus. Triangles across a sharp edge are exempt, when their
vertex normals spread wider than 45 degrees and their leaves are at most
one level up: dual contouring rounds a sharp edge at every cell size (the
uniform gear strays 0.46 cells along its teeth), and holding those to the
tolerance cost the gear 37,476 triangles for no gain in error. The level
condition keeps a tight curve from passing for an edge; without it a
large triangle on the torus at 0.2 strayed 0.36 cells.

*The count.* Adaptive meshing alone meets decision 4's 1.5-times target
on smooth parts (the sphere comes in under the simplifier, the block at
1.15 times, the torus at 1.7) but not on parts with flat faces and many
features: the plate at 7.9 times, the cradle's gussets at 16, the gear
at 5.7. The octree is the limit, not the tolerance -- the plate's count
does not move between 0.05 and 0.4, nor with `levels` raised or balance
off (1,668). An octree leaf cannot make the long, thin triangles that
edge collapse lays along a 0.4 mm stroke wall, or along a tooth.

*Adaptive, then simplified.* Simplifying the adaptive mesh, ten to fifty
times smaller than the uniform one, reaches the simplifier's count or
better on every part, at its error (the 99th percentiles match at 0.05),
and costs up to 5 times less than meshing uniformly and simplifying (the
torus about the same):
the gear in 19 s instead of 48, the block in 0.9 s instead of 5.1. The
gear's worst error rises from 0.39 to 0.51 cells, at its sharp edges,
where the uniform mesh had 0.46.

*Default tolerance: 0.05.* Finished adaptive parts are now simplified by
default (§7, decision 4, revised), and the simplifier cannot bring a mesh
closer to the field than it starts, so the adaptive step defaults to the
simplifier's own tolerance, a twentieth of a cell. That is the "adaptive
0.05 + simplify" column above: the simplifier's count or better, at its
error, for up to five times less work.

**D. Default.** Adaptive stays opt-in for now (§7, decision 1). Switching
`to_solid` to adaptive is a separate decision, made once C shows equal or
better error at lower cost and the opt-in mesher has been used in practice.

As expected, sampling stays at stage A's cost, so the time saved is the
simplifier's.

## 7. Decisions (settled 2026-11-21 and 22)

1. **Default behaviour: opt-in.** `adaptive=False` stays the default.
   Stage D is a later decision, made once the opt-in mesher has a track
   record, not automatically when stage C measures well.
2. **Knobs: keep `resolution`; nothing is deprecated** (confirmed
   2026-12-07). `resolution` (or `cell_mm`) sets the finest cell, as it
   does for the uniform mesher, and the coarse cap is `levels`, the number
   of times a cell may double; the record stores it as `coarsest`,
   `resolution` divided by `2 ** levels`. An earlier draft had
   `resolution` set `cell_max`; that was rejected, since it would bound
   how finely the mesher can resolve detail rather than how coarsely it
   may merge, and would change how `to_solid`'s refinement reads it.
3. **Determinism: required.** For a given backend, the same node and
   parameters give the same mesh, byte for byte, as uniform meshes do.
   Balancing and every other pass run in key order, never in an order that
   depends on evaluation or thread scheduling.
4. **Simplifier: on by default on adaptive output** (revised 2026-12-07,
   after stage C). As first settled, `simplify_finished` did not run on
   adaptive output, which was meant to be a single-pass alternative to
   uniform meshing plus simplification, within about 1.5 times its
   triangle count at equal or better error. Stage C measured that
   adaptive meshing alone does not get there on flat, feature-rich parts
   (5 to 16 times the simplified count: an octree leaf cannot make the
   long thin triangles edge collapse makes), while adaptive meshing then
   simplifying reaches the simplifier's count at its error for up to five
   times less work. So finished adaptive parts are simplified, as uniform
   ones are, with `YAPCAD_SDF_SIMPLIFY` and `simplify=False` turning it
   off, and the adaptive tolerance defaults to 0.05 to match.
5. **Record format: cell bounds, in cells.** The record keeps `resolution`,
   cells across the longest axis at the finest cell, as it does today, and
   an adaptive mesh adds
   `"adaptive": {"coarsest": <cells across at cell_max>,
   "tolerance": <chordal tolerance as a fraction of the finest cell>}`.
   `resolution` must be `coarsest` times a power of two, and that power is
   the tree's depth, so `adaptiveDepth` is dropped from `SDF-DESIGN.md`
   §8.2. The bounds are recorded in cells rather than millimetres for the
   reason `resolution` already is (`convert.py`, `_deferred_solid`): it is
   what survives a transform, since a part scaled after meshing is still
   the same number of cells across, where its cell size in millimetres has
   changed. Nothing has written `adaptiveDepth` yet.
6. **Thin features: sample fine, merge upward** (settled 2026-11-22). The
   tree is built bottom-up from stage A's `cell_min` band, with the
   topology test of Ju et al. (R3) and the error test (R4) deciding merges,
   instead of top-down with a hidden-crossing split test. Top-down edge
   bisection was considered and rejected: it loses features inside a
   leaf that touch none of its edges. The cost is that sampling is not
   reduced below stage A's band.

## 8. The menagerie (2026-12-08)

The six parts in stage C showed triangle counts and error, but not where
meshing breaks. `tools/sdf_menagerie` (see its README) is a set of 73 SDF
cases built to find that:

- fractals made by subtraction and by union;
- thin walls and tubes;
- tangencies and coincident faces;
- tiny features on large parts;
- fields that are not distances;
- real parts.

Each case is meshed uniformly, adaptively, and adaptively then simplified.
Each mesh is checked for manifold defects and for its topology against a
known answer, where one exists. A case's answer is counted exactly from
cubes for the Menger sponges, worked out by hand for Sierpinski tetrahedra,
sphere lattices, Cantor dust and other cases, and taken from a finer
reference mesh otherwise. Each mesh is also measured for `|f|`, and for
coverage: how far the true surface lies from the mesh, which catches lost
features. Both sampling paths are checked for byte-identical output.

The run writes a report with a thumbnail of every mesh and an interactive
viewer. It isn't a routine test: run it when the mesher changes, and
compare against a baseline with `--baseline`.

**First run, quick tier** (68 instances; 5 more run only in the full tier):
37 pass, 24 warn, 7 fail.

- **Identity holds everywhere.** Chunk and octree sampling gave
  byte-identical meshes in all 68 uniform checks and all 60 adaptive
  checks. The quick tier re-runs adaptive meshing for this check only when
  it took under 30 s.
- **Adaptive meshing never lost what the uniform mesh got right:**
  - no case has defects in the adaptive mesh that the uniform mesh lacks;
  - every Menger sponge and carpet keeps its exact genus (1409 for level 3);
  - every hand-counted genus matches where the uniform mesh does;
  - coverage is no worse.

  The two exceptions are both point contacts, where any manifold answer
  is acceptable:
  - **spheres-tangent:** the uniform mesh joins the two spheres; the
    adaptive mesh keeps them apart.
  - **sierpinski-touching-3:** the adaptive mesh has 401 pinched vertices
    where the uniform mesh has 44.
- **Triangles:** adaptive then simplified gives 17 times fewer triangles
  than uniform at the median. Across the whole set, 12.9 M fell to 2.3 M.
- **Time:** adaptive meshing takes 2.4 times as long as uniform at the
  median, and up to 5.5 times (menger-union-2: 102 s against 18 s).

**Findings.** None of these is specific to adaptive meshing. All but the
last two show up in the uniform mesher too, which the stage C bench never
exposed.

1. **Coincident vertices survive `_weld_coincident`.** Two surface
   components of one cell that pinch at a point can't be merged, so each
   vertex is nudged towards its own mass point. When the two mass points
   coincide, or a vertex already sits on its mass point, the nudge is zero
   and the pair stays coincident:
   - swiss-cheese-ball: 18 pairs;
   - star-pyramid: 32 pairs.

   The same path leaves fin-gradient with a zero-area slit (4 boundary
   edges) where a fin meets the plate on a lattice plane.

   *Status: fixed.* The pair's vertices are now inset first and then
   stepped apart along the difference of their mass points. The
   fin-gradient slit was a different cause, an exact zero on the shared
   face read as outside; such a corner is now settled as inside
   (`contour._settle_zeros`), and the fin meshes as one surface.
2. **Pinched vertices are not detected.** These are two sheets meeting at
   a single vertex, with every edge used exactly twice, so
   `manifold_defects` and `issolidclosed` both pass them. They appear:
   - wherever a sharp tip thinner than a cell is sampled as a lone inside
     corner: an "island" touching the body at a point, as on the fused
     Sierpinski tetrahedra;
   - at tangencies and near-contacts;
   - once on the smooth tree.

   The menagerie counts them, from the fans of faces round each vertex,
   and draws them in red. `manifold_defects` should probably count them
   too.

   *Status: fixed.* `manifold_defects` counts them (`"pinched"`), and dual
   contouring splits them: each fan round a pinched vertex gets its own
   vertex, moved a thousandth of a cell into its own material
   (`contour._split_pinched`).
3. **Zero-area triangles from splitting quads.** When three of a quad's
   four vertices are collinear, the split can produce a triangle with
   exactly zero area:
   - capsule-tree: 1;
   - smooth-tree: 1;
   - thin-bridge: 32.

   Choosing the other diagonal would avoid it.

   *Status: fixed,* though not by the other diagonal, which can duplicate
   an existing edge: the middle vertex is merged into the nearer end of
   the long edge, an edge collapse that keeps the mesh a manifold
   (`contour._collapse_degenerate`). Sheets thinner than a cell can still
   leave a few.
4. **Islands.** A needle tip thinner than a cell meshes as a separate
   closed surface enclosing less than a cell cubed: 4 on each fused
   Sierpinski tetrahedron, 64 on the herringbone twist. These are counted
   apart from the topology.

   *Status: open.* Islands are still counted apart; where one touches the
   body at a point, the pinch is now split (finding 2).
5. **The stage C chordal check dominates adaptive time on expensive
   fields.** On menger-3 at resolution 64, `_strayed_vertices` takes 32
   of the 40 s, because it samples every triangle on every unmerge round.
   The drilled block (bores crossing on three grids) didn't finish within
   30 minutes, so it and the other slowest instances run only in the full
   tier.

   Checking only triangles whose leaves merged would skip the
   finest-level triangles, which are the uniform mesher's own. Caching
   sample values between rounds would save more.

   *Status: open.* `_strayed_vertices` still samples every triangle on
   every round.
6. **Simplifying is the slowest stage** on large, curved, finely featured
   meshes: 406 s for the thin gyroid, 449 s for menger-3, against 12 s and
   80 s to mesh adaptively.

The other warnings are dual contouring's known limits, in cases marked
sub-cell, meaning built to have features smaller than a cell somewhere:

- thin walls, slots and fins vanish or tear;
- holes narrower than a cell close;
- sheets closer than a cell meet.

## References

- T. Ju, F. Losasso, S. Schaefer, J. Warren. *Dual Contouring of Hermite
  Data.* SIGGRAPH 2002.
- S. Schaefer, T. Ju, J. Warren. *Manifold Dual Contouring.* IEEE TVCG 13(3),
  2007.
- S. Schaefer, J. Warren. *Dual Marching Cubes.* Pacific Graphics 2004: an
  alternative that contours the dual of the octree, worth a look if the
  mixed-depth cases in §4 prove troublesome.
