# The SDF mesher menagerie

Several dozen SDF parts built to find where meshing breaks:

- fractals made by subtraction and by union;
- thin walls and tubes;
- tangencies and coincident faces;
- tiny features on large parts;
- fields that are not distances;
- real parts.

Each part is meshed every way yapCAD can mesh it, then measured, checked and drawn. This is not a routine test: run it when you change the mesher, and compare against a baseline.

The menagerie needs scipy, which yapCAD itself does not (`pip install scipy`).

```bash
python tools/sdf_menagerie                       # quick tier: 68 instances
python tools/sdf_menagerie --tier full --jobs 8  # each case at two resolutions, plus a rotated copy
python tools/sdf_menagerie --only fractal-subtract,thin
python tools/sdf_menagerie --case menger-3,sphereflake-3
python tools/sdf_menagerie --list
python tools/sdf_menagerie --baseline build/menagerie-before/results.json
```

The run writes `build/menagerie/index.html`, which you can open straight from disk:

- **index page:** a card for each instance, with its status, a thumbnail of each mesh and the checks it raised;
- **viewer:** click a thumbnail to open an interactive viewer for that mesh;
- **results file:** `results.json` holds every number.

The exit status is 1 if any instance fails, errors, times out or regresses against the baseline.

## What is meshed

| mode | what |
| --- | --- |
| `uniform` | `dual_contour(node, **kw)` |
| `adaptive` | `dual_contour(node, adaptive=True, **kw)` |
| `adaptive+simplify` | the adaptive mesh after `simplify_mesh` at 0.05 cell, which is what `to_solid(adaptive=True)` produces by default |
| `uniform+simplify` | full tier only: the uniform mesh simplified the same way |
| `adaptive, thin=refine` | only where the lattice missed walls or gaps thinner than a cell: adaptive meshing at half the cell, then half again if any are still missed, as `to_solid(thin="refine")` would. The card shows the cell it settled on |

There is also a **reference mesh**: a uniform mesh at half the cell. It isn't shown. Its points are projected onto the field's zero set and used as the true surface.

## What is measured

All distances are in cells of the instance's own lattice.

- **defects:**
  - boundary, non-manifold, coincident and degenerate counts, from `manifold_defects`;
  - **pinched** vertices: two sheets of the surface meeting at a single vertex, which no edge count can see;
  - the offending edges, and a cross at each pinched vertex, are drawn in red in the thumbnails and the viewer.
- **topology:**
  - closed surfaces and their total genus, from the Euler characteristic of each edge-connected component;
  - each vertex counts once for each fan of faces around it, so a pinch separates surfaces rather than joining them;
  - a surface enclosing less than one cell cubed is an **island**, for example the tip of a needle thinner than a cell, sampled as a lone inside corner. Islands are counted separately and left out of the topology.
- **|f| p50 / p99 / max:** the field's value on the mesh. It is sampled uniformly by area and at every triangle's centroid and edge midpoints. It shows how far the mesh strays from the surface.
- **missed p99 / max:** the distance from the true surface to the mesh, computed exactly from point to triangle. |f| can't see a lost feature (a closed hole, a vanished fin, a detached sphere); this metric can.
- **volume:** checked against the exact volume where the case knows it.
- **thin:** walls and gaps thinner than a cell that the lattice passed over, from `yapcad.sdf.thin.missed_features`, counted in lattice edges. The rounding every sharp edge gets isn't counted.
- **identity:** `sampling="chunks"` and `sampling="octree"` must give byte-identical meshes, both uniform and adaptive. This is checked up to 2^25 corners.
- **time and peak memory:** recorded for each mode and for each instance. Each instance runs in its own process.

## Expected topology

A case states its true topology where it is known:

- **`voxels`:** counted exactly from a set of lattice cubes, using the Euler characteristic of the cubical complex. Used for the Menger sponges.
- **`hand`:** worked out by hand, for example:
  - the Sierpinski tetrahedron's genus is the cycle rank of its contact graph;
  - a 6×6×6 lattice of overlapping spheres has genus 325;
  - Cantor dust is 8^n separate cubes.
- **`reference`:** where the case knows only the surface count, the genus is taken from the reference mesh. A mismatch against this source is only a warning, because it trusts the mesher to check itself.

## Checks

A check is `fail`, `warn` or `info`.

Hard failures:

- **`manifold`:** any defect, in a case not marked sub-cell.
- **`topology`:** a mismatch with a `voxels` or `hand` oracle, in a case not marked sub-cell.
- **`adaptive-manifold` / `adaptive-topology`:** adaptive meshing broke something the uniform mesh got right. This is the regression adaptive meshing must never introduce.
- **`adaptive-coverage`:** the adaptive mesh misses the surface by more than a cell, and by more than twice what the uniform mesh does.
- **`simplify-topology`:** simplification changed the topology.
- **`identity`:** the two sampling paths gave different meshes.

Warnings: walls or gaps the lattice missed (`thin`), and any still missed after refining (`thin-refine`), islands, large |f|, coverage misses, the adaptive tolerance being exceeded, and volume errors larger than 0.1 cell times the surface area. Dual contouring rounds edges by a fraction of a cell, so that is the scale volume loss can reach.

Cases marked **sub-cell** have features smaller than a cell on purpose: fin, slot and hole gradients, thin bridges, tight shells, and parts that touch only at a point or an edge, whose true solid isn't a manifold. Defects and lost features are expected there, so they're reported as warnings. The interest is in *how* the mesher degrades.

## Adding a case

Add a builder to `cases.py`:

```python
@case("my-part", "thin", dict(resolution=128),
      [dict(resolution=128), dict(resolution=256)],
      expect=Expect(1, 3), notes="What it tests.")
def _my_part():
    return sdf.subtract(...)
```

- **`quick`:** the `dual_contour` keywords for the quick tier.
- **`full`:** one instance for each entry. The full tier also meshes a copy rotated 31.7° about (1, 2, 3), so faces don't sit on the lattice. Pass `rotate=False` to skip it.
- **`subcell=True`:** marks a part meant to break.

## pytest

`tests/test_sdf_menagerie.py` runs the quick tier in-process and asserts that no check fails. It's skipped unless asked for:

```bash
YAPCAD_MENAGERIE=1 pytest -m menagerie tests/test_sdf_menagerie.py
```
