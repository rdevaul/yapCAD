#!/usr/bin/env python3
"""Triangle count against error for adaptive dual contouring (stage C of
docs/sdf-adaptive-contouring.md).

    python tools/bench_adaptive_contouring.py
    python tools/bench_adaptive_contouring.py --only sphere,torus --tolerance 0.05,0.1

For each part, at its finest cell, it meshes

* uniformly, and uniformly then simplified (``simplify_mesh`` at a
  twentieth of the cell, ``simplify_finished``'s default);
* adaptively at each tolerance, alone and then simplified the same way;

and reports triangles, wall time (a simplified row includes the meshing it
starts from) and the error: ``|f|`` at points sampled uniformly by area,
as its median and 99th percentile, and the worst over those and every
triangle's centroid and edge midpoints, all in finest cells.
"""

import argparse
import sys
import time
import warnings

import numpy as np

from yapcad import sdf
from yapcad.sdf import contour
from yapcad.sdf.evaluate import evaluate
from yapcad.sdf.simplify import DEFAULT_TOLERANCE_CELLS, simplify_mesh


def _plate():
    cutters = [sdf.translate(sdf.box([0.4, 3.0, 1.0]), [x, 0.0, 1.6])
               for x in np.arange(-8.0, 8.5, 1.1)]
    return sdf.subtract(sdf.box([20.0, 6.0, 4.0]), sdf.union(*cutters))


def _gear():
    from yapcad.gears.bevel import StraightBevelGearSpec
    from yapcad.sdf import gears
    spec = StraightBevelGearSpec(teeth=24, mate_teeth=24,
                                 outer_module_mm=1.5, face_width_mm=8.0,
                                 backlash_mm=0.25, bore_diameter_mm=8.4)
    node = gears.straight_bevel_gear(
        spec, flank_samples=gears.DEFAULT_FLANK_SAMPLES)
    return node, dict(cell_mm=gears.tip_land(
        spec, gears.DEFAULT_FLANK_SAMPLES) / 2.5)


def _wedge_y(width, h, cx, y0, z0, direction):
    bounds = sdf.translate(sdf.box((width, h, h)),
                           (cx, y0 + direction * h / 2.0, z0 + h / 2.0))
    cube = sdf.rotate(sdf.box((width + 2.0, 4.0 * h, 4.0 * h)),
                      (1, 0, 0), 45.0)
    keep = sdf.translate(cube, (cx, y0 - direction * 1.41421356 * h,
                                z0 + h - 1.41421356 * h))
    return sdf.intersect(bounds, keep)


def _cradle():
    """The yapRover differential cradle's gussets, cut 2 mm above their
    base (tests/test_sdf_refine.py)."""
    gusset = _wedge_y(20.0, 12.0, 0.0, -36.0, -11.0, -1.0)
    return sdf.subtract(
        sdf.union(sdf.rotate(gusset, (0, 0, 1), -90.0),
                  sdf.rotate(gusset, (0, 0, 1), 90.0)),
        sdf.translate(sdf.box((120.0, 30.0, 20.0)), (0.0, 0.0, 1.0)))


def parts():
    yield "plate", _plate(), dict(cell_mm=0.1)
    yield ("miter gear",) + _gear()
    yield "cradle gussets", _cradle(), dict(cell_mm=0.5)
    yield "block+bore", sdf.subtract(
        sdf.box([20.0, 20.0, 10.0]),
        sdf.translate(sdf.sphere(6.0), [0.0, 0.0, 5.0])), dict(resolution=128)
    yield "sphere", sdf.sphere(6.0), dict(resolution=64)
    yield "torus", sdf.torus(8.0, 2.0), dict(resolution=64)


def _area_samples(T, n, rng):
    area = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0],
                                         T[:, 2] - T[:, 0]), axis=1)
    pick = rng.choice(len(T), size=n, p=area / area.sum())
    s, r = np.sqrt(rng.random(n)), rng.random(n)
    w = np.stack([1 - s, s * (1 - r), s * r], axis=1)
    return np.einsum("nk,nkd->nd", w, T[pick])


def error(node, V, F, cell, samples=400_000):
    T = V[F]
    e = np.abs(np.asarray(evaluate(node, _area_samples(
        T, samples, np.random.default_rng(0)))).ravel()) / cell
    mids = np.concatenate([T.mean(axis=1)] + [0.5 * (T[:, a] + T[:, b])
                          for a, b in ((0, 1), (1, 2), (2, 0))])
    worst = np.abs(np.asarray(evaluate(node, mids)).ravel()).max() / cell
    return np.percentile(e, 50), np.percentile(e, 99), max(worst, e.max())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--only", help="comma-separated part names")
    parser.add_argument("--tolerance", default="0.05,0.1",
                        help="adaptive tolerances, in finest cells")
    args = parser.parse_args(argv)
    only = set(args.only.split(",")) if args.only else None
    tolerances = [float(t) for t in args.tolerance.split(",")]
    warnings.simplefilter("ignore", RuntimeWarning)

    print(f"{'part':15s} {'mesh':24s} {'triangles':>9s} {'time':>8s} "
          f"{'p50':>6s} {'p99':>6s} {'max':>6s}")
    for name, node, kw in parts():
        if only and name not in only:
            continue
        _, cell, _ = contour._resolve_region(
            node, None, kw.get("resolution", 64), None, kw.get("cell_mm"))

        def report(label, V, F, seconds):
            p50, p99, worst = error(node, V, F, cell)
            print(f"{name:15s} {label:24s} {len(F):9d} {seconds:7.2f}s "
                  f"{p50:6.3f} {p99:6.3f} {worst:6.3f}", flush=True)

        def simplified(label, mesh, seconds):
            start = time.perf_counter()
            V, F = simplify_mesh(node, mesh.vertices, mesh.triangles,
                                 DEFAULT_TOLERANCE_CELLS * cell)
            report(label + " + simplify", V, F,
                   seconds + time.perf_counter() - start)

        start = time.perf_counter()
        mesh = sdf.dual_contour(node, **kw)
        seconds = time.perf_counter() - start
        report("uniform", mesh.vertices, mesh.triangles, seconds)
        simplified("uniform", mesh, seconds)
        for tolerance in tolerances:
            start = time.perf_counter()
            mesh = sdf.dual_contour(node, adaptive=True,
                                    tolerance=tolerance, **kw)
            seconds = time.perf_counter() - start
            report(f"adaptive {tolerance:g}", mesh.vertices, mesh.triangles,
                   seconds)
            simplified(f"adaptive {tolerance:g}", mesh, seconds)
    return 0


if __name__ == "__main__":
    sys.exit(main())
