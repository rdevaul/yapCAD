"""Mesh one instance every way, measure it, and judge it.

A worker process runs one instance (``python tools/sdf_menagerie --worker
NAME``) so that each gets its own peak-memory figure, a crash or a hang
costs one row, and instances run in parallel.  The parent schedules them
and writes the report.
"""

import base64
import json
import math
import os
import resource
import subprocess
import sys
import time
import traceback
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from yapcad import sdf
from yapcad.sdf import contour
from yapcad.sdf.simplify import DEFAULT_TOLERANCE_CELLS, simplify_mesh

from . import cases as registry
from . import metrics
from .render import render

#: Modes meshed at each tier.  "uniform+simplify" is what to_solid did by
#: default before adaptive meshing.
MODES = {
    "quick": ["uniform", "adaptive", "adaptive+simplify"],
    "full": ["uniform", "uniform+simplify", "adaptive", "adaptive+simplify"],
}

#: Skip the reference mesh when its lattice would pass this many corners.
REFERENCE_CORNERS = 1 << 29
#: Skip the chunks-against-octree identity check above this many corners:
#: chunk sampling holds the whole lattice.
IDENTITY_CORNERS = 1 << 25
#: Embed a mesh in the viewer only up to this many triangles.
VIEWER_TRIANGLES = 1_500_000
#: Where the lattice missed walls or gaps thinner than a cell, the mode
#: THIN_MODE meshes adaptively at half the cell, and half again, up to this
#: many times, as ``to_solid(thin="refine")`` would ...
THIN_DOUBLINGS = 2
#: ... while the lattice stays under this many corners.
THIN_CORNERS = 1 << 30
THIN_MODE = "adaptive, thin=refine"

SCHEMA = 1


def _find(name, tier):
    for inst in registry.instances(tier):
        if inst.name == name:
            return inst
    raise SystemExit(f"no instance {name!r} at tier {tier}")


def _write_mesh_js(path, key, V, F, defects):
    V32 = np.ascontiguousarray(V, dtype=np.float32)
    F32 = np.ascontiguousarray(F, dtype=np.uint32)
    D32 = np.ascontiguousarray(np.asarray(defects).reshape(-1, 3),
                               dtype=np.float32)
    enc = [base64.b64encode(a.tobytes()).decode("ascii")
           for a in (V32, F32, D32)]
    path.write_text(
        "menagerieMesh(%s,%s);\n" % (json.dumps(key), json.dumps(
            {"positions": enc[0], "indices": enc[1], "defects": enc[2]})))


def run_instance(name, tier, out, reference=True, identity=True):
    inst = _find(name, tier)
    c = inst.case
    kw = registry.resolve_kw(c, inst.kw)
    warnings.simplefilter("ignore", RuntimeWarning)
    slug = _slug(name)
    record = {"schema": SCHEMA, "name": name, "case": c.name,
              "category": c.category, "notes": c.notes, "tier": tier,
              "subcell": c.subcell, "rotated": inst.rotated,
              "kw": {k: v for k, v in kw.items()}, "modes": {},
              "expect": None if c.expected() is None
              else vars(c.expected()),
              "volume_exact": c.volume}
    t0 = time.perf_counter()
    node = inst.node()
    origin, cell, counts = contour._resolve_region(
        node, None, kw.get("resolution", 64), None, kw.get("cell_mm"))
    corners = math.prod(n + 1 for n in counts)
    record.update(cell=cell, counts=list(counts), corners=corners)

    meshes = {}

    def timed(fn):
        start = time.perf_counter()
        value = fn()
        return value, time.perf_counter() - start

    for mode in MODES[tier]:
        if mode == "uniform":
            m, s = timed(lambda: sdf.dual_contour(node, **kw))
            meshes[mode] = (m.vertices, m.triangles, s, cell)
        elif mode == "adaptive":
            m, s = timed(lambda: sdf.dual_contour(node, adaptive=True, **kw))
            meshes[mode] = (m.vertices, m.triangles, s, cell)
        else:
            src = mode.split("+")[0]
            V, F, s0, _ = meshes[src]
            (V2, F2), s = timed(lambda: simplify_mesh(
                node, V, F, DEFAULT_TOLERANCE_CELLS * cell))
            meshes[mode] = (V2, F2, s0 + s, cell)

    # What the lattice passed over: walls and gaps thinner than a cell.
    missed, s = timed(lambda: _missed(node, origin, cell, counts))
    record["missed"] = {"walls": missed.walls, "gaps": missed.gaps,
                        "seconds": s}
    if missed.walls or missed.gaps:
        refined = _thin_refine(node, kw, cell, counts)
        if refined:
            V, F, s, fine, row = refined
            meshes[THIN_MODE] = (V, F, s, fine)
            record["thin"] = row

    # The true surface, sampled from a finer uniform mesh.
    truth = None
    if reference:
        ref_counts = [2 * n for n in counts]
        if math.prod(n + 1 for n in ref_counts) <= REFERENCE_CORNERS:
            rkw = dict(kw)
            rkw.pop("resolution", None)
            rkw["cell_mm"] = cell / 2
            (ref, s) = timed(lambda: sdf.dual_contour(node, **rkw))
            truth = metrics.surface_points(node, ref.vertices, ref.triangles,
                                           200_000)
            rtop = metrics.topology(ref.vertices, ref.triangles, cell / 2)
            record["reference"] = {
                "cell": cell / 2, "triangles": int(len(ref.triangles)),
                "seconds": s, "topology": rtop,
                "volume": metrics.volume(ref.vertices, ref.triangles),
                "defects": dict(sdf.manifold_defects(ref),
                                pinched=rtop["pinched"])}
            del ref
        else:
            record["reference"] = {"skipped": "too large"}

    if identity and corners <= IDENTITY_CORNERS:
        same = {}
        runs = [("uniform", {})]
        # The quick tier re-runs adaptive meshing only where it is cheap.
        if tier == "full" or meshes["adaptive"][2] < 30.0:
            runs.append(("adaptive", {"adaptive": True}))
        for label, extra in runs:
            a = sdf.dual_contour(node, sampling="chunks", **extra, **kw)
            b = sdf.dual_contour(node, sampling="octree", **extra, **kw)
            same[label] = all(x.tobytes() == y.tobytes()
                              for x, y in zip(a, b))
        record["identity"] = same

    meshdir = out / "meshes"
    thumbs = out / "thumbs"
    meshdir.mkdir(parents=True, exist_ok=True)
    thumbs.mkdir(parents=True, exist_ok=True)
    tolerance = contour.ADAPTIVE_TOLERANCE
    for mode, (V, F, seconds, mode_cell) in meshes.items():
        mesh = contour.Mesh(V, np.zeros_like(V), F)
        defects = metrics.marks(V, F, mode_cell)
        topo = metrics.topology(V, F, mode_cell)
        row = {
            "triangles": int(len(F)), "vertices": int(len(V)),
            "seconds": seconds, "cell": mode_cell,
            "defects": dict(sdf.manifold_defects(mesh),
                            pinched=topo["pinched"]),
            "topology": topo,
            "volume": metrics.volume(V, F),
            "area": metrics.area(V, F),
            "error": metrics.field_error(node, V, F, mode_cell),
        }
        if truth is not None:
            # In the instance's cell, so the modes compare directly.
            row["coverage"] = metrics.coverage(truth, V, F, cell)
        key = f"{slug}__{_slug(mode)}"
        render(V, F, defects=defects).save(thumbs / f"{key}.png")
        if len(F) <= VIEWER_TRIANGLES:
            _write_mesh_js(meshdir / f"{key}.js", key, V, F, defects)
            row["mesh"] = f"meshes/{key}.js"
        row["thumb"] = f"thumbs/{key}.png"
        record["modes"][mode] = row
    record["tolerance"] = tolerance
    record["seconds"] = time.perf_counter() - t0
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Bytes on macOS, kilobytes on Linux.
    record["peak_mb"] = peak / 2 ** 20 if sys.platform == "darwin" \
        else peak / 2 ** 10
    record["checks"] = judge(record)
    record["status"] = _status(record["checks"])
    return record


def _missed(node, origin, cell, counts):
    """What the instance's lattice missed (:mod:`yapcad.sdf.thin`)."""
    from yapcad.sdf.octree import sample_band
    from yapcad.sdf.thin import missed_features
    lattice = sample_band(node, origin, cell, counts)
    return missed_features(node, lattice, origin, cell)


def _thin_refine(node, kw, cell, counts):
    """Adaptive meshing at half the cell, and half again, until nothing is
    missed: ``(V, F, seconds, cell, row)``, or None if the first halving
    is already too large to mesh."""
    start = time.perf_counter()
    fine, best = cell, None
    for doubling in range(1, THIN_DOUBLINGS + 1):
        if math.prod(2 ** doubling * n + 1 for n in counts) > THIN_CORNERS:
            break
        fine = cell / 2 ** doubling
        rkw = {k: v for k, v in kw.items() if k != "resolution"}
        rkw["cell_mm"] = fine
        found = {}
        m = sdf.dual_contour(node, adaptive=True, diagnostics=found, **rkw)
        left = found["missed"]
        best = (m.vertices, m.triangles, fine,
                {"doublings": doubling, "cell": fine, "walls": left.walls,
                 "gaps": left.gaps})
        if not (left.walls or left.gaps):
            break
    if best is None:
        return None
    V, F, fine, row = best
    return V, F, time.perf_counter() - start, fine, row


# ---------------------------------------------------------------------------
# Judging


def _topo_eq(t, e):
    if t is None or e is None:
        return None
    if t["surfaces"] != e["surfaces"]:
        return False
    if e.get("genus") is None:
        return True
    return t["genus"] == e["genus"]


def _fmt_topo(t):
    g = "?" if t.get("genus") is None else t["genus"]
    return f"{t['surfaces']} surf, genus {g}"


def judge(r):
    """A list of ``(level, check, message)``: level is "fail", "warn" or
    "info"."""
    out = []
    soft = "warn" if r["subcell"] else "fail"
    modes = r["modes"]
    expect = r["expect"]
    ref = r.get("reference", {})
    ref_top = ref.get("topology") if ref.get("defects") and not any(
        ref["defects"].values()) else None
    truth, source = (expect, expect.get("source", "hand")) if expect \
        else (ref_top, "reference")
    if truth and expect and expect.get("genus") is None and ref_top \
            and ref_top["surfaces"] == expect["surfaces"]:
        truth, source = ref_top, "reference"

    for mode, row in modes.items():
        # The refined mode meshes at a cell the case was not written for,
        # so what goes wrong there is worth seeing but is not a failure.
        hard = mode != THIN_MODE and not r["subcell"]
        if row["triangles"] == 0:
            out.append(("fail", "empty", f"{mode}: no triangles"))
        bad = {k: v for k, v in row["defects"].items() if v}
        if bad:
            out.append(("fail" if hard else "warn", "manifold",
                        f"{mode}: " + ", ".join(
                            f"{v} {k}" for k, v in bad.items())))
        ok = _topo_eq(row["topology"], truth)
        if ok is False:
            out.append(("warn" if not hard else
                        ("fail" if source != "reference" else "warn"),
                        "topology",
                        f"{mode}: {_fmt_topo(row['topology'])}, "
                        f"expected {_fmt_topo(truth)} ({source})"))
        if row["topology"].get("islands"):
            out.append(("warn", "islands",
                        f"{mode}: {row['topology']['islands']} islands "
                        "smaller than a cell"))
        err = row.get("error")
        if err and err[2] > 0.5:
            out.append(("warn", "error",
                        f"{mode}: worst |f| {err[2]:.2f} cells"))
        cov = row.get("coverage")
        if cov and cov[1] > 1.0:
            out.append(("warn", "coverage",
                        f"{mode}: true surface up to {cov[1]:.2f} cells "
                        f"from the mesh ({100 * cov[2]:.2f}% beyond 1)"))

    # What adaptive meshing must not do: lose what the uniform mesh got.
    u, a = modes.get("uniform"), modes.get("adaptive")
    if u and a:
        u_clean = not any(u["defects"].values())
        a_clean = not any(a["defects"].values())
        nu = sum(u["defects"].values())
        na = sum(a["defects"].values())
        if u_clean and not a_clean:
            out.append(("fail", "adaptive-manifold",
                        "adaptive has defects the uniform mesh does not"))
        elif na > 2 * nu + 10:
            out.append(("fail", "adaptive-manifold",
                        f"adaptive has {na} defects, uniform {nu}"))
        u_right = _topo_eq(u["topology"], truth) is not False
        if u_clean and a_clean and u_right and (
                u["topology"]["surfaces"], u["topology"]["genus"]) != (
                a["topology"]["surfaces"], a["topology"]["genus"]):
            out.append((soft, "adaptive-topology",
                        f"adaptive {_fmt_topo(a['topology'])}, uniform "
                        f"{_fmt_topo(u['topology'])}"))
        if a.get("error") and a["error"][1] > r["tolerance"] * 1.5 \
                and a["error"][1] > u["error"][1] * 1.5:
            out.append(("warn", "adaptive-tolerance",
                        f"adaptive p99 |f| {a['error'][1]:.3f} cells "
                        f"(tolerance {r['tolerance']})"))
        uc, ac = u.get("coverage"), a.get("coverage")
        if uc and ac and ac[1] > max(1.0, 2 * uc[1]):
            out.append(("fail" if not r["subcell"] else "warn",
                        "adaptive-coverage",
                        f"adaptive misses the surface by {ac[1]:.2f} "
                        f"cells; uniform {uc[1]:.2f}"))
    s = modes.get("adaptive+simplify")
    if a and s and a["topology"]["genus"] is not None and (
            s["topology"]["surfaces"], s["topology"]["genus"]) != (
            a["topology"]["surfaces"], a["topology"]["genus"]):
        out.append((soft, "simplify-topology",
                    f"simplifying changed {_fmt_topo(a['topology'])} to "
                    f"{_fmt_topo(s['topology'])}"))
    m = r.get("missed")
    if m and (m["walls"] or m["gaps"]):
        out.append(("warn", "thin",
                    f"the lattice missed {_thin_text(m)}"))
        t = r.get("thin")
        if t and (t["walls"] or t["gaps"]):
            out.append(("warn", "thin-refine",
                        f"still missed after {t['doublings']} halvings of "
                        f"the cell: {_thin_text(t)}"))
        elif t:
            out.append(("info", "thin-refine",
                        f"nothing missed at cell {t['cell']:.4g} mm "
                        f"({t['doublings']} halvings)"))
    for label, same in r.get("identity", {}).items():
        if not same:
            out.append(("fail", "identity",
                        f"{label}: chunks and octree sampling differ"))
    if r.get("volume_exact"):
        # Dual contouring rounds edges by a fraction of a cell, so the
        # volume it may lose scales with cell times area, not with volume.
        for mode, row in modes.items():
            if "area" not in row:
                continue
            off = abs(row["volume"] - r["volume_exact"])
            allowed = 0.1 * r["cell"] * row.get("area", 0.0)
            if off > allowed:
                out.append(("warn", "volume",
                            f"{mode}: volume off by {off:.3g} mm^3 "
                            f"({100 * off / r['volume_exact']:.2f}%), over "
                            f"0.1 cell x area"))
    return out


def _thin_text(m):
    return " and ".join(
        f"{kind} thinner than a cell on {m[kind]} edges"
        for kind in ("walls", "gaps") if m[kind])


def _status(checks):
    levels = {lvl for lvl, _, _ in checks}
    return "fail" if "fail" in levels else (
        "warn" if "warn" in levels else "pass")


def _slug(s):
    return "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in s)


# ---------------------------------------------------------------------------
# The parent


def worker_main(name, tier, out, reference, identity):
    out = Path(out)
    try:
        record = run_instance(name, tier, out, reference, identity)
    except Exception:
        record = {"schema": SCHEMA, "name": name, "status": "error",
                  "error": traceback.format_exc()}
    (out / "results").mkdir(parents=True, exist_ok=True)
    (out / "results" / f"{_slug(name)}.json").write_text(
        json.dumps(record, indent=1, default=_json_default))
    return 0


def _json_default(x):
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, tuple):
        return list(x)
    raise TypeError(type(x))


def run_all(names, tier, out, jobs, timeout, reference, identity,
            progress=print):
    out = Path(out)
    (out / "results").mkdir(parents=True, exist_ok=True)
    here = Path(__file__).resolve().parent
    env = dict(os.environ)
    # One thread each for numpy's BLAS: the workers are the parallelism.
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
        env.setdefault(var, "1")
    records = {}
    done = [0]

    def one(name):
        cmd = [sys.executable, str(here), "--worker", name, "--tier", tier,
               "--out", str(out)]
        if not reference:
            cmd.append("--no-reference")
        if not identity:
            cmd.append("--no-identity")
        start = time.perf_counter()
        path = out / "results" / f"{_slug(name)}.json"
        if path.exists():
            path.unlink()
        try:
            proc = subprocess.run(cmd, env=env, capture_output=True,
                                  text=True, timeout=timeout)
            if path.exists():
                rec = json.loads(path.read_text())
            else:
                rec = {"name": name, "status": "error",
                       "error": (proc.stderr or proc.stdout)[-4000:]}
        except subprocess.TimeoutExpired:
            rec = {"name": name, "status": "timeout",
                   "error": f"no result after {timeout} s"}
        rec.setdefault("seconds", time.perf_counter() - start)
        records[name] = rec
        done[0] += 1
        fails = [m for lvl, _, m in rec.get("checks", []) if lvl == "fail"]
        progress(f"[{done[0]:3d}/{len(names)}] {rec['status']:7s} "
                 f"{name:34s} {rec['seconds']:7.1f}s"
                 + (f"  {fails[0]}" if fails else ""))
        return rec

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(one, names))
    return [records[n] for n in names]
