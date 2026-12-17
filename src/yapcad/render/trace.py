"""Sphere tracing a field, in numpy, headlessly.

This is the same step rule the rest of :mod:`yapcad.sdf` is built on.  Because
hard CSG produces a conservative *lower* bound on the true distance rather
than an exact one, a march that advances by ``|f| / L`` can never step through
a surface: ``exact=False`` costs iterations, never correctness.  That is why a
tree of boxes and subtractions can be ray-marched at all.

Two things carry the performance, and both are here:

* **Ray/box clipping.** Rays start at the field's bounding box rather than at
  the eye, and a ray that misses the box is never marched.
* **Live-ray compaction.** Each iteration evaluates only the rays still in
  flight.  Rays finish at wildly different times -- a silhouette ray takes far
  longer than one that lands on a flat face -- so without compaction every
  iteration pays for the slowest ray in the frame.

On a 105-node part at 512x512 the two together were worth 43x -- 1.8 s
against 79 s -- of which compaction is 37x and clipping 2.9x.  What they do
*not* fix is the cost of walking a large tree per evaluation, which is why
assemblies are rendered one part at a time and composited: see
:mod:`yapcad.render.buffers`.
"""

import math
import os
import warnings

import numpy as np

from yapcad.sdf.evaluate import (
    AUTO_BACKEND,
    WGPU_BACKEND,
    evaluate,
    normal,
    resolve_backend,
)
from yapcad.sdf.tape import TapeUnsupported

#: The backend a render evaluates fields with.  ``"auto"`` uses the compiled
#: tape (:mod:`yapcad.sdf.tape`) when numba is installed and the part's tree
#: can be flattened, and numpy otherwise; ``YAPCAD_RENDER_BACKEND`` overrides
#: it with ``numpy``, ``numba`` or ``auto``.  A preview is the one place the
#: compiled backend is the default: it agrees with numpy to rounding, which
#: an image cannot show, and it is not used for meshes.
DEFAULT_BACKEND = (os.environ.get("YAPCAD_RENDER_BACKEND", "").strip().lower()
                   or "auto")

from yapcad.render.buffers import PartBuffer

#: Rays evaluated per call.  Bounds peak memory on a large frame without
#: measurably slowing a small one.
DEFAULT_CHUNK = 1 << 18

#: Hit tolerance as a fraction of a pixel.  Below about a quarter of a pixel
#: the extra iterations buy nothing a viewer can see.
TOLERANCE_FRACTION = 0.45


#: Node kinds the wgpu fallback has already warned about, so a scene with
#: many gears says so once rather than once per gear.
_FALLBACK_WARNED = set()


def gpu_fallback(node, error, what="the field"):
    """The backend to use for ``node`` after the wgpu backend raised
    ``error`` (a :class:`~yapcad.sdf.tape.TapeUnsupported`).

    The GPU runs the same tape as numba, so a kind with no tape emitter
    falls back to whatever ``"auto"`` resolves to -- numba where the tape
    can be built, numpy where it cannot.  Warns once per node kind, naming
    the kind and the backend used instead.
    """
    fallback = resolve_backend(node, AUTO_BACKEND)
    fresh = [k for k in error.kinds if k not in _FALLBACK_WARNED]
    if fresh:
        _FALLBACK_WARNED.update(fresh)
        warnings.warn(
            f"the wgpu backend has no tape emitter for node kind"
            f"{'s' if len(fresh) > 1 else ''} {', '.join(fresh)}; "
            f"evaluating {what} with the {fallback} backend instead",
            RuntimeWarning, stacklevel=3)
    return AUTO_BACKEND


def slab(origins, dirs, bounds):
    """Ray/box intersection parameters, one pair per ray.

    :return: ``(enter, exit)``; a ray misses the box where
        ``enter >= exit``.  Handles axis-parallel rays and infinite bounds,
        both of which a naive division turns into ``nan``.
    """
    lo = np.asarray(bounds[0], dtype=float)
    hi = np.asarray(bounds[1], dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = 1.0 / dirs
        ta = (lo - origins) * inv
        tb = (hi - origins) * inv
    near = np.minimum(ta, tb)
    far = np.maximum(ta, tb)
    flat = dirs == 0.0
    if flat.any():
        # A ray with no component along an axis is either inside that slab
        # for its whole length or outside it for all of it.  The override has
        # to land after the min/max, or an empty slab comes back inverted and
        # the box swallows every ray.
        inside = (origins >= lo) & (origins <= hi)
        near = np.where(flat, np.where(inside, -np.inf, np.inf), near)
        far = np.where(flat, np.where(inside, np.inf, -np.inf), far)
    return np.maximum(near.max(axis=1), 0.0), far.min(axis=1)


def _chunked(fn, points, chunk):
    if points.shape[0] <= chunk:
        return fn(points)
    return np.concatenate([fn(points[i:i + chunk])
                           for i in range(0, points.shape[0], chunk)])


def _lipschitz(node):
    """The constant a march divides by, with a warning and 1 for a field
    that does not report a usable one."""
    lipschitz = float(node.lipschitz)
    if not math.isfinite(lipschitz) or lipschitz <= 0.0:
        warnings.warn(
            f"field reports a Lipschitz constant of {node.lipschitz}; "
            "marching with L = 1, which may step through thin features",
            RuntimeWarning, stacklevel=4)
        lipschitz = 1.0
    return lipschitz


def march_gpu(node, origins, dirs, bounds, far, tol, max_steps=256,
              epsilon=None):
    """March every ray on the GPU and return ``(depth, normals, stats)``.

    The whole march -- every step of every ray, and the normal where it
    lands -- is one dispatch per :data:`yapcad.sdf.tape_wgpu.MARCH_RAYS`
    rays, where :func:`march` goes back to the backend once per step with
    the rays still in flight.  With the field itself on the GPU those round
    trips were most of a frame.

    Rays are clipped to the box here, in double precision, and handed over
    as the point where each enters it and how far it may go, so the GPU's
    single precision is spent on the part and not on the distance from the
    camera.  The rule for a step, a hit and a miss is :func:`march`'s.
    """
    from yapcad.sdf import tape, tape_wgpu
    from yapcad.sdf.evaluate import _SINGLE_PRECISION_STEP, _default_epsilon
    lipschitz = _lipschitz(node)
    enter, leave = slab(origins, dirs, bounds)
    leave = np.minimum(leave, float(far))
    live = np.nonzero(enter < leave)[0]
    depth = np.full(origins.shape[0], np.inf)
    normals = np.zeros((origins.shape[0], 3))
    step = (_SINGLE_PRECISION_STEP * _default_epsilon(node)
            if epsilon is None else float(epsilon))
    starts = origins[live] + enter[live, None] * dirs[live]
    travelled, hit_normals, steps, unconverged = tape_wgpu.march(
        tape.compiled(node), starts, dirs[live], leave[live] - enter[live],
        tol, lipschitz, max_steps, step)
    depth[live] = enter[live] + travelled
    normals[live] = hit_normals
    hits = int(np.isfinite(travelled).sum())
    stats = {"backend": "wgpu",
             "rays": int(origins.shape[0]),
             "clipped": int(origins.shape[0] - live.size),
             "steps": int(steps.max()) if steps.size else 0,
             # The marching steps, and six more for each hit's normal.
             "evaluations": int(steps.sum()) + 6 * hits,
             "unconverged": int(unconverged.sum()),
             "tolerance": float(tol),
             "hits": hits}
    return depth, normals, stats


def march(node, origins, dirs, bounds, far, tol, max_steps=256,
          backend=DEFAULT_BACKEND, chunk=DEFAULT_CHUNK):
    """March every ray and return ``(depth, stats)``.

    ``depth`` is ``inf`` where the ray missed.  ``stats`` reports the
    iterations used, the rays that ran out of iterations while still inside
    the box, and the evaluations spent -- the last being the number to watch
    when a render feels slow.
    """
    lipschitz = _lipschitz(node)

    enter, leave = slab(origins, dirs, bounds)
    leave = np.minimum(leave, float(far))
    depth = np.full(origins.shape[0], np.inf)
    t = enter.copy()
    live = np.nonzero(enter < leave)[0]
    min_step = 0.5 * tol
    evaluations = 0
    used = 0
    while used < max_steps and live.size:
        used += 1
        points = origins[live] + t[live, None] * dirs[live]
        values = _chunked(lambda p: evaluate(node, p, backend=backend),
                          points, chunk)
        evaluations += values.size
        hit = np.abs(values) < tol
        if hit.any():
            depth[live[hit]] = t[live[hit]]
        t[live] += np.maximum(np.abs(values) / lipschitz, min_step)
        live = live[~hit & (t[live] < leave[live])]
    stats = {"backend": resolve_backend(node, backend),
             "rays": int(origins.shape[0]),
             "clipped": int(origins.shape[0] - int((enter < leave).sum())),
             "steps": int(used),
             "evaluations": int(evaluations),
             "unconverged": int(live.size),
             "tolerance": float(tol)}
    return depth, stats


def render_part(node, camera, name="", group="", tol=None, max_steps=256,
                backend=DEFAULT_BACKEND, chunk=DEFAULT_CHUNK, bounds=None,
                epsilon=None, rays=None):
    """Fill a :class:`~yapcad.render.buffers.PartBuffer` from a field.

    This is the backend side of the contract in
    :mod:`yapcad.render.buffers`: one part in, one depth-and-normal buffer
    out, no knowledge of what else is in the scene.

    :param node: the field to trace.
    :param camera: the shared :class:`~yapcad.render.camera.Camera`.
    :param bounds: clip box; defaults to the field's own bounds, falling back
        to the camera's reach for an unbounded field.
    :param tol: hit tolerance in millimetres; defaults to a fraction of a
        pixel.
    :param epsilon: finite-difference step for the normals; defaults to
        :mod:`yapcad.sdf`'s own choice for the tree.
    :param rays: ``camera.rays()``, if the caller already has them.  Every
        part of a scene is traced with the same rays, and building them is
        a visible share of a many-part frame once the fields are fast.
    """
    origins, dirs = camera.rays() if rays is None else rays
    box = node.bounds if bounds is None else bounds
    lo = np.asarray(box[0], dtype=float)
    hi = np.asarray(box[1], dtype=float)
    if not (np.all(np.isfinite(lo)) and np.all(np.isfinite(hi))):
        # An unbounded field still has to stop somewhere: fall back to the
        # region the camera can see at all.
        reach = camera.far
        centre = np.asarray(camera.target, dtype=float)
        lo = np.where(np.isfinite(lo), lo, centre - reach)
        hi = np.where(np.isfinite(hi), hi, centre + reach)
    tolerance = TOLERANCE_FRACTION * camera.mm_per_px if tol is None \
        else float(tol)
    gpu = None
    if resolve_backend(node, backend) == WGPU_BACKEND:
        try:
            gpu = march_gpu(node, origins, dirs, (lo, hi), camera.far,
                            tolerance, max_steps=max_steps, epsilon=epsilon)
        except TapeUnsupported as exc:
            # One part the GPU cannot run should not cost the whole scene:
            # trace this part on the CPU and carry on.
            backend = gpu_fallback(node, exc, name or "the field")
    if gpu is not None:
        depth, normals, stats = gpu
    else:
        depth, stats = march(node, origins, dirs, (lo, hi), camera.far,
                             tolerance, max_steps=max_steps, backend=backend,
                             chunk=chunk)
        normals = np.zeros((depth.size, 3))
        index = np.nonzero(np.isfinite(depth))[0]
        if index.size:
            points = origins[index] + depth[index, None] * dirs[index]
            normals[index] = _chunked(
                lambda p: normal(node, p, eps=epsilon, backend=backend),
                points, chunk)
        stats["hits"] = int(index.size)

    if stats["unconverged"] > 0.01 * stats["rays"]:
        warnings.warn(
            f"{stats['unconverged']} of {stats['rays']} rays did not converge "
            f"in {max_steps} steps while rendering {name or 'the field'}; the "
            "image may have holes along grazing surfaces. Raise max_steps, or "
            "tol if the field is not Lipschitz-tight.",
            RuntimeWarning, stacklevel=2)

    height, width = camera.height, camera.width
    return PartBuffer(depth=depth.reshape(height, width),
                      normal=normals.reshape(height, width, 3),
                      name=name, group=group, stats=stats)
