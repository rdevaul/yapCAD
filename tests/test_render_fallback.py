"""The wgpu backend falls back, part by part, for a field it cannot run.

The GPU runs the tape, and a node kind with no tape emitter -- a gear --
cannot run there.  A render or section asked for ``wgpu`` evaluates such a
part on the CPU instead, and warns once per kind.  CI has no GPU, so the GPU
march is stood in for here: the stand-in refuses what the real one refuses
(anything :func:`yapcad.sdf.tape.compiled` cannot flatten) and traces the
rest on the CPU.
"""

import importlib
import warnings

import numpy as np
import pytest

from yapcad import sdf
from yapcad.render import api
from yapcad.render.camera import Camera
from yapcad.sdf import tape, tape_wgpu
from yapcad.sdf.evaluate import normal, resolve_backend
from yapcad.sdf.node import SdfError
from yapcad.sdf.tape import TapeUnsupported

# The package re-exports functions named like these modules, so reach the
# modules themselves.
trace = importlib.import_module("yapcad.render.trace")
section_module = importlib.import_module("yapcad.render.sections")

GEAR = sdf.spur_gear(20, 1.5, 8.0)
BLOCK = sdf.subtract(sdf.box([30, 30, 10]), sdf.cylinder(4, 20))
PLACED_GEAR = sdf.translate(GEAR, [40, 0, 0])
SCENE = {"block": BLOCK, "gear": PLACED_GEAR}


@pytest.fixture
def fake_gpu(monkeypatch):
    """Stand in for the GPU: refuse an untapeable field as the real march
    does, trace anything else on the CPU, and record what it was given."""
    seen = []

    def march_gpu(node, origins, dirs, bounds, far, tol, max_steps=256,
                  epsilon=None):
        tape.compiled(node)  # raises TapeUnsupported, as the real one does
        seen.append(node)
        depth, stats = trace.march(node, origins, dirs, bounds, far, tol,
                                   max_steps=max_steps, backend="numpy")
        normals = np.zeros((depth.size, 3))
        hit = np.isfinite(depth)
        if hit.any():
            points = origins[hit] + depth[hit, None] * dirs[hit]
            normals[hit] = normal(node, points, backend="numpy")
        stats["backend"] = "wgpu"
        stats["hits"] = int(hit.sum())
        return depth, normals, stats

    def run(flat, points):
        raise AssertionError("the GPU should not be reached for this field")

    monkeypatch.setattr(trace, "march_gpu", march_gpu)
    monkeypatch.setattr(tape_wgpu, "run", run)
    monkeypatch.setattr(trace, "_FALLBACK_WARNED", set())
    return seen


def fallback_warnings(caught):
    return [w for w in caught if "no tape emitter" in str(w.message)]


def camera():
    scene = sdf.union(BLOCK, PLACED_GEAR)
    return Camera.fit(scene.bounds, "iso", pixels=(48, 36))


class TestRender:

    def test_a_gear_part_falls_back_and_the_rest_stays_on_the_gpu(
            self, fake_gpu):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            gbuf = api.render(SCENE, camera(), backend="wgpu")
        assert fake_gpu == [BLOCK]
        # Both parts made it into the image.
        assert set(np.unique(gbuf.part[gbuf.part >= 0])) == {0, 1}
        found = fallback_warnings(caught)
        assert len(found) == 1
        assert issubclass(found[0].category, RuntimeWarning)
        message = str(found[0].message)
        assert "spur_gear" in message
        fallback = resolve_backend(GEAR, "auto")
        assert f"with the {fallback} backend" in message

    def test_the_image_matches_the_cpu_render(self, fake_gpu):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gpu = api.image(SCENE, pixels=(48, 36), backend="wgpu",
                            annotate=False)
        cpu = api.image(SCENE, pixels=(48, 36), backend="numpy",
                        annotate=False)
        assert gpu.shape == cpu.shape == (36, 48, 3)
        assert np.mean(np.any(gpu != cpu, axis=-1)) < 0.02

    def test_it_warns_once_per_kind(self, fake_gpu):
        gears = {f"gear {i}": sdf.translate(GEAR, [40 * i, 0, 0])
                 for i in range(1, 4)}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            api.render(gears, camera(), backend="wgpu")
            api.render(gears, camera(), backend="wgpu")
        assert len(fallback_warnings(caught)) == 1

    def test_other_errors_are_not_swallowed(self, monkeypatch):
        def broken(*args, **kwargs):
            raise SdfError("the wgpu backend found no usable GPU")
        monkeypatch.setattr(trace, "march_gpu", broken)
        with pytest.raises(SdfError, match="no usable GPU"):
            api.render(BLOCK, camera(), backend="wgpu")

    def test_other_backends_still_refuse_by_name(self):
        if not tape.numba_available():
            pytest.skip("numba is not installed")
        with pytest.raises(TapeUnsupported):
            trace.render_part(GEAR, camera(), backend="numba")


class TestSection:

    def test_a_section_with_a_gear_falls_back_as_a_whole(self, fake_gpu):
        scene = sdf.union(BLOCK, PLACED_GEAR)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            img = api.section_view(scene, axis="z", pixels=(48, 36),
                                   backend="wgpu", annotate=False)
        expected = api.section_view(scene, axis="z", pixels=(48, 36),
                                    backend="numpy", annotate=False)
        assert np.array_equal(img, expected)
        found = fallback_warnings(caught)
        assert len(found) == 1
        assert "spur_gear" in str(found[0].message)
        assert "the section" in str(found[0].message)

    def test_a_section_that_fails_otherwise_still_raises(self, monkeypatch):
        def broken(node, points, backend="numpy"):
            raise SdfError("the wgpu backend found no usable GPU")
        monkeypatch.setattr(section_module, "evaluate", broken)
        with pytest.raises(SdfError, match="no usable GPU"):
            section_module.section(BLOCK, backend="wgpu")
