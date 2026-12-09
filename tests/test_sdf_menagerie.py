"""The SDF mesher menagerie, as pytest: not a routine test.

Skipped unless asked for; it meshes every case of the quick tier, which
takes minutes.  The usual way to run the menagerie is its own runner,
which runs in parallel and writes a report with thumbnails and an
interactive viewer::

    python tools/sdf_menagerie

This wrapper asserts the hard checks only (no "fail" check), for CI or a
pre-merge run::

    YAPCAD_MENAGERIE=1 pytest -m menagerie tests/test_sdf_menagerie.py
"""

import os
import sys
from pathlib import Path

import pytest

# Skip the whole module, before importing the menagerie: collecting it
# builds every case, and the menagerie needs scipy, which yapCAD does not.
if not os.environ.get("YAPCAD_MENAGERIE"):
    pytest.skip("set YAPCAD_MENAGERIE=1 to run the menagerie",
                allow_module_level=True)
pytest.importorskip("scipy", reason="the menagerie needs scipy")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

from sdf_menagerie import cases, runner  # noqa: E402

pytestmark = pytest.mark.menagerie


def test_every_case_builds():
    for c in cases.CASES:
        assert c.build().bounds is not None, c.name


def test_the_voxel_oracle_knows_the_menger_sponge():
    # Level 1 is a cube with three crossing square tunnels: genus 5.
    assert cases.voxel_topology(cases._menger_cubes(1)).genus == 5
    # Two cubes sharing only an edge are not a manifold.
    assert cases.voxel_topology([(0, 0, 0), (1, 1, 0)]) is None


@pytest.mark.parametrize("name", [i.name for i in cases.instances("quick")])
def test_no_hard_failures(name, tmp_path):
    record = runner.run_instance(name, "quick", tmp_path)
    fails = [m for level, _, m in record["checks"] if level == "fail"]
    assert not fails, fails
