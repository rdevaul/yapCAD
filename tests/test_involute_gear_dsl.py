"""The source copied into a gear package must reproduce its geometry."""

import subprocess
import sys
from pathlib import Path

import pytest

from examples.involute_gear_package.involute_gear import (
    generate_involute_profile,
    generate_involute_spur,
)
from yapcad.dsl import compile_and_run
from yapcad.dsl.types import REGION2D, SOLID
from yapcad.geom import line, point


SOURCE = (Path(__file__).resolve().parents[1] / "examples" /
          "involute_gear_package" / "src" / "involute_gear.dsl")


def test_gear_source_checks():
    subprocess.run([sys.executable, "-m", "yapcad.dsl", "check", str(SOURCE)],
                   check=True)


@pytest.mark.parametrize("params,width", [
    ({"teeth": 18, "module_mm": 2.0}, 8.0),
    ({"teeth": 6, "module_mm": 0.2, "pressure_angle_deg": 14.5}, 1.0),
    ({"teeth": 22, "module_mm": 0.2, "pressure_angle_deg": 27.57}, 1.0),
    ({"teeth": 22, "module_mm": 0.2, "pressure_angle_deg": 27.58}, 1.0),
])
def test_gear_source_matches_package(params, width):
    source = SOURCE.read_text()
    profile = compile_and_run(source, "INVOLUTE_SPUR2D", params)
    assert profile.success, profile.error_message
    assert profile.emit_result.type == REGION2D
    points = [point(x, y) for x, y in generate_involute_profile(**params)]
    assert profile.geometry == [line(a, b) for a, b in zip(points, points[1:])]

    solid_params = dict(params, face_width_mm=width)
    gear = compile_and_run(source, "INVOLUTE_SPUR", solid_params)
    assert gear.success, gear.error_message
    assert gear.emit_result.type == SOLID
    assert gear.metadata["derived2d"] == profile.geometry
    _, expected = generate_involute_spur(**solid_params)
    # Compare the full mesh, excluding optional OpenCASCADE handles.
    assert gear.geometry[1] == expected[1]


@pytest.mark.parametrize("teeth,module_mm", [(5, 2.0), (18, 0.0)])
def test_gear_source_rejects_invalid_profile(teeth, module_mm):
    params = {"teeth": teeth, "module_mm": module_mm}
    for command in ("INVOLUTE_SPUR2D", "INVOLUTE_SPUR"):
        if command == "INVOLUTE_SPUR":
            params["face_width_mm"] = 8.0
        result = compile_and_run(SOURCE.read_text(), command, params)
        assert not result.success
        assert result.require_failures


@pytest.mark.parametrize("command", ["PROFILE", "GEAR"])
def test_imported_gear_enforces_profile_constraints(tmp_path, command):
    (tmp_path / SOURCE.name).write_text(SOURCE.read_text())
    caller = """module caller
use involute_gear

command PROFILE(teeth: int, module_mm: float) -> region2d:
    emit INVOLUTE_SPUR2D(teeth, module_mm)

command GEAR(teeth: int, module_mm: float) -> solid:
    emit INVOLUTE_SPUR(teeth, module_mm, 1.0)
"""

    def run(teeth, module_mm):
        params = {"teeth": teeth, "module_mm": module_mm}
        return compile_and_run(caller, command, params,
                               source_path=str(tmp_path / "caller.dsl"))

    valid = run(6, 0.2)
    assert valid.success, valid.error_message
    assert not run(5, 0.2).success
    assert not run(6, 0.0).success
