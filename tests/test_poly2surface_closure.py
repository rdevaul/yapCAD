"""Caps made by poly2surfaceXY share every edge with the extruded walls."""
import math

import pytest

from examples.involute_gear_package.involute_gear import generate_involute_spur
from yapcad.geom import epsilon, point
from yapcad.geom3d import issolidclosed, poly2surfaceXY
from yapcad.geom3d_util import extrude


def _ring(count, radius):
    return [point(radius * math.cos(2 * math.pi * i / count),
                  radius * math.sin(2 * math.pi * i / count))
            for i in range(count)]


def test_small_polygon_keeps_all_its_triangles():
    # Every triangle here is far below the old absolute area cut-off.
    surface, _ = poly2surfaceXY(_ring(24, 0.01))
    assert len(surface[3]) == 22
    assert issolidclosed(extrude(surface, 0.01))


def test_boundary_drops_the_points_the_triangulator_merges():
    ring = _ring(12, 1.0)
    doubled = []
    for p in ring:
        doubled.append(p)
        doubled.append(point(p[0] + epsilon / 2, p[1]))
    surface, _ = poly2surfaceXY(doubled + [doubled[0]])
    assert len(surface[4]) == 12
    assert len(surface[3]) == 10
    assert issolidclosed(extrude(surface, 1.0))


@pytest.mark.parametrize("teeth,module_mm,pressure_angle_deg", [
    (40, 0.1, 20.0),    # small triangles
    (12, 0.02, 20.0),
    (22, 0.2, 27.5),
    (22, 0.2, 27.58),   # base circle meets root circle: near-duplicate points
])
def test_small_gears_are_closed(teeth, module_mm, pressure_angle_deg):
    _, gear = generate_involute_spur(teeth, module_mm, 1.0, pressure_angle_deg)
    assert issolidclosed(gear)
