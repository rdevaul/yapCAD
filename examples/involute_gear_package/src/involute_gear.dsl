module involute_gear

# Match the package builder's straight tooth roots and sampling. The
# involute_gear builtin uses spline roots and only produces a solid.
native python {
    from yapcad.contrib.figgear import make_gear_figure
    from yapcad.geom3d import poly2surfaceXY
    from yapcad.geom3d_util import extrude

    def gear_points(teeth, module_mm, pressure_angle_deg):
        # A failed require is recorded but does not stop the command.
        if teeth < 6:
            raise ValueError("teeth must be >= 6 for a usable spur gear")
        points, _ = make_gear_figure(
            m=module_mm, z=teeth, alpha_deg=pressure_angle_deg,
            bottom_type="line", involute_step=max(module_mm / 12, 0.05),
        )
        area2 = sum(x * v - u * y for (x, y), (u, v) in zip(points, points[1:]))
        if area2 < 0:
            points.reverse()
        return points[:-1]  # polygon closes the loop

    def extrude_gear(profile, face_width_mm):
        # Close explicitly so poly2surfaceXY removes the duplicate, even
        # when the last distinct vertex is within tolerance of the first.
        outline = [edge[0] for edge in profile] + [profile[-1][1]]
        surface, _ = poly2surfaceXY(outline)
        gear = extrude(surface, face_width_mm)
        gear[3] = []  # omit the embedded construction history
        return gear
} exports {
    fn gear_points(teeth: int, module_mm: float, pressure_angle_deg: float) -> list<point>;
    fn extrude_gear(profile: region2d, face_width_mm: float) -> solid;
}

command INVOLUTE_SPUR2D(
    teeth: int,
    module_mm: float,
    pressure_angle_deg: float = 20.0
) -> region2d:
    require teeth >= 6
    require module_mm > 0.0

    emit polygon(gear_points(teeth, module_mm, pressure_angle_deg)), layer="gear-profile"

command INVOLUTE_SPUR(
    teeth: int,
    module_mm: float,
    face_width_mm: float,
    pressure_angle_deg: float = 20.0
) -> solid:
    require teeth >= 6
    require module_mm > 0.0

    profile: region2d = INVOLUTE_SPUR2D(teeth, module_mm, pressure_angle_deg)
    blank: solid = extrude_gear(profile, face_width_mm)
    emit blank, layer="gear", derived2d=profile, metadata={"description": "Involute spur gear"}
