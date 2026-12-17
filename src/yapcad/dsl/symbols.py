"""
Symbol table management for the yapCAD DSL type checker.

Provides scoped symbol tables for tracking variable definitions,
function signatures, and type information during type checking.
"""

from dataclasses import dataclass, field
from typing import Optional, Dict, List, Callable, Any, Tuple, FrozenSet
from enum import Enum, auto

from .types import (
    Type, FunctionType, ListType, ERROR, UNKNOWN,
    INT, FLOAT, BOOL, STRING,
    POINT, POINT2D, POINT3D, VECTOR, VECTOR2D, VECTOR3D, TRANSFORM,
    LINE_SEGMENT, ARC, CIRCLE, ELLIPSE, PARABOLA, HYPERBOLA,
    CATMULLROM, NURBS, BEZIER,
    PATH2D, PATH3D, REGION2D,
    SURFACE, SOLID, DICT, ASSEMBLY, EDGE,
    make_list_type, make_optional_type,
)
from .tokens import SourceSpan


class SymbolKind(Enum):
    """The kind of symbol being tracked."""
    VARIABLE = auto()
    PARAMETER = auto()
    FUNCTION = auto()
    COMMAND = auto()
    MODULE = auto()


@dataclass
class Symbol:
    """A symbol in the symbol table."""
    name: str
    kind: SymbolKind
    type: Type
    span: Optional[SourceSpan] = None  # Where it was defined
    is_mutable: bool = False
    has_python_block: bool = False  # Commands with Python blocks


@dataclass
class FunctionSignature:
    """Type signature for a function or built-in."""
    name: str
    params: List[Tuple[str, Type, Optional[Any]]]  # (name, type, default)
    return_type: Type
    is_method: bool = False  # True for methods like curve.at()
    is_variadic: bool = False  # True for functions that accept list<T> as well
    literal_values: Dict[str, FrozenSet[Any]] = field(default_factory=dict)


@dataclass
class Scope:
    """A single scope in the scope stack."""
    symbols: Dict[str, Symbol] = field(default_factory=dict)
    parent: Optional["Scope"] = None
    name: str = ""  # For debugging: "command MAKE_GEAR", "for loop", etc.

    def define(self, symbol: Symbol) -> None:
        """Define a symbol in this scope."""
        self.symbols[symbol.name] = symbol

    def lookup_local(self, name: str) -> Optional[Symbol]:
        """Look up a symbol in this scope only."""
        return self.symbols.get(name)

    def lookup(self, name: str) -> Optional[Symbol]:
        """Look up a symbol in this scope or any parent scope."""
        symbol = self.symbols.get(name)
        if symbol is not None:
            return symbol
        if self.parent is not None:
            return self.parent.lookup(name)
        return None


class SymbolTable:
    """
    Manages scopes and symbol definitions for type checking.

    Provides:
    - Nested scope management (push/pop)
    - Symbol definition and lookup
    - Built-in function registry
    """

    def __init__(self):
        # Global scope contains built-in functions and types
        self._global_scope = Scope(name="global")
        self._current_scope = self._global_scope

        # Built-in function signatures
        self._builtins: Dict[str, FunctionSignature] = {}

        # Initialize built-ins
        self._init_builtins()

    def _init_builtins(self) -> None:
        """Initialize built-in function signatures."""
        # Tier 1: Point and Vector constructors
        self._register_builtin("point", [
            ("x", FLOAT, None),
            ("y", FLOAT, None),
            ("z", FLOAT, "optional"),  # Optional - presence determines 2D/3D, default 0.0
        ], POINT)

        # Convenience constructor for 2D points (z=0)
        self._register_builtin("point2d", [
            ("x", FLOAT, None),
            ("y", FLOAT, None),
        ], POINT2D)

        self._register_builtin("vector", [
            ("dx", FLOAT, None),
            ("dy", FLOAT, None),
            ("dz", FLOAT, None),
        ], VECTOR)

        # Convenience constructor for 2D vectors (dz=0)
        self._register_builtin("vector2d", [
            ("dx", FLOAT, None),
            ("dy", FLOAT, None),
        ], VECTOR2D)

        # Solid transformation functions (translate, rotate, scale solids directly)
        self._register_builtin("translate", [
            ("s", SOLID, None),
            ("x", FLOAT, None),
            ("y", FLOAT, None),
            ("z", FLOAT, None),
        ], SOLID)
        self._register_builtin("rotate", [
            ("s", SOLID, None),
            ("x", FLOAT, None),
            ("y", FLOAT, None),
            ("z", FLOAT, None),
        ], SOLID)
        self._register_builtin("scale", [
            ("s", SOLID, None),
            ("x", FLOAT, None),
            ("y", FLOAT, None),
            ("z", FLOAT, None),
        ], SOLID)

        # Transform constructors (for advanced use - create transform matrices)
        self._register_builtin("translate_xform", [("v", VECTOR, None)], TRANSFORM)
        self._register_builtin("rotate_xform", [
            ("axis", VECTOR3D, None),
            ("angle", FLOAT, None),
        ], TRANSFORM)
        self._register_builtin("rotate_2d", [("angle", FLOAT, None)], TRANSFORM)
        self._register_builtin("scale_xform", [("factors", VECTOR, None)], TRANSFORM)
        self._register_builtin("scale_uniform", [("factor", FLOAT, None)], TRANSFORM)
        self._register_builtin("mirror", [("s", SOLID, None), ("plane_normal", VECTOR3D, None)], SOLID)
        self._register_builtin("mirror_2d", [("axis", VECTOR2D, None)], TRANSFORM)
        self._register_builtin("mirror_y", [], TRANSFORM)  # Convenience
        self._register_builtin("identity_transform", [], TRANSFORM)

        # Tier 2: Curve constructors
        self._register_builtin("line", [
            ("start", POINT, None),
            ("end", POINT, None),
        ], LINE_SEGMENT)

        self._register_builtin("arc", [
            ("center", POINT, None),
            ("radius", FLOAT, None),
            ("start_angle", FLOAT, None),
            ("end_angle", FLOAT, None),
        ], ARC)

        self._register_builtin("circle", [
            ("center", POINT, None),
            ("radius", FLOAT, None),
        ], CIRCLE)

        self._register_builtin("ellipse", [
            ("center", POINT, None),
            ("semi_major", FLOAT, None),
            ("semi_minor", FLOAT, None),
            ("rotation", FLOAT, "optional"),
            ("start", FLOAT, "optional"),
            ("end", FLOAT, "optional"),
        ], ELLIPSE)

        self._register_builtin("bezier", [
            ("control_points", make_list_type(POINT), None),
        ], BEZIER)

        self._register_builtin("catmullrom", [
            ("points", make_list_type(POINT), None),
            ("closed", BOOL, "optional"),  # default false
            ("alpha", FLOAT, "optional"),  # default 0.5
        ], CATMULLROM)

        self._register_builtin("nurbs", [
            ("points", make_list_type(POINT), None),
            ("weights", make_list_type(FLOAT), "optional"),  # default all 1.0
            ("degree", INT, "optional"),  # default 3
        ], NURBS)

        # Curve sampling functions
        self._register_builtin("sample_curve", [
            ("curve", UNKNOWN, None),  # Any curve type
            ("t", FLOAT, None),
        ], POINT)

        self._register_builtin("sample_curve_n", [
            ("curve", UNKNOWN, None),
            ("n", INT, None),
        ], make_list_type(POINT))

        self._register_builtin("curve_length", [
            ("curve", UNKNOWN, None),
        ], FLOAT)

        # Tier 3: Path/Region operations
        # Path3D constructors for sweep operations (variadic)
        self._register_builtin("make_path3d", [
            ("segment", PATH3D, None),
        ], PATH3D, is_variadic=True)

        self._register_builtin("path3d_line", [
            ("start", POINT3D, None),
            ("end", POINT3D, None),
        ], PATH3D)

        self._register_builtin("path3d_arc", [
            ("center", POINT3D, None),
            ("start", POINT3D, None),
            ("end", POINT3D, None),
            ("normal", VECTOR3D, None),
        ], PATH3D)

        # Arc with auto-computed normal from geometry
        # flip=false: normal = (center->start) x (center->end), takes shorter arc
        # flip=true: negated normal, takes longer arc (opposite direction)
        self._register_builtin("path3d_arc_auto", [
            ("center", POINT3D, None),
            ("start", POINT3D, None),
            ("end", POINT3D, None),
            ("flip", BOOL, None),
        ], PATH3D)

        self._register_builtin("rectangle", [
            ("width", FLOAT, None),
            ("height", FLOAT, None),
            ("center", POINT2D, "optional"),
        ], REGION2D)

        self._register_builtin("regular_polygon", [
            ("n", INT, None),
            ("radius", FLOAT, None),
            ("center", POINT2D, "optional"),
        ], REGION2D)

        # Polygon from points
        self._register_builtin("polygon", [
            ("points", make_list_type(POINT), None),
        ], REGION2D)

        # Disk (filled circle as polygon)
        self._register_builtin("disk", [
            ("center", POINT, None),
            ("radius", FLOAT, None),
            ("segments", INT, "optional"),  # default 64
        ], REGION2D)

        # 2D Boolean operations
        self._register_builtin("union2d", [
            ("a", REGION2D, None),
            ("b", REGION2D, None),
        ], REGION2D)

        self._register_builtin("difference2d", [
            ("a", REGION2D, None),
            ("b", REGION2D, None),
        ], REGION2D)

        self._register_builtin("intersection2d", [
            ("a", REGION2D, None),
            ("b", REGION2D, None),
        ], REGION2D)

        # Phase 3: 2D boolean aggregation functions
        self._register_builtin("union2d_all", [
            ("regions", make_list_type(REGION2D), None),
        ], REGION2D)

        self._register_builtin("difference2d_all", [
            ("base", REGION2D, None),
            ("tools", make_list_type(REGION2D), None),
        ], REGION2D)

        self._register_builtin("intersection2d_all", [
            ("regions", make_list_type(REGION2D), None),
        ], REGION2D)

        # Path2D construction
        self._register_builtin("make_path2d", [
            ("curves", make_list_type(UNKNOWN), None),
        ], PATH2D)

        self._register_builtin("close_path", [
            ("path", PATH2D, None),
        ], REGION2D)

        # Region from spline
        self._register_builtin("region_from_spline", [
            ("spline", UNKNOWN, None),
            ("segments", INT, "optional"),
        ], REGION2D)

        # Tier 5: Solid operations
        self._register_builtin("extrude", [
            ("profile", REGION2D, None),
            ("height", FLOAT, None),
            ("direction", VECTOR3D, "optional"),
        ], SOLID)

        self._register_builtin("revolve", [
            ("profile", REGION2D, None),
            ("axis", VECTOR3D, None),
            ("angle", FLOAT, None),
        ], SOLID)

        self._register_builtin("sweep", [
            ("profile", REGION2D, None),
            ("spine", PATH3D, None),
        ], SOLID)

        self._register_builtin("sweep_hollow", [
            ("outer_profile", REGION2D, None),
            ("inner_profile", REGION2D, None),
            ("spine", PATH3D, None),
        ], SOLID)

        self._register_builtin("sweep_adaptive", [
            ("profile", REGION2D, None),
            ("spine", PATH3D, None),
            ("threshold", FLOAT, None),  # Angle in degrees
        ], SOLID)

        self._register_builtin("sweep_adaptive_hollow", [
            ("outer_profile", REGION2D, None),
            ("inner_profiles", REGION2D, None),  # Single region2d or list
            ("spine", PATH3D, None),
            ("threshold", FLOAT, None),
        ], SOLID)

        # Frenet frame variants - profile follows natural curvature
        self._register_builtin("sweep_adaptive_frenet", [
            ("profile", REGION2D, None),
            ("spine", PATH3D, None),
            ("threshold", FLOAT, None),
        ], SOLID)

        self._register_builtin("sweep_adaptive_hollow_frenet", [
            ("outer_profile", REGION2D, None),
            ("inner_profiles", REGION2D, None),
            ("spine", PATH3D, None),
            ("threshold", FLOAT, None),
        ], SOLID)

        self._register_builtin("loft", [
            ("profiles", make_list_type(REGION2D), None),
        ], SOLID)

        self._register_builtin("box", [
            ("width", FLOAT, None),
            ("depth", FLOAT, None),
            ("height", FLOAT, None),
        ], SOLID)

        self._register_builtin("cylinder", [
            ("radius", FLOAT, None),
            ("height", FLOAT, None),
        ], SOLID)

        self._register_builtin("sphere", [
            ("radius", FLOAT, None),
        ], SOLID)

        self._register_builtin("oblate_spheroid", [
            ("equatorial_diameter", FLOAT, None),
            ("oblateness", FLOAT, None),
        ], SOLID)

        self._register_builtin("cone", [
            ("radius1", FLOAT, None),
            ("radius2", FLOAT, None),
            ("height", FLOAT, None),
        ], SOLID)

        # Involute gear - creates a proper gear profile
        self._register_builtin("involute_gear", [
            ("teeth", INT, None),
            ("module_mm", FLOAT, None),
            ("pressure_angle", FLOAT, None),
            ("face_width", FLOAT, None),
        ], SOLID)

        # Straight bevel gear.  Spherical involute is the first supported
        # generator; octoid and Gleason are reserved public API values.
        self._register_builtin("straight_bevel_gear", [
            ("teeth", INT, None),
            ("mate_teeth", INT, None),
            ("outer_module_mm", FLOAT, None),
            ("face_width_mm", FLOAT, None),
            ("shaft_angle_deg", FLOAT, None),
            ("pressure_angle_deg", FLOAT, None),
            ("backlash_mm", FLOAT, None),
            ("bore_diameter_mm", FLOAT, None),
            ("generation_type", STRING, "optional"),
        ], SOLID, literal_values={
            "generation_type": frozenset({
                "spherical_involute", "octoid", "gleason",
            }),
        })

        self._register_builtin("miter_gear", [
            ("teeth", INT, None),
            ("outer_module_mm", FLOAT, None),
            ("face_width_mm", FLOAT, None),
            ("pressure_angle_deg", FLOAT, 20.0),
            ("backlash_mm", FLOAT, 0.0),
            ("bore_diameter_mm", FLOAT, 0.0),
            ("generation_type", STRING, "spherical_involute"),
        ], SOLID, literal_values={
            "generation_type": frozenset({
                "spherical_involute", "octoid", "gleason",
            }),
        })

        # Herringbone gear - double-helix gear with smooth tooth surfaces
        self._register_builtin("herringbone_gear", [
            ("teeth", INT, None),
            ("module_mm", FLOAT, None),
            ("face_width", FLOAT, None),
            ("helix_angle", FLOAT, None),
        ], SOLID)

        # Sun gear with integrated hub - optimized to avoid expensive boolean
        self._register_builtin("sun_gear_with_hub", [
            ("teeth", INT, None),
            ("module_mm", FLOAT, None),
            ("face_width", FLOAT, None),
            ("helix_angle", FLOAT, None),
            ("hub_diameter", FLOAT, None),
            ("hub_height", FLOAT, None),
            ("bolt_circle", FLOAT, None),
            ("num_bolts", INT, None),
            ("bolt_hole_diameter", FLOAT, None),
        ], SOLID)

        # Phase 2 geometry primitives
        self._register_builtin("dodecahedron", [
            ("diameter", FLOAT, None),
        ], SOLID)

        self._register_builtin("tube", [
            ("outer_diameter", FLOAT, None),
            ("wall_thickness", FLOAT, None),
            ("length", FLOAT, None),
        ], SOLID)

        self._register_builtin("conic_tube", [
            ("bottom_od", FLOAT, None),
            ("top_od", FLOAT, None),
            ("wall_thickness", FLOAT, None),
            ("length", FLOAT, None),
        ], SOLID)

        self._register_builtin("spherical_shell", [
            ("outer_diameter", FLOAT, None),
            ("wall_thickness", FLOAT, None),
        ], SOLID)

        self._register_builtin("helical_extrude", [
            ("profile", REGION2D, None),
            ("height", FLOAT, None),
            ("twist_angle", FLOAT, None),
        ], SOLID)

        # Phase 3 text support. text_solid is registered further down with
        # three parameters; registering it here as well had no effect, because
        # _register_builtin assigns into self._builtins and so the later
        # registration silently won. The runtime implemented four parameters
        # against this dead signature, which left text_solid unusable at
        # every arity until #91.

        self._register_builtin("engrave_text", [
            ("target", SOLID, None),
            ("text", STRING, None),
            ("position", VECTOR3D, None),
            ("normal", VECTOR3D, None),
            ("height", FLOAT, None),
            ("depth", FLOAT, None),
            ("spacing", FLOAT, None),
        ], SOLID)

        self._register_builtin("text_width", [
            ("text", STRING, None),
            ("height", FLOAT, None),
            ("spacing", FLOAT, None),
        ], FLOAT)

        # Phase 4 path utilities & manufacturing
        self._register_builtin("path3d_eval", [
            ("path", PATH3D, None),
            ("t", FLOAT, None),
        ], POINT3D)  # Returns point (tangent available via separate call if needed)

        self._register_builtin("path3d_length", [
            ("path", PATH3D, None),
        ], FLOAT)

        self._register_builtin("split_solid", [
            ("s", SOLID, None),
            ("plane_point", POINT3D, None),
            ("plane_normal", VECTOR3D, None),
        ], make_list_type(SOLID))  # [-normal side half, +normal side half]

        # Fasteners - hex bolts and nuts from catalog
        # Metric fasteners (ISO 4014/4017 bolts, ISO 4032 nuts)
        self._register_builtin("metric_hex_bolt", [
            ("size", STRING, None),           # e.g., "M8", "M10"
            ("length", FLOAT, None),          # shank length in mm
            # Extra radial thread clearance in mm for the fabrication
            # process; omitted, YAPCAD_FASTENER_CLEARANCE decides.
            ("clearance", FLOAT, "optional"),
        ], SOLID)

        self._register_builtin("metric_hex_nut", [
            ("size", STRING, None),           # e.g., "M8", "M10"
            ("clearance", FLOAT, "optional"),
        ], SOLID)

        # Unified fasteners (ASME B18.2.1 bolts, ASME B18.2.2 nuts)
        self._register_builtin("unified_hex_bolt", [
            ("size", STRING, None),           # e.g., "1/4-20", "1/2-13"
            ("length", FLOAT, None),          # shank length in inches
            ("clearance", FLOAT, "optional"),  # mm, as for the metric ones
        ], SOLID)

        self._register_builtin("unified_hex_nut", [
            ("size", STRING, None),           # e.g., "1/4-20", "1/2-13"
            ("clearance", FLOAT, "optional"),
        ], SOLID)

        # Text solid generation - 3D extruded text
        self._register_builtin("text_solid", [
            ("text", STRING, None),           # Text string to render
            ("height", FLOAT, None),          # Character height in mm
            ("depth", FLOAT, None),           # Extrusion depth in mm
        ], SOLID)

        self._register_builtin("text_solid_fitted", [
            ("text", STRING, None),           # Text string to render
            ("max_width", FLOAT, None),       # Maximum width in mm (auto-scales height)
            ("depth", FLOAT, None),           # Extrusion depth in mm
        ], SOLID)

        # text_on_surface - Simple way to place text on any surface
        # Handles all coordinate frame transformations automatically
        self._register_builtin("text_on_surface", [
            ("text", STRING, None),           # Text string to render
            ("surface_center", POINT3D, None), # Center point of target surface (x, y, z)
            ("surface_normal", POINT3D, None), # Outward-pointing normal vector
            ("up_direction", POINT3D, None),   # "Up" direction on surface (text baseline to top)
            ("max_width", FLOAT, None),        # Maximum text width in mm
            ("depth", FLOAT, None),            # How far text protrudes from surface
            ("margin", FLOAT, "optional"),     # Gap from surface, default 0
            ("font", STRING, "optional"),      # Font path or name
        ], SOLID)

        # Boolean operations (variadic)
        self._register_builtin("union", [
            ("a", SOLID, None),
            ("b", SOLID, None),
        ], SOLID, is_variadic=True)

        self._register_builtin("difference", [
            ("a", SOLID, None),
            ("b", SOLID, None),
        ], SOLID, is_variadic=True)

        self._register_builtin("intersection", [
            ("a", SOLID, None),
            ("b", SOLID, None),
        ], SOLID, is_variadic=True)

        self._register_builtin("compound", [
            ("a", SOLID, None),
            ("b", SOLID, None),
        ], SOLID, is_variadic=True)

        # List-based boolean aggregation (Phase 3 functional combinators)
        self._register_builtin("union_all", [
            ("solids", make_list_type(SOLID), None),
        ], SOLID)

        self._register_builtin("difference_all", [
            ("base", SOLID, None),
            ("tools", make_list_type(SOLID), None),
        ], SOLID)

        self._register_builtin("intersection_all", [
            ("solids", make_list_type(SOLID), None),
        ], SOLID)

        # Fillet and chamfer operations (OCC-based edge finishing)
        self._register_builtin("fillet", [
            ("s", SOLID, None),
            ("radius", FLOAT, None),
        ], SOLID)

        self._register_builtin("chamfer", [
            ("s", SOLID, None),
            ("distance", FLOAT, None),
        ], SOLID)

        # BREP edge selection and selective finishing (OCC only).  The
        # selectors return list<edge>; the defaults noted here are the
        # runtime's when the optional argument is left out.
        edges = make_list_type(EDGE)
        self._register_builtin("select_vertical_edges", [
            ("s", SOLID, None),
            ("tolerance", FLOAT, "optional"),  # degrees, default 1.0
        ], edges)
        self._register_builtin("select_horizontal_edges", [
            ("s", SOLID, None),
            ("tolerance", FLOAT, "optional"),  # degrees, default 1.0
        ], edges)
        self._register_builtin("select_edges_by_direction", [
            ("s", SOLID, None),
            ("direction", VECTOR3D, None),
            ("tolerance", FLOAT, "optional"),  # degrees, default 1.0
        ], edges)
        self._register_builtin("select_edges_by_length", [
            ("s", SOLID, None),
            ("min_length", FLOAT, "optional"),  # default: no lower bound
            ("max_length", FLOAT, "optional"),  # default: no upper bound
        ], edges)
        self._register_builtin("select_edges_at_z", [
            ("s", SOLID, None),
            ("z", FLOAT, None),
            ("tolerance", FLOAT, "optional"),  # default 0.001
        ], edges)
        self._register_builtin("select_edges_in_z_range", [
            ("s", SOLID, None),
            ("z_min", FLOAT, None),
            ("z_max", FLOAT, None),
            ("tolerance", FLOAT, "optional"),  # default 0.001
        ], edges)
        self._register_builtin("select_top_edges", [
            ("s", SOLID, None),
            ("tolerance", FLOAT, "optional"),  # default 0.001
        ], edges)
        self._register_builtin("select_bottom_edges", [
            ("s", SOLID, None),
            ("tolerance", FLOAT, "optional"),  # default 0.001
        ], edges)
        self._register_builtin("union_edges", [
            ("a", edges, None),
            ("b", edges, None),
        ], edges)
        self._register_builtin("intersect_edges", [
            ("a", edges, None),
            ("b", edges, None),
        ], edges)
        self._register_builtin("subtract_edges", [
            ("a", edges, None),
            ("b", edges, None),
        ], edges)
        self._register_builtin("fillet_edges", [
            ("s", SOLID, None),
            ("edges", edges, None),
            ("radius", FLOAT, None),
        ], SOLID)
        self._register_builtin("chamfer_edges", [
            ("s", SOLID, None),
            ("edges", edges, None),
            ("distance", FLOAT, None),
        ], SOLID)

        # Field (SDF) primitives and operations.  These exist only as
        # fields: the primitives are SDF-authored in either representation,
        # and the operations need SDF-authored operands.
        self._register_builtin("capsule", [
            ("start", POINT3D, None),
            ("end", POINT3D, None),
            ("radius", FLOAT, None),
        ], SOLID)

        self._register_builtin("torus", [
            ("major_radius", FLOAT, None),
            ("minor_radius", FLOAT, None),
        ], SOLID)

        for _blend in ("smooth_union", "smooth_difference",
                       "smooth_intersection"):
            self._register_builtin(_blend, [
                ("a", SOLID, None),
                ("b", SOLID, None),
                ("radius", FLOAT, None),
            ], SOLID)

        self._register_builtin("offset_solid", [
            ("s", SOLID, None),
            ("distance", FLOAT, None),
        ], SOLID)

        self._register_builtin("shell_solid", [
            ("s", SOLID, None),
            ("thickness", FLOAT, None),
        ], SOLID)

        self._register_builtin("twist_solid", [
            ("s", SOLID, None),
            ("degrees_per_unit", FLOAT, None),
        ], SOLID)

        for _lattice in ("gyroid_lattice", "schwarz_p_lattice"):
            self._register_builtin(_lattice, [
                ("s", SOLID, None),
                ("period", FLOAT, None),
                ("thickness", FLOAT, None),
            ], SOLID)

        # Repetition on a rectilinear lattice, and a region extruded as a
        # field.
        self._register_builtin("repeat_solid", [
            ("s", SOLID, None),
            ("px", FLOAT, None),
            ("py", FLOAT, None),
            ("pz", FLOAT, None),
            ("nx", INT, None),
            ("ny", INT, None),
            ("nz", INT, None),
        ], SOLID)

        self._register_builtin("repeat_fill", [
            ("pattern", SOLID, None),
            ("region", SOLID, None),
            ("px", FLOAT, None),
            ("py", FLOAT, None),
            ("pz", FLOAT, None),
        ], SOLID)

        self._register_builtin("extrude_field", [
            ("profile", REGION2D, None),
            ("height", FLOAT, None),
        ], SOLID)

        self._register_builtin("revolve_field", [
            ("profile", REGION2D, None),
        ], SOLID)

        self._register_builtin("repeat_polar", [
            ("s", SOLID, None),
            ("count", INT, None),
        ], SOLID)

        # Pattern operations
        self._register_builtin("radial_pattern", [
            ("shape", UNKNOWN, None),  # Any geometry
            ("count", INT, None),
            ("axis", VECTOR3D, None),
            ("center", POINT, None),
        ], UNKNOWN)  # Returns same type as input

        self._register_builtin("linear_pattern", [
            ("shape", UNKNOWN, None),
            ("count", INT, None),
            ("spacing", VECTOR, None),
        ], UNKNOWN)

        # Query operations
        self._register_builtin("volume", [("s", SOLID, None)], FLOAT)
        self._register_builtin("surface_area", [("s", SOLID, None)], FLOAT)
        self._register_builtin("area", [("r", REGION2D, None)], FLOAT)
        self._register_builtin("perimeter", [("r", REGION2D, None)], FLOAT)
        self._register_builtin("centroid", [("s", SOLID, None)], POINT3D)
        self._register_builtin("vertex_centroid", [("s", SOLID, None)], POINT3D)
        self._register_builtin("distance", [
            ("a", POINT, None),
            ("b", POINT, None),
            ("tolerance", FLOAT, None),
        ], FLOAT)

        # Transform application - type-specific versions
        self._register_builtin("apply", [
            ("t", TRANSFORM, None),
            ("shape", SOLID, None),
        ], SOLID)
        self._register_builtin("apply_surface", [
            ("t", TRANSFORM, None),
            ("shape", SURFACE, None),
        ], SURFACE)
        self._register_builtin("apply_point", [
            ("t", TRANSFORM, None),
            ("p", POINT, None),
        ], POINT)
        self._register_builtin("apply_vector", [
            ("t", TRANSFORM, None),
            ("v", VECTOR3D, None),
        ], VECTOR3D)

        # Math functions
        self._register_builtin("sin", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("cos", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("tan", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("asin", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("acos", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("atan", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("atan2", [("y", FLOAT, None), ("x", FLOAT, None)], FLOAT)
        self._register_builtin("sqrt", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("abs", [("x", FLOAT, None)], FLOAT)
        # min/max take one or more numbers; the result is an int when every
        # argument is (see the return-type inference in the checker).
        for name in ("min", "max"):
            self._register_builtin(
                name, [("a", FLOAT, None), ("b", FLOAT, "optional")],
                FLOAT, is_variadic=True)
        self._register_builtin("radians", [("degrees", FLOAT, None)], FLOAT)
        self._register_builtin("degrees", [("radians", FLOAT, None)], FLOAT)
        self._register_builtin("floor", [("x", FLOAT, None)], INT)
        self._register_builtin("ceil", [("x", FLOAT, None)], INT)
        self._register_builtin("round", [("x", FLOAT, None)], INT)
        self._register_builtin("pow", [("base", FLOAT, None), ("exp", FLOAT, None)], FLOAT)
        self._register_builtin("exp", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("log", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("log10", [("x", FLOAT, None)], FLOAT)
        self._register_builtin("pi", [], FLOAT)  # Constant: pi
        self._register_builtin("tau", [], FLOAT)  # Constant: tau (2*pi)

        # List operations
        self._register_builtin("len", [("list", make_list_type(UNKNOWN), None)], INT)
        self._register_builtin("range", [("end", INT, None)], make_list_type(INT), is_variadic=True)
        self._register_builtin("concat", [
            ("list1", make_list_type(UNKNOWN), None),
            ("list2", make_list_type(UNKNOWN), None),
        ], make_list_type(UNKNOWN))  # Concatenate two lists
        self._register_builtin("append", [
            ("list", make_list_type(UNKNOWN), None),
            ("item", UNKNOWN, None),
        ], make_list_type(UNKNOWN))  # A new list with item added at the end
        self._register_builtin("reverse", [
            ("list", make_list_type(UNKNOWN), None),
        ], make_list_type(UNKNOWN))  # Reverse a list
        self._register_builtin("flatten", [
            ("list", make_list_type(make_list_type(UNKNOWN)), None),
        ], make_list_type(UNKNOWN))  # Flatten nested list
        self._register_builtin("print", [("value", UNKNOWN, None)], BOOL, is_variadic=True)
        # str(...) joins the text of its arguments: the DSL has no string
        # operators, and a recursive command needs a name per instance.
        self._register_builtin("str", [("value", UNKNOWN, None)], STRING, is_variadic=True)
        # Conversions between the scalar types.  The checker also requires
        # the argument to be an int, float, bool or string (E272).
        self._register_builtin("float", [("value", UNKNOWN, None)], FLOAT)
        self._register_builtin("int", [("value", UNKNOWN, None)], INT)
        self._register_builtin("bool", [("value", UNKNOWN, None)], BOOL)

        # Phase 3: Numeric aggregation functions
        self._register_builtin("sum", [
            ("values", make_list_type(FLOAT), None),
        ], FLOAT)  # Sum of numeric list
        self._register_builtin("product", [
            ("values", make_list_type(FLOAT), None),
        ], FLOAT)  # Product of numeric list
        self._register_builtin("any_true", [
            ("values", make_list_type(BOOL), None),
        ], BOOL)  # True if any element is true
        self._register_builtin("all_true", [
            ("values", make_list_type(BOOL), None),
        ], BOOL)  # True if all elements are true
        self._register_builtin("min_of", [
            ("values", make_list_type(FLOAT), None),
        ], FLOAT)  # Minimum value in list
        self._register_builtin("max_of", [
            ("values", make_list_type(FLOAT), None),
        ], FLOAT)  # Maximum value in list

        # Utility
        self._register_builtin("is_empty", [("s", SOLID, None)], BOOL)
        self._register_builtin("empty_solid", [], SOLID)

        # ---------------------------------------------------------------
        # Assembly builtins (Phase 2 + 3 of yapcad-assembly-integration)
        # ---------------------------------------------------------------
        # Mirrors the registrations in
        # ``yapcad.dsl.runtime.builtins.BuiltinRegistry.__init__``;
        # signatures must match or the type-checker will reject
        # well-formed DSL programs at parse time.
        self._register_builtin("assembly", [
            ("name", STRING, None),
        ], ASSEMBLY)
        self._register_builtin("add_part", [
            ("asm",   ASSEMBLY, None),
            ("solid", SOLID,    None),
            ("name",  STRING,   None),
        ], ASSEMBLY)
        self._register_builtin("add_mate", [
            ("asm",     ASSEMBLY, None),
            ("kind",    STRING,   None),
            ("part_a",  STRING,   None),
            ("datum_a", STRING,   None),
            ("part_b",  STRING,   None),
            ("datum_b", STRING,   None),
        ], ASSEMBLY)
        self._register_builtin("add_named_mate", [
            ("asm",       ASSEMBLY, None),
            ("name",      STRING,   None),
            ("kind",      STRING,   None),
            ("part_a",    STRING,   None),
            ("datum_a",   STRING,   None),
            ("part_b",    STRING,   None),
            ("datum_b",   STRING,   None),
        ], ASSEMBLY)
        self._register_builtin("fix_part", [
            ("asm", ASSEMBLY, None),
            ("name", STRING, None),
        ], ASSEMBLY)
        self._register_builtin("solve_assembly", [
            ("asm", ASSEMBLY, None),
            ("root_part", STRING, None),
        ], ASSEMBLY)
        self._register_builtin("set_joint_position", [
            ("asm", ASSEMBLY, None),
            ("mate_name", STRING, None),
            ("value", FLOAT, None),
        ], ASSEMBLY)
        self._register_builtin("set_mate_limits", [
            ("asm", ASSEMBLY, None),
            ("mate_name", STRING, None),
            ("min_value", FLOAT, None),
            ("max_value", FLOAT, None),
        ], ASSEMBLY)
        self._register_builtin("add_joint_coupling", [
            ("asm", ASSEMBLY, None),
            ("name", STRING, None),
            ("dependent_joint", STRING, None),
            ("driver_joints", make_list_type(STRING), None),
            ("coefficients", make_list_type(FLOAT), None),
            ("offset", FLOAT, None),
        ], ASSEMBLY)
        self._register_builtin("part_transform", [
            ("asm", ASSEMBLY, None),
            ("part_name", STRING, None),
        ], TRANSFORM)
        self._register_builtin("assembly_compound", [
            ("asm", ASSEMBLY, None),
        ], SOLID)
        self._register_builtin("validate_assembly", [
            ("asm", ASSEMBLY, None),
        ], BOOL)
        self._register_builtin("assembly_report", [
            ("asm", ASSEMBLY, None),
        ], STRING)
        self._register_builtin("emit_assembly", [
            ("asm", ASSEMBLY, None),
        ], STRING)

    def _register_builtin(
        self,
        name: str,
        params: List[Tuple[str, Type, Optional[Any]]],
        return_type: Type,
        is_variadic: bool = False,
        literal_values: Optional[Dict[str, FrozenSet[Any]]] = None,
    ) -> None:
        """Register a built-in function signature."""
        self._builtins[name] = FunctionSignature(
            name=name,
            params=params,
            return_type=return_type,
            is_variadic=is_variadic,
            literal_values=literal_values or {},
        )

    def push_scope(self, name: str = "") -> None:
        """Push a new scope onto the stack."""
        new_scope = Scope(parent=self._current_scope, name=name)
        self._current_scope = new_scope

    def pop_scope(self) -> None:
        """Pop the current scope."""
        if self._current_scope.parent is not None:
            self._current_scope = self._current_scope.parent

    def define(self, symbol: Symbol) -> bool:
        """
        Define a symbol in the current scope.

        Returns True if successful, False if already defined in current scope.
        """
        if self._current_scope.lookup_local(symbol.name) is not None:
            return False
        self._current_scope.define(symbol)
        return True

    def lookup(self, name: str) -> Optional[Symbol]:
        """Look up a symbol in the current scope chain."""
        return self._current_scope.lookup(name)

    def lookup_builtin(self, name: str) -> Optional[FunctionSignature]:
        """Look up a built-in function signature."""
        return self._builtins.get(name)

    def is_builtin(self, name: str) -> bool:
        """Check if a name is a built-in function."""
        return name in self._builtins

    def current_scope_name(self) -> str:
        """Get the name of the current scope (for debugging)."""
        return self._current_scope.name

    def get_all_builtins(self) -> Dict[str, FunctionSignature]:
        """Get all registered built-in functions."""
        return dict(self._builtins)


# =============================================================================
# Method Signatures for Object Types
# =============================================================================

# Methods available on curve types (Tier 2)
CURVE_METHODS: Dict[str, FunctionSignature] = {
    "at": FunctionSignature(
        name="at",
        params=[("t", FLOAT, None)],
        return_type=POINT,
        is_method=True
    ),
    "tangent_at": FunctionSignature(
        name="tangent_at",
        params=[("t", FLOAT, None)],
        return_type=VECTOR,
        is_method=True
    ),
    "normal_at": FunctionSignature(
        name="normal_at",
        params=[("t", FLOAT, None)],
        return_type=VECTOR,
        is_method=True
    ),
    "curvature_at": FunctionSignature(
        name="curvature_at",
        params=[("t", FLOAT, None)],
        return_type=FLOAT,
        is_method=True
    ),
    "length": FunctionSignature(
        name="length",
        params=[],
        return_type=FLOAT,
        is_method=True
    ),
}

# Methods available on solid types (Tier 5)
SOLID_METHODS: Dict[str, FunctionSignature] = {
    "union": FunctionSignature(
        name="union",
        params=[("other", SOLID, None)],
        return_type=SOLID,
        is_method=True
    ),
    "difference": FunctionSignature(
        name="difference",
        params=[("other", SOLID, None)],
        return_type=SOLID,
        is_method=True
    ),
    "intersection": FunctionSignature(
        name="intersection",
        params=[("other", SOLID, None)],
        return_type=SOLID,
        is_method=True
    ),
    "translate": FunctionSignature(
        name="translate",
        params=[("v", VECTOR, None)],
        return_type=SOLID,
        is_method=True
    ),
    "rotate": FunctionSignature(
        name="rotate",
        params=[("axis", VECTOR3D, None), ("angle", FLOAT, None)],
        return_type=SOLID,
        is_method=True
    ),
    "scale": FunctionSignature(
        name="scale",
        params=[("factors", VECTOR, None)],
        return_type=SOLID,
        is_method=True
    ),
    "apply": FunctionSignature(
        name="apply",
        params=[("t", TRANSFORM, None)],
        return_type=SOLID,
        is_method=True
    ),
}

# Methods available on region2d types (Tier 3)
REGION2D_METHODS: Dict[str, FunctionSignature] = {
    "union": FunctionSignature(
        name="union",
        params=[("other", REGION2D, None)],
        return_type=REGION2D,
        is_method=True
    ),
    "difference": FunctionSignature(
        name="difference",
        params=[("other", REGION2D, None)],
        return_type=REGION2D,
        is_method=True
    ),
    "intersection": FunctionSignature(
        name="intersection",
        params=[("other", REGION2D, None)],
        return_type=REGION2D,
        is_method=True
    ),
}

# Methods available on transform types
TRANSFORM_METHODS: Dict[str, FunctionSignature] = {
    "compose": FunctionSignature(
        name="compose",
        params=[("other", TRANSFORM, None)],
        return_type=TRANSFORM,
        is_method=True
    ),
    "inverse": FunctionSignature(
        name="inverse",
        params=[],
        return_type=TRANSFORM,
        is_method=True
    ),
    "translation": FunctionSignature(
        name="translation",
        params=[],
        return_type=VECTOR3D,
        is_method=True
    ),
    "is_rigid": FunctionSignature(
        name="is_rigid",
        params=[],
        return_type=BOOL,
        is_method=True
    ),
}


def get_method_signature(obj_type: Type, method_name: str) -> Optional[FunctionSignature]:
    """Get the method signature for a type, if it exists."""
    from .types import is_curve, is_solid, is_compound_curve

    if is_curve(obj_type):
        return CURVE_METHODS.get(method_name)

    if is_solid(obj_type):
        return SOLID_METHODS.get(method_name)

    if is_compound_curve(obj_type) and obj_type.name == "region2d":
        return REGION2D_METHODS.get(method_name)

    if obj_type.name == "transform":
        return TRANSFORM_METHODS.get(method_name)

    return None
