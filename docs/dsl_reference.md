# yapCAD DSL Reference

> **Looking for how to *write* DSL, not just look up a function?** Start with the
> [DSL Language Guide](dsl_guide.md) (mental model, idioms) and the
> [DSL Tutorial](dsl_tutorial.md) (worked example). This Reference is the
> complete catalog — your day-to-day lookup. Learning path: Guide → Tutorial → Reference.

A domain-specific language for parametric CAD design with full type safety and provenance tracking.

## Quick Start

```python
module my_design

command MAKE_BOX(width: float, height: float, depth: float) -> solid:
    result: solid = box(width, height, depth)
    emit result
```

## CLI Usage

```bash
# Check DSL syntax and types
python -m yapcad.dsl check myfile.dsl

# List available commands
python -m yapcad.dsl list myfile.dsl

# Run a command
python -m yapcad.dsl run myfile.dsl COMMAND_NAME

# Run with parameters
python -m yapcad.dsl run myfile.dsl COMMAND_NAME --param width=10.0 --param height=5.0

# Export to a file: .step/.stp or .stl for a solid, .dxf for 2D geometry
python -m yapcad.dsl run myfile.dsl COMMAND_NAME --output result.step
python -m yapcad.dsl run myfile.dsl COMMAND_NAME --output result.stl

# Export to package
python -m yapcad.dsl run myfile.dsl COMMAND_NAME --package output.ycpkg

# Build primitives, fasteners and gears as SDF fields instead of meshes
python -m yapcad.dsl run myfile.dsl COMMAND_NAME --representation sdf --output part.stl

# Increase recursion limit for deeply recursive designs
python -m yapcad.dsl run myfile.dsl COMMAND_NAME --recursion-limit 500
# Or via environment variable:
YAPCAD_DSL_RECURSION_LIMIT=500 python -m yapcad.dsl run myfile.dsl COMMAND_NAME
```

`run` options:

| Option | Meaning |
|---|---|
| `-p`, `--param NAME=VALUE` | Set a command parameter (repeatable) |
| `-o`, `--output FILE` | Write STEP (`.step`/`.stp`) or STL (`.stl`) for a solid, DXF (`.dxf`) for 2D geometry |
| `-f`, `--force` | Overwrite an existing output |
| `--package DIR` | Write a `.ycpkg` package instead (`--name`, `--version`, `--description`, `--component-export`) |
| `--strict-step` / `--strict-stl` | Refuse faceted STEP / display-mesh STL fallbacks |
| `--recursion-limit N` | Command call depth limit (default 100; env `YAPCAD_DSL_RECURSION_LIMIT`) |
| `--representation mesh\|sdf` | Build primitives, fasteners and gears as meshes or SDF fields (default `mesh`; env `YAPCAD_DSL_REPRESENTATION`) |
| `--sdf-cell MM` | Cell size SDF primitives are meshed at (env `YAPCAD_DSL_SDF_CELL_MM`) |
| `--no-simplify` | With `--representation sdf`, keep the uniform meshes instead of simplifying finished parts against their fields (env `YAPCAD_SDF_SIMPLIFY=0`) |
| `--defer-mesh` / `--no-defer-mesh` | With `--representation sdf`, mesh the finished field once at export, or every primitive on the way. Deferred is the default for SDF builds written to STL |
| `--require-watertight` | Fail if the deferred STL mesh is not watertight |

`run -o FILE` exits non-zero whenever it writes no file: a solid asked for
as DXF, 2D geometry asked for as STEP or STL, and an unknown extension are
all errors, and the message says which formats would work.

## Syntax Overview

yapCAD DSL uses Python-like syntax:
- Colons (`:`) after command signatures and control flow
- Indentation defines blocks
- `#` for comments
- Strong static typing with explicit type annotations
- Both `let name: type = value` and `name: type = value` for variable declaration

## Module Structure

```python
module module_name

# Imports: see Cross-module imports below
use other_module
use package.submodule as alias

# Helper command (lowercase name, not exported)
command make_helper(x: float) -> solid:
    # ...
    emit result

# Exported command (UPPERCASE name, appears in CLI)
command MAKE_PART(param: float, param2: float = 10.0) -> solid:
    # body
    emit result
```

**Note:** By convention, UPPERCASE commands are a module's entry points and lowercase commands are helpers. This is a naming convention only: `dsl list` shows every command, and `dsl run` can run any of them.

## Cross-module imports

A `use` statement brings another module's commands into the current one.
Module paths resolve as files relative to the importing file's directory, so
`use pkg.inner` loads `pkg/inner.dsl` beside it. An import may not resolve
outside that directory.

```python
use shapes              # shapes.dsl, as CUBE(...) and shapes.CUBE(...)
use pkg.inner           # pkg/inner.dsl, as inner.INNER(...)
use shapes as s         # shapes.dsl, as s.CUBE(...) only
```

Every import has a **namespace**: the alias when there is one, otherwise the
last component of the module path. The imported commands are always reachable
through it with a dot:

```python
use shapes
use pkg.inner as parts

command PART() -> solid:
    emit union(shapes.CUBE(3.0), parts.INNER(1.0))
```

**Without an alias**, each imported command is *also* offered under its bare
name, which is the usual way to call it:

```python
use shapes

command PART() -> solid:
    emit CUBE(3.0)
```

**With an alias**, only the namespace is offered: after `use shapes as s`,
`CUBE(...)` is not defined, only `s.CUBE(...)`. An alias is a request for a
namespace, so it is taken as one.

Calls *between* an imported module's own commands are resolved inside that
module, so a library whose commands call each other keeps working however it
is imported, and never reaches a same-named command somewhere else.

A local variable takes precedence over a namespace, so an ordinary method
call on a value is never captured by an import of the same name.

An unaliased import's bare names can also be asked for on the command line:
`dsl run main.dsl CUBE` runs an imported `CUBE` as the entry point.

### Name conflicts

A bare name that two imports both offer is left unbound, and calling it is
an error that names the alternatives:

```
Ambiguous command 'BOLT': imported from more than one module, which offer
'mod_a.BOLT', 'mod_b.BOLT'. Call one of those by its qualified name to say
which you mean.
```

Nothing else about those imports is affected: every other command of both
modules is still callable by its bare name, and `mod_a.BOLT(...)` and
`mod_b.BOLT(...)` both work. So importing two libraries that happen to share
one command name costs nothing until that name is called unqualified.

Two module paths ending in the same component — `use a.shapes` and
`use b.shapes` — share one namespace. A command they both define cannot be
qualified apart, and the error says so; alias one of the imports.

A command the importing module **defines itself** wins over an imported one
of the same name. That is how a design overrides one command of a library,
but doing it by accident would quietly change geometry, so `dsl check`
reports it as a warning (`W290`) and names the import that lost. The
import's own version remains reachable through its namespace.

The same module arriving twice by different routes is *not* a conflict — two
modules that both `use base` can be imported together, since what matters is
where a command is defined, not which import reached it first.

A module's imports are not re-exported: `use mid` offers what `mid` itself
defines, not what `mid` imported.

### Errors

A `use` that cannot be honoured is reported by `dsl check` as well as
`dsl run`:

- the file does not exist, or resolves outside the source directory;
- the import is circular;
- the imported module itself fails to parse or type-check;
- two imports share an alias;
- `export use`, which has no implementation.

Imports need to know where the importing file lives. The CLI passes this
automatically; a direct call to `compile_and_run()` or `package_from_dsl()`
must pass `source_path=` for a design that uses imports.

Imported modules are cached per file and reloaded when the file changes on
disk. `yapcad.dsl.modules.clear_module_cache()` forces a reload.

(parameter-decorators)=
## Parameter Decorators

A `command` may carry `@meta(...)` decorators, which annotate the solid it
emits, and its parameters may carry a `@ui(...)` decorator, which gives
viewer and widget hints to the yapCAD workbench.  Neither changes geometry.

### `@meta(...)` — Command Output Metadata

Placed on a `command` (or `def`) definition, before the parameter list.  Multiple
`@meta` decorators on the same command are **merged** — later decorators win on
key collision.

```python
@meta(assembly.joint_kind="axial")
@meta(operation.kind="subtract", operation.feature_kind="pocket")
command MAKE_POCKET(
    depth: float @ui(widget="slider", min=1.0, max=50.0) = 10.0
) -> solid:
    emit box(20.0, 20.0, depth)
```

#### Key syntax

Keys may be **plain identifiers** or **dotted namespace paths**:

| Form | Example | Meaning |
|------|---------|--------|
| Plain | `label="Hinge bracket"` | Unnamespaced, free-form |
| Dotted | `assembly.joint_kind="axial"` | Namespaced to the v1.1 `assembly` namespace |
| Dotted | `operation.kind="subtract"` | Namespaced to the v1.1 `operation` namespace |

Type-keyword words (`surface`, `solid`, `float`, …) are valid key segments even
though the lexer classifies them as type tokens (e.g. `assembly.surface`).

#### Values

Same literal rules as `@ui`: strings, integers, floats, booleans, unary-minus
numerics, and lists of the above.  Non-literals are stringified.

#### Namespace conventions (v1.1)

| Prefix | Namespace | v1.1 helpers |
|--------|-----------|-------------|
| `assembly.*` | Assembly metadata | `get_assembly_metadata()`, `set_assembly()` |
| `operation.*` | Operation/machining | `get_operation_metadata()`, `set_operation()` |
| *(none)* | Free-form | Stored as-is |

**v1.1 enum vocabularies** (values outside these sets raise `ValueError` at apply time):

| Key | Valid values |
|-----|--------------|
| `assembly.joint_kind` | `axial`, `radial`, `mixed`, `none` |
| `operation.kind` | `subtract`, `intersect`, `union` |
| `operation.policy` | `strict`, `warn`, `ignore` |
| `operation.feature_kind` | `access_panel`, `vent`, `parachute_door`, `fastener_through`, `wire_pass`, `channel`, `pocket`, `other` |

#### Magnets

yapCAD has no magnet primitive.  Mark a permanent magnet with a `magnet`
section so viewers can draw its magnetization and EM tools can pick it up:

```python
@meta(material={"name": "N52"},
      magnet={"M": [0.0, 1.0, 0.0], "Br_T": 1.28})
command RING_MAGNET() -> solid:
    emit difference(cylinder(10.0, 5.0), translate(cylinder(4.0, 7.0), 0.0, 0.0, -1.0))
```

| Key | Type | Meaning |
|-----|------|---------|
| `magnet.M` | 3-vector | Magnetization direction in the part's own frame (normalised by consumers) |
| `magnet.Br_T` | float | Remanence, tesla |
| `magnet.Hcj_kA_m` | float, optional | Intrinsic coercivity, kA/m |
| `magnet.grade` | string, optional | Grade name, e.g. `"N52"` |
| `magnet.pattern` | string, optional | `"axial"` (default), `"diametric"` or `"radial"`; with `"radial"`, `M` is ignored and the field points away from the part's axis |

The direction is in the part's frame, so it turns with the part when an
assembly places it.  `compound` keeps each child's `magnet` section.

#### Surfaced through the service API

The `/dsl/commands` endpoint includes `meta_hint` in each command object when
one or more `@meta` decorators are present:

```json
{
  "name": "MAKE_POCKET",
  "params": [...],
  "meta_hint": {
    "assembly.joint_kind": "axial",
    "operation.kind": "subtract",
    "operation.feature_kind": "pocket"
  }
}
```

#### Evaluator behaviour

`@meta` never changes geometry, but it is not ignored:

- `dsl check` warns about keys it does not know: W310 for an unknown
  namespace or root field, W311 for an unknown `assembly.*` field, W312 for
  an unknown `operation.*` field.
- When the command emits a solid, the evaluator writes the hints into that
  solid's metadata through the v1.1 namespace helpers
  (`yapcad.dsl.meta_apply.apply_meta_hint`). A value outside an enum
  vocabulary above fails the run.
- Consumers such as the workbench can also read `meta_hint` from the command
  descriptor.

---

### `@ui(...)` — Workbench Widget Hints

Syntax: placed after the type annotation and before the default value.

```python
command MY_PART(
    radius:    float @ui(widget="circle_r", label="Radius", snap="mm") = 50.0,
    n_sides:   int   @ui(label="Sides", min=3, max=64)                 = 6,
    label:     string @ui(label="Name", group="Metadata")              = "part",
    thickness: float = 3.0   # no @ui — plain parameter, no widget hint
) -> solid:
    emit cylinder(radius, thickness)
```

#### Recognised keys

| Key | Type | Description |
|-----|------|-------------|
| `widget` | string | Widget type.  Currently defined: `"circle_r"` (drag-handle circle radius), `"slider"` (linear slider). |
| `label` | string | Human-readable label shown in the parameter panel. |
| `snap` | string | Value-snap preset.  Defined presets: `"mm"`, `"metric_tap"`, `"unified_clearance"`. |
| `min` | float/int | Minimum allowed value (advisory; not enforced by evaluator). |
| `max` | float/int | Maximum allowed value (advisory; not enforced by evaluator). |
| `step` | float | Slider step size. |
| `group` | string | UI group/section heading for the parameter panel. |

All key values must be **literals** (strings, numbers, booleans, or lists of
literals).  Non-literal expressions are accepted by the parser but stringified.

#### Surfaced through the service API

The `/dsl/commands` REST endpoint includes `ui_hint` in each parameter object
when a `@ui` decorator is present:

```json
{
  "name": "radius",
  "type": "float",
  "default": 50.0,
  "ui_hint": { "widget": "circle_r", "label": "Radius", "snap": "mm" }
}
```

The `/dsl/ui_eval` endpoint (POST) evaluates a command and returns its scalar
or list-of-scalars result — useful for commands that compute a derived display
value from current widget state rather than emitting geometry.

## Types

### Primitive Types

| Type | Description | Examples |
|------|-------------|----------|
| `int` | Integer number | `42`, `-10`, `0` |
| `float` | Floating-point number | `3.14`, `-1.5`, `0.0` |
| `bool` | Boolean | `true`, `false` |
| `string` | Text string | `"hello"`, `"gear_1"` |

### Geometric Types

| Type | Description | Constructor |
|------|-------------|-------------|
| `point` | 2D or 3D point | `point(x, y)` or `point(x, y, z)` |
| `point2d` | 2D point | `point2d(x, y)` |
| `point3d` | 3D point | `point(x, y, z)` |
| `vector` | 2D or 3D direction | `vector(dx, dy)` or `vector(dx, dy, dz)` |
| `vector2d` | 2D vector | `vector2d(dx, dy)` |
| `vector3d` | 3D vector | `vector(dx, dy, dz)` |
| `transform` | Transformation matrix | `translate_xform()`, `rotate_xform()`, etc. |

### Curve Types

| Type | Description | Constructor |
|------|-------------|-------------|
| `line_segment` | Straight line | `line(start, end)` |
| `arc` | Circular arc | `arc(center, radius, start_angle, end_angle)` |
| `circle` | Full circle | `circle(center, radius)` |
| `ellipse` | Ellipse or elliptical arc | `ellipse(center, semi_major, semi_minor, ...)` |
| `bezier` | Bezier curve | `bezier(control_points)` |
| `catmullrom` | Catmull-Rom spline | `catmullrom(points, closed?, alpha?)` |
| `nurbs` | NURBS curve | `nurbs(points, weights?, degree?)` |

### Compound Types

| Type | Description | Constructor |
|------|-------------|-------------|
| `path2d` | 2D path of segments | `make_path2d(curves)` |
| `path3d` | 3D path of segments | `make_path3d(segments)`, `path3d_line()`, `path3d_arc()` |
| `region2d` | Closed 2D region | `rectangle()`, `regular_polygon()`, `polygon()`, `disk()` |
| `solid` | 3D solid volume | `box()`, `cylinder()`, `sphere()`, etc. |
| `edge` | BREP edge handle for selective finishing | `select_vertical_edges(solid, tolerance)` |
| `assembly` | Handle for parts, mates and joints | `assembly(name)`; see Assembly Solving and Posing below |

### Generic Types

| Type | Description | Example |
|------|-------------|---------|
| `list<T>` | List of elements | `list<float>`, `list<point>`, `list<solid>` |

## Built-in Functions

Signatures below are written `name(param: type, ...) -> type`. Arguments may
be passed by position or by name, using the parameter names shown:

```python
plate: solid = box(width=40.0, depth=20.0, height=3.0)
gear: solid = miter_gear(24, 1.5, 8.0, backlash_mm=0.25)
```

Positional arguments come first. An unknown name (E273), a name given twice
(E275) or a missing required argument (E271) is a type error.

### Math Functions

> **Trig functions use RADIANS** (`sin`, `cos`, `tan` take radians; `asin`,
> `acos`, `atan`, `atan2` return radians). This is the opposite of the
> geometry/transform functions (`rotate`, `arc`, `ellipse`), which use
> **degrees**. Use `radians(deg)` / `degrees(rad)` to convert between them.

```python
# Trigonometry (argument in radians)
sin(x: float) -> float
cos(x: float) -> float
tan(x: float) -> float
asin(x: float) -> float
acos(x: float) -> float
atan(x: float) -> float
atan2(y: float, x: float) -> float

# General math
sqrt(x: float) -> float
abs(x: float) -> float
pow(base: float, exp: float) -> float
exp(x: float) -> float          # e^x
log(x: float) -> float          # natural logarithm
log10(x: float) -> float        # base-10 logarithm
floor(x: float) -> int
ceil(x: float) -> int
round(x: float) -> int
min(a: float, b: float, ...) -> float  # two or more arguments
max(a: float, b: float, ...) -> float  # two or more arguments

# Angle conversion
radians(degrees: float) -> float
degrees(radians: float) -> float

# Constants
pi() -> float   # 3.14159...
tau() -> float  # 2 * pi
```

### Point and Vector Constructors

```python
# Points
point(x: float, y: float) -> point2d
point(x: float, y: float, z: float) -> point3d
point2d(x: float, y: float) -> point2d

# Vectors
vector(dx: float, dy: float) -> vector2d
vector(dx: float, dy: float, dz: float) -> vector3d
vector2d(dx: float, dy: float) -> vector2d
```

### 2D Shape Constructors

```python
# Rectangle centered at a point (or origin if center omitted)
rectangle(width: float, height: float) -> region2d
rectangle(width: float, height: float, center: point2d) -> region2d

# Regular polygon
regular_polygon(n: int, radius: float) -> region2d
regular_polygon(n: int, radius: float, center: point2d) -> region2d

# Polygon from list of points
polygon(points: list<point>) -> region2d

# Disk (filled circle as polygon approximation)
disk(center: point, radius: float) -> region2d
disk(center: point, radius: float, segments: int) -> region2d  # default 64 segments
```

### Curve Constructors

```python
# Line segment between two points
line(start: point, end: point) -> line_segment

# Arc from center point (angles in degrees)
arc(center: point, radius: float, start_angle: float, end_angle: float) -> arc

# Full circle
circle(center: point, radius: float) -> circle

# Ellipse (angles in degrees, rotation in degrees)
ellipse(center: point, semi_major: float, semi_minor: float) -> ellipse
ellipse(center: point, semi_major: float, semi_minor: float,
        rotation: float, start: float, end: float) -> ellipse

# Bezier curve from control points
bezier(control_points: list<point>) -> bezier

# Catmull-Rom spline
catmullrom(points: list<point>) -> catmullrom
catmullrom(points: list<point>, closed: bool, alpha: float) -> catmullrom
# alpha: 0.0=uniform, 0.5=centripetal (default), 1.0=chordal

# NURBS curve
nurbs(points: list<point>) -> nurbs
nurbs(points: list<point>, weights: list<float>, degree: int) -> nurbs
# degree default: 3
```

### Curve Sampling Functions

```python
# Sample a point on a curve at parameter t in [0, 1]
sample_curve(curve, t: float) -> point

# Sample n points along a curve
sample_curve_n(curve, n: int) -> list<point>

# Get the length of a curve
curve_length(curve) -> float
```

### Path Constructors

#### 2D Paths

```python
# Create a path from a list of curves
make_path2d(curves: list<curve>) -> path2d

# Close an open path to create a region
close_path(path: path2d) -> region2d

# Convert a spline to a region (polygon approximation)
region_from_spline(spline, segments: int = 64) -> region2d
```

#### 3D Paths (for sweep operations)

```python
# Create a path3d from segments
make_path3d(segment: path3d, ...) -> path3d  # variadic: make_path3d(seg1, seg2, seg3)

# Line segment for path3d
path3d_line(start: point3d, end: point3d) -> path3d

# Arc segment for path3d (explicit normal)
path3d_arc(center: point3d, start: point3d, end: point3d, normal: vector3d) -> path3d

# Arc segment with auto-computed normal
# flip=false: shorter arc, flip=true: longer arc (opposite direction)
path3d_arc_auto(center: point3d, start: point3d, end: point3d, flip: bool) -> path3d
```

### 2D Boolean Operations

```python
# Union of two 2D regions
union2d(a: region2d, b: region2d) -> region2d

# Difference (subtract b from a)
difference2d(a: region2d, b: region2d) -> region2d

# Intersection (keep overlapping area)
intersection2d(a: region2d, b: region2d) -> region2d

# Aggregation operations (for lists)
union2d_all(regions: list<region2d>) -> region2d        # Union all regions
difference2d_all(base: region2d, tools: list<region2d>) -> region2d  # Subtract all tools from base
intersection2d_all(regions: list<region2d>) -> region2d  # Intersect all regions
```

### Solid Constructors

```python
# Box: width (X), depth (Y), height (Z) - centered at origin
box(width: float, depth: float, height: float) -> solid

# Cylinder: base at Z=0, extends to Z=height (NOT centered)
# Note: To center, use translate(cylinder(r, h), 0.0, 0.0, -h/2.0)
cylinder(radius: float, height: float) -> solid

# Sphere: centered at origin
sphere(radius: float) -> solid

# Oblate spheroid (flattened sphere like Earth/Mars)
oblate_spheroid(equatorial_diameter: float, oblateness: float) -> solid
# oblateness: 0=sphere, typical values: Earth~0.00335, Mars~0.00648

# Regular dodecahedron centered at origin
dodecahedron(diameter: float) -> solid

# Cone/frustum: radius1 at bottom, radius2 at top
# Base at Z=0, extends to Z=height (NOT centered, same as cylinder)
cone(radius1: float, radius2: float, height: float) -> solid

# Hollow primitives
tube(outer_diameter: float, wall_thickness: float, length: float) -> solid
conic_tube(bottom_od: float, top_od: float, wall_thickness: float, length: float) -> solid
spherical_shell(outer_diameter: float, wall_thickness: float) -> solid

# Involute spur gear (centered at origin, extends Z=0 to face_width)
involute_gear(teeth: int, module_mm: float, pressure_angle: float, face_width: float) -> solid

# Spherical-involute straight bevel gear. Axis is +Z; pitch apex is the
# origin; the large end is away from the apex. Built as an OCC BREP when
# pythonocc-core is available; without it, or with --representation sdf,
# as an SDF field.
straight_bevel_gear(
    teeth: int,
    mate_teeth: int,
    outer_module_mm: float,
    face_width_mm: float,
    shaft_angle_deg: float,
    pressure_angle_deg: float,
    backlash_mm: float,
    bore_diameter_mm: float,
    generation_type: string = "spherical_involute"
) -> solid

# Equal-tooth, 90-degree convenience form.
miter_gear(
    teeth: int,
    outer_module_mm: float,
    face_width_mm: float,
    pressure_angle_deg: float = 20.0,
    backlash_mm: float = 0.0,
    bore_diameter_mm: float = 0.0,
    generation_type: string = "spherical_involute"
) -> solid

# generation_type also recognizes "octoid" and "gleason" as reserved
# values. They currently produce an explicit not-implemented runtime error.

# Herringbone gear and sun gear helper geometry
herringbone_gear(teeth: int, module_mm: float, face_width: float, helix_angle: float) -> solid
sun_gear_with_hub(
    teeth: int,
    module_mm: float,
    face_width: float,
    helix_angle: float,
    hub_diameter: float,
    hub_height: float,
    bolt_circle: float,
    num_bolts: int,
    bolt_hole_diameter: float
) -> solid

# === Fasteners (catalog-based with parametric threads) ===

# Metric hex bolt per ISO 4014/4017 (head up, threads at bottom)
# Size examples: "M3", "M4", "M5", "M6", "M8", "M10", "M12", "M14", "M16", "M20", "M24"
metric_hex_bolt(size: string, length: float, clearance: float = unset) -> solid

# Metric hex nut per ISO 4032
metric_hex_nut(size: string, clearance: float = unset) -> solid

# Unified (UNC) hex bolt per ASME B18.2.1
# Size examples: "#4-40", "#6-32", "#8-32", "#10-24", "#12-24",
#                "1/4-20", "5/16-18", "3/8-16", "1/2-13", "5/8-11", "3/4-10", "1-8"
# Length is in inches (converted to mm internally)
unified_hex_bolt(size: string, length: float, clearance: float = unset) -> solid

# Unified hex nut per ASME B18.2.2
unified_hex_nut(size: string, clearance: float = unset) -> solid
```

**Thread fit.** Threads are modelled to their tolerance class (6g bolts,
6H nuts; 2A and 2B for unified), at the middle of the class, with the
standard 60 degree profile, **plus a clearance of 0.1 mm by default**.
The class alone is the right part for a machined thread and too tight for
most additive processes, which add material to every surface; the default
clearance is there for those.

> **Machined parts: pass `clearance=0`** (or set
> `YAPCAD_FASTENER_CLEARANCE=0`). The default 0.1 mm is an allowance for
> printing. A thread cut to it would be loose, and outside its tolerance
> class.

`clearance` is extra radial room in millimetres for the process: a bolt's
thread is made that much smaller in radius and a nut's that much larger,
like a slicer's horizontal compensation applied to the thread alone. A
bolt and a nut each made with clearance `c` have `2c` more room radially
and `c` more square to the flanks.

```python
bolt: solid = metric_hex_bolt("M8", 30.0, 0.1)
nut: solid = metric_hex_nut("M8", clearance=0.1)
```

Left out, the clearance is 0.1 mm, or a tenth of the pitch on threads
finer than 1 mm (0.07 mm on an M4, 0.05 mm on an M3), so that it does not
use up a small thread. `YAPCAD_FASTENER_CLEARANCE` (millimetres) replaces
that default, and is used as it stands: set it once to fit every fastener
in a design to a printer, or to 0 for machining, without editing the
design. Clearance comes out of the thread's depth, which on a small thread
is not much -- an M4 has 0.38 mm of radial overlap in all -- so a
clearance that leaves less than half of it draws a warning.

**Primitive Positioning Summary:**

| Primitive | X/Y Centering | Z Positioning |
|-----------|---------------|---------------|
| `box` | Centered | Centered |
| `sphere` | Centered | Centered |
| `dodecahedron` | Centered | Centered |
| `cylinder` | Centered | Base at Z=0 |
| `cone` | Centered | Base at Z=0 |
| `tube` | Centered | Base at Z=0 |
| `conic_tube` | Centered | Base at Z=0 |
| `spherical_shell` | Centered | Centered |
| `involute_gear` | Centered | Base at Z=0 |
| `herringbone_gear` | Centered | Base at Z=0 |
| `metric_hex_bolt` | Centered | Head up, tip at Z=0 |
| `metric_hex_nut` | Centered | Base at Z=0 |
| `unified_hex_bolt` | Centered | Head up, tip at Z=0 |
| `unified_hex_nut` | Centered | Base at Z=0 |

### Solid from 2D Operations

```python
# Extrude a 2D region along Z axis (or along an optional direction)
extrude(profile: region2d, height: float) -> solid
extrude(profile: region2d, height: float, direction: vector3d) -> solid

# Revolve a 2D region around an axis
revolve(profile: region2d, axis: vector3d, angle: float) -> solid

# Helical extrusion with twist along Z
helical_extrude(profile: region2d, height: float, twist_angle: float) -> solid

# Sweep a 2D profile along a 3D path
sweep(profile: region2d, spine: path3d) -> solid

# Sweep with inner void (hollow tube)
sweep_hollow(outer_profile: region2d, inner_profile: region2d, spine: path3d) -> solid

# Adaptive sweep - profile rotates to track path tangent
# Uses minimal-twist frame (default) to avoid unwanted rotation
sweep_adaptive(profile: region2d, spine: path3d, threshold: float) -> solid  # degrees

# Adaptive sweep with hollow profile
sweep_adaptive_hollow(
    outer_profile: region2d,
    inner_profiles: region2d,
    spine: path3d,
    threshold: float
) -> solid

# Frenet frame variants - profile follows natural curve curvature
# Appropriate for paths like helices where you want natural twisting
sweep_adaptive_frenet(profile: region2d, spine: path3d, threshold: float) -> solid

sweep_adaptive_hollow_frenet(
    outer_profile: region2d,
    inner_profiles: region2d,
    spine: path3d,
    threshold: float
) -> solid

# Loft between multiple profiles
loft(profiles: list<region2d>) -> solid
```

### Boolean Operations

```python
# Union (combine) solids
union(a: solid, b: solid, ...) -> solid  # variadic; for a list, union_all

# Difference (subtract b from a)
difference(a: solid, b: solid, ...) -> solid  # variadic; for a list, difference_all

# Intersection (keep overlapping volume)
intersection(a: solid, b: solid, ...) -> solid  # variadic; for a list, intersection_all

# Compound - combine without merging (for multi-body assemblies).
# Each child keeps its identity: its surfaces carry its material, and the
# compound's metadata lists the children under compound.children, with the
# range of surfaces each one contributed and its material, layer and tags.
compound(a: solid, b: solid, ...) -> solid  # variadic

# Aggregation operations (for lists)
union_all(solids: list<solid>) -> solid        # Union all solids in list
difference_all(base: solid, tools: list<solid>) -> solid  # Subtract all tools from base
intersection_all(solids: list<solid>) -> solid  # Intersect all solids in list
```

### Edge Finishing and Selection

Edge selection functions operate on BREP/OCC solids and return edge handles that
can be combined before applying selective fillets or chamfers.

The whole-solid `fillet` and `chamfer` also work on SDF-authored solids,
where they substitute the finished field primitive and need no OCC at all;
see the [SDF guide](sdf_guide.rst). Everything else in this section is
BREP-only.

```python
# Whole-solid finishing
fillet(s: solid, radius: float) -> solid
chamfer(s: solid, distance: float) -> solid

# Select edges by orientation (angular tolerance in degrees)
select_vertical_edges(s: solid, tolerance_deg: float) -> list<edge>
select_horizontal_edges(s: solid, tolerance_deg: float) -> list<edge>
select_edges_by_direction(s: solid, direction: vector3d, tolerance_deg: float) -> list<edge>

# Select edges by length, and by Z location (position tolerance in model units)
select_edges_by_length(s: solid, min_length: float, max_length: float) -> list<edge>
select_edges_at_z(s: solid, z: float, tolerance: float) -> list<edge>
select_edges_in_z_range(s: solid, z_min: float, z_max: float, tolerance: float) -> list<edge>
select_top_edges(s: solid, tolerance: float) -> list<edge>
select_bottom_edges(s: solid, tolerance: float) -> list<edge>

# Combine edge selections
union_edges(a: list<edge>, b: list<edge>) -> list<edge>
intersect_edges(a: list<edge>, b: list<edge>) -> list<edge>
subtract_edges(a: list<edge>, b: list<edge>) -> list<edge>

# Apply finishing to selected edges
fillet_edges(s: solid, edges: list<edge>, radius: float) -> solid
chamfer_edges(s: solid, edges: list<edge>, distance: float) -> solid
```

The selectors and `*_edges` finishers need pythonocc-core and a solid that
carries BREP data; otherwise they stop with an error saying so. For example,
rounding only the vertical edges of a block:

```python
command ROUNDED_BLOCK() -> solid:
    block: solid = box(40.0, 20.0, 10.0)
    vertical: list<edge> = select_vertical_edges(block, 1.0)
    emit fillet_edges(block, vertical, 2.0)
```

### Field Primitives and Operations

These exist only as signed distance fields: there is no mesh or BREP
construction behind them. The two primitives are SDF-authored in either
representation. The operations take SDF-authored solids and return one, so a
design that uses them is built with `--representation sdf`
(`representation="sdf"`); given a mesh or BREP solid they stop with an error
that says so. See the [SDF guide](sdf_guide.rst).

```python
# A capsule: everything within `radius` of the segment start-end
capsule(start: point3d, end: point3d, radius: float) -> solid

# A torus in the XY plane, centred on the origin
torus(major_radius: float, minor_radius: float) -> solid

# Booleans whose seam is blended over `radius` instead of left sharp
smooth_union(a: solid, b: solid, radius: float) -> solid
smooth_difference(a: solid, b: solid, radius: float) -> solid
smooth_intersection(a: solid, b: solid, radius: float) -> solid

# Grow a part outward by `distance` (negative shrinks it). The offset of a
# part is the same distance from it everywhere, which makes it the running
# clearance of a print-in-place joint: difference(socket, offset_solid(pin, 0.3))
offset_solid(s: solid, distance: float) -> solid

# A wall of `thickness` straddling the part's surface
shell_solid(s: solid, thickness: float) -> solid

# Twist about the Z axis: the section at height z turns counter-clockwise,
# seen from +Z, by degrees_per_unit * z DEGREES
twist_solid(s: solid, degrees_per_unit: float) -> solid

# The part of `s` occupied by a lattice sheet of the given period.
# `thickness` is the sheet's level-set half-width, not a wall in model units
gyroid_lattice(s: solid, period: float, thickness: float) -> solid
schwarz_p_lattice(s: solid, period: float, thickness: float) -> solid

# Copies of a part on a rectilinear lattice: nx by ny by nz of them, spaced
# px, py and pz apart. The first copy is `s` where it stands and the rest
# follow along +x, +y, +z. An axis that is not repeated takes a period of
# 0.0 and a count of 1, so (px, 0, 0, n, 1, 1) is a row and
# (px, py, 0, nx, ny, 1) a sheet.
repeat_solid(s: solid, px: float, py: float, pz: float,
             nx: int, ny: int, nz: int) -> solid

# `region` filled with copies of `pattern`: the lattice with no end, cut to
# the region. A period of 0.0 leaves that axis unrepeated. Copies are laid
# out from where `pattern` stands, so moving it slides the whole lattice.
# The result keeps the region's metadata.
repeat_fill(pattern: solid, region: solid,
            px: float, py: float, pz: float) -> solid

# A 2D region extruded from z = 0 to `height` as a field, placed as
# extrude() places its solid. Holes are kept; arcs and curves are followed
# by short chords. Always SDF-authored, like capsule and torus.
extrude_field(profile: region2d, height: float) -> solid

# A 2D region swept all the way round the Z axis as a field. The region is
# read with x as the distance from the axis and y as the height; only the
# part at positive x is used. To close the shape on the axis, carry the
# profile across to negative x. Always SDF-authored.
revolve_field(profile: region2d) -> solid

# `count` copies of a part evenly spaced round the Z axis. The first copy is
# `s` where it stands: draw one fin, spoke or porthole away from the axis
# and repeat it.
repeat_polar(s: solid, count: int) -> solid
```

Copies made by `repeat_solid` and `repeat_fill` may overlap their
neighbours -- a stitch reaching into the next row, a scale lapping the one
below. The cost is per query point, not per copy: a sheet of ten thousand
stitches evaluates as fast as one of nine.

Each result is meshed no coarser than its operands were, as the field
booleans are, and keeps the first operand's `@meta` metadata. A blend's
bounds grow by its radius, so blend first and cut to size afterwards when a
face has to stay flat -- on the print bed, say.

### Transformation Functions

> **Angles are in DEGREES.** All rotation transforms (`rotate`, `rotate_2d`,
> `rotate_xform`) and the angle arguments of `arc`/`ellipse` take **degrees**.
> This is the opposite of the trig math functions (`sin`/`cos`/`tan`), which
> take **radians** — convert with `radians(...)` / `degrees(...)`. Mixing the
> two type-checks but yields wrong geometry. See the Math Functions section.

```python
# Transform solids directly (angles in degrees)
translate(s: solid, x: float, y: float, z: float) -> solid
rotate(s: solid, x: float, y: float, z: float) -> solid  # Euler angles
scale(s: solid, x: float, y: float, z: float) -> solid
# Mirror across a coordinate plane: yz, xz or xy, whichever has its normal
# axis closest to plane_normal
mirror(s: solid, plane_normal: vector3d) -> solid

# Create transform matrices (for advanced use)
translate_xform(v: vector) -> transform
rotate_xform(axis: vector3d, angle: float) -> transform
rotate_2d(angle: float) -> transform
scale_xform(factors: vector) -> transform
scale_uniform(factor: float) -> transform
mirror_2d(axis: vector2d) -> transform
mirror_y() -> transform  # Convenience: mirror across Y axis
identity_transform() -> transform

# Apply transform to geometry
apply(t: transform, shape: solid) -> solid
apply_surface(t: transform, shape: surface) -> surface
apply_point(t: transform, p: point) -> point
apply_vector(t: transform, v: vector3d) -> vector3d
```

### Pattern Functions

```python
# Create repeated geometry without manually writing loops
radial_pattern(shape, count: int, axis: vector3d, center: point) -> list
linear_pattern(shape, count: int, spacing: vector) -> list
```

### Text Functions

```python
# Text solids and engraving helpers. With --representation sdf, text_solid
# builds its text as a field, placed as the mesh text is.
text_solid(text: string, height: float, depth: float) -> solid
engrave_text(
    target: solid,
    text: string,
    position: vector3d,
    normal: vector3d,
    height: float,
    depth: float,
    spacing: float
) -> solid
text_width(text: string, height: float, spacing: float) -> float
text_solid_fitted(text: string, max_width: float, depth: float) -> solid
text_on_surface(
    text: string,
    center: point3d,
    normal: point3d,
    up: point3d,
    max_width: float,
    depth: float,
    margin: float = unset,   # optional
    font: string = unset     # optional
) -> solid
```

### Path and Manufacturing Utilities

```python
# Evaluate and measure 3D paths
path3d_eval(path: path3d, t: float) -> point3d
path3d_length(path: path3d) -> float

# Split a solid by a plane; returns both resulting halves
split_solid(s: solid, plane_point: point3d, plane_normal: vector3d) -> list<solid>
```

### Query Functions

```python
# Solid queries
volume(s: solid) -> float           # closed solids only
surface_area(s: solid) -> float     # includes internal void shells
centroid(s: solid) -> point3d       # volume centroid of a closed solid
vertex_centroid(s: solid) -> point3d  # mean of mesh vertices (legacy)
is_empty(s: solid) -> bool
```

Every solid query refuses a solid whose mesh is deferred (see
`sdf.realize`), rather than answering from its empty surface list.
`centroid` is the centre of mass at uniform density and does not depend on
tessellation; it raises for an open, empty or zero-volume solid.  It used
to return the mean of the mesh vertices, which is biased toward
densely tessellated regions; `vertex_centroid` keeps that estimate for
reproducing older results.

```python

# Region2D queries
area(r: region2d) -> float
perimeter(r: region2d) -> float

# Distance between points
distance(a: point, b: point, tolerance: float) -> float
```

### List Functions

```python
# List operations
len(list: list<T>) -> int
range(end: int) -> list<int>                       # [0, 1, ..., end-1]
range(start: int, end: int) -> list<int>           # [start, ..., end-1]
range(start: int, end: int, step: int) -> list<int>
concat(list1: list<T>, list2: list<T>) -> list<T>
append(list: list<T>, item: T) -> list<T>          # a new list; the argument is unchanged
reverse(list: list<T>) -> list<T>
flatten(list: list<list<T>>) -> list<T>
```

An empty list literal takes the element type of the list it is assigned to,
so a typed list can be seeded empty and filled in a loop (a fragment from a
command body, with `LEG` another command and `n` a parameter):

```python
parts: list<solid> = []
for i in range(n):
    parts = append(parts, translate(LEG(), 20.0 * i, 0.0, 0.0))
```

### Aggregation Functions

```python
# Numeric aggregation
sum(values: list<float>) -> float       # Sum all values
product(values: list<float>) -> float   # Multiply all values
min_of(values: list<float>) -> float    # Find minimum value
max_of(values: list<float>) -> float    # Find maximum value

# Boolean aggregation
any_true(values: list<bool>) -> bool    # True if any element is true
all_true(values: list<bool>) -> bool    # True if all elements are true
```

### Utility Functions

```python
# Debug output
print(value, ...) -> bool  # variadic, returns true

# Join the text of the arguments: str("leaf_", 2, "_", 0.5) == "leaf_2_0.5".
# The DSL has no string operators; this is how a loop or a recursive command
# gives each part and mate it adds a name of its own.
str(value, ...) -> string  # variadic

# Convert one scalar (int, float, bool or string) to another scalar type.
# int() truncates toward zero; a number is true when non-zero; text must
# spell a number, or "true" / "false" for bool(). Bad text fails at run time.
float(value) -> float      # float(2) == 2.0, float("1.5") == 1.5
int(value) -> int          # int(2.9) == 2, int(-2.9) == -2, int("42") == 42
bool(value) -> bool        # bool(0) == false, bool("true") == true

# Empty solid, e.g. to seed a union accumulator
empty_solid() -> solid
```

Other type names (`solid`, `string`, `region2d`, ...) are not functions: a
call such as `string(3)` is error `E270`. Use `str(...)` to make a string.

## No Method Syntax

yapCAD 1.2.0 has no method calls on values: `dsl check` rejects
`my_solid.translate(...)`, `region.union(...)` and the like with an error
saying methods are not supported. Use the function form instead --
`translate(my_solid, 10.0, 0.0, 0.0)`, `union2d(a, b)`,
`apply(t, my_solid)`. The dotted form `name.COMMAND(...)` is still how a
command is called through an import namespace (see Cross-module imports).

## Statements

Most snippets in this section are fragments of a command body; the complete
programs are under Common Patterns below.

### Variable Declaration

```python
# Explicit type annotation (preferred)
width: float = 10.0
gear: solid = involute_gear(24, 2.0, 20.0, 10.0)

# With 'let' keyword (also supported)
let height: float = 5.0
```

### Require (Assertions)

```python
# Validate parameters - raises error if false
require width > 0.0
require height > 0.0 and depth > 0.0
```

### Emit (Output)

```python
# Return the result from a command
emit result
```

### For Loops

```python
# Iterate over a range
for i in range(10):
    # body

# Iterate over a list
for item in my_list:
    # body
```

**Note:** The DSL does not support `while` loops. This restriction ensures all DSL programs
are statically verifiable (guaranteed to terminate). Use `for i in range(max_iterations)`
with early return instead:

```python
# Newton's method for the square root of `target`
command FIND_ROOT(target: float = 2.0) -> float:
    require target > 0.0
    x: float = target
    for i in range(100):  # Maximum 100 iterations
        if abs(x * x - target) < 0.000001:
            emit x  # Early return when condition met
        x = x - (x * x - target) / (2.0 * x)
    emit x  # Return best result after max iterations
```

### Command Recursion

Commands can call other commands, enabling modular designs:

```python
command make_branch(depth: int) -> solid:
    if depth <= 0:
        emit cylinder(1.0, 5.0)
    branch: solid = cylinder(1.0, 5.0)
    sub: solid = make_branch(depth - 1)  # Recursive call
    emit union(branch, translate(sub, 0.0, 0.0, 5.0))
```

A recursive command can also be called for its effect -- growing an
assembly, one `add_part` and one `add_named_mate` per call -- and may call
itself more than once to branch. (A fragment: `LINK` stands for a part
command whose `@meta(assembly.datums=...)` declares `root` and `tip` datums.)

```python
command grow(a: assembly, parent: string, name: string, n: int) -> assembly:
    if n <= 0:
        emit a
    add_part(a, LINK(), name)
    add_named_mate(a, str("j_", name), "revolute", parent, "tip", name, "root")
    grow(a, name, str(name, "s"), n - 1)        # carry on
    if n > 1:
        grow(a, name, str(name, "b"), n - 1)    # and branch
    emit a
```

**Repeated calls are built once.** A command's result depends only on its
arguments, so a call with the same arguments as an earlier one returns that
call's result -- the same solid, not a copy. A recursive design therefore
builds, meshes and simplifies each *distinct* part once, however many times
the recursion asks for it. This applies to calls whose arguments are all
numbers, booleans and strings; a command given an assembly (like `grow`
above) always runs, as does one that calls `print` or native code. Set
`YAPCAD_DSL_MEMOIZE=0` to turn it off.

Because the repeats are one solid, Python code that edits a returned part
in place (tagging it, setting its material) changes every instance of that
part. Copy the solid first to change just one.

**Recursion Limits:** To prevent runaway recursion, command-to-command call depth is
limited to 100 by default. The type checker warns about recursive call patterns.
Configure the limit via:
- CLI: `--recursion-limit 200`
- Environment: `YAPCAD_DSL_RECURSION_LIMIT=200`

### Conditionals

```python
if condition:
    # body
elif other_condition:
    # body
else:
    # body
```

### Conditional Expressions (Ternary)

The DSL supports Python-style conditional expressions for inline value selection:

```python
# Basic syntax: value_if_true if condition else value_if_false
result: float = 10.0 if use_metric else 25.4 * value

# With comparison
status: string = "hot" if temperature > 100.0 else "cold"

# Nested (chained) conditionals
grade: string = "A" if score >= 90.0 else ("B" if score >= 80.0 else "C")

# Selecting geometry
shape: solid = box(10.0, 10.0, 10.0) if use_cube else cylinder(5.0, 10.0)
```

Conditional expressions are useful for:
- Selecting between two values based on a boolean parameter
- Unit conversion (metric vs imperial)
- Choosing geometry based on configuration
- Inline computation without separate if/else blocks

**Note:** Both branches must have compatible types, and the condition must be a boolean.

### List Comprehensions

Create lists using comprehension syntax:

```python
# Map: transform each element
squares: list<float> = [x * x for x in values]

# Generate from range
angles: list<float> = [i * 30.0 for i in range(12)]

# Filter: select elements matching condition
positives: list<float> = [x for x in values if x > 0.0]

# Combined map and filter
big_squares: list<float> = [x * x for x in values if x > 10.0]
```

#### Nested Comprehensions

Multiple `for` clauses create nested iterations (cartesian products):

```python
# Nested comprehension - generates all (x, y) combinations
sums: list<int> = [x + y for x in xs for y in ys]
# Equivalent to: for x in xs: for y in ys: append(x + y)

# With conditions on outer loop
filtered_outer: list<int> = [x + y for x in xs if x > 0 for y in ys]

# With conditions on inner loop
filtered_inner: list<int> = [x + y for x in xs for y in ys if y < 10]

# With conditions on both loops
filtered_both: list<int> = [x + y for x in xs if x > 0 for y in ys if y < 10]

# Triple nesting
products: list<int> = [x + y + z for x in xs for y in ys for z in zs]
```

**Resource Limits:** To prevent combinatorial explosion, list comprehensions have two limits:
- **Maximum nesting depth:** 4 levels (e.g., `[... for a in xs for b in ys for c in zs for d in ws]`)
- **Maximum result size:** 100,000 elements

Exceeding either limit raises a runtime error. For larger datasets, use explicit for loops
with batch processing.

**Example: Creating patterns with symmetric geometry** (a fragment:
`make_hole` stands for a helper command of your own)

```python
# Generate holes at 3 sectors (0°, 120°, 240°) with multiple angles per sector
sector_offsets: list<float> = [0.0, 120.0, 240.0]
base_angles: list<float> = [50.0, 60.0, 70.0]

all_holes: list<solid> = [
    make_hole(radius, thickness, base_angle + offset)
    for offset in sector_offsets
    for base_angle in base_angles
]
# Creates 9 holes: 3 sectors × 3 angles per sector
```

## Common Patterns

### Box with Hole

```python
module bracket

command MAKE_BRACKET(
    width: float,
    height: float,
    thickness: float,
    hole_radius: float
) -> solid:
    # Create main plate
    plate: solid = box(width, height, thickness)

    # Create hole cylinder (slightly longer for clean cut)
    hole: solid = cylinder(hole_radius, thickness + 1.0)

    # box() is centred on Z = 0 but cylinder() starts at Z = 0, so move the
    # hole down by half its length to cut through both faces
    hole_pos: solid = translate(hole, 0.0, 0.0, -(thickness + 1.0) / 2.0)

    # Subtract hole from plate
    result: solid = difference(plate, hole_pos)
    emit result
```

### Hollow Box (Shell)

```python
module enclosure

command MAKE_ENCLOSURE(
    width: float,
    depth: float,
    height: float,
    wall_thickness: float
) -> solid:
    require wall_thickness < width / 2.0
    require wall_thickness < depth / 2.0

    outer: solid = box(width, depth, height)

    inner_w: float = width - 2.0 * wall_thickness
    inner_d: float = depth - 2.0 * wall_thickness

    # Both boxes are centred on Z = 0. Raising a full-height cavity by the
    # wall thickness leaves a floor that thick and opens the top cleanly.
    inner: solid = box(inner_w, inner_d, height)
    inner_positioned: solid = translate(inner, 0.0, 0.0, wall_thickness)

    # (`shell` is a reserved type name, so it can't be a variable name)
    hollow: solid = difference(outer, inner_positioned)
    emit hollow
```

### Swept Path with Bends

```python
module pipe_jig

# Helper: create a path with two bends
command make_bent_path(
    seg1_length: float,
    seg2_length: float,
    seg3_length: float,
    bend_angle: float
) -> path3d:
    angle_rad: float = radians(bend_angle)
    double_rad: float = radians(2.0 * bend_angle)

    # First segment along Y
    p0: point3d = point(0.0, 0.0, 0.0)
    p1: point3d = point(0.0, seg1_length, 0.0)

    # Direction after first bend
    dir1_x: float = sin(angle_rad)
    dir1_y: float = cos(angle_rad)

    # Second bend point
    p2_x: float = seg2_length * dir1_x
    p2_y: float = seg1_length + seg2_length * dir1_y
    p2: point3d = point(p2_x, p2_y, 0.0)

    # Direction after second bend
    dir2_x: float = sin(double_rad)
    dir2_y: float = cos(double_rad)

    # End point
    p3_x: float = p2_x + seg3_length * dir2_x
    p3_y: float = p2_y + seg3_length * dir2_y
    p3: point3d = point(p3_x, p3_y, 0.0)

    # Build path segments
    seg1: path3d = path3d_line(p0, p1)
    seg2: path3d = path3d_line(p1, p2)
    seg3: path3d = path3d_line(p2, p3)

    spine: path3d = make_path3d(seg1, seg2, seg3)
    emit spine

# Main command: sweep a profile along the bent path
command MAKE_BENT_TUBE(
    profile_width: float = 10.0,
    profile_height: float = 10.0,
    bend_angle: float = 15.0
) -> solid:
    # Create profile
    profile: region2d = rectangle(profile_width, profile_height)

    # Create path
    spine: path3d = make_bent_path(50.0, 200.0, 50.0, bend_angle)

    # Sweep with adaptive tangent tracking (5 degree threshold)
    result: solid = sweep_adaptive(profile, spine, 5.0)
    emit result
```

### Gear Creation

```python
module gears

command MAKE_SPUR_GEAR(
    teeth: int,
    module_mm: float,
    face_width: float
) -> solid:
    require teeth >= 6
    require module_mm > 0.0

    # Standard 20-degree pressure angle
    gear: solid = involute_gear(teeth, module_mm, 20.0, face_width)
    emit gear
```

For a 1:1 right-angle pair, place both gears at the same pitch apex. Keep the
first axis on `+Z`, rotate the mate axis 90 degrees about `+Y`, and phase the
mate by half a tooth pitch (`180 / teeth` degrees). During motion, an external
miter pair follows `mate_angle = phase - driver_angle`. The core
`make_straight_bevel_pair()` helper applies this placement and phase convention
for validation or Python-based assembly construction.

```python
command MAKE_PRINTABLE_MITER() -> solid:
    emit miter_gear(
        teeth=24,
        outer_module_mm=1.5,
        face_width_mm=8.0,
        backlash_mm=0.25,
        bore_diameter_mm=8.3,
        generation_type="spherical_involute",
    )
```

### Pattern with For Loop

```python
module assembly

command MAKE_PEGBOARD(count: int) -> solid:
    require count > 0 and count <= 10

    # Create base
    base: solid = box(100.0, 100.0, 10.0)
    peg: solid = cylinder(5.0, 20.0)

    # Create pegs in a grid
    result: solid = base
    spacing: float = 80.0 / (count + 1)

    for i in range(count):
        for j in range(count):
            x: float = -40.0 + (i + 1) * spacing
            y: float = -40.0 + (j + 1) * spacing
            peg_pos: solid = translate(peg, x, y, 10.0)
            result = union(result, peg_pos)

    emit result
```

### Pattern with Aggregation Functions

Using `union_all` and `difference_all` for cleaner multi-body operations:

```python
module thrust_plate

command MAKE_PLATE_WITH_HOLES(
    diameter: float,
    thickness: float,
    hole_radius: float
) -> solid:
    # Create base plate
    plate: solid = cylinder(diameter / 2.0, thickness)

    # Create holes at 120° intervals using list comprehension
    hole_angles: list<float> = [i * 120.0 for i in range(3)]
    holes: list<solid> = [
        translate(
            cylinder(hole_radius, thickness + 2.0),
            (diameter / 3.0) * cos(radians(angle)),
            (diameter / 3.0) * sin(radians(angle)),
            -1.0
        )
        for angle in hole_angles
    ]

    # Subtract all holes at once using difference_all
    result: solid = difference_all(plate, holes)
    emit result
```

Using `union_all` to combine multiple parts:

```python
module assembly

command MAKE_FRAME() -> solid:
    # Create individual parts
    bottom_rail: solid = box(100.0, 10.0, 10.0)
    top_rail: solid = translate(box(100.0, 10.0, 10.0), 0.0, 0.0, 50.0)
    left_post: solid = translate(box(10.0, 10.0, 50.0), -45.0, 0.0, 25.0)
    right_post: solid = translate(box(10.0, 10.0, 50.0), 45.0, 0.0, 25.0)

    # Union all parts at once
    parts: list<solid> = [bottom_rail, top_rail, left_post, right_post]
    frame: solid = union_all(parts)
    emit frame
```

### Spline-Based Profile

```python
module organic

command MAKE_BLOB(scale: float = 10.0) -> solid:
    # Create organic shape using Catmull-Rom spline
    pts: list<point> = [
        point(1.0 * scale, 0.0),
        point(0.8 * scale, 0.6 * scale),
        point(0.0, 1.0 * scale),
        point(-0.8 * scale, 0.6 * scale),
        point(-1.0 * scale, 0.0),
        point(-0.8 * scale, -0.6 * scale),
        point(0.0, -1.0 * scale),
        point(0.8 * scale, -0.6 * scale)
    ]

    # Create closed Catmull-Rom spline
    spline: catmullrom = catmullrom(pts, true, 0.5)

    # Convert to region and extrude
    profile: region2d = region_from_spline(spline, 64)
    result: solid = extrude(profile, scale * 0.5)
    emit result
```

## Type System Notes

1. **Int/Float compatibility**: `int` is assignable to `float` parameters
2. **Point polymorphism**: `point2d` and `point3d` are subtypes of `point`
3. **Vector polymorphism**: `vector2d` and `vector3d` are subtypes of `vector`
4. **Annotations recommended**: an annotated declaration (`x: float = ...`) is
   checked against its type; an unannotated assignment (`x = 3.0`) takes the
   type of its value, or updates an existing variable of the same or an
   enclosing scope, which must then accept the new value's type

## Error Messages

`dsl check` reports each problem with its line:

```
Type checking failed with 1 error(s):
  Line 4: Cannot assign 'string' to variable of type 'float'
```

Common error codes (from `yapcad/dsl/errors.py` and `checker.py`):

| Code | Meaning |
|---|---|
| `E001`–`E008` | Lexer errors: unexpected character, unterminated string or comment, bad escape or number literal |
| `E101`–`E103` | Parser errors: unexpected token, unexpected end of file, invalid expression |
| `E201` | Command already defined |
| `E202` / `E203` | Duplicate parameter / default value of the wrong type |
| `E205` | Function already defined |
| `E210` / `E212` | Value of the wrong type assigned to a variable / target |
| `E211` | Variable already defined in this scope |
| `E220`, `E226`, `E227` | `require`, `if`, `elif` condition is not boolean |
| `E230` | `emit` value does not match the command's return type |
| `E231` | `return` used in a command; a command returns with `emit` |
| `E240` | Undefined identifier |
| `E250`–`E261` | Operator applied to operands of the wrong type |
| `E270` | Unknown function |
| `E271` | Too many arguments, or a required argument missing |
| `E272` / `E274` | Argument of the wrong type (by name / by position) |
| `E273` / `E275` | Unknown parameter name / argument given twice |
| `E276` | Argument value outside the allowed set (e.g. `generation_type`) |
| `E291` | Ambiguous imported command |
| `E301` | `require` constraint failed (at run time) |

## Assembly Solving and Posing

The DSL can retain emitted part solids, lift their annotated datums, solve a
rooted assembly tree, pose revolute joints, and emit positioned geometry.
(A fragment from a command body: `base`, `rocker` and `right_rocker` are
solids whose `@meta(assembly.datums=...)` declare the named datums.)

```python
let mechanism: assembly = assembly("mechanism")
add_part(mechanism, base, "base")
add_part(mechanism, rocker, "rocker")
add_part(mechanism, right_rocker, "right_rocker")
add_named_mate(mechanism, "rocker_pivot", "revolute",
               "base", "pivot", "rocker", "root_axis")
set_mate_limits(mechanism, "rocker_pivot", -0.785398, 0.785398)
add_named_mate(mechanism, "right_rocker_pivot", "revolute",
               "base", "right_pivot", "right_rocker", "root_axis")
add_joint_coupling(mechanism, "rocker_differential",
                   "right_rocker_pivot", ["rocker_pivot"], [-1.0], 0.0)
solve_assembly(mechanism, "base")
set_joint_position(mechanism, "rocker_pivot", 0.785398)
emit assembly_compound(mechanism)
```

Assembly builtins:

| Function | Result | Purpose |
|---|---|---|
| `assembly(name)` | `assembly` | Create an assembly handle |
| `add_part(asm, solid, name)` | `assembly` | Add and retain a solid instance; lift `assembly.datums` metadata |
| `add_mate(asm, kind, part_a, datum_a, part_b, datum_b)` | `assembly` | Add a backwards-compatible synthesized-name mate |
| `add_named_mate(asm, name, kind, part_a, datum_a, part_b, datum_b)` | `assembly` | Add a stable, pose-addressable mate |
| `solve_assembly(asm, root_part)` | `assembly` | Solve a rooted rigid/revolute placement tree |
| `fix_part(asm, name)` | `assembly` | Keep a part at the pose it was added in, instead of placing it by mates; parts mated to it are placed from it |
| `set_joint_position(asm, mate_name, value)` | `assembly` | Set an absolute revolute position in radians and re-solve |
| `set_mate_limits(asm, mate_name, min_value, max_value)` | `assembly` | Set inclusive revolute position limits in radians |
| `add_joint_coupling(asm, name, dependent, drivers, coefficients, offset)` | `assembly` | Define `dependent = offset + sum(coefficients[i] * drivers[i])` |
| `part_transform(asm, part_name)` | `transform` | Return a solved instance transform |
| `assembly_compound(asm)` | `solid` | Return all retained solids in solved world positions |
| `validate_assembly(asm)` | `bool` | Evaluate design constraints at current transforms |
| `assembly_report(asm)` | `string` | Produce a human-readable structure/validation report |
| `emit_assembly(asm)` | `string` | Export semantic Mechatron-shaped graph JSON |

The placement graph must be connected and acyclic. Each non-root part must
have one placement parent. Rooted solving currently supports `rigid` and
`revolute` mates; unsupported placement kinds fail with an explicit diagnostic.
Joint values are absolute radians, not accumulated deltas.
Revolute limits also use radians and include both boundary values. Limits on
dependent joints are checked after coupling expressions have been evaluated.

Two things to know when the parts come from a parametric or recursive
command:

- **`solve_assembly` solves with every joint at zero**, and refuses if a
  joint's limits exclude zero. For a joint whose range does not include
  zero -- a side branch that only swings between 55 and 135 degrees -- solve
  first, then `set_joint_position`, then `set_mate_limits`.
- **Datums are literals and do not follow a transform.** A part's
  `@meta(assembly.datums=[...])` positions are in the frame the command
  emits its solid in; `translate`, `rotate` or `scale` applied to that solid
  afterwards moves the geometry and leaves the datums where they were. Build
  the part where its datums say it is. A command whose size depends on a
  parameter can declare one datum per size (`tip0`, `tip1`, ...) and let the
  caller pick with `str("tip", level)`.

`examples/ivy_vine/ivy_vine.dsl` does both.

Once a design carries datums, named mates and limits, it can be swept for
clearance without meshing: build it with `representation="sdf"` and hand the
result to `yapcad.rom`. See the [ROM sweep guide](rom_guide.rst).

Joint couplings currently operate on revolute mate coordinates. Each coupling
names its dependent joint explicitly, making chained dependencies deterministic
and independent of declaration order. Driver and coefficient lists must have
the same length. A dependent joint cannot be positioned directly; pose one of
its drivers instead. Coupling cycles, duplicate dependent joints, unknown mate
names, and derived values outside mate limits fail without changing the last
valid pose. For the rover differential, `right = -1.0 * left` enforces
`left + right = 0` in chassis-relative coordinates.

## Package Integration

When using `--package`, the DSL automatically:
- Creates a `.ycpkg` directory structure
- Exports geometry to JSON format
- Records provenance metadata (DSL command, parameters, version)

When the emitted solid comes from `assembly_compound(asm)`, packaging retains
the assembly as a `ycpkg-spec-v0.2` product definition. It writes canonical
component geometry, positioned instances, the native mate/coupling graph, and a
BOM derived from instance quantities in addition to the positioned primary
geometry used by existing viewers. Entity-only commands continue to produce
`ycpkg-spec-v0.1` packages. STEP files can be generated with the package export
tool and registered under `exports`.

For an assembly package, repeat `--component-export stl` and
`--component-export step` to create one component-local manufacturing model per
unique fabricated component. Component STEP export requires analytic BREP. For
a direct STEP output, add `--strict-step` to reject faceted fallback explicitly;
use `--strict-stl` to reject display-mesh STL fallback.

```bash
# Create a package with full provenance
python -m yapcad.dsl run design.dsl MAKE_PART --package output.ycpkg

# View the package
python tools/ycpkg_viewer.py output.ycpkg
```

## Programmatic API

For scripts and automation:

```python
from yapcad.dsl import compile_and_run

# Run a DSL command programmatically
source = open("design.dsl").read()
result = compile_and_run(source, "MAKE_PART", {"width": 10.0, "height": 5.0})

if result.success:
    solid = result.geometry  # The yapCAD solid (same as result.emit_result.data)
    # Use the solid...
else:
    print(f"Error: {result.error_message}")
```

`compile_and_run(source, command_name, parameters, ...)` also takes:

| Keyword | Meaning |
|---|---|
| `source_path` | Path of the source file; needed to resolve `use` imports |
| `recursion_limit` | Command call depth limit (default 100) |
| `representation` | `"mesh"` (default) or `"sdf"`, as `--representation` |
| `sdf_cell_mm` | Cell size SDF primitives are meshed at, as `--sdf-cell` |
| `sdf_simplify` | `False` keeps uniform meshes of finished SDF parts, as `--no-simplify` |
| `sdf_mesh` | `False` defers meshing SDF results, as `--defer-mesh` |

`package_from_dsl` takes the same `representation`, `sdf_cell_mm`,
`sdf_simplify` and `source_path` keywords.

## Static Verifiability and Safety

The yapCAD DSL is designed for **static verifiability**: programs are guaranteed to terminate
and have bounded resource consumption (within configured limits). This makes DSL files safe
to execute without manual review, unlike arbitrary Python code.

### Safety Guarantees

| Feature | Guarantee | Mechanism |
|---------|-----------|-----------|
| Iteration | Bounded | `for` loops iterate over pre-computed finite lists; `while` is not supported |
| Recursion | Depth-limited | Command-to-command calls limited to 100 (configurable) |
| List sizes | Bounded | Comprehensions limited to 100,000 elements |
| Nesting | Depth-limited | Comprehensions limited to 4 nesting levels |

### Resource Limits

| Resource | Default Limit | Configuration |
|----------|---------------|---------------|
| Recursion depth | 100 | `--recursion-limit N` or `YAPCAD_DSL_RECURSION_LIMIT` |
| Comprehension elements | 100,000 | Code constant (recompile to change) |
| Comprehension nesting | 4 levels | Code constant (recompile to change) |

### Escape Hatches (Advanced Use)

For complex operations that cannot be expressed in pure DSL, two escape hatches exist.
These **bypass static verifiability** and require manual review. (The `@meta` and
`@ui` decorators, by contrast, run no code; see [Parameter Decorators](#parameter-decorators).)

**@native decorator** - Embed Python functions:
```python
@native
def complex_calculation(x: float, y: float) -> float:
    # Arbitrary Python code - not statically verified
    import numpy as np
    return float(np.sqrt(x**2 + y**2))
```

**Legacy Python blocks** (deprecated):
```python
native python {
    def helper(x):
        return x * 2
} exports {
    fn helper(x: float) -> float;
}
```

The `exports` block declares each native function with `fn name(args) ->
type;`; the declaration is checked against the Python code when the module
loads, and a mismatch is a load-time error.  The block body may be
indented; yapCAD dedents it before execution.

The type checker issues warnings (W212, W213) when native code is present, indicating
that manual review is required for type safety.

### Type Checker Warnings

| Code | Meaning |
|------|---------|
| W201 | Unknown statement type |
| W210 | Python block requires manual review |
| W211 | Python expression requires manual review |
| W212 | Native Python block requires manual review |
| W213 | Native function requires manual review |
| W220 | Unknown expression type |
| W230 | `if` branches have different types |
| W231 | `match` pattern may not match the subject's type |
| W290 | A local command shadows an imported one of the same name |
| W301 | Direct recursion detected (command calls itself) |
| W302 | Mutual recursion detected (command call cycle) |
| W310 | `@meta`: unknown namespace or root field |
| W311 | `@meta`: unknown field in the `assembly` namespace |
| W312 | `@meta`: unknown field in the `operation` namespace |

## See Also

- `docs/yapCADone.rst` - yapCAD 1.0 roadmap and feature status
- `docs/ycpkg_spec.rst` - Package specification
- `examples/` - Example DSL files
