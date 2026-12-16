"""The type checker and the runtime have to agree about the built-ins.

A built-in the checker knows but the runtime lacks passes ``check`` and then
fails when the program runs; one the runtime has but the checker lacks is
unusable, because ``check`` (and so ``run``) rejects it as unknown.  These
tests hold the two tables together and cover the specific mismatches that
were found before the 1.2.0 release.
"""

import textwrap

import pytest

from yapcad.dsl import compile_and_run
from yapcad.dsl.checker import check
from yapcad.dsl.lexer import tokenize
from yapcad.dsl.parser import parse
from yapcad.dsl.runtime.builtins import get_builtin_registry
from yapcad.dsl.symbols import SymbolTable
from yapcad.dsl.types import EDGE, SOLID, ListType
from yapcad.brep import occ_available
from yapcad.geom3d import issolid


# Names allowed in one table but not the other.  Each needs a reason; keep
# both empty unless a built-in genuinely cannot appear in the other table.
CHECKER_ONLY = {
    # (none)
}
RUNTIME_ONLY = {
    # (none)
}


def check_source(source):
    return check(parse(tokenize(textwrap.dedent(source))))


def errors(result):
    return [d for d in result.diagnostics if d.code.startswith("E")]


def test_every_checker_builtin_has_a_runtime_implementation():
    checker = set(SymbolTable().get_all_builtins())
    runtime = set(get_builtin_registry()._functions)
    missing = sorted(checker - runtime - set(CHECKER_ONLY))
    assert missing == [], f"checker-only builtins: {missing}"


def test_every_runtime_builtin_has_a_checker_signature():
    checker = set(SymbolTable().get_all_builtins())
    runtime = set(get_builtin_registry()._functions)
    missing = sorted(runtime - checker - set(RUNTIME_ONLY))
    assert missing == [], f"runtime-only builtins: {missing}"


def test_the_allow_lists_name_only_real_mismatches():
    """An exception that is no longer one should be taken off the list."""
    checker = set(SymbolTable().get_all_builtins())
    runtime = set(get_builtin_registry()._functions)
    assert set(CHECKER_ONLY) <= checker - runtime
    assert set(RUNTIME_ONLY) <= runtime - checker


# --------------------------------------------------------------- edges

EDGE_FUNCTIONS = [
    "select_vertical_edges", "select_horizontal_edges",
    "select_edges_by_direction", "select_edges_by_length",
    "select_edges_at_z", "select_edges_in_z_range",
    "select_top_edges", "select_bottom_edges",
    "union_edges", "intersect_edges", "subtract_edges",
]


@pytest.mark.parametrize("name", EDGE_FUNCTIONS)
def test_edge_selectors_return_a_list_of_edges(name):
    sig = SymbolTable().lookup_builtin(name)
    assert sig.return_type == ListType(EDGE)


@pytest.mark.parametrize("name", ["fillet_edges", "chamfer_edges"])
def test_selective_finishing_returns_a_solid(name):
    sig = SymbolTable().lookup_builtin(name)
    assert [p[1] for p in sig.params][:2] == [SOLID, ListType(EDGE)]
    assert sig.return_type == SOLID


def test_the_edge_selection_calls_check():
    result = check_source("""
        command C() -> solid:
            let b: solid = box(20.0, 20.0, 10.0)
            let v: list<edge> = select_vertical_edges(b)
            let v2: list<edge> = select_vertical_edges(b, 2.0)
            let up: vector3d = vector(0.0, 0.0, 1.0)
            let d: list<edge> = select_edges_by_direction(b, up)
            let l: list<edge> = select_edges_by_length(b, 5.0, 50.0)
            let z: list<edge> = select_edges_at_z(b, 5.0)
            let r: list<edge> = select_edges_in_z_range(b, 0.0, 10.0, 0.01)
            let t: list<edge> = select_top_edges(b)
            let u: list<edge> = union_edges(t, select_bottom_edges(b))
            let i: list<edge> = intersect_edges(u, l)
            let s: list<edge> = subtract_edges(v, z)
            let h: list<edge> = select_horizontal_edges(b, tolerance=1.0)
            emit chamfer_edges(fillet_edges(b, s, 1.0), r, 0.5)
    """)
    assert errors(result) == []


def test_an_edge_list_is_not_a_solid():
    result = check_source("""
        command C() -> solid:
            let b: solid = box(20.0, 20.0, 10.0)
            emit fillet_edges(b, b, 1.0)
    """)
    assert [d.code for d in errors(result)] == ["E272"]


@pytest.mark.requires_occ
@pytest.mark.skipif(not occ_available(), reason="needs pythonocc-core")
def test_a_selective_fillet_checks_and_runs():
    source = textwrap.dedent("""
        command C() -> solid:
            let b: solid = box(20.0, 20.0, 10.0)
            let vertical: list<edge> = select_vertical_edges(b)
            let top: list<edge> = select_top_edges(b)
            let picked: list<edge> = union_edges(vertical, top)
            emit fillet_edges(b, picked, 1.0)
    """)
    assert errors(check(parse(tokenize(source)))) == []
    result = compile_and_run(source, "C", {})
    assert result.success, result.error_message
    assert issolid(result.geometry)


# ------------------------------------------------------- other signatures

def test_split_solid_is_a_list_of_solids():
    result = check_source("""
        command C() -> solid:
            let halves: list<solid> = split_solid(box(2.0, 2.0, 2.0),
                point(0.0, 0.0, 0.0), vector(0.0, 0.0, 1.0))
            emit halves[0]
    """)
    assert errors(result) == []
    sig = SymbolTable().lookup_builtin("split_solid")
    assert sig.return_type == ListType(SOLID)
    runtime = get_builtin_registry().get_function("split_solid")
    assert runtime.signature.return_type == ListType(SOLID)


@pytest.mark.parametrize("args, expected", [
    ("3.0", 3.0),
    ("3.0, 1.5", 1.5),
    ("3.0, 1.5, 2.0, 0.25", 0.25),
])
def test_min_takes_one_or_more_numbers(args, expected):
    source = f"""
        command C() -> float:
            emit min({args})
    """
    assert errors(check_source(source)) == []
    result = compile_and_run(textwrap.dedent(source), "C", {})
    assert result.success, result.error_message
    assert result.geometry == pytest.approx(expected)


def test_max_of_ints_is_an_int_and_its_arguments_are_numbers():
    ok = check_source("""
        command C() -> int:
            let n: int = max(1, 4, 2)
            emit n
    """)
    assert errors(ok) == []
    bad = check_source("""
        command C() -> float:
            emit max(1.0, 2.0, "three")
    """)
    assert [d.code for d in errors(bad)] == ["E272"]


def test_min_needs_an_argument():
    assert [d.code for d in errors(check_source("""
        command C() -> float:
            emit min()
    """))] == ["E271"]


def test_text_on_surface_takes_margin_and_font():
    result = check_source("""
        command C() -> solid:
            emit text_on_surface("A", point(0.0, 0.0, 0.0),
                point(0.0, 0.0, 1.0), point(0.0, 1.0, 0.0), 10.0, 1.0,
                0.5, "DejaVuSans")
    """)
    assert errors(result) == []
    sig = SymbolTable().lookup_builtin("text_on_surface")
    assert [p[0] for p in sig.params][-2:] == ["margin", "font"]


@pytest.mark.parametrize("call", [
    "empty_region()",
    "join(a, b)",
    "path([a])",
    "planar_surface(a)",
    "cylindrical_surface(a, 1.0, 2.0)",
    "loft_surface([a])",
    "planet_gear_with_hub(20, 1.0, 5.0, 0.0, 3.0)",
])
def test_builtins_with_no_implementation_are_unknown(call):
    result = check_source(f"""
        command C(a: float, b: float) -> solid:
            let x = {call}
            emit box(1.0, 1.0, 1.0)
    """)
    assert "E270" in [d.code for d in errors(result)]


# ``shell(...)`` is not in the list above: ``shell`` is also a type name, and
# the checker accepts a call to any type name as a loosely checked
# constructor.  That is a separate gap and is not covered here.


def test_shell_is_still_a_type():
    result = check_source("""
        command C(s: shell) -> solid:
            emit box(1.0, 1.0, 1.0)
    """)
    assert errors(result) == []


# ----------------------------------------------------------- methods

@pytest.mark.parametrize("call, hint", [
    ("s.translate(1.0, 0.0, 0.0)", "translate(s, ...)"),
    ("s.union(s)", "union(s, ...)"),
    ("arc(point(0.0, 0.0), 1.0, 0.0, 90.0).at(0.5)", "at"),
])
def test_method_calls_are_rejected_with_the_function_form(call, hint):
    result = check_source(f"""
        command C() -> solid:
            let s: solid = box(1.0, 1.0, 1.0)
            let x = {call}
            emit s
    """)
    found = [d for d in errors(result) if d.code == "E280"]
    assert len(found) == 1
    assert "Method calls are not supported" in found[0].message
    assert hint in found[0].message


# ----------------------------------------------------------- @meta

def test_magnet_is_a_known_meta_field():
    result = check_source("""
        @meta(material={"name": "N52"},
              magnet={"M": [0.0, 1.0, 0.0], "Br_T": 1.28})
        command RING_MAGNET() -> solid:
            emit box(1.0, 1.0, 1.0)

        @meta(magnet.Br_T=1.28)
        command DOTTED() -> solid:
            emit box(1.0, 1.0, 1.0)
    """)
    assert result.diagnostics == []
