"""A require that fails in a called command fails the caller too."""
import textwrap

from yapcad.dsl import compile_and_run
from yapcad.dsl.__main__ import main

SOURCE = textwrap.dedent("""
    module nested
    command INNER(r: float) -> solid:
        require r > 0.0, "radius must be positive"
        emit box(abs(r) + 1.0, 1.0, 1.0)

    command MIDDLE(r: float) -> solid:
        emit INNER(r)

    command OUTER(r: float) -> solid:
        part: solid = MIDDLE(r)
        emit part
""")


def test_nested_require_failure_reaches_the_caller():
    for command in ("INNER", "MIDDLE", "OUTER"):
        result = compile_and_run(SOURCE, command, {"r": -1.0})
        assert not result.success, command
        assert len(result.require_failures) == 1, command


def test_nested_call_with_valid_arguments_still_succeeds():
    result = compile_and_run(SOURCE, "OUTER", {"r": 1.0})
    assert result.success, result.error_message
    assert result.require_failures == []


def test_a_failed_call_is_not_answered_from_the_memo():
    source = SOURCE + textwrap.dedent("""
        command TWICE(r: float) -> solid:
            first: solid = INNER(r)
            emit INNER(r)
    """)
    result = compile_and_run(source, "TWICE", {"r": -1.0})
    assert not result.success
    assert len(result.require_failures) == 2


def test_require_message_is_recorded_as_text():
    result = compile_and_run(SOURCE, "INNER", {"r": -1.0})
    failure = result.require_failures[0]
    assert failure.message == "radius must be positive"
    assert "radius must be positive" in result.error_message
    assert "r > 0.0" in result.error_message


def test_cli_reports_the_failed_require(tmp_path, capsys):
    dsl = tmp_path / "nested.dsl"
    dsl.write_text(SOURCE)
    code = main(["run", str(dsl), "OUTER", "--param", "r=-1.0"])
    assert code == 1
    assert "radius must be positive" in capsys.readouterr().err
