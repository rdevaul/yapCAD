"""Tests for the viewer's positions-file parsing (no VTK needed).

The chain-to-viewer hand-off: ``KinematicChain.export_json`` writes parts
under ``"parts"`` with a ``world_transform`` each, and the viewer must place
them from that (issue #147). The flat viewer format must keep working.
"""

import json

import numpy as np
import pytest

from yapcad.kinematics import (
    CoordinateFrame, Joint, JointType, KinematicChain, KinematicPart,
    Transform,
)
from yapcad.viewer.positions import (
    is_chain_document, load_positions, parse_positions,
)


def _two_link_chain():
    """BASE at (10, 0, 0); LINK1 on BASE's MOUNT (z=5), revolved 90 deg."""
    chain = KinematicChain("arm")
    base = KinematicPart(
        name="BASE",
        joint=Joint("base_joint", JointType.FIXED,
                    base_transform=Transform.from_translation(10, 0, 0)),
        frames={"MOUNT": CoordinateFrame(
            name="MOUNT", transform=Transform.from_translation(0, 0, 5))},
        color=(0.1, 0.2, 0.3),
    )
    chain.add_part(base)
    link = KinematicPart(
        name="LINK1",
        parent="BASE",
        parent_frame="MOUNT",
        joint=Joint("joint1", JointType.REVOLUTE, axis=(0, 0, 1)),
        stl_path="link1.stl",
    )
    chain.add_part(link)
    chain.set_joint_value("LINK1", 90.0)
    return chain


def test_chain_export_parses_to_world_matrices(tmp_path):
    chain = _two_link_chain()
    path = tmp_path / "positions.json"
    chain.export_json(str(path))

    positions = load_positions(path)

    assert set(positions) == {"BASE", "LINK1"}
    for name in positions:
        expected = chain.get_world_transform(name).matrix
        got = np.array(positions[name]["transform_matrix"])
        assert got.shape == (4, 4)
        np.testing.assert_allclose(got, expected, atol=1e-12)

    # LINK1: translated up by the MOUNT frame and turned 90 deg about z.
    link = np.array(positions["LINK1"]["transform_matrix"])
    base = np.array(positions["BASE"]["transform_matrix"])
    np.testing.assert_allclose(
        base, Transform.from_translation(10, 0, 0).matrix)
    np.testing.assert_allclose(link[:3, 3], [10, 0, 5], atol=1e-9)
    np.testing.assert_allclose(link[:3, 0], [0, 1, 0], atol=1e-9)
    np.testing.assert_allclose(link[:3, 1], [-1, 0, 0], atol=1e-9)

    # Part metadata carries over.
    assert positions["LINK1"]["stl_file"] == "link1.stl"
    assert "stl_file" not in positions["BASE"]
    assert positions["BASE"]["color"] == [0.1, 0.2, 0.3]


def test_stl_files_mapping_supplies_and_overrides(tmp_path):
    data = _two_link_chain().to_dict()
    positions = parse_positions(
        data, stl_files={"BASE": tmp_path / "base.stl", "LINK1": "l.stl",
                         "MISSING": "x.stl"})
    assert positions["BASE"]["stl_file"] == str(tmp_path / "base.stl")
    assert positions["LINK1"]["stl_file"] == "l.stl"
    assert "MISSING" not in positions


def test_chain_format_detected():
    data = _two_link_chain().to_dict()
    assert is_chain_document(data)
    # The document's "name" key is not mistaken for a part.
    assert "name" not in parse_positions(data)
    assert "parts" not in parse_positions(data)


def test_world_transform_from_translation_and_rotation():
    data = {"name": "a", "parts": {"P": {"world_transform": {
        "translation": [1, 2, 3], "rotation_xyz": [0, 0, 90]}}}}
    m = np.array(parse_positions(data)["P"]["transform_matrix"])
    np.testing.assert_allclose(m[:3, 3], [1, 2, 3], atol=1e-12)
    np.testing.assert_allclose(m[:3, 0], [0, 1, 0], atol=1e-9)


def test_chain_without_world_transforms_is_an_error():
    data = _two_link_chain().to_dict(include_world_transforms=False)
    with pytest.raises(ValueError, match="include_world_transforms"):
        parse_positions(data)


def test_flat_format_unchanged(tmp_path):
    flat = {
        "SERVO": {
            "stl_file": "xh540_servo.stl",
            "transform_matrix": [[1, 0, 0, 0], [0, 1, 0, 0],
                                 [0, 0, 1, 28], [0, 0, 0, 1]],
            "color": [0.2, 0.2, 0.2],
        },
        "BRACKET": {"transform_matrix": np.eye(4).tolist()},
    }
    path = tmp_path / "flat.json"
    path.write_text(json.dumps(flat))
    assert not is_chain_document(flat)
    assert load_positions(path) == flat


def test_flat_format_with_part_named_parts():
    flat = {"parts": {"transform_matrix": np.eye(4).tolist()}}
    assert not is_chain_document(flat)
    assert parse_positions(flat) == flat


def test_malformed_matrix_rejected():
    data = {"parts": {"P": {"world_transform": {"matrix": [[1, 0], [0, 1]]}}}}
    with pytest.raises(ValueError, match="4x4"):
        parse_positions(data)


def test_parser_imports_without_vtk():
    # Run the import in a fresh interpreter where ``import vtk`` fails.
    import subprocess
    import sys
    code = (
        "import sys; sys.modules['vtk'] = None\n"
        "from yapcad.viewer.positions import parse_positions\n"
        "print(parse_positions({'parts': {'P': {'world_transform': "
        "{'matrix': [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]}}}})['P']"
        "['transform_matrix'][3][3])\n"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                         text=True, check=True)
    assert out.stdout.strip() == "1.0"


@pytest.mark.skipif(
    __import__("importlib").util.find_spec("vtk") is None,
    reason="VTK not installed")
def test_vtk_viewer_loads_chain_export(tmp_path):
    from yapcad.viewer.config import ViewerConfig
    try:
        from yapcad.viewer.vtk_viewer import VTKViewer
    except Exception as exc:  # pragma: no cover - broken VTK install
        pytest.skip(f"VTK viewer unavailable: {exc}")

    chain = _two_link_chain()
    chain.export_json(str(tmp_path / "positions.json"))
    stl = ("solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\n"
           "vertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid t\n")
    (tmp_path / "BASE.stl").write_text(stl)
    (tmp_path / "other.stl").write_text(stl)

    config = ViewerConfig(stl_dir=str(tmp_path))
    try:
        viewer = VTKViewer(config)
    except Exception as exc:  # pragma: no cover - no render context
        pytest.skip(f"cannot create VTK viewer: {exc}")
    loaded = viewer.load_from_json(tmp_path / "positions.json",
                                   stl_files={"LINK1": "other.stl"})
    assert loaded == 2
    assert set(viewer.get_part_names()) == {"BASE", "LINK1"}
    vm = viewer.actor_transforms["LINK1"].GetMatrix()
    got = [[vm.GetElement(i, j) for j in range(4)] for i in range(4)]
    np.testing.assert_allclose(
        got, chain.get_world_transform("LINK1").matrix, atol=1e-9)
