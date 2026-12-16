"""Object-valued and string-valued ``material`` metadata in packages."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from yapcad.assembly import Assembly, PartDefinition
from yapcad.geom3d_util import prism
from yapcad.metadata import get_solid_metadata, set_material
from yapcad.package import (
    create_package_from_assembly,
    create_package_from_entities,
    validate_package,
)
from yapcad.package.core import material_entry_from_metadata


def _solid(**material):
    sld = prism(2, 2, 2)
    if material:
        set_material(get_solid_metadata(sld, create=True), **material)
    return sld


def _solid_with_ref(ref):
    sld = prism(2, 2, 2)
    get_solid_metadata(sld, create=True)["material"] = ref
    return sld


def _solid_entries(manifest):
    doc = json.loads(manifest.geometry_primary_path().read_text())
    return doc, [e for e in doc["entities"] if e["type"] == "solid"]


def _strictly_valid(root: Path):
    ok, messages = validate_package(root, strict=True)
    assert ok, messages
    assert not [m for m in messages if m.startswith("ERROR")], messages


def test_object_material_packages_and_registers_one_entry(tmp_path: Path):
    sld = _solid(name="6061", grade="6061-T6")
    manifest = create_package_from_entities(
        [sld], tmp_path / "pkg.ycpkg", name="part", version="0.1.0",
    )

    materials = manifest.data["materials"]
    assert list(materials) == ["6061-T6"]
    _, solids = _solid_entries(manifest)
    assert [s["metadata"]["material"] for s in solids] == ["6061-T6"]
    # The in-memory solid keeps its metadata-namespace object.
    assert get_solid_metadata(sld)["material"] == {
        "name": "6061", "grade": "6061-T6",
    }
    _strictly_valid(manifest.root)


def test_object_fields_map_onto_material_schema():
    entry = material_entry_from_metadata({
        "name": "6061 Aluminum",
        "standard": "ASTM B209-14",
        "grade": "6061-T6",
        "density_kg_m3": 2700.0,
        "source": "McMaster 89015K18",
        "visual": {"color": [0.7, 0.7, 0.75]},
        "finish": "anodized",
    })
    assert entry["name"] == "6061 Aluminum"
    assert entry["source"]["type"] == "standard"
    assert entry["source"]["standard"] == {
        "body": "ASTM", "designation": "6061-T6", "reference": "ASTM B209-14",
    }
    assert entry["source"]["vendor"] == {"name": "McMaster 89015K18"}
    assert entry["properties"]["density"] == {"value": 2700.0, "unit": "kg/m3"}
    assert entry["visual"] == {"color": [0.7, 0.7, 0.75]}
    assert entry["finish"] == "anodized"

    vendor_only = material_entry_from_metadata(
        {"name": "PLA", "source": "Prusament"}
    )
    assert vendor_only["source"] == {
        "type": "vendor", "vendor": {"name": "Prusament"},
    }
    bare = material_entry_from_metadata({"name": "PETG"})
    assert bare["source"]["type"] == "custom"


def test_identical_objects_share_and_different_objects_split(tmp_path: Path):
    entities = [
        _solid(name="6061", grade="6061-T6"),
        _solid(name="6061", grade="6061-T6"),
        _solid(name="6061", grade="6061-T6", density_kg_m3=2700),
        _solid(name="PLA"),
    ]
    manifest = create_package_from_entities(
        entities, tmp_path / "pkg.ycpkg", name="part", version="0.1.0",
    )
    materials = manifest.data["materials"]
    assert len(materials) == 3
    _, solids = _solid_entries(manifest)
    refs = [s["metadata"]["material"] for s in solids]
    assert refs[0] == refs[1] == "6061-T6"
    assert refs[2] != refs[0] and refs[2].startswith("6061-T6-")
    assert refs[3] == "PLA"
    assert set(refs) == set(materials)
    assert "density" in materials[refs[2]]["properties"]
    _strictly_valid(manifest.root)


def test_ids_are_deterministic(tmp_path: Path):
    def build(name):
        return create_package_from_entities(
            [_solid(name="6061", grade="6061-T6"),
             _solid(name="6061", grade="6061-T6", density_kg_m3=2700)],
            tmp_path / name, name="part", version="0.1.0",
        ).data["materials"]

    first, second = build("a.ycpkg"), build("b.ycpkg")
    assert list(first) == list(second)
    assert first == second


def test_string_ids_unchanged_and_not_shadowed(tmp_path: Path):
    manifest = create_package_from_entities(
        [_solid_with_ref("aluminum_6061")], tmp_path / "plain.ycpkg",
        name="part", version="0.1.0",
    )
    assert list(manifest.data["materials"]) == ["aluminum_6061"]
    entry = manifest.data["materials"]["aluminum_6061"]
    assert entry["source"]["type"] == "custom"
    _, solids = _solid_entries(manifest)
    assert solids[0]["metadata"]["material"] == "aluminum_6061"

    supplied = {"PLA": {"source": {"type": "custom"},
                        "visual": {"color": [1.0, 0.0, 0.0]}}}
    manifest = create_package_from_entities(
        [_solid_with_ref("PLA"), _solid(name="PLA", density_kg_m3=1240)],
        tmp_path / "mixed.ycpkg", name="part", version="0.1.0",
        materials=supplied,
    )
    materials = manifest.data["materials"]
    assert materials["PLA"] == supplied["PLA"]
    _, solids = _solid_entries(manifest)
    object_ref = solids[1]["metadata"]["material"]
    assert object_ref != "PLA" and object_ref in materials
    _strictly_valid(manifest.root)


def test_viewer_buckets_object_material_by_id(tmp_path: Path):
    # The viewer needs pyglet, which needs a display: skip without one.
    try:
        from yapcad.package.viewer import _collect_triangles
    except Exception as exc:  # ImportError, or pyglet's NoSuchDisplayException
        pytest.skip(f"package viewer unavailable: {exc}")
    manifest = create_package_from_entities(
        [_solid(name="PLA", grade="black")], tmp_path / "pkg.ycpkg",
        name="part", version="0.1.0",
    )
    doc, _ = _solid_entries(manifest)
    buckets, _, _ = _collect_triangles(doc, manifest.get_materials())
    assert "mat:PLA-black" in buckets


def test_assembly_package_with_object_material(tmp_path: Path):
    assembly = Assembly("demo")
    part = PartDefinition("bracket")
    part.component_id = "bracket"
    part.material = {"name": "6061", "grade": "6061-T6"}
    geometry = _solid(name="6061", grade="6061-T6")
    assembly.add_part(part, "left", np.eye(4), geometry)
    assembly.add_part(part, "right", np.eye(4), geometry)

    manifest = create_package_from_assembly(
        assembly, tmp_path / "asm.ycpkg", name="demo", version="0.1.0",
    )
    assert list(manifest.data["materials"]) == ["6061-T6"]
    assert manifest.data["components"][0]["material"] == "6061-T6"
    component_path = manifest.data["components"][0]["geometry"]["path"]
    component_doc = json.loads((manifest.root / component_path).read_text())
    refs = [e["metadata"].get("material") for e in component_doc["entities"]
            if e["type"] == "solid"]
    assert refs == ["6061-T6"]
    _strictly_valid(manifest.root)


DSL_OBJECT_MATERIAL = r'''
module materials

@meta(material={"name": "PLA", "grade": "black"})
command OBJECT_MATERIAL() -> solid:
    emit box(10.0, 10.0, 10.0)

@meta(material="PETG")
command STRING_MATERIAL() -> solid:
    emit box(10.0, 10.0, 10.0)
'''


def test_dsl_meta_material_object_and_string(tmp_path: Path):
    from yapcad.dsl.packaging import package_from_dsl

    result = package_from_dsl(
        DSL_OBJECT_MATERIAL, "OBJECT_MATERIAL", {}, tmp_path / "obj.ycpkg",
        name="obj", version="0.1.0",
    )
    assert result.success, result.error_message
    assert list(result.manifest.data["materials"]) == ["PLA-black"]
    _strictly_valid(result.manifest.root)

    result = package_from_dsl(
        DSL_OBJECT_MATERIAL, "STRING_MATERIAL", {}, tmp_path / "str.ycpkg",
        name="str", version="0.1.0",
    )
    assert result.success, result.error_message
    assert list(result.manifest.data["materials"]) == ["PETG"]


def test_cli_validator_strict_accepts_object_material(tmp_path: Path):
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "ycpkg_validate", root / "tools" / "ycpkg_validate.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    manifest = create_package_from_entities(
        [_solid(name="6061", grade="6061-T6", standard="AA 6061")],
        tmp_path / "pkg.ycpkg", name="part", version="0.1.0",
    )
    assert module.main([str(manifest.root), "--strict"]) == 0
