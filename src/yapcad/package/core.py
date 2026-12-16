"""Core `.ycpkg` packaging helpers."""

from __future__ import annotations

import datetime as _dt
import hashlib
import shutil
import json
import math
import re
import uuid
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence

from yapcad import __version__ as _yapcad_version
from yapcad.geom3d import issolid, issurface
from yapcad.io.geometry_json import SCHEMA_ID as GEOMETRY_SCHEMA, geometry_from_json, geometry_to_json
from yapcad.metadata import (
    get_solid_metadata,
    get_surface_metadata,
)

PACKAGE_SCHEMA = "ycpkg-spec-v0.1"
ASSEMBLY_PACKAGE_SCHEMA = "ycpkg-spec-v0.2"
MANIFEST_FILENAME = "manifest.yaml"


def _compute_hash(path: Path, algorithm: str = "sha256") -> str:
    h = hashlib.new(algorithm)
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return f"{algorithm}:{h.hexdigest()}"


def _now_iso() -> str:
    return _dt.datetime.now(_dt.timezone.utc).isoformat()


def _collect_tags(entities: Iterable[list]) -> List[str]:
    tags: List[str] = []
    seen = set()
    for entity in entities:
        if issolid(entity):
            meta = get_solid_metadata(entity, create=False) or {}
        elif issurface(entity):
            meta = get_surface_metadata(entity, create=False) or {}
        else:
            continue
        for tag in meta.get("tags", []):
            if tag not in seen:
                tags.append(tag)
                seen.add(tag)
    return tags


def _collect_material_refs(entities: Iterable[list]) -> List[str]:
    """Collect unique material references from entities."""
    refs: List[str] = []
    seen = set()
    for entity in entities:
        if issolid(entity):
            meta = get_solid_metadata(entity, create=False) or {}
        elif issurface(entity):
            meta = get_surface_metadata(entity, create=False) or {}
        else:
            continue
        mat_ref = meta.get("material")
        # String ids only; object-valued materials go to _MaterialTable.
        if isinstance(mat_ref, str) and mat_ref and mat_ref not in seen:
            refs.append(mat_ref)
            seen.add(mat_ref)
    return refs


def _ensure_subdirs(root: Path) -> None:
    subdirectories = (
        "geometry", "geometry/entities", "instances", "metadata",
        "validation/plans", "validation/results", "exports", "attachments",
    )
    for sub in subdirectories:
        (root / sub).mkdir(parents=True, exist_ok=True)


_MATERIAL_ID_UNSAFE = re.compile(r"[^A-Za-z0-9._-]+")
# Material-schema sections an object may already carry in schema form.
_MATERIAL_SCHEMA_SECTIONS = (
    "classification", "properties", "manufacturing", "visual",
)
# Metadata-namespace keys that material_entry_from_metadata maps.
_MATERIAL_NAMESPACE_KEYS = {
    "name", "standard", "grade", "density_kg_m3", "source",
}


def _material_canonical(value: Dict[str, Any]) -> str:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), default=str
    )


def _material_base_id(value: Dict[str, Any]) -> str:
    """Readable id from an object material's name and grade."""
    name = str(value.get("name") or "").strip()
    grade = str(value.get("grade") or "").strip()
    if name and grade:
        if name.lower() in grade.lower():
            label = grade
        elif grade.lower() in name.lower():
            label = name
        else:
            label = f"{name}-{grade}"
    else:
        label = name or grade or str(value.get("standard") or "")
    slug = _MATERIAL_ID_UNSAFE.sub("-", label).strip("-._")
    return slug or "material"


def material_entry_from_metadata(value: Dict[str, Any]) -> Dict[str, Any]:
    """Map a metadata-namespace ``material`` object onto a materials entry.

    ``name`` is kept as is; ``standard`` (``"ASTM B209-14"``) and ``grade``
    become ``source.standard`` (body, designation, and the full string as
    ``reference``); a supplier string in ``source`` becomes
    ``source.vendor.name``; ``density_kg_m3`` becomes ``properties.density``.
    Schema sections the object already carries (``source`` as a dict,
    ``classification``, ``properties``, ``manufacturing``, ``visual``) are
    copied, and any other key is kept verbatim at the top level.
    """
    entry: Dict[str, Any] = {}
    if value.get("name") is not None:
        entry["name"] = value["name"]

    raw_source = value.get("source")
    grade = value.get("grade")
    if isinstance(raw_source, dict):
        source: Dict[str, Any] = deepcopy(raw_source)
    else:
        source = {}
        standard = value.get("standard")
        if isinstance(standard, dict):
            source["type"] = "standard"
            source["standard"] = deepcopy(standard)
        elif standard:
            body, _, rest = str(standard).strip().partition(" ")
            block: Dict[str, Any] = {"body": body}
            designation = grade or rest.strip()
            if designation:
                block["designation"] = designation
            block["reference"] = str(standard)
            source["type"] = "standard"
            source["standard"] = block
        if raw_source:
            source.setdefault("type", "vendor")
            source["vendor"] = {"name": raw_source}
        if not source:
            source["type"] = "custom"
            custom: Dict[str, Any] = {"notes": "From solid metadata"}
            if grade:
                custom["grade"] = grade
            source["custom"] = custom
    entry["source"] = source

    for section in _MATERIAL_SCHEMA_SECTIONS:
        if section in value:
            entry[section] = deepcopy(value[section])
    density = value.get("density_kg_m3")
    if density is not None:
        properties = entry.setdefault("properties", {})
        if isinstance(properties, dict):
            properties.setdefault(
                "density", {"value": float(density), "unit": "kg/m3"}
            )

    for key, item in value.items():
        if key in _MATERIAL_NAMESPACE_KEYS or key in _MATERIAL_SCHEMA_SECTIONS:
            continue
        entry.setdefault(key, deepcopy(item))
    return entry


class _MaterialTable:
    """Registers object-valued materials under deterministic ids.

    A string material stays an id into the ``materials`` table.  An object
    (the metadata-namespace form ``set_material`` builds) is registered once
    per distinct content, under an id from its name and grade.  An object
    whose id is already taken -- by a different object, by a string
    reference, or by an entry the caller supplied -- gets a suffix from a
    hash of its content.
    """

    def __init__(self, reserved: Iterable[str] = ()):
        self.entries: Dict[str, Dict[str, Any]] = {}
        self._ids: Dict[str, str] = {}
        self._reserved = set(reserved)

    def ref(self, value: Any) -> Any:
        if not isinstance(value, dict):
            return value
        key = _material_canonical(value)
        if key in self._ids:
            return self._ids[key]
        base = _material_base_id(value)
        digest = hashlib.sha256(key.encode("utf-8")).hexdigest()
        material_id = base
        length = 8
        while material_id in self._reserved or material_id in self.entries:
            material_id = f"{base}-{digest[:length]}"
            length += 4
        self._ids[key] = material_id
        self.entries[material_id] = material_entry_from_metadata(value)
        return material_id

    def rewrite_doc(self, doc: Dict[str, Any]) -> None:
        """Replace object materials in a geometry document with their ids.

        Each metadata record changed is copied first: surface records in the
        document can be the live dicts of the caller's entities.
        """
        for entity in doc.get("entities", []):
            meta = entity.get("metadata")
            if not isinstance(meta, dict):
                continue
            changed = False
            if isinstance(meta.get("material"), dict):
                meta = dict(meta)
                meta["material"] = self.ref(meta["material"])
                changed = True
            compound = meta.get("compound")
            children = None
            if isinstance(compound, dict):
                children = compound.get("children")
            if isinstance(children, list) and any(
                _has_object_material(child) for child in children
            ):
                new_children = []
                for child in children:
                    if _has_object_material(child):
                        child = dict(child)
                        child["material"] = self.ref(child["material"])
                    new_children.append(child)
                meta = dict(meta)
                meta["compound"] = dict(compound, children=new_children)
                changed = True
            if changed:
                entity["metadata"] = meta


def _has_object_material(record: Any) -> bool:
    return isinstance(record, dict) and isinstance(record.get("material"), dict)


def _string_material_refs(entities: Iterable[Any]) -> List[str]:
    """String material ids on solids, their surfaces and compound children."""
    refs: List[str] = []

    def add(value: Any) -> None:
        if isinstance(value, str) and value and value not in refs:
            refs.append(value)

    for entity in entities:
        if issolid(entity):
            meta = get_solid_metadata(entity, create=False) or {}
            for surface in entity[1] or []:
                surface_meta = get_surface_metadata(surface, create=False)
                add((surface_meta or {}).get("material"))
            compound = meta.get("compound")
            if isinstance(compound, dict):
                for child in compound.get("children") or []:
                    if isinstance(child, dict):
                        add(child.get("material"))
        elif issurface(entity):
            meta = get_surface_metadata(entity, create=False) or {}
        else:
            continue
        add(meta.get("material"))
    return refs


def _merge_materials(
    base: Optional[Dict[str, Dict[str, Any]]], table: _MaterialTable,
) -> Optional[Dict[str, Dict[str, Any]]]:
    """Add the registered object materials, never replacing an entry."""
    if not table.entries:
        return base
    merged = dict(base or {})
    for material_id, entry in table.entries.items():
        merged.setdefault(material_id, entry)
    return merged


def _serialize_geometry(
    entities: Sequence[list], target: Path, root: Path,
    materials: Optional[_MaterialTable] = None,
) -> Dict[str, Any]:
    doc = geometry_to_json(entities)
    if materials is not None:
        materials.rewrite_doc(doc)
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", encoding="utf-8") as fp:
        json.dump(doc, fp, indent=2, sort_keys=False)
        fp.write("\n")
    entity_ids = [entry["id"] for entry in doc.get("entities", []) if entry.get("id")]
    return {
        "path": str(target.relative_to(root)),
        "schema": GEOMETRY_SCHEMA,
        "entities": entity_ids,
    }


@dataclass
class PackageManifest:
    """Wrapper around the manifest document."""

    root: Path
    data: Dict[str, Any] = field(default_factory=dict)
    manifest_name: str = MANIFEST_FILENAME

    @property
    def manifest_path(self) -> Path:
        return self.root / self.manifest_name

    @classmethod
    def load(cls, package_path: Path | str) -> "PackageManifest":
        root = Path(package_path)
        manifest_path = root / MANIFEST_FILENAME
        if not manifest_path.exists():
            raise FileNotFoundError(f"manifest not found: {manifest_path}")
        with manifest_path.open("r", encoding="utf-8") as fp:
            data = json.load(fp) if manifest_path.suffix == ".json" else None
        if data is None:
            import yaml  # local import to avoid hard dependency if unused
            with manifest_path.open("r", encoding="utf-8") as fp:
                data = yaml.safe_load(fp) or {}
        return cls(root=root, data=data)

    def save(self) -> None:
        self.data.setdefault("schema", PACKAGE_SCHEMA)
        self.root.mkdir(parents=True, exist_ok=True)
        import yaml

        with self.manifest_path.open("w", encoding="utf-8") as fp:
            yaml.safe_dump(self.data, fp, sort_keys=False)

    def recompute_hashes(self, *, algorithm: str = "sha256") -> None:
        geom = self.data.get("geometry", {})
        for section in ("primary",):
            info = geom.get(section)
            if info:
                path = self.root / info["path"]
                if path.exists():
                    info["hash"] = _compute_hash(path, algorithm)
        for key in ("derived",):
            items = geom.get(key, []) or []
            for info in items:
                path = self.root / info["path"]
                if path.exists():
                    info["hash"] = _compute_hash(path, algorithm)

        for entry_key in ("exports", "attachments"):
            for info in self.data.get(entry_key, []) or []:
                path = self.root / info["path"]
                if path.exists():
                    info["hash"] = _compute_hash(path, algorithm)

        for component in self.data.get("components", []) or []:
            info = component.get("geometry")
            if info:
                path = self.root / info["path"]
                if path.exists():
                    info["hash"] = _compute_hash(path, algorithm)
        for entry_key in ("assembly", "bom"):
            info = self.data.get(entry_key)
            if info and info.get("path"):
                path = self.root / info["path"]
                if path.exists():
                    info["hash"] = _compute_hash(path, algorithm)

    def geometry_primary_path(self) -> Path:
        geom = self.data.get("geometry", {}).get("primary")
        if not geom:
            raise ValueError("manifest missing geometry.primary section")
        return self.root / geom["path"]

    def get_materials(self) -> Dict[str, Any]:
        """Return the materials dictionary from the manifest."""
        return self.data.get("materials", {})

    def get_material(self, material_id: str) -> Optional[Dict[str, Any]]:
        """Get a specific material definition by ID."""
        return self.data.get("materials", {}).get(material_id)

    def get_component(self, component_id: str) -> Optional[Dict[str, Any]]:
        """Return a v0.2 component definition by stable ID."""
        return next(
            (item for item in self.data.get("components", [])
             if item.get("id") == component_id),
            None,
        )

    def load_component_geometry(self, component_id: str) -> List[list]:
        """Load canonical local geometry for a v0.2 component."""
        component = self.get_component(component_id)
        if component is None:
            raise KeyError(f"component not found: {component_id}")
        geometry = component.get("geometry")
        if not geometry:
            return []
        with (self.root / geometry["path"]).open("r", encoding="utf-8") as fp:
            return geometry_from_json(json.load(fp))

    def load_assembly_record(self) -> Dict[str, Any]:
        """Load the native v0.2 assembly graph document."""
        entry = self.data.get("assembly") or {}
        if not entry.get("path"):
            raise ValueError("manifest missing assembly.path")
        with (self.root / entry["path"]).open("r", encoding="utf-8") as fp:
            return json.load(fp)

    def load_bom(self) -> Dict[str, Any]:
        """Load the derived v0.2 engineering BOM document."""
        entry = self.data.get("bom") or {}
        if not entry.get("path"):
            raise ValueError("manifest missing bom.path")
        with (self.root / entry["path"]).open("r", encoding="utf-8") as fp:
            return json.load(fp)


def create_package_from_entities(
    entities: Sequence[list],
    target_dir: Path | str,
    *,
    name: str,
    version: str,
    description: Optional[str] = None,
    author: Optional[str] = None,
    units: Optional[str] = None,
    materials: Optional[Dict[str, Dict[str, Any]]] = None,
    generator: Optional[Dict[str, Any]] = None,
    overwrite: bool = False,
    hash_algorithm: str = "sha256",
) -> PackageManifest:
    if not entities:
        raise ValueError("no entities supplied for packaging")

    root = Path(target_dir)
    if root.exists():
        if not overwrite and any(root.iterdir()):
            raise FileExistsError(f"target directory {root} already exists and is not empty")
    else:
        root.mkdir(parents=True)

    _ensure_subdirs(root)
    material_table = _MaterialTable(
        list(materials or {}) + _string_material_refs(entities)
    )
    primary_path = root / "geometry" / "primary.json"
    geometry_info = _serialize_geometry(
        entities, primary_path, root, material_table
    )
    geometry_info["hash"] = _compute_hash(primary_path, hash_algorithm)

    tags = _collect_tags(entities)
    material_refs = _collect_material_refs(entities)
    manifest_data: Dict[str, Any] = {
        "schema": PACKAGE_SCHEMA,
        "id": str(uuid.uuid4()),
        "name": name,
        "version": version,
        "description": description or "",
        "created": {
            "timestamp": _now_iso(),
        },
        "generator": generator
        or {
            "tool": "yapCAD",
            "version": _yapcad_version,
        },
        "units": units or "mm",
        "tags": tags,
        "geometry": {
            "primary": geometry_info,
        },
    }
    if author:
        manifest_data["created"]["author"] = author
    # Add materials section if provided or if entities reference materials
    if materials:
        manifest_data["materials"] = materials
    elif material_refs:
        # Entity references materials but none provided - create placeholder entries
        manifest_data["materials"] = {
            ref: {
                "source": {"type": "custom", "custom": {"notes": "Placeholder - define material properties"}},
                "visual": {"color": [0.6, 0.85, 1.0], "metallic": 0.0, "roughness": 0.5},
            }
            for ref in material_refs
        }
    merged = _merge_materials(manifest_data.get("materials"), material_table)
    if merged:
        manifest_data["materials"] = merged
    manifest = PackageManifest(root=root, data=manifest_data)
    manifest.save()
    return manifest


_COMPONENT_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_DISPOSITIONS = {"make", "buy", "raw_stock", "consumable"}


def _json_write(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fp:
        json.dump(value, fp, indent=2, sort_keys=False)
        fp.write("\n")


def _datum_record(datum: Any) -> Dict[str, Any]:
    kind = getattr(datum.datum_type, "value", str(datum.datum_type))
    result: Dict[str, Any] = {
        "id": datum.name,
        "kind": kind,
        "origin": [float(value) for value in datum.origin[:3]],
    }
    for field_name in ("direction", "normal", "x_axis", "y_axis"):
        value = getattr(datum, field_name, None)
        if value is not None:
            result[field_name] = [float(item) for item in value[:3]]
    if getattr(datum, "radius", None) is not None:
        result["radius"] = float(datum.radius)
    return result


def _limits_record(limits: Any) -> Optional[Dict[str, float]]:
    if limits is None:
        return None
    result = {}
    for name in ("min_value", "max_value", "max_velocity", "max_effort"):
        value = getattr(limits, name, None)
        if value is not None:
            result[name] = float(value)
    return result or None


def _native_assembly_record(assembly: Any, root_part: Optional[str]) -> Dict[str, Any]:
    parts: Dict[str, Any] = {}
    for instance_name, definition in assembly.parts.items():
        transform = assembly.transforms.get(instance_name)
        parts[instance_name] = {
            "component": definition.component_id or definition.name,
            "transform": (
                [[float(value) for value in row] for row in transform.tolist()]
                if transform is not None else None
            ),
            "datums": [_datum_record(datum) for datum in definition.datums.values()],
        }
    mates = []
    for mate in assembly.mates:
        entry = {
            "id": mate.name,
            "kind": mate.mate_type.value,
            "partA": mate.part_a,
            "datumA": mate.datum_a,
            "partB": mate.part_b,
            "datumB": mate.datum_b,
            "offset": float(mate.offset),
            "angle": float(mate.angle),
        }
        limits = _limits_record(mate.limits)
        if limits:
            entry["limits"] = limits
        mates.append(entry)
    return {
        "schema": "yapcad-assembly-v0.1",
        "name": assembly.name,
        "rootPart": root_part,
        "solved": bool(getattr(assembly, "_solved", False)),
        "parts": parts,
        "mates": mates,
        "jointValues": {
            name: float(value)
            for name, value in getattr(assembly, "_joint_values", {}).items()
        },
        "jointCouplings": [
            coupling.to_dict() for coupling in assembly.joint_couplings
        ],
    }


def _component_record(definition: Any) -> Dict[str, Any]:
    component_id = definition.component_id or definition.name
    if not _COMPONENT_ID_RE.fullmatch(component_id):
        raise ValueError(
            f"invalid component id {component_id!r}; use letters, digits, '.', '_' or '-'"
        )
    disposition = getattr(definition, "disposition", "make")
    if disposition not in _DISPOSITIONS:
        raise ValueError(
            f"invalid component disposition {disposition!r} for {component_id!r}"
        )
    quantity = float(getattr(definition, "quantity_per_instance", 1.0))
    if not math.isfinite(quantity) or quantity <= 0:
        raise ValueError(f"component {component_id!r} quantity must be positive")
    record: Dict[str, Any] = {
        "id": component_id,
        "name": definition.component_name or definition.name,
        "description": definition.description,
        "disposition": disposition,
        "quantityPerInstance": quantity,
        "unit": getattr(definition, "unit", "each"),
    }
    optional = {
        "partNumber": getattr(definition, "part_number", None),
        "revision": getattr(definition, "revision", None),
        "material": getattr(definition, "material", None),
        "manufacturing": getattr(definition, "manufacturing", None),
        "procurement": getattr(definition, "procurement", None),
        "pmi": getattr(definition, "pmi", None),
    }
    record.update({key: value for key, value in optional.items() if value})
    return record


def _geometry_fingerprint(solid: Any) -> str:
    """Hash local geometry while excluding volatile metadata IDs.

    The tessellation is the usual subject, but it is not the only
    authoritative representation a solid can have: a field-authored solid
    whose mesh has not been built carries no triangles at all, and hashing
    only those would give every such part the same fingerprint.  The field's
    content digest goes in alongside, so two different parts differ whether
    or not either has been meshed.
    """
    def surface_payload(surface: Any) -> Dict[str, Any]:
        return {
            "vertices": surface[1],
            "normals": surface[2],
            "faces": surface[3],
        }

    surfaces = []

    def collect(value: Any) -> None:
        if issurface(value):
            surfaces.append(surface_payload(value))
        elif isinstance(value, (list, tuple)):
            for item in value:
                collect(item)

    collect(solid[1:])
    payload: Dict[str, Any] = {"surfaces": surfaces}
    field = _field_digest(solid)
    if field is not None:
        payload["sdf"] = field
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def _field_digest(solid: Any) -> Any:
    """The content digest of a solid's SDF tree, or ``None``."""
    if not (isinstance(solid, list) and len(solid) > 3
            and isinstance(solid[3], list) and solid[3][:1] == ["sdf"]):
        return None
    try:
        from yapcad.construction import get_construction
        from yapcad.sdf.node import from_construction
        node = from_construction(get_construction(solid))
    except Exception:
        return None
    return None if node is None else node.digest


def _derive_bom(
    components: List[Dict[str, Any]], instances: List[Dict[str, Any]],
) -> Dict[str, Any]:
    by_id = {component["id"]: component for component in components}
    quantities = {component_id: 0.0 for component_id in by_id}
    for instance in instances:
        component = by_id[instance["component"]]
        quantities[component["id"]] += float(component["quantityPerInstance"])
    items = []
    for item_number, component in enumerate(components, start=1):
        quantity = quantities[component["id"]]
        if quantity.is_integer():
            quantity = int(quantity)
        item = {
            "item": item_number,
            "component": component["id"],
            "partNumber": component.get("partNumber"),
            "revision": component.get("revision"),
            "description": component["name"],
            "disposition": component["disposition"],
            "quantity": quantity,
            "unit": component["unit"],
        }
        items.append(item)
    return {"schema": "yapcad-bom-v0.1", "generatedFrom": "instances", "items": items}


def create_package_from_assembly(
    assembly: Any,
    target_dir: Path | str,
    *,
    name: str,
    version: str,
    root_part: Optional[str] = None,
    description: Optional[str] = None,
    author: Optional[str] = None,
    units: str = "mm",
    materials: Optional[Dict[str, Dict[str, Any]]] = None,
    generator: Optional[Dict[str, Any]] = None,
    overwrite: bool = False,
    hash_algorithm: str = "sha256",
) -> PackageManifest:
    """Create a v0.2 product-definition package from an Assembly."""
    if not assembly.parts:
        raise ValueError("assembly has no parts")
    if root_part is not None and root_part not in assembly.parts:
        raise ValueError(f"root part {root_part!r} is not present in the assembly")
    root = Path(target_dir)
    if root.exists():
        if not overwrite and any(root.iterdir()):
            raise FileExistsError(f"target directory {root} already exists and is not empty")
    else:
        root.mkdir(parents=True)
    _ensure_subdirs(root)

    material_table = _MaterialTable(
        list(materials or {})
        + _string_material_refs(assembly.geometry.values())
        + [
            definition.material for definition in assembly.parts.values()
            if isinstance(getattr(definition, "material", None), str)
        ]
    )
    primary_path = root / "geometry" / "primary.json"
    primary_info = _serialize_geometry(
        [assembly.compound_geometry(strict=False)], primary_path, root,
        material_table,
    )
    primary_info["hash"] = _compute_hash(primary_path, hash_algorithm)

    components: List[Dict[str, Any]] = []
    component_by_id: Dict[str, Dict[str, Any]] = {}
    component_fingerprints: Dict[str, str] = {}
    instances: List[Dict[str, Any]] = []
    for instance_name, definition in assembly.parts.items():
        record = _component_record(definition)
        if "material" in record:
            record["material"] = material_table.ref(record["material"])
        component_id = record["id"]
        has_geometry = instance_name in assembly.geometry
        if component_id not in component_by_id:
            if not has_geometry and record["disposition"] == "make":
                raise ValueError(f"component {component_id!r} has no geometry")
            if has_geometry:
                component_path = root / "geometry" / "entities" / f"{component_id}.json"
                geometry_info = _serialize_geometry(
                    [assembly.get_part_geometry(instance_name, positioned=False)],
                    component_path, root, material_table,
                )
                geometry_info["hash"] = _compute_hash(component_path, hash_algorithm)
                record["geometry"] = geometry_info
                component_fingerprints[component_id] = _geometry_fingerprint(
                    assembly.geometry[instance_name]
                )
            component_by_id[component_id] = record
            components.append(record)
        else:
            existing = component_by_id[component_id]
            for field_name in (
                "name", "description", "disposition", "quantityPerInstance",
                "unit", "partNumber", "revision", "material", "manufacturing",
                "procurement", "pmi",
            ):
                if existing.get(field_name) != record.get(field_name):
                    raise ValueError(
                        f"component {component_id!r} has conflicting {field_name} metadata"
                    )
            existing_has_geometry = component_id in component_fingerprints
            if has_geometry != existing_has_geometry:
                raise ValueError(
                    f"component {component_id!r} is used with conflicting local geometry"
                )
            if has_geometry:
                fingerprint = _geometry_fingerprint(assembly.geometry[instance_name])
                if fingerprint != component_fingerprints[component_id]:
                    raise ValueError(
                        f"component {component_id!r} is used with conflicting local geometry"
                    )
        transform = assembly.transforms[instance_name]
        instances.append({
            "id": instance_name,
            "component": component_id,
            "transform": [[float(value) for value in row] for row in transform.tolist()],
        })

    assembly_path = root / "metadata" / "assembly.json"
    _json_write(assembly_path, _native_assembly_record(assembly, root_part))
    bom_path = root / "metadata" / "bom.json"
    _json_write(bom_path, _derive_bom(components, instances))

    manifest_data: Dict[str, Any] = {
        "schema": ASSEMBLY_PACKAGE_SCHEMA,
        "id": str(uuid.uuid4()),
        "name": name,
        "version": version,
        "description": description or "",
        "created": {"timestamp": _now_iso()},
        "generator": generator or {"tool": "yapCAD", "version": _yapcad_version},
        "units": units,
        "tags": [],
        "product": {"rootAssembly": assembly.name, "lifecycle": "prototype"},
        "geometry": {"primary": primary_info},
        "components": components,
        "instances": instances,
        "assembly": {
            "path": str(assembly_path.relative_to(root)),
            "hash": _compute_hash(assembly_path, hash_algorithm),
            "rootPart": root_part,
        },
        "bom": {
            "path": str(bom_path.relative_to(root)),
            "hash": _compute_hash(bom_path, hash_algorithm),
            "generatedFrom": "instances",
        },
    }
    if author:
        manifest_data["created"]["author"] = author
    if materials:
        manifest_data["materials"] = materials
    else:
        material_refs = sorted({
            component["material"] for component in components
            if component.get("material")
            and component["material"] not in material_table.entries
        })
        if material_refs:
            manifest_data["materials"] = {
                material_ref: {
                    "source": {
                        "type": "custom",
                        "custom": {
                            "notes": "Placeholder - define engineering material properties"
                        },
                    },
                    "visual": {
                        "color": [0.6, 0.85, 1.0],
                        "metallic": 0.0,
                        "roughness": 0.5,
                    },
                }
                for material_ref in material_refs
            }
    merged = _merge_materials(manifest_data.get("materials"), material_table)
    if merged:
        manifest_data["materials"] = merged
    manifest = PackageManifest(root=root, data=manifest_data)
    manifest.save()
    return manifest


def load_geometry(manifest: PackageManifest) -> List[list]:
    primary_path = manifest.geometry_primary_path()
    with primary_path.open("r", encoding="utf-8") as fp:
        doc = json.load(fp)
    return geometry_from_json(doc)


def add_geometry_file(
    manifest: PackageManifest,
    source: Path | str,
    *,
    dest_relative: str | None = None,
    purpose: Optional[str] = None,
    category: str = "derived",
    overwrite: bool = False,
    metadata: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Copy an external geometry file (e.g., STEP/STL) into the package and record it.

    Args:
        manifest: Loaded manifest wrapper.
        source: Path to the external file that should be bundled.
        dest_relative: Optional relative destination path inside the package root.
            Defaults to ``geometry/derived/<source.name>``.
        purpose: Optional description stored alongside the entry.
        category: Manifest section to update. Supported: ``"derived"`` (default), ``"attachments"``.
        overwrite: Allow replacing an existing file at the target location.
        metadata: Additional key/value pairs merged into the manifest entry.

    Returns:
        The manifest entry dictionary that was inserted.
    """

    src_path = Path(source)
    if not src_path.exists():
        raise FileNotFoundError(f"geometry source not found: {src_path}")

    if dest_relative is None:
        if category == "derived":
            dest_relative_path = Path("geometry") / "derived" / src_path.name
        elif category == "attachments":
            dest_relative_path = Path("attachments") / src_path.name
        else:
            dest_relative_path = Path(src_path.name)
    else:
        dest_relative_path = Path(dest_relative)
        if dest_relative_path.is_absolute():
            raise ValueError("dest_relative must be a relative path")

    dest_path = manifest.root / dest_relative_path
    dest_path.parent.mkdir(parents=True, exist_ok=True)

    if dest_path.exists() and not overwrite:
        raise FileExistsError(f"target file already exists: {dest_path}")

    shutil.copy2(src_path, dest_path)

    entry: Dict[str, Any] = {
        "path": str(dest_relative_path.as_posix()),
        "hash": _compute_hash(dest_path),
        "format": src_path.suffix.lstrip(".").lower(),
        "source": {
            "kind": "import",
            "original": str(src_path),
        },
    }
    if purpose:
        entry["purpose"] = purpose
    if metadata:
        entry.update(metadata)

    if category == "derived":
        geometry = manifest.data.setdefault("geometry", {})
        derived = geometry.setdefault("derived", [])
        derived = [item for item in derived if item.get("path") != entry["path"]]
        derived.append(entry)
        geometry["derived"] = derived
    elif category == "attachments":
        attachments = manifest.data.setdefault("attachments", [])
        attachments = [item for item in attachments if item.get("path") != entry["path"]]
        entry.setdefault("id", dest_relative_path.stem)
        attachments.append(entry)
        manifest.data["attachments"] = attachments
    else:
        raise ValueError(f"unsupported category for geometry file: {category}")

    return entry


__all__ = [
    "PACKAGE_SCHEMA",
    "MANIFEST_FILENAME",
    "PackageManifest",
    "create_package_from_entities",
    "create_package_from_assembly",
    "ASSEMBLY_PACKAGE_SCHEMA",
    "load_geometry",
    "_compute_hash",
    "add_geometry_file",
]
