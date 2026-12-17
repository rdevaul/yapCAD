"""
Positions-file parsing for the assembly viewer
==============================================

Pure-Python helpers that turn a positions document into the viewer's
per-part form, ``{PART: {"transform_matrix": 4x4, "stl_file": ..., "color":
...}}``. They need neither VTK nor a display, so the format handling can be
tested on its own.

Two document layouts are accepted:

* The viewer's flat format, in which every top-level key is a part name::

      {"SERVO": {"transform_matrix": [[...], ...], "stl_file": "servo.stl",
                 "color": [0.2, 0.2, 0.2]}}

* The format written by :meth:`yapcad.kinematics.KinematicChain.export_json`,
  in which the parts sit under ``"parts"`` and each carries its world
  transform::

      {"name": "arm", "parts": {"SERVO": {..., "world_transform":
                                           {"matrix": [[...], ...], ...}}}}

  A chain part's ``stl_path`` (when set) and ``color`` are carried over as
  ``stl_file`` and ``color``.
"""

import json
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Union

PathLike = Union[str, Path]


def is_chain_document(data: Any) -> bool:
    """Return True if ``data`` looks like ``KinematicChain.to_dict`` output.

    A chain document has a ``"parts"`` mapping of part dictionaries. A flat
    positions file with a part that happens to be called ``"parts"`` is told
    apart by that entry's own ``transform_matrix``.
    """
    if not isinstance(data, Mapping):
        return False
    parts = data.get("parts")
    if not isinstance(parts, Mapping) or "transform_matrix" in parts:
        return False
    return all(isinstance(entry, Mapping) for entry in parts.values())


def _world_transform_matrix(name: str, world: Mapping) -> list:
    """Convert a ``Transform.to_dict`` mapping to a 4x4 nested list."""
    if "matrix" in world:
        matrix = [[float(v) for v in row] for row in world["matrix"]]
    elif "translation" in world and "rotation_xyz" in world:
        from yapcad.kinematics.transform import Transform

        matrix = Transform.from_dict(dict(world)).matrix.tolist()
    else:
        raise ValueError(
            f"Part '{name}': world_transform needs 'matrix' or "
            f"'translation' and 'rotation_xyz'"
        )
    if len(matrix) != 4 or any(len(row) != 4 for row in matrix):
        raise ValueError(f"Part '{name}': world_transform matrix is not 4x4")
    return matrix


def parse_positions(
    data: Mapping,
    stl_files: Optional[Mapping[str, PathLike]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Normalise a positions document to the viewer's per-part form.

    :param data: A decoded positions document, in either the flat viewer
        format or the ``KinematicChain.export_json`` format.
    :param stl_files: Optional mapping of part name to STL path. An entry here
        overrides any ``stl_file`` (or chain ``stl_path``) in the document;
        chain parts usually have no ``stl_path``, so this is how their STLs
        are supplied.
    :returns: ``{PART: {"transform_matrix": ..., "stl_file": ..., "color":
        ...}}``, with ``stl_file`` and ``color`` present only when known.
    :raises ValueError: If a chain document has a part without a world
        transform (export it with ``include_world_transforms=True``), or a
        transform is malformed.
    """
    if not isinstance(data, Mapping):
        raise ValueError("Positions document must be a JSON object")

    result: Dict[str, Dict[str, Any]] = {}

    if is_chain_document(data):
        for name, part in data["parts"].items():
            world = part.get("world_transform")
            if world is None:
                raise ValueError(
                    f"Part '{name}' has no world_transform; export the chain "
                    f"with export_json(..., include_world_transforms=True)"
                )
            entry: Dict[str, Any] = {
                "transform_matrix": _world_transform_matrix(name, world),
            }
            if part.get("stl_path"):
                entry["stl_file"] = part["stl_path"]
            if part.get("color") is not None:
                entry["color"] = list(part["color"])
            result[name] = entry
    else:
        for name, part in data.items():
            if not isinstance(part, Mapping):
                continue
            result[name] = dict(part)

    if stl_files:
        for name, stl in stl_files.items():
            if name in result:
                result[name]["stl_file"] = str(stl)

    return result


def load_positions(
    path: PathLike,
    stl_files: Optional[Mapping[str, PathLike]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Read a positions JSON file and normalise it (see parse_positions)."""
    with open(path) as f:
        data = json.load(f)
    return parse_positions(data, stl_files)


__all__ = ["is_chain_document", "parse_positions", "load_positions"]
