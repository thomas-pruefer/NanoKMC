# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Run inside Blender with its --python option; the extension stays external."""
import argparse
import hashlib
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

import bpy


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("importer", type=Path)
    parser.add_argument("frame", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args(sys.argv[sys.argv.index("--") + 1:])
    module_hash = sha(args.importer)
    if module_hash != "f0fa9116f48ece92dde25614d7623c12ae906b0143e0c82265cd34d0f499c091":
        raise ValueError("Expected the reviewed, unmodified Atomic Blender 1.9.1 XYZ importer")
    if args.output.exists() or args.frame.resolve() in args.output.resolve().parents:
        raise FileExistsError(args.output)
    # Import exactly the original source file. Do not install or enable an add-on globally.
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("reviewed_atomic_blender_xyz", args.importer)
    importer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(importer)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    rows = [line.split() for line in args.frame.read_text().splitlines()[2:]]
    importer.import_xyz("1", 8, 4, 1.0, "0", 1.0, False, False, False, False, str(args.frame))
    bpy.context.view_layer.update()
    structures = []
    recovered = []
    for obj in importer.STRUCTURE:
        materials = [child.active_material.name for child in obj.children]
        points = [list(obj.matrix_world @ vertex.co) for vertex in obj.data.vertices]
        recovered.extend(points)
        structures.append({"object": obj.name, "instances": len(points), "materials": materials})
    if len(recovered) != len(rows):
        raise AssertionError("Different Blender instance count")
    max_error = max(abs(float(row[k + 1]) - point[k])
                    for row, point in zip(rows, recovered) for k in range(3))
    if max_error > 1e-5 or [item["materials"] for item in structures] != [["Silicon"]]:
        raise AssertionError((max_error, structures))
    receipt = {
        "status": "pass", "viewer": bpy.app.version_string,
        "route": "Atomic Blender PDB/XYZ 1.9.1 unmodified importer in background Blender",
        "extension_installation": "Direct importer API, without add-on registration",
        "xyz_import_sha256": module_hash, "input": str(args.frame), "input_sha256": sha(args.frame),
        "first_tokens": dict(Counter(row[0] for row in rows)),
        "fifth_tokens": dict(Counter(row[4] for row in rows)), "structures": structures,
        "scale": 1, "centering": False, "max_world_coordinate_error": max_error,
        "observation": "Two model codes produce a single Silicon material.",
    }
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2)


if __name__ == "__main__":
    main()
