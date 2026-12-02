# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Verify a saved occupancy scene and its PNG sequence against an independent oracle."""
if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import hashlib
import json
import struct
import sys
from pathlib import Path

import bpy


def main():
    oracle_path, directory, output = map(Path, sys.argv[sys.argv.index("--") + 1:])
    oracle = json.loads(oracle_path.read_text())
    receipt = json.loads((directory / "receipt.json").read_text())
    blend = directory / "occupancies.blend"
    bpy.ops.wm.open_mainfile(filepath=str(blend.resolve()), load_ui=False, use_scripts=False)
    scene = bpy.context.scene
    assert (scene.frame_start, scene.frame_end) == (1, len(receipt["frames"]))
    assert scene.render.filepath == "//occupancy-"
    assert receipt["clock"] == oracle["clock"] and receipt["units"] == oracle["unit"]
    assert all(receipt[key] == oracle[key] for key in ("basis", "cell", "origin", "pbc"))
    assert receipt["code_to_label"] == oracle["species"]
    expected_ids = list(range(oracle["site_count"]))
    verified = []
    codes_by_frame = []
    max_error = 0.0
    for tick, frame in enumerate(receipt["frames"], 1):
        scene.frame_set(tick)
        bpy.context.view_layer.update()
        objects = sorted((obj for obj in scene.objects if "site_id" in obj and not obj.hide_render),
                         key=lambda obj: obj["site_id"])
        assert [obj["site_id"] for obj in objects] == expected_ids
        expected = oracle["frames"][frame["ordinal"]]
        assert all(frame[key] == expected[key] for key in ("target_mcs", "reached_mcs", "actual_attempts"))
        codes = []
        for site_id, obj in enumerate(objects):
            assert not obj.hide_viewport
            expected_code = expected["codes"][site_id]
            label = oracle["species"][expected_code]
            mat = obj.active_material
            codes.append(mat["species_code"])
            assert mat["species_code"] == expected_code and mat["model_label"] == label
            color = next(n for n in mat.node_tree.nodes if n.type == "BSDF_PRINCIPLED").inputs["Base Color"]
            assert max(abs(a-b) for a, b in zip(color.default_value[:3], receipt["linear_rgb"][label])) < 1e-6
            error = max(abs(a-b) for a, b in zip(obj.matrix_world.translation, oracle["positions"][site_id]))
            max_error = max(max_error, error)
            assert error <= oracle["tolerance_absolute"]
        codes_by_frame.append(codes)
        assert frame["visible_material_codes_in_site_order"] == codes
        png = (directory / frame["image"]).read_bytes()
        assert png[:8] == b"\x89PNG\r\n\x1a\n" and struct.unpack(">II", png[16:24]) == (480, 480)
        image = bpy.data.images.load(str((directory / frame["image"]).resolve()), check_existing=False)
        assert tuple(image.size) == (480, 480)
        assert len({tuple(round(v, 3) for v in image.pixels[i:i+3])
                    for i in range(0, 480*480*4, 4*211)}) > 32
        bpy.data.images.remove(image)
        actual_hash = hashlib.sha256(png).hexdigest()
        assert actual_hash == frame["image_sha256"]
        verified.append({"sequence_frame": tick, "ordinal": frame["ordinal"],
                         "checked_site_materials_and_positions": len(codes),
                         "occupancy_sha256": hashlib.sha256(bytes(codes)).hexdigest(),
                         "dimensions": [480, 480], "png_sha256": actual_hash})
    changed = [i for i in expected_ids if len({codes[i] for codes in codes_by_frame}) > 1]
    assert len(codes_by_frame) >= 2 and changed
    assert len({frame["png_sha256"] for frame in verified}) >= 2
    report = {"status": "pass", "blender": bpy.app.version_string, "scene_reopened": True,
              "scene_sha256": hashlib.sha256(blend.read_bytes()).hexdigest(),
              "oracle_sha256": hashlib.sha256(oracle_path.read_bytes()).hexdigest(),
              "frames": verified, "max_absolute_position_error": max_error,
              "absolute_position_tolerance": oracle["tolerance_absolute"], "changed_sites": len(changed),
              "examples": [{"site_id": i, "position": oracle["positions"][i],
                            "model_labels": [oracle["species"][codes[i]] for codes in codes_by_frame]}
                           for i in changed[:5]], "linear_rgb": receipt["linear_rgb"]}
    with output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)


if __name__ == "__main__":
    main()
