# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Render selected saved occupations in background Blender. See viewer-workflows.md."""
import argparse
import colorsys
from dataclasses import asdict
import hashlib
import itertools
import json
from pathlib import Path
import sys
import tempfile

import bpy
from mathutils import Vector

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from nanokmc_results import RunResult, safe_output


def material(name, rgb):
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (*rgb, 1)
    if mat.node_tree is None:
        mat.use_nodes = True
    shader = mat.node_tree.nodes.get("Principled BSDF")
    shader.inputs["Base Color"].default_value = (*rgb, 1)
    shader.inputs["Roughness"].default_value = 0.52
    return mat


def cell_edges(scene, cell, origin, width):
    spans = [Vector(row) for row in cell]
    vertices = {key: Vector(origin) + sum((v * n for v, n in zip(spans, key)), Vector((0, 0, 0)))
                for key in itertools.product((0, 1), repeat=3)}
    lines = bpy.data.curves.new("Periodic cell", "CURVE")
    lines.dimensions = "3D"
    lines.bevel_depth = width
    lines.bevel_resolution = 2
    for key, start in vertices.items():
        for axis in range(3):
            if key[axis] == 0:
                end_key = list(key)
                end_key[axis] = 1
                segment = lines.splines.new("POLY")
                segment.points.add(1)
                segment.points[0].co = (*start, 1)
                segment.points[1].co = (*vertices[tuple(end_key)], 1)
    obj = bpy.data.objects.new("Periodic cell", lines)
    scene.collection.objects.link(obj)
    lines.materials.append(material("Cell edges", (0.20, 0.22, 0.25)))
    return list(vertices.values())


def setup_scene(scene, vertices):
    center = sum(vertices, Vector((0, 0, 0))) / len(vertices)
    radius = max((v - center).length for v in vertices)
    view = Vector((1.25, -1.55, 1.05)).normalized()
    camera = bpy.data.cameras.new("Orthographic")
    camera.type = "ORTHO"
    camera.ortho_scale = 2.15 * radius
    camera.clip_end = 12 * radius
    camera.clip_start = radius * 0.001
    obj = bpy.data.objects.new("Occupancy camera", camera)
    scene.collection.objects.link(obj)
    obj.location = center + 4 * radius * view
    obj.rotation_euler = (-view).to_track_quat("-Z", "Y").to_euler()
    scene.camera = obj
    for direction, energy in [((1, -2, 3), 2.4), ((-2, -1, 1), 0.9)]:
        light = bpy.data.lights.new("Sun", "SUN")
        light.energy = energy
        sun = bpy.data.objects.new("Sun", light)
        scene.collection.objects.link(sun)
        sun.rotation_euler = (-Vector(direction)).to_track_quat("-Z", "Y").to_euler()
    scene.world = bpy.data.worlds.new("Background")
    scene.world.color = (0.32, 0.34, 0.37)
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = 32
    scene.cycles.use_denoising = True
    scene.view_settings.view_transform = "Standard"
    scene.render.resolution_x = 480
    scene.render.resolution_y = 480
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = "PNG"
    return {"projection": "orthographic", "view_from": list(view), "center": list(center),
            "orthographic_width": camera.ortho_scale}


def palette(labels, path):
    if path:
        colors = json.loads(path.read_text(encoding="utf-8-sig"))
        if set(colors) != set(labels):
            raise ValueError("Provide exactly one RGB triplet per model label")
    else:
        # Purely presentational code-to-color assignment, including any vacancy label.
        colors = {label: colorsys.hsv_to_rgb((0.08 + i * 0.55) % 1, 0.86, 0.86)
                  for i, label in enumerate(labels)}
    for rgb in colors.values():
        if len(rgb) != 3 or any(type(v) not in (float, int) or not 0 <= v <= 1 for v in rgb):
            raise ValueError("Palette entries must be three linear RGB values in [0, 1]")
    return colors


def render(result, geometry, ordinals, colors, destination):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.context.preferences.filepaths.file_preview_type = "NONE"
    scene = bpy.context.scene
    positions = list(geometry.positions())
    radius = 0.36 * min(Vector(row).length for row in geometry.basis)
    camera = setup_scene(scene, cell_edges(scene, geometry.cell, geometry.origin, radius * 0.06))
    # One shared sphere mesh per model label. Only visibility changes between saved frames.
    meshes = []
    for code, label in enumerate(result.species):
        bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=2, radius=radius)
        prototype = bpy.context.object
        mesh = prototype.data
        mesh.name = f"Sites with label {label}"
        mat = material("Label " + label, colors[label])
        mat["species_code"] = code
        mat["model_label"] = label
        mesh.materials.append(mat)
        for face in mesh.polygons:
            face.use_smooth = True
        meshes.append(mesh)
        bpy.data.objects.remove(prototype, do_unlink=True)
    scene.frame_start = 1
    scene.frame_end = len(ordinals)
    previous = None
    instances = {}
    for tick, ordinal in enumerate(ordinals, 1):
        codes = result.occupations(ordinal)
        for site_id, code in enumerate(codes):
            if previous is not None and previous[site_id] == code:
                continue
            if previous is not None:
                visibility(instances[site_id, previous[site_id]], tick, False)
            if (site_id, code) not in instances:
                obj = bpy.data.objects.new(f"Site {site_id} / {result.species[code]}", meshes[code])
                obj["site_id"] = site_id
                scene.collection.objects.link(obj)
                obj.location = positions[site_id]
                instances[site_id, code] = obj
                if tick > 1:
                    visibility(obj, 1, False)
            visibility(instances[site_id, code], tick, True)
        previous = codes
    frames = []
    observed_positions = None
    for tick, ordinal in enumerate(ordinals, 1):
        scene.frame_set(tick)
        bpy.context.view_layer.update()
        visible = [obj for obj in instances.values() if not obj.hide_render]
        visible.sort(key=lambda obj: obj["site_id"])
        if [obj["site_id"] for obj in visible] != list(range(result.site_count)):
            raise ValueError("Missing or duplicate visible site in scene")
        coords = [list(obj.matrix_world.translation) for obj in visible]
        if observed_positions is not None and coords != observed_positions:
            raise ValueError("A fixed site's position changed")
        observed_positions = coords
        assignments = [obj.active_material["species_code"] for obj in visible]
        if bytes(assignments) != result.occupations(ordinal):
            raise ValueError("Scene materials disagree with recorded occupations")
        image = destination / f"occupancy-{tick:03d}.png"
        scene.render.filepath = str(image)
        bpy.ops.render.render(write_still=True)
        frames.append({**asdict(result.frames[ordinal]), "sequence_frame": tick,
                       "visible_material_codes_in_site_order": assignments, "image": image.name,
                       "image_sha256": hashlib.sha256(image.read_bytes()).hexdigest()})
    scene.frame_set(1)
    scene.render.filepath = "//occupancy-"
    bpy.ops.wm.save_as_mainfile(filepath=str(destination / "occupancies.blend"), compress=True,
                                relative_remap=False)
    return {"blender": bpy.app.version_string, "code_to_label": result.species, "linear_rgb": colors,
            "selection": "all fixed sites", "bonds": False, "radius_in_geometry_units": radius,
            "units": geometry.unit, "basis": geometry.basis, "origin": geometry.origin,
            "cell": geometry.cell, "pbc": geometry.pbc, "geometry_mapping": geometry.mapping,
            "clock": result.clock, "run_json_sha256": hashlib.sha256((result.path / "run.json").read_bytes()).hexdigest(),
            "camera": camera, "frames": frames, "visible_positions_in_site_order": observed_positions,
            "material_records": [{"label": mesh.materials[0]["model_label"],
                                  "code": mesh.materials[0]["species_code"],
                                  "linear_rgba": list(mesh.materials[0].diffuse_color)} for mesh in meshes],
            "method": "One step per stored frame; all meshes at fixed site positions. No interpolation or bonds."}


def visibility(obj, frame, visible):
    for field in ("hide_render", "hide_viewport"):
        setattr(obj, field, not visible)
        obj.keyframe_insert(data_path=field, frame=frame)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path, help="Fresh sibling or external output directory")
    parser.add_argument("--frames", type=int, nargs="+", required=True, help="Saved zero-based ordinals")
    parser.add_argument("--palette", type=Path, help="Model label to linear RGB JSON")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--index-space", action="store_true")
    group.add_argument("--bcc-display", action="store_true")
    args = parser.parse_args(sys.argv[sys.argv.index("--") + 1:])
    result = RunResult(args.run)
    output = safe_output(args.output, result)
    if any(i < 0 or i >= len(result.frames) for i in args.frames):
        raise ValueError("Unknown frame ordinal")
    mode = "index-space" if args.index_space else "bcc-display" if args.bcc_display else "physical"
    geometry = result.geometry(mode)
    colors = palette(result.species, args.palette)
    # Publish the completed directory as a unit; preserve a pre-existing destination.
    with tempfile.TemporaryDirectory(prefix="occupancy-", dir=output.parent) as scratch:
        staging = Path(scratch) / "render"
        staging.mkdir()
        receipt = render(result, geometry, args.frames, colors, staging)
        (staging / "receipt.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
        staging.rename(output)


if __name__ == "__main__":
    main()
