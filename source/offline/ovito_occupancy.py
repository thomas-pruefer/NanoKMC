# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Import a Stage12 extended XYZ with OVITO's Python reader and report recovered fields."""
import argparse
from collections import Counter
import colorsys
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare_values(observed, expected, tolerance, field):
    if isinstance(expected, (tuple, list)):
        require(len(observed) == len(expected), "Different length: " + field)
        for a, b in zip(observed, expected):
            compare_values(a, b, tolerance, field)
    elif isinstance(expected, float):
        require(math.isclose(observed, expected, abs_tol=tolerance, rel_tol=0),
                f"Unexpected {field}: {observed} vs {expected}")
    else:
        require(observed == expected, f"Unexpected {field}: {observed} vs {expected}")


def illustration(pipeline, manifest, frame, output):
    from ovito.vis import Viewport, TachyonRenderer

    # Assign materials by original model code, bypassing chemical element defaults.
    legend = manifest["legend"]
    palette = [colorsys.hsv_to_rgb((0.08 + 0.55 * item["code"]) % 1, 0.86, 0.86)
               for item in legend]
    geometry = manifest["geometry"]
    radius = 0.36 * min(math.sqrt(sum(v*v for v in row)) for row in geometry["basis"])

    def style(frame, data):
        import numpy as np
        codes = np.asarray(data.particles["species_code"])
        data.particles_.create_property("Color", data=np.array(palette)[codes])
        data.particles_.create_property("Radius", data=np.full(len(codes), radius))
        data.cell.vis.line_width = radius * 0.06

    pipeline.modifiers.append(style)
    pipeline.add_to_scene()
    try:
        direction = (-1.05, -1.30, -1.55) if geometry["preset"] == "bcc" else (-1.25, 1.55, -1.05)
        view = Viewport(type=Viewport.Type.Ortho, camera_dir=direction, camera_up=(0, 0, 1))
        view.zoom_all(size=(480, 480))
        if geometry["preset"] == "bcc":
            import numpy as np
            # Fit the projections of the full skew cell, including space for boundary spheres.
            right = np.cross(view.camera_dir, view.camera_up)
            right /= np.linalg.norm(right)
            up = np.cross(right, view.camera_dir)
            cell = np.asarray(geometry["cell"])
            half_extent = 0.5 * max(sum(abs(cell @ right)), sum(abs(cell @ up)))
            view.fov = 1.06 * (half_extent + radius)
        from nanokmc_results import publish_new
        with tempfile.TemporaryDirectory(dir=output.parent) as scratch:
            staged = Path(scratch) / output.name
            view.render_image(size=(480, 480), filename=str(staged), frame=frame,
                              background=(0.96, 0.96, 0.96), renderer=TachyonRenderer())
            publish_new(staged, output)
        return {"file": output.name, "sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
                "frame_in_export": frame, "source_frame_ordinal": manifest["frames"][frame]["ordinal"],
                "geometry_unit": geometry["unit"], "selection": manifest["selection"],
                "origin": geometry["origin"], "cell": geometry["cell"], "point_radius": radius,
                "model_rgb": {item["model_label"]: palette[item["code"]] for item in legend},
                "camera_direction": list(view.camera_dir), "camera_up": list(view.camera_up),
                "camera_position": list(view.camera_pos), "orthographic_fov": view.fov,
                "dimensions": [480, 480], "renderer": "OVITO Tachyon", "bonds": False}
    finally:
        pipeline.remove_from_scene()


def inspect(xyz, oracle, image=None, image_frame=None):
    import ovito
    from ovito.io import import_file

    sidecar = Path(str(xyz) + ".json")
    manifest = json.loads(sidecar.read_text(encoding="utf-8"))
    with xyz.open("rb") as stream:
        value = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    require(value.hexdigest() == manifest["xyz_sha256"], "XYZ and sidecar differ")
    legend = {item["code"]: item for item in manifest["legend"]}
    pipeline = import_file(str(xyz.resolve()), input_format="xyz", sort_particles=False)
    require(pipeline.source.num_frames == len(manifest["frames"]), "Different frame count")
    tolerance = oracle["tolerance_absolute"] if oracle else 1e-8
    report = {"viewer": ovito.version_string, "xyz": xyz.name, "xyz_sha256": value.hexdigest(),
              "route": "OVITO Python XYZ reader, default extended-XYZ column mapping, sorting disabled",
              "geometry_unit": manifest["geometry"]["unit"], "clock": manifest["clock"],
              "site_id_semantics": "Fixed lattice site of the displayed occupant", "frames": []}
    for index, record in enumerate(manifest["frames"]):
        data = pipeline.compute(index)
        attrs = data.attributes
        particles = data.particles
        keys = {k.lower().replace(" ", "_"): k for k in particles.keys()}
        id_key = keys.get("site_id", keys.get("particle_identifier"))
        require(id_key is not None and "species_code" in keys, "Missing numeric site ID or model code")
        ids = list(map(int, particles[id_key]))
        codes = list(map(int, particles[keys["species_code"]]))
        xyz_types = [particles.particle_types.type_by_id(int(i)).name for i in particles.particle_types]
        require(len(ids) == len(codes) == record["exported_count"] and len(ids) == len(set(ids))
                and all(0 <= i < manifest["source_site_count"] for i in ids),
                "Incorrect particle count or duplicate site ID")
        require(xyz_types == [legend[code]["xyz_species"] for code in codes], "Model label/type mismatch")
        matrix = data.cell.matrix
        cell = [[float(matrix[k, i]) for k in range(3)] for i in range(3)]
        origin = [float(matrix[k, 3]) for k in range(3)]
        pbc = list(map(bool, data.cell.pbc))
        for key, values in (("cell", cell), ("origin", origin), ("pbc", pbc)):
            compare_values(values, manifest["geometry"][key], tolerance, key)
        expected = oracle["frames"][record["ordinal"]] if oracle else None
        max_position_error = None
        if oracle:
            require(manifest["selection"]["mode"] == "all_sites",
                    "The fixture oracle check requires a complete all-site export")
            require(sorted(ids) == list(range(oracle["site_count"])), "Site ID inventory mismatch")
            for key, values in (("cell", cell), ("origin", origin), ("pbc", pbc)):
                compare_values(values, oracle[key], tolerance, key)
            for row, site_id in enumerate(ids):
                compare_values(list(particles.positions[row]), oracle["positions"][site_id], tolerance, "position")
                require(codes[row] == expected["codes"][site_id], "Incorrect occupancy at site " + str(site_id))
                require(legend[codes[row]]["model_label"] == oracle["species"][codes[row]], "Invalid model legend")
            max_position_error = max(abs(particles.positions[row][k] - oracle["positions"][site_id][k])
                                     for row, site_id in enumerate(ids) for k in range(3))
        fields = {}
        metadata = {"ordinal": record["ordinal"], "clock": manifest["clock"],
                    "length_unit": manifest["geometry"]["unit"], "target_mcs": record["target_mcs"],
                    "requested_target_mcs": record["requested_target_mcs"], "reached_mcs": record["reached_mcs"],
                    "actual_attempts": record["actual_attempts"]}
        if oracle:
            for name in ("ordinal", "target_mcs", "reached_mcs", "actual_attempts"):
                compare_values(metadata[name], expected[name], tolerance, name)
            require(metadata["clock"] == oracle["clock"] and metadata["length_unit"] == oracle["unit"],
                    "Wrong clock or length unit")
        for name, wanted in metadata.items():
            if wanted is None:
                # OVITO 3.17.2 can report a prior/default value when this frame omits
                # an attribute. The explicit null in the hash-matched sidecar is authoritative.
                fields[name] = {"source": "sidecar", "value": None, "ovito_present": name in attrs,
                                "ovito_raw": attrs[name] if name in attrs else None}
            elif name in attrs:
                recovered = attrs[name]
                if type(wanted) is int:
                    # Compare the actual imported value before converting it for JSON.
                    # Python compares an int with a float without rounding the int.
                    if isinstance(recovered, str) and recovered.isdecimal():
                        recovered = int(recovered)
                    require(type(recovered) in (int, float) and recovered == wanted,
                            f"Inexact integer {name}: OVITO returned {recovered!r}, sidecar records {wanted}")
                    recovered = int(recovered)
                elif type(wanted) is float:
                    recovered = float(recovered)
                compare_values(recovered, wanted, tolerance, name)
                fields[name] = {"source": "OVITO", "value": recovered}
            else:
                fields[name] = {"source": "sidecar", "value": wanted}
        order = sorted(range(len(ids)), key=ids.__getitem__)
        code_digest = hashlib.sha256(bytes(codes[i] for i in order)).hexdigest()
        if manifest["selection"]["mode"] == "all_sites":
            require(code_digest == record["occupations_sha256"], "Site-ordered occupation digest mismatch")
        report["frames"].append({"attributes": fields, "cell": cell, "origin": origin, "pbc": pbc,
                                 "particle_properties": list(particles.keys()), "site_id_property": id_key,
                                 "viewer_type_ids": {str(t.id): t.name for t in particles.particle_types.types},
                                 "source_order_retained": order == list(range(len(ids))),
                                 "counts_by_model_label": dict(Counter(legend[c]["model_label"] for c in codes)),
                                 "checked_sites": len(ids), "oracle_compared": oracle is not None,
                                 "maximum_position_error": max_position_error,
                                 "occupations_in_site_order_sha256": code_digest})
    if image is not None:
        if image_frame is None:
            image_frame = pipeline.source.num_frames - 1
        require(0 <= image_frame < pipeline.source.num_frames, "Image frame outside imported sequence")
        report["image"] = illustration(pipeline, manifest, image_frame, image)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xyz", type=Path)
    parser.add_argument("--oracle", type=Path, help="Optional independent qualification fixture")
    parser.add_argument("--receipt", type=Path, help="New JSON output; defaults to standard output")
    parser.add_argument("--image", type=Path, help="Optional fresh PNG for an orthographic Tachyon rendering")
    parser.add_argument("--image-frame", type=int, help="Frame index in the exported sequence; default last")
    args = parser.parse_args()
    for output in (args.receipt, args.image):
        if output is None:
            continue
        dest = output.resolve()
        if (os.path.lexists(output) or not dest.parent.is_dir()
                or any((p / f).is_file() for p in dest.parents for f in ("case.toml", "run.json", "nanokmc.in"))):
            parser.error("Select a new output path outside case and result directories")
    if args.image and (args.image.suffix.lower() != ".png" or
                        args.receipt and args.image.resolve() == args.receipt.resolve()):
        parser.error("Use a separate new .png path for --image")
    if not args.image and args.image_frame is not None:
        parser.error("--image-frame requires --image")
    oracle = json.loads(args.oracle.read_text()) if args.oracle else None
    try:
        report = inspect(args.xyz, oracle, args.image, args.image_frame)
    except ModuleNotFoundError as exc:
        parser.exit(2, "OVITO Python and its runtime dependencies are required: " + str(exc) + "\n")
    message = json.dumps(report, indent=2)
    if args.receipt:
        with args.receipt.open("x", encoding="utf-8") as stream:
            stream.write(message + "\n")
    else:
        print(message)


if __name__ == "__main__":
    main()
