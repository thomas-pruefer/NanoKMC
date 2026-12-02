# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Read NanoKMC public schema-1 results and export saved fixed-site occupations."""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import tempfile
from collections import Counter
from dataclasses import asdict, dataclass
from functools import cached_property
from pathlib import Path


VERSION = "stage12.1"


class ResultError(ValueError):
    """A result or requested conversion does not satisfy its public contract."""


def require(condition, message):
    if not condition:
        raise ResultError(message)


def uint(value):
    return type(value) is int and value >= 0


def read_json(path):
    try:
        data = json.loads(path.read_text(encoding="utf-8-sig"))
        require(isinstance(data, dict), f"{path}: expected a JSON object")
        return data
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ResultError(f"Cannot read {path}: {error}") from error


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


@dataclass(frozen=True)
class FrameInfo:
    """Index one saved occupation frame by ordinal and byte offset.

    Times are in MCS. A mean-clock frame without a matching scalar row can
    have a target but no known reached time. An additional controller-close
    snapshot can share an attempt with a scheduled frame and has no request.
    """

    ordinal: int
    target_mcs: int | None
    reached_mcs: float | None
    actual_attempts: int | None
    offset: int
    requested_target_mcs: int | None


@dataclass(frozen=True)
class Geometry:
    preset: str
    dimensions: tuple
    basis: tuple
    unit: str
    mapping: str
    origin: tuple = (0, 0, 0)
    pbc: tuple = (True, True, True)

    @property
    def cell(self):
        return tuple(tuple(n * v for v in row) for n, row in zip(self.dimensions, self.basis))

    def positions(self):
        """Yield Cartesian coordinates in immutable zero-based public site-ID order."""
        # Same public ordering as Stage11 nanokmc_case_input.site_coordinates.
        nx, ny, nz = self.dimensions
        a, b, c = self.basis
        for x in range(nx):
            for y in range(ny):
                zs = range((x + y) % 2, nz, 2) if self.preset == "fcc" else range(nz)
                for z in zs:
                    yield tuple(x * a[k] + y * b[k] + z * c[k] for k in range(3))


def checked_basis(rows):
    require(isinstance(rows, (list, tuple)) and len(rows) == 3 and all(
        isinstance(row, (list, tuple)) and len(row) == 3 and all(
            type(v) in (int, float) and math.isfinite(v) for v in row) for row in rows),
        "Expected three finite basis vectors with three components each")
    (a, b, c), (d, e, f), (g, h, i) = rows
    determinant = a * (e*i - f*h) + b * (f*g - d*i) + c * (d*h - e*g)
    require(math.isfinite(determinant) and determinant != 0, "The basis is singular or unbounded")
    return tuple(tuple(row) for row in rows)


def scalar_value(column, value):
    if value == "":
        return None
    if column == "observation_phase":
        return value
    try:
        if column in {"actual_mcs", "advance_seconds", "evolution_seconds"}:
            number = float(value)
            require(math.isfinite(number) and number >= 0, f"Invalid {column}: {value}")
            return number
        if column in {"target_mcs", "actual_attempts", "accepted_exchanges", "eligible_edges",
                      "unlike_edges", "observation_index", "frame_offset_bytes", "selected_proposals"} or column.startswith("count_"):
            number = int(value)
            require(number >= 0, f"Negative {column}: {value}")
            return number
    except ValueError as error:
        raise ResultError(f"Invalid schema-1 scalar {column}={value!r}") from error
    # Keep any unrecognized extra column literally, without inventing a numeric type.
    return value


class RunResult:
    """Offline view of a single public result directory. No executable is loaded."""

    def __init__(self, directory):
        self.path = Path(directory).resolve()
        self.metadata = read_json(self.path / "run.json")
        m = self.metadata
        require(type(m.get("schema")) is int and m["schema"] == 1,
                f"Unsupported NanoKMC run schema {m.get('schema')!r}; this reader supports 1")
        self.status = m.get("status")
        require(self.status in ("completed", "stopped", "validated", "failed"),
                f"Incomplete or unsupported run status {self.status!r}")
        self.outputs = m.get("outputs", {})
        require(isinstance(self.outputs, dict), "Invalid schema-1 outputs index")
        self.session = m.get("mode") == "editable_session"
        if self.status == "failed":
            return
        require(m.get("mode") in (None, "editable_session") and (self.status != "stopped" or self.session),
                "Unsupported or incomplete run mode")
        self.species = m.get("species")
        require(isinstance(self.species, list) and 2 <= len(self.species) <= 16 and all(
            isinstance(s, str) and s.isprintable() and s.strip() == s and s and '"' not in s and ';' not in s
            for s in self.species) and len(set(self.species)) == len(self.species), "Invalid schema-1 species labels")
        self.site_count = m.get("site_count")
        require(uint(self.site_count) and self.site_count > 0, "Missing or invalid site_count")
        self.clock = m.get("clock")
        require(self.clock in ("mean_mcs", "exact_mcs") and (not self.session or self.clock == "exact_mcs"),
                f"Unsupported schema-1 clock {self.clock!r}")
        model = m.get("model")
        require(isinstance(model, dict) and model.get("species") == self.species and
                isinstance(model.get("run"), dict) and model["run"].get("clock") == self.clock,
                "Inconsistent or missing schema-1 model, species or clock")
        worker = m.get("worker")
        require(isinstance(worker, dict) and isinstance(worker.get("sha256"), str) and
                re.fullmatch("[0-9a-fA-F]{64}", worker["sha256"]) and
                isinstance(worker.get("version"), str) and worker["version"] and
                worker.get("sha256") == m.get("executable_sha256"), "Missing or inconsistent worker identity")
        require(isinstance(m.get("units"), dict) and isinstance(model.get("units"), dict),
                "Missing or invalid schema-1 model units")
        require(isinstance(m.get("method"), str) and m["method"] == model["run"].get("method")
                and isinstance(m.get("evaluator"), str) and m["evaluator"]
                and uint(m.get("seed")) and m["seed"] == model["run"].get("seed"),
                "Missing or inconsistent method, evaluator or seed")
        counts = m.get("initial_species_counts")
        require(isinstance(counts, list) and len(counts) == len(self.species) and
                all(uint(n) for n in counts) and sum(counts) == self.site_count, "Invalid initial site inventory")

    def _observed(self):
        require(self.status in {"completed", "stopped"},
                f"Run status {self.status!r} has no usable observations")

    def _path(self, relative):
        require(isinstance(relative, str) and relative and not Path(relative).anchor,
                f"Invalid result-relative path {relative!r}")
        path = (self.path / relative).resolve()
        require(path != self.path and path.is_relative_to(self.path), f"Output escapes result directory: {relative}")
        return path

    def _file(self, key):
        require(key in self.outputs, f"Run has no declared {key} product")
        path = self._path(self.outputs[key])
        require(path.is_file(), f"Declared {key} file is missing: {path}")
        return path

    @cached_property
    def resolved(self):
        result = read_json(self._file("resolved_configuration"))
        require(type(result.get("schema")) is int and result["schema"] == 1,
                f"Unsupported resolved configuration schema {result.get('schema')!r}")
        lattice = result.get("lattice")
        selection = result.get("selection")
        run = result.get("run")
        worker = result.get("worker")
        require(isinstance(lattice, dict) and isinstance(selection, dict) and isinstance(run, dict)
                and isinstance(worker, dict), "Incomplete resolved configuration")
        require(result.get("species") == self.species and lattice.get("dimensions") == self.metadata.get("dimensions")
                and lattice.get("site_count") == self.site_count and run.get("clock") == self.clock
                and run.get("seed") == self.metadata["seed"] and worker.get("sha256") == self.metadata["worker"]["sha256"]
                and all(selection.get(k) == self.metadata.get(k) for k in ("method", "evaluator", "variation")),
                "Resolved geometry, method, clock, seed, species or worker disagree with run receipt")
        return result

    def products(self):
        """Distinguish unrequested, unsupported, missing and present products."""
        products = {}
        nb = self.metadata.get("method") == "newman_barkema"
        for key in ("resolved_configuration", "native_directory", "observations", "frames", "events", "profile", "restarts"):
            if key not in self.outputs:
                unavailable = ((key == "events" and not nb) or
                               (key == "restarts" and (not nb or self.metadata.get("clock") != "exact_mcs" or self.session)) or
                               (key == "profile" and not self.metadata.get("worker", {}).get("profiling")))
                products[key] = {"status": "unsupported" if unavailable else "absent", "paths": []}
                continue
            value = self.outputs[key]
            if key == "restarts":
                require(isinstance(value, list) and all(isinstance(r, dict) and uint(r.get("target_mcs"))
                        and isinstance(r.get("files"), list) and r["files"] for r in value), "Invalid restart index")
                names = [p for record in value for p in record["files"]]
            elif key == "profile":
                require(isinstance(value, list) and value, "Invalid profile file index")
                names = value
            else:
                names = [value]
            paths = [self._path(name) for name in names]
            present = all(p.is_dir() if key == "native_directory" else p.is_file() for p in paths)
            products[key] = {"status": "available" if present else "missing", "paths": names}
        return products

    def inspect(self):
        return {**self.metadata, "reader_version": VERSION, "products": self.products()}

    @cached_property
    def _rows(self):
        self._observed()
        path = self._file("observations")
        rows = []
        last_recorded = {}
        with path.open(encoding="utf-8-sig", newline="") as stream:
            table = csv.DictReader(stream, strict=True)
            names = table.fieldnames or []
            required = {"observation_index", "target_mcs", "actual_mcs", "accepted_exchanges"}
            required.update(f"count_{i}" for i in range(len(self.species)))
            if self.clock == "exact_mcs":
                required.add("actual_attempts")
            require(required <= set(names) and len(names) == len(set(names)), "Invalid schema-1 scalar header")
            for index, raw in enumerate(table):
                require(None not in raw and None not in raw.values(), f"Malformed scalar row {index}")
                row = {name: scalar_value(name, raw[name]) for name in names}
                require(row["observation_index"] == index and row["actual_mcs"] is not None and
                        uint(row["accepted_exchanges"]), f"Invalid scalar index or observation at row {index}")
                if self.session and row.get("observation_phase") == "controller_close":
                    require(row["target_mcs"] is None, "Controller-close row has a requested target")
                else:
                    require(uint(row["target_mcs"]) and row["actual_mcs"] >= row["target_mcs"],
                            f"Invalid requested/reached MCS at row {index}")
                if self.clock == "exact_mcs":
                    require(uint(row["actual_attempts"]) and row["actual_mcs"] == row["actual_attempts"] / self.site_count,
                            f"Inconsistent exact attempted clock at row {index}")
                counts = [row[f"count_{i}"] for i in range(len(self.species))]
                require(all(uint(n) for n in counts) and sum(counts) == self.site_count,
                        f"Invalid site inventory at scalar row {index}")
                if not self.session:
                    require(counts == self.metadata["initial_species_counts"],
                            f"Batch species inventory changed at scalar row {index}")
                # A session can observe an edited state at the same attempt. Blank
                # optional counters do not erase the last value that was recorded.
                for name in ("actual_mcs", "accepted_exchanges", "actual_attempts", "selected_proposals"):
                    value = row.get(name)
                    if value is not None:
                        require(value >= last_recorded.get(name, 0), f"{name} decreased at scalar row {index}")
                        last_recorded[name] = value
                rows.append(row)
        require(rows and len(rows) == self.metadata.get("observation_count"), "Incomplete scalar series")
        terminal = self.metadata.get("terminal_observation")
        require(isinstance(terminal, dict) and rows[-1] == terminal,
                "Terminal scalar row disagrees with the run receipt")
        return rows

    def scalars(self):
        """Return native column names with numeric types and empty values as None."""
        return [row.copy() for row in self._rows]

    @cached_property
    def frames(self):
        """Return saved frames in file order after validating the index and scalar offsets."""
        self._observed()
        index = self.metadata.get("frames")
        observe = self.resolved.get("observe")
        schedule = observe.get("frames_at") if isinstance(observe, dict) else None
        require(isinstance(schedule, list) and all(uint(t) for t in schedule) and schedule == sorted(set(schedule)),
                "Missing or invalid resolved frame schedule")
        if index is None:
            require("frames" not in self.outputs and not schedule, "Scheduled or declared frames lack a frame index")
            return ()
        require(isinstance(index, dict) and index.get("file") == self.outputs.get("frames") and
                index.get("order") == "site_id" and index.get("dtype") == "uint8" and
                index.get("frame_size_bytes") == self.site_count and index.get("offset_column") == "frame_offset_bytes",
                "Unsupported or inconsistent schema-1 frame metadata")
        path = self._file("frames")
        close_ordinal = None
        if self.session:
            attempts = index.get("actual_attempts")
            require(isinstance(attempts, list) and all(uint(a) for a in attempts) and attempts == sorted(attempts),
                    "Editable-session frames require nondecreasing exact attempts")
            scheduled = {t * self.site_count: t for t in schedule}
            targets = [scheduled.get(a) for a in attempts]
            terminal = self._rows[-1]["actual_attempts"]
            expected_attempts = [a for a in scheduled if a <= terminal]
            require(attempts == expected_attempts or attempts == [*expected_attempts, terminal],
                    "Session frame attempts disagree with the recorded schedule and closing boundary")
            if len(attempts) > len(expected_attempts):
                close_ordinal = len(attempts) - 1
        else:
            targets = index.get("targets_mcs")
            require(isinstance(targets, list) and targets and all(uint(t) for t in targets) and
                    targets == sorted(set(targets)), "Batch frames require distinct, ordered integer targets")
            require(targets == schedule, "Batch frame index disagrees with resolved frame schedule")
            attempts = [t * self.site_count if self.clock == "exact_mcs" else None for t in targets]
        require(path.stat().st_size == len(targets) * self.site_count,
                "Frame file length disagrees with declared site and frame counts")
        frame_times = [None if a is None else a / self.site_count for a in attempts]
        requested = list(targets)
        if close_ordinal is not None:
            # A close row may instead reference a scheduled frame already saved
            # at this exact attempt. Only an additional snapshot has a null request.
            requested[close_ordinal] = None
            last = self._rows[-1]
            require(last.get("observation_phase") == "controller_close" and
                    last.get("frame_offset_bytes") == close_ordinal * self.site_count,
                    "Additional session frame lacks its matching controller-close row")
        rows_by_offset = {}
        for row in self._rows:
            require("frame_offset_bytes" in row, "Scalar series lacks declared frame offset column")
            offset = row["frame_offset_bytes"]
            if offset is None:
                continue
            ordinal, remainder = divmod(offset, self.site_count)
            require(remainder == 0 and 0 <= ordinal < len(targets), f"Invalid scalar frame offset {offset}")
            require(row["target_mcs"] == targets[ordinal] or (self.session and row["target_mcs"] is None),
                    f"Scalar/frame target mismatch at offset {offset}")
            if self.clock == "exact_mcs":
                require(row["actual_attempts"] == attempts[ordinal], f"Scalar/frame attempts mismatch at offset {offset}")
            require(offset not in rows_by_offset, f"Duplicate scalar frame offset {offset}")
            rows_by_offset[offset] = row
            frame_times[ordinal] = row["actual_mcs"]
            attempts[ordinal] = row.get("actual_attempts")
        if not self.session:
            offsets = {t: i*self.site_count for i, t in enumerate(targets)}
            require(all(row["frame_offset_bytes"] == offsets.get(row["target_mcs"]) for row in self._rows),
                    "Missing or mismatched scalar/frame offset at a shared batch boundary")
        return tuple(FrameInfo(i, t, frame_times[i], attempts[i], i * self.site_count, requested[i])
                     for i, t in enumerate(targets))

    def frame_at(self, target, actual_attempts=None):
        """Resolve a requested boundary. Same-attempt edit snapshots require ordinal."""
        require(uint(target), "Target must be a nonnegative integer MCS")
        matches = [f for f in self.frames if f.target_mcs == target and
                   (actual_attempts is None or f.actual_attempts == actual_attempts)]
        require(matches, f"No saved frame at target {target} with the requested attempts")
        require(len(matches) == 1, f"Ambiguous target {target}, choose a saved ordinal")
        return matches[0]

    def occupations(self, ordinal):
        """Read one frame as species-code bytes indexed by immutable public site ID."""
        frames = self.frames
        require(uint(ordinal) and ordinal < len(frames), f"Saved frame ordinal {ordinal!r} outside [0, {len(frames)})")
        with self._file("frames").open("rb") as stream:
            stream.seek(frames[ordinal].offset)
            data = stream.read(self.site_count)
        require(len(data) == self.site_count, f"Truncated frame {ordinal}")
        require(max(data) < len(self.species), f"Invalid species code in frame {ordinal}")
        if not self.session:
            counts = [data.count(i) for i in range(len(self.species))]
            require(counts == self.metadata["initial_species_counts"], f"Invalid conserved inventory in frame {ordinal}")
        return data

    def geometry(self, mode="physical", *, display_map=None):
        """Resolve the metric and units for fixed-site positions.

        Physical coordinates require recorded basis and length units. Explicit
        index-space or display coordinates can be used for results lacking a metric.
        """
        self._observed()
        lattice = self.metadata["model"].get("lattice")
        require(isinstance(lattice, dict) and lattice.get("boundary") == "periodic", "Missing periodic lattice")
        preset = lattice.get("preset")
        require(preset in ("fcc", "bcc", "sc", "custom"), f"Unsupported lattice preset {preset!r}")
        fcc = preset == "fcc"
        repeats = lattice.get("conventional_cells" if fcc else "primitive_cells")
        require(isinstance(repeats, list) and len(repeats) == 3 and all(uint(n) and n > 0 for n in repeats),
                "Missing or invalid public lattice repeats")
        dims = [2*n if fcc else n for n in repeats]
        require(dims == self.metadata.get("dimensions") and self.site_count == math.prod(repeats) * (4 if fcc else 1),
                "Public dimensions/site count disagree with model")
        resolved_lattice = self.resolved["lattice"]
        require(resolved_lattice.get("preset") == preset and resolved_lattice.get("boundary") == "periodic" and
                resolved_lattice.get("cell_repeats") == repeats, "Resolved lattice disagrees with run model")
        if mode == "physical":
            rows = lattice.get("basis")
            unit = self.metadata.get("units", {}).get("length")
            require(rows is not None and isinstance(unit, str) and unit.strip(),
                    "Missing physical basis or length unit. Choose an explicit display mapping or --index-space.")
            resolved_units = self.resolved.get("units")
            require(isinstance(resolved_units, dict) and resolved_units.get("length") == unit
                    and self.metadata["model"]["units"].get("length") == unit and resolved_lattice.get("basis") == rows,
                    "Declared physical basis or length unit disagrees between run and resolved configuration")
        elif mode == "index-space":
            rows = [[1,0,0], [0,1,0], [0,0,1]]
            unit = "dimensionless"
        elif mode == "bcc-display":
            require(preset == "bcc", "BCC display embedding requires primitive BCC")
            rows = [[-.5,.5,.5], [.5,-.5,.5], [.5,.5,-.5]]
            unit = "dimensionless"
        elif mode == "display-map":
            require(isinstance(display_map, dict), "Supply a display map with basis and unit")
            rows = display_map.get("basis")
            unit = display_map.get("unit")
            require(isinstance(unit, str) and unit.strip(), "A display map requires an explicit unit")
        else:
            raise ResultError(f"Unknown geometry mode {mode!r}")
        return Geometry(preset, tuple(dims), checked_basis(rows), unit, mode)


def safe_output(output, result, *, sidecar=False):
    """Protect source case/results and existing derived files, including symlinks."""
    output = Path(output).absolute()
    require(not output.is_reserved() and (os.name != "nt" or ":" not in output.name),
            "Choose an ordinary output filename")
    parent = output.parent.resolve(strict=True)
    require(parent.is_dir(), f"Output directory does not exist: {parent}")
    require(not parent.is_relative_to(result.path), "Choose an output outside the source result")
    for ancestor in (parent, *parent.parents):
        require(not any((ancestor / name).is_file() for name in ("case.toml", "run.json", "nanokmc.in")),
                f"Choose an output outside case and result directories: {ancestor}")
    destinations = (output, Path(str(output) + ".json")) if sidecar else (output,)
    for dest in destinations:
        require(not os.path.lexists(dest), f"Output already exists: {dest}")
    return parent / output.name


def header_string(value):
    # Whitespace and special characters in model units must stay one header value.
    if not value.isprintable():
        return '"see_manifest"'
    return '"' + value.replace('\\', '\\\\').replace('"', '\\"') + '"'


def publish_new(source, destination):
    if os.name == "nt":
        # On Windows rename fails if another process created the destination.
        source.rename(destination)
    else:
        os.link(source, destination)
        source.unlink()


def export_xyz(result, output, *, frames=None, species=None, mode="physical", display_map=None):
    """Export requested ordinals in caller order. Manifest accompanies a new XYZ."""
    output = safe_output(output, result, sidecar=True)
    index = result.frames
    require(index, "Run contains no saved occupation frames")
    selected_frames = list(range(len(index))) if frames is None else list(frames)
    require(selected_frames and all(uint(i) and i < len(index) for i in selected_frames),
            f"Choose saved frame ordinals in [0, {len(index)})")
    labels = result.species if species is None else list(species)
    require(labels and all(s in result.species for s in labels) and len(set(labels)) == len(labels),
            f"Unknown or repeated label. Available model labels: {result.species}")
    selected_codes = {result.species.index(label) for label in labels}
    geometry = result.geometry(mode, display_map=display_map)
    # extXYZ species tokens must remain single portable strings, including for
    # valid model labels that contain spaces, Unicode, or reader punctuation.
    tokens = result.species
    if not all(re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", s) for s in tokens):
        tokens = [f"Type{i}" for i in range(len(tokens))]
    legend = [{"code": i, "model_label": label, "xyz_species": tokens[i]}
              for i, label in enumerate(result.species)]
    receipt = {
        "schema": 1, "reader_version": VERSION, "source_run": result.path.name,
        "run_json_sha256": digest(result.path / "run.json"),
        "worker": {k: v for k, v in result.metadata["worker"].items() if k != "path"},
        "input_sha256": result.metadata.get("input_sha256"), "source_site_count": result.site_count,
        "method": result.metadata.get("method"), "evaluator": result.metadata.get("evaluator"),
        "seed": result.metadata.get("seed"), "clock": result.clock, "time_unit": "MCS",
        "geometry": {**asdict(geometry), "cell": geometry.cell},
        "selection": {"mode": "all_sites" if species is None else "named_species", "species": labels},
        "legend": legend, "frames": [], "properties": "species:S:1:pos:R:3:site_id:I:1:species_code:I:1",
        "field_notes": {
            "site_id": "Stable zero-based lattice site, independent of its current occupant.",
            "species_code": "Original zero-based model label index. Viewer type numbers can differ.",
            "positions": "Fixed public sites in cell row-vector order and zero origin; no unwrapping.",
            "time": "Omitted XYZ time attributes are recorded as null here. Native clock is in MCS.",
            "target_mcs": "Scheduled frame boundary at this time, including an edit at the same boundary. requested_target_mcs is null for a controller-close observation.",
            "units": "Viewers may omit the unit or choose their own display scale.",
            "chemistry": "A species token is a model label or legend alias. The file declares no chemical bonds.",
        },
    }
    lattice = " ".join(format(v, ".17g") for vector in geometry.cell for v in vector)
    sidecar = Path(str(output) + ".json")
    # Private sibling temporaries complete and close before either name is published.
    # Commit the manifest first. The public XYZ name is the final commit point.
    with tempfile.TemporaryDirectory(prefix=".nanokmc-xyz-", dir=output.parent) as temp:
        xyz_tmp = Path(temp) / "data"
        with xyz_tmp.open("x", encoding="utf-8", newline="\n") as stream:
            for ordinal in selected_frames:
                info = index[ordinal]
                codes = result.occupations(ordinal)
                counts = Counter(codes)
                total = sum(counts[i] for i in selected_codes)
                frame = {**asdict(info), "source_site_count": result.site_count, "exported_count": total,
                         "source_counts_by_code": [counts[i] for i in range(len(tokens))],
                         "occupations_sha256": hashlib.sha256(codes).hexdigest()}
                receipt["frames"].append(frame)
                attrs = [f'Lattice="{lattice}"', 'pbc="T T T"', f'Properties={receipt["properties"]}',
                         f"ordinal={ordinal}", f'clock={result.clock}', f'length_unit={header_string(geometry.unit)}',
                         f'source_sites={result.site_count}', f'exported_sites={total}']
                for key in ("target_mcs", "requested_target_mcs", "reached_mcs", "actual_attempts"):
                    value = getattr(info, key)
                    if value is not None:
                        attrs.append(f"{key}={value}")
                stream.write(f"{total}\n{' '.join(attrs)}\n")
                for site, (pos, code) in enumerate(zip(geometry.positions(), codes, strict=True)):
                    if code in selected_codes:
                        coordinate = " ".join(format(v, ".17g") for v in pos)
                        stream.write(f"{tokens[code]} {coordinate} {site} {code}\n")
        receipt["xyz_sha256"] = digest(xyz_tmp)
        json_tmp = Path(temp) / "manifest"
        json_tmp.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        publish_new(json_tmp, sidecar)
        try:
            publish_new(xyz_tmp, output)
        except BaseException:
            sidecar.unlink()
            raise
    return receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (("inspect", "Show the run receipt and availability of indexed products"),
                            ("frames", "Show saved ordinals, byte offsets and clock boundaries"),
                            ("scalars", "Show typed public observations in recorded order"),
                            ("export", "Write a new extended XYZ and companion .xyz.json manifest")):
        command = commands.add_parser(name, help=help_text)
        command.add_argument("run", type=Path, help="public result directory containing run.json")
    command.add_argument("output", type=Path, help="new XYZ file in an existing directory outside results and cases")
    choose = command.add_mutually_exclusive_group()
    choose.add_argument("--frames", type=int, nargs="+", metavar="ORDINAL", help="zero-based saved ordinals, in export order")
    choose.add_argument("--target", type=int, help="one unambiguous saved target in MCS")
    command.add_argument("--actual-attempts", type=int, help="optional exact attempt count to disambiguate --target")
    command.add_argument("--species", nargs="+", metavar="LABEL", help="include only the named original model labels")
    maps = command.add_mutually_exclusive_group()
    maps.add_argument("--index-space", action="store_true", help="use public index coordinates, dimensionless")
    maps.add_argument("--bcc-display", action="store_true", help="use a dimensionless primitive BCC embedding")
    maps.add_argument("--display-map", type=Path, help="JSON object with three basis rows and an explicit unit")
    args = parser.parse_args(argv)
    try:
        result = RunResult(args.run)
        if args.command == "inspect":
            data = result.inspect()
        elif args.command == "scalars":
            data = result.scalars()
        elif args.command == "frames":
            data = [asdict(f) for f in result.frames]
        else:
            require(args.actual_attempts is None or args.target is not None, "--actual-attempts requires --target")
            frames = args.frames if args.target is None else [result.frame_at(args.target, args.actual_attempts).ordinal]
            mode = "physical"
            mapping = None
            if args.display_map:
                mode, mapping = "display-map", read_json(args.display_map)
            elif args.index_space:
                mode = "index-space"
            elif args.bcc_display:
                mode = "bcc-display"
            receipt = export_xyz(result, args.output, frames=frames, species=args.species, mode=mode, display_map=mapping)
            data = {"output": str(args.output), "manifest": str(args.output) + ".json",
                    "frames": len(receipt["frames"]), "xyz_sha256": receipt["xyz_sha256"]}
        print(json.dumps(data, indent=2, allow_nan=False))
    except (ValueError, OSError, csv.Error) as error:
        parser.exit(2, f"NanoKMC offline: {error}\n")


if __name__ == "__main__":
    main()
