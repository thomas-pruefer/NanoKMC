"""Compile a version-1 scientific case into a private NanoKMC run directory."""
import csv
import hashlib
import math
import shutil
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        from pip._vendor import tomli as tomllib


METHODS = {"newman_barkema": "KMCNewmanBarkema", "classical": "KMCClassical",
           "exact_class": "KMCExactClassOptimized", "partial_filter": "KMCPartialFilterOptimized",
           "rate_category": "KMCRateCategoryOptimized"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def keys(table, name, required, optional=""):
    require(isinstance(table, dict), f"{name} must be a table")
    missing = set(required.split()) - table.keys()
    extra = table.keys() - set((required + " " + optional).split())
    require(not missing, f"{name} missing fields: {sorted(missing)}")
    require(not extra, f"{name} unknown fields: {sorted(extra)}")


def finite(value):
    try:
        return type(value) in (float, int) and math.isfinite(value)
    except OverflowError:
        return False


def sha256(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def write_rows(path, rows):
    with path.open("x", encoding="ascii", newline="\n") as stream:
        for row in rows:
            stream.write(" ".join(map(str, row)) + "\n")


def site_coordinates(dimensions, topology):
    """Return public coordinates in stable numerical site-ID order."""
    dx, dy, dz = dimensions
    for x in range(dx):
        for y in range(dy):
            zs = range((x + y) % 2, dz, 2) if topology == "fcc" else range(dz)
            for z in zs:
                yield x, y, z


def site_id(x, y, z, dimensions, topology):
    dx, dy, dz = dimensions
    require(0 <= x < dx and 0 <= y < dy and 0 <= z < dz, "coordinate outside the public lattice")
    if topology == "fcc":
        require((x + y + z) % 2 == 0, "FCC coordinate must have even parity")
        return (x * dy + y) * (dz // 2) + z // 2
    return (x * dy + y) * dz + z


def initial_labels(source, species, dimensions, topology, site_count):
    labels = bytearray([255]) * site_count
    with source.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        header = reader.fieldnames or []
        cols = set(header)
        coords = {"x", "y", "z"}
        require(len(cols) == len(header) and cols <= (coords | {"site_id", "species", "label"}),
                "initial.occupations has duplicate or unknown columns")
        require((not cols & coords or coords <= cols) and ("site_id" in cols or coords <= cols),
                "initial.occupations requires site_id or all x,y,z coordinates")
        require(cols & {"species", "label"}, "initial.occupations requires a numeric species or a label")
        for row in reader:
            try:
                require(None not in row and None not in row.values(), "wrong number of columns")
                idx = int(row["site_id"]) if "site_id" in cols else None
                if coords <= cols:
                    pos = site_id(*(int(row[k]) for k in ("x", "y", "z")), dimensions, topology)
                    require(idx is None or idx == pos, "site_id and coordinates disagree")
                    idx = pos
                value = int(row["species"]) if "species" in cols else species.index(row["label"])
                require(0 <= idx < site_count and labels[idx] == 255, "invalid or duplicate site_id")
                require(0 <= value < len(species), "species index outside the declared order")
                require("label" not in cols or row["label"] == species[value], "species and label disagree")
                labels[idx] = value
            except (TypeError, ValueError) as error:
                raise ValueError(f"initial.occupations line {reader.line_num}: {error}") from error
    require(255 not in labels, "initial.occupations must specify every site exactly once")
    return labels


def geometry(lattice, method, options, native):
    keys(lattice, "lattice", "preset boundary", "conventional_cells primitive_cells vectors basis")
    topology = lattice["preset"]
    require(topology in ("fcc", "sc", "bcc", "custom"), "lattice.preset must be fcc, sc, bcc, or custom")
    require(lattice["boundary"] == "periodic", "lattice.boundary must be periodic")
    fcc = topology == "fcc"
    field = "conventional_cells" if fcc else "primitive_cells"
    other = "primitive_cells" if fcc else "conventional_cells"
    cells = lattice.get(field)
    require(other not in lattice and isinstance(cells, list) and len(cells) == 3 and
            all(type(n) is int and n >= (2 if fcc else 1) for n in cells), f"lattice.{field} requires three valid repeats")
    dims = [2*n for n in cells] if fcc else list(cells)
    storage = dims if fcc else [*dims[:2], 2*dims[2]]
    sites = math.prod(cells) * (4 if fcc else 1)
    require(sites <= 2**31 - 1 and max(storage) < 2**31, "lattice exceeds native index range")
    if "basis" in lattice:
        basis = lattice["basis"]
        require(isinstance(basis, list) and len(basis) == 3 and all(
            isinstance(r, list) and len(r) == 3 and all(finite(v) for v in r) for r in basis),
            "lattice.basis needs three physical displacement vectors")
        (a,b,c), (d,e,f), (g,h,i) = basis
        volume = a*(e*i-f*h) + b*(f*g-d*i) + c*(d*h-e*g)
        require(math.isfinite(volume) and volume != 0, "lattice.basis must be nonsingular")
    require(("vectors" in lattice) == (topology == "custom"), "lattice.vectors is required only for custom")
    native_topology = "Custom" if topology == "custom" else topology.upper()
    if method == "newman_barkema":
        options.update(CoreTopology=native_topology, CoreBoxCells=" ".join(map(str, cells)))
    else:
        require(fcc and all((n & (n-1)) == 0 for n in dims), f"{method} requires FCC power-of-two coordinate extents")
        options.update({f"kn{axis}": n.bit_length()-1 for axis, n in zip("xyz", dims)})
    if topology == "custom":
        vectors = lattice["vectors"]
        require(isinstance(vectors, list) and bool(vectors) and all(isinstance(v, list) and len(v) == 3 and
                all(type(n) is int and -2**31 < n < 2**31 for n in v) for v in vectors),
                "lattice.vectors requires forward primitive translations with three integers per row")
        options["CoreVectorsFile"] = "vectors.dat"
        write_rows(native / "vectors.dat", vectors)
    elif fcc:
        # Canonical half-grid directions, in the native fixed-FCC edge-ID order.
        vectors = [[1, 0, 1], [0, -1, 1], [-1, 0, 1], [0, 1, 1], [1, 1, 0], [-1, 1, 0]]
    else:
        vectors = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        if topology == "bcc":
            vectors.append([1, 1, 1])
    lattice_info = dict(preset=topology, boundary="periodic", cell_convention=field,
                        cell_repeats=cells, dimensions=dims, storage_dimensions=storage,
                        site_count=sites, basis=lattice.get("basis"),
                        coordinate_convention="FCC half-cell" if fcc else "primitive integer",
                        site_order="x, y, z (z fastest); zero-based",
                        site_id_formula="(x * ny + y) * (nz // 2) + z // 2" if fcc
                                        else "(x * ny + y) * nz + z",
                        site_constraint="(x+y+z) % 2 == 0" if fcc else "all primitive coordinates",
                        native_xyz=["x", "y", "z" if fcc else "2*z + ((x+y) % 2)"])
    return lattice_info, vectors


def explicit_targets(observe, key, until):
    values = observe.get(key, [])
    require(isinstance(values, list) and all(type(t) is int and 0 <= t <= until for t in values)
            and values == sorted(set(values)),
            f"observe.{key} must contain increasing unique integer MCS targets within run.until")
    return values


def observation_schedules(observe, until):
    keys(observe, "observe", "", "at every fields frames_at restart_at")
    require(not ("at" in observe and "every" in observe), "choose observe.at or observe.every")
    if "every" in observe:
        step = observe["every"]
        require(type(step) is int and step >= 1, "observe.every must be a positive MCS interval")
        targets = range(0, until + 1, step)
    else:
        targets = explicit_targets(observe, "at", until)
    scalars = sorted({0, until, *targets})
    fields = observe.get("fields", [])
    require(fields in ([], ["occupations"]), 'observe.fields accepts [] or ["occupations"]')
    frames = explicit_targets(observe, "frames_at", until) if "frames_at" in observe else scalars if fields else []
    return scalars, frames, explicit_targets(observe, "restart_at", until)


def exchange_options(exchange, species, method, native, options):
    keys(exchange, "exchange", "neighbours allowed")
    require(exchange["neighbours"] == "first", "exchange.neighbours must be first (custom uses lattice.vectors)")
    pairs = exchange["allowed"]
    if pairs == "all_unlike":
        return [[int(a != b) for b in species] for a in species]
    require(isinstance(pairs, list), "exchange.allowed must be all_unlike or a list of species pairs")
    mask = [[0] * len(species) for _ in species]
    for pair in pairs:
        require(isinstance(pair, list) and len(pair) == 2 and all(s in species for s in pair), "exchange.allowed contains an invalid pair")
        a, b = map(species.index, pair)
        require(a != b and not mask[a][b], "exchange.allowed contains a same-species or duplicate pair")
        mask[a][b] = mask[b][a] = 1
    if any(a != b and not row[b] for a, row in enumerate(mask) for b in range(len(species))):
        require(method == "newman_barkema", f"{method} does not support restricted exchange.allowed")
        options["ExchangeMaskFile"] = "mask.dat"
        write_rows(native / "mask.dat", mask)
    return mask


def local_sidecar(source, destination, dimensions, topology, field):
    """Site and edge override rows address public coordinates. Adapt their z coordinate."""
    with source.open(encoding="utf-8-sig") as inp, destination.open("x", encoding="utf-8") as out:
        for line, data in enumerate(inp, 1):
            tokens = data.split("#", 1)[0].split()
            if not tokens:
                continue
            require(len(tokens) == (5 if field == "site_energies" else 7), f"law.{field} invalid row {line}")
            x, y, z = map(int, tokens[:3])
            site_id(x, y, z, dimensions, topology)
            if topology != "fcc":
                tokens[2] = str(2*z + ((x+y) & 1))
            out.write(" ".join(tokens) + "\n")


def law_options(law, run, species, dims, topology, native, options, asset):
    kind = law.get("kind") if isinstance(law, dict) else None
    method = run["method"]
    nb = method == "newman_barkema"
    if kind == "physical":
        keys(law, "law", "kind", "pair_matrix bond_scale shells edge_overrides site_energies stencil mobility")
        require(("pair_matrix" in law) != ("bond_scale" in law), "law.physical requires pair_matrix or bond_scale")
        if "pair_matrix" in law:
            matrix = law["pair_matrix"]
            require(isinstance(matrix, list) and len(matrix) == len(species) and
                    all(isinstance(r, list) and len(r) == len(species) and all(finite(v) for v in r) for r in matrix),
                    "law.pair_matrix needs one finite value per species pair")
            require(all(matrix[i][j] == matrix[j][i] for i in range(len(species)) for j in range(i)), "law.pair_matrix must be symmetric")
            if nb:
                options.update(PairEnergiesFile="pairs.dat", Ea=0)
                write_rows(native / "pairs.dat", matrix)
            else:
                require(matrix[0][0] == matrix[1][1] and matrix[0][1] == 0,
                        f"{method} requires equal like-pair energies and zero unlike energy")
                options["Ea"] = -2 * matrix[0][0]
        else:
            require(finite(law["bond_scale"]), "law.bond_scale must be a finite like-bond scale Ea")
            options["Ea"] = law["bond_scale"]
        require(nb or options["Ea"] >= 0, f"{method} requires a nonnegative physical bond scale")
        for field, key in (("shells", "EnergyShellsFile"), ("edge_overrides", "EdgePairEnergyFile"), ("site_energies", "SiteEnergiesFile")):
            if field in law:
                require(nb, f"{method} does not support law.{field}")
                name = field + ".dat"
                options[key] = name
                source = asset(law[field])
                if field == "shells":
                    shutil.copyfile(source, native / name)
                else:
                    local_sidecar(source, native / name, dims, topology, field)
    else:
        require(kind in ("delta_h", "probability"), "law.kind must be physical, delta_h or probability")
        require(nb, f"{method} does not support law.kind={kind} or this table layout")
        keys(law, "law", "kind layout values", "applies_at_kBT temperature_independent stencil mobility")
        if kind == "probability":
            require("mobility" not in law, "law.probability is complete and cannot have a mobility factor")
            if "applies_at_kBT" in law:
                t = law["applies_at_kBT"]
                require(finite(t) and t == run["kBT"] and "temperature_independent" not in law,
                        "law.applies_at_kBT must match run.kBT without a temperature_independent declaration")
            else:
                require(law.get("temperature_independent") is True, "law.probability requires applies_at_kBT or temperature_independent=true")
        else:
            require("applies_at_kBT" not in law and "temperature_independent" not in law, "temperature applicability belongs to probability tables")
        layout = law["layout"]
        layouts = {
            "fcc_binary_counts_v1": ("binary-counts", "LocalExchangeProbabilitiesFile"),
            "fcc_species_counts_v1": ("species-counts", "CountExchangeProbabilitiesFile"),
            "fcc_binary_positions14_v1": ("positions", "PositionalExchangeProbabilitiesFile"),
            "fcc_binary_positions18_v1": ("positions", "PositionalExchangeProbabilitiesFile"),
            "regular_positions_v1": ("local-positions", "LocalPositionProbabilitiesFile")}
        require(isinstance(layout, str) and layout in layouts, "law.layout is unsupported")
        key, probability_file = layouts[layout]
        if key != "local-positions":
            require(topology == "fcc" and "ExchangeMaskFile" not in options,
                    f"law.layout={layout} requires unrestricted FCC")
            require(3 <= len(species) <= 5 if key == "species-counts" else len(species) == 2,
                    f"species count incompatible with law.layout={layout}")
            require("mobility" not in law, f"law.layout={layout} has no separate mobility factor")
        if kind == "delta_h":
            options.update(ExchangeEnergyChangesFile="values.dat", ExchangeTableLayout=key)
        else:
            options[probability_file] = "values.dat"
        source = asset(law["values"])
        if key == "positions":
            with (native / "values.dat").open("xb") as out, source.open("rb") as inp:
                out.write(b"14\n" if "positions14" in layout else b"18\n")
                shutil.copyfileobj(inp, out)
        else:
            shutil.copyfile(source, native / "values.dat")
    stencil_needed = law.get("layout") == "regular_positions_v1" or "mobility" in law
    require(("stencil" in law) == stencil_needed, "law.stencil required exactly for regular positional tables or mobility")
    for field, key in (("stencil", "LocalStencilFile"), ("mobility", "LocalMobilityFile")):
        if field in law:
            require(nb, f"{method} does not support law.{field}")
            options[key] = field + ".dat"
            shutil.copyfile(asset(law[field]), native / options[key])


def prepare_case(manifest, native_dir, *, editable=False):
    """Read one immutable manifest into a fresh native staging directory."""
    manifest = Path(manifest).resolve(strict=True)
    native = Path(native_dir)
    native.mkdir(parents=True, exist_ok=True)
    require(not any(native.iterdir()), "native staging directory must be empty")
    hashes = {manifest.name: sha256(manifest)}

    def asset(filename):
        require(isinstance(filename, str) and filename and not Path(filename).is_absolute(), "case data must use a case-relative file path")
        path = (manifest.parent / filename).resolve(strict=True)
        require(path.is_relative_to(manifest.parent) and path.is_file(), f"case data must be a file inside the case: {filename}")
        name = path.relative_to(manifest.parent).as_posix()
        if name not in hashes:
            hashes[name] = sha256(path)
        return path

    with manifest.open("rb") as stream:
        model = tomllib.load(stream)
    keys(model, "case", "schema species units lattice initial exchange law run", "observe")
    require(type(model["schema"]) is int and model["schema"] == 1, "case.schema requires version 1")
    species = model["species"]
    require(isinstance(species, list) and 2 <= len(species) <= 16 and
            all(isinstance(s, str) and s and s.isprintable() and '"' not in s and ';' not in s
                and s == s.strip() for s in species)
            and len(set(species)) == len(species), "species must contain 2–16 distinct nonempty labels")
    units = model["units"]
    keys(units, "units", "energy", "length")
    require(all(isinstance(v, str) and v.strip() for v in units.values()), "units require nonempty names")
    run = model["run"]
    keys(run, "run", "method clock until kBT seed", "variation replica particle_tracking accepted_events profile profile_seed")
    method = run["method"]
    require(isinstance(method, str) and method in METHODS, f"run.method must be one of {list(METHODS)}")
    nb = method == "newman_barkema"
    if not nb:
        require(len(species) == 2, f"{method} requires exactly two species")
    variation = run.get("variation", "auto" if nb else None)
    require((nb and variation in ("auto", "generic", "binary_nn")) or (not nb and "variation" not in run),
            "run.variation accepts auto, generic, binary_nn on newman_barkema")
    require(variation != "binary_nn" or len(species) == 2, "binary_nn requires exactly two species")
    clock = run["clock"]
    require(clock in ("mean_mcs", "exact_mcs") and (nb or clock == "mean_mcs"), f"run.clock incompatible with {method}")
    require(not editable or (nb and clock == "exact_mcs"),
            "Editable sessions require run.method=newman_barkema and run.clock=exact_mcs")
    require(finite(run["kBT"]) and run["kBT"] > 0, "run.kBT must be finite and positive")
    require(type(run["until"]) is int and 0 <= run["until"] <= 2**32-1, "run.until must be a nonnegative native MCS coordinate")
    require(type(run["seed"]) is int and 0 <= run["seed"] < 2**64, "run.seed must be an unsigned 64-bit integer")
    require("replica" not in run or type(run["replica"]) in (str, int), "run.replica must be an integer or string")
    observe = model.get("observe", {})
    schedule, frames, restarts = observation_schedules(observe, run["until"])
    require(not restarts or (nb and clock == "exact_mcs"), "observe.restart_at requires newman_barkema and exact_mcs")
    particles = run.get("particle_tracking", False)
    events = run.get("accepted_events", False)
    require(type(particles) is bool and type(events) is bool, "run.particle_tracking and run.accepted_events require booleans")
    require(nb or not (particles or events), "accepted events and particle tracking require newman_barkema")
    require(not editable or not particles, "Editable sessions require particle tracking to be off")
    require(not editable or not restarts, "observe.restart_at requires an ordinary batch run")
    options = dict(SystemID=METHODS[method], Seed=run["seed"], NSpecies=len(species), lc=1, Ea=0,
                   kT=run["kBT"], dev=0, EvalParam=" Benchmark ", SysEvalParam=" ")
    mode = run.get("profile","off")
    require(mode in ("off","summary","detailed"), "run.profile must be off, summary or detailed")
    require(not editable or mode == "off", "Profiling requires a scheduled batch run")
    seed = run.get("profile_seed",24681357)
    require(type(seed) is int and 0 <= seed <= 0xffffffff, "run.profile_seed requires an unsigned 32-bit integer")
    if mode != "off":
        options.update(ProfileMode=mode, ProfileSeed=seed)
    if nb:
        options.update(NewmanBarkemaVariation=variation, ParticleTracking="on" if particles else "off",
                       AttemptClock="exact" if clock == "exact_mcs" else "mean")
    if events:
        options["EventTracking"] = "accepted"
    lattice_info, vectors = geometry(model["lattice"], method, options, native)
    topology, dims, sites = lattice_info["preset"], lattice_info["dimensions"], lattice_info["site_count"]
    require("basis" not in model["lattice"] or "length" in units, "lattice.basis requires units.length")
    mask = exchange_options(model["exchange"], species, method, native, options)
    law_options(model["law"], run, species, dims, topology, native, options, asset)
    keys(model["initial"], "initial", "occupations")
    labels = initial_labels(asset(model["initial"]["occupations"]), species, dims, topology, sites)
    populations = [labels.count(i) for i in range(len(species))]
    options["clvl"] = populations[0] / sites
    for i, label in enumerate(species, 1):
        options.update({f"SpeciesName({i})": label, f"SpeciesColor({i})": "[0,0,0]", f"RasmolSpeciesPlot({i})": 1})
    (native / "output/bit").mkdir(parents=True)
    union_targets = sorted(set(schedule).union(frames, restarts))
    (native / "initial.u8").write_bytes(labels)
    options["InitialOccupationsFile"] = "initial.u8"
    if not editable:
        options["ObservationScheduleFile"] = "observations.dat"
        scalar_set, frame_set, restart_set = set(schedule), set(frames), set(restarts)
        write_rows(native / "observations.dat", ((t, int(t in scalar_set), int(t in frame_set), int(t in restart_set))
                                                for t in union_targets))
    with (native / "output/CalcData.csv").open("x", encoding="ascii") as out:
        for target in union_targets:
            # RecordCount=1 marks the supplied frame, including a state with zero eligible edges.
            row = [0, 0, 1, 0, 0, *populations] if target == 0 else [target] + [0]*(4+len(species))
            out.write(";".join(map(str, row)) + ";\n")
    with (native / "nanokmc.in").open("x", encoding="utf-8") as out:
        for key, value in options.items():
            out.write(f'{key}="{value}";\n' if isinstance(value, str) else f"{key}={value};\n")
    # Capture these fingerprints before native initialization can update the schedule ledger.
    # The normalized occupation digest identifies site-ID order independently of the CSV encoding.
    initial_digest = hashlib.sha256(labels).hexdigest()
    native_hashes = {path.name: sha256(path) for path in native.iterdir()
                     if path.is_file() and path.name != "initial.u8"}
    native_hashes["initial.u8"] = initial_digest
    native_hashes["output/CalcData.csv"] = sha256(native / "output/CalcData.csv")
    effective_law = dict(model["law"])
    if "bond_scale" in effective_law:
        like_energy = -0.5 * effective_law["bond_scale"]
        effective_law["pair_matrix"] = [[like_energy if a == b else 0.0 for b in species] for a in species]
    effective_run = dict(run, variation=variation, system_id=options["SystemID"],
                         particle_tracking=particles, accepted_events=events, profile=mode, profile_seed=seed)
    resolved = dict(schema=1, units=units, species=species, lattice=lattice_info,
                    initial=dict(occupations=model["initial"]["occupations"], species_counts=populations,
                                 site_ordered_u8_sha256=initial_digest),
                    exchange=dict(neighbours=model["exchange"]["neighbours"], forward_vectors=vectors,
                                  degree=2*len(vectors), undirected_bonds=sites*len(vectors), allowed_mask=mask),
                    law=effective_law, run=effective_run, input_sha256=hashes,
                    observe=dict(scalar_at=schedule, frames_at=frames, restart_at=restarts,
                                 frame_on_unscheduled_close=editable and "frames_at" not in observe and bool(frames)),
                    invocation="editable_session" if editable else "batch",
                    native_input=dict(options=options, files_sha256=native_hashes))
    return dict(model=model, resolved_configuration=resolved, species=species, dimensions=dims,
                storage_dimensions=lattice_info["storage_dimensions"], topology=topology,
                site_count=sites, schedule=schedule, frame_targets=frames, restart_targets=restarts, method=method, variation=variation,
                system_id=METHODS[method], clock=clock, seed=run["seed"], input_sha256=hashes,
                initial_species_counts=populations, coordinate_convention=lattice_info["coordinate_convention"])
