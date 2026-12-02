# Running a case

For a batch calculation supply a `case.toml` file (or its directory), the assets it references and a fresh result directory outside the input. The installed executable dispatches to its adjacent `nanokmc_io` adapter. The Python API uses the same reader, staging rules and native model factory. The ordinary executable is the production worker. Enable a profiling mode only on a compatible worker selected explicitly by path. [Working CLI and Python commands](quickstart.md) · [Profiling](profiling.md)

## What to put in the manifest

For a small multispecies example, from the extracted package root in PowerShell run `.\bin\nanokmc.exe case .\examples\case_bcc_vacancy --output results/bcc`. Its 210-site periodic BCC lattice has 101 A atoms, 99 B atoms and ten vacancies. A and B can each exchange with a vacancy, with conditional probabilities 1 and 0.25 respectively. A–B exchanges are structurally forbidden. The nine-entry table indexes just the two endpoints. The run writes four observations and ends after exactly 21,000 original trial opportunities. This is an interface example with prescribed dimensionless probabilities. [BCC vacancy manifest](../examples/case_bcc_vacancy/case.toml)

| Field | Meaning in schema 1 |
|---|---|
| `species`, `units` | Species codes follow list order from zero. Set `units.energy` and give `run.kBT` in that unit. An optional `units.length` and three nonsingular `lattice.basis` vectors describe physical displacements per coordinate step for analysis. On FCC a coordinate step is a half-conventional-cell step. |
| `lattice` | Choose `preset="fcc"` with `conventional_cells=[nx,ny,nz]`, or `sc`, `bcc`, `custom` with `primitive_cells`. Use `boundary="periodic"`. A custom graph supplies forward integer translations in `vectors`; the corresponding reverse edges are implicit. BCC uses its primitive axes. |
| `initial.occupations` | Case-relative UTF-8 CSV containing `site_id` or integer columns `x,y,z`, plus numeric `species` or species `label`. If both representations appear they must agree. Supply every site exactly once, in any row order. A fraction of A is the fraction of all sites assigned label A. Represent an empty physical site by declaring and placing a vacancy label, with its own allowed exchanges. Site IDs enumerate x, then y, then z (z varies fastest). FCC includes only even-parity coordinates. |
| `exchange` | Use `neighbours="first"` for the preset graph or declared custom vectors. Set `allowed="all_unlike"`, or list permitted unordered species pairs such as `[["A","V"],["B","V"]]`. Extra energy shells never add exchange edges. |
| `run` | `method="newman_barkema"` accepts `variation="auto"` (default), `"generic"`, or `"binary_nn"`. Generic admits 2–16 species and BinaryNN requires two. `clock="mean_mcs"` applies the method's mean time increment. On the structurally filtered routes, `"exact_mcs"` counts original trials using a geometric wait to the next eligible proposal. Supply an integer `until`, an unsigned integer `seed` and positive `kBT`. Optional `replica` identifies the run. |
| Reference methods | `classical`, `partial_filter`, `rate_category` and `exact_class` use their existing native algorithms and share the case command and output schema. Their current case inputs are binary power-of-two FCC boxes, unrestricted exchange, the benchmark symmetric like-bond law and their native mean-MCS conventions. |
| `observe` | `at=[...]` supplies strictly increasing integer MCS targets. Alternatively `every=k` sets a regular interval. Initial and terminal scalar rows are always included. Set `fields=["occupations"]` to take a frame with each scalar row. `frames_at=[...]` overrides that shorthand with an independent frame schedule. `restart_at=[...]` requests exact-clock Newman-Barkema restart checkpoints. Both lists use explicit increasing integer targets within the horizon. |

### Choosing a manageable observation schedule

Case preparation materializes the requested MCS coordinates in memory, including
when you use `--validate` on a case. For horizon `H = run.until` and interval
`k = observe.every`, the scalar schedule contains `1 + ceil(H/k)` coordinates.
The extra terminal target is included when the interval does not divide the horizon.
For example, `until=10` and `every=4` writes scalar targets 0, 4, 8 and 10.

Batch staging sorts the union of scalar, frame and restart coordinates and writes
one native schedule row per distinct target, with separate flags for the products
requested there. The target lists and membership sets occupy memory proportional
to the number of requested coordinates. A large horizon with a few explicit
`at` values can be practical while `until=4294967295` and `every=1` would request
4,294,967,296 scalar targets before evolution starts. Choose an interval or an
explicit list that fits the available memory and output space. Frames also store
one occupation byte per site per frame in the public trajectory.

### Energy and probability

Use exactly one local law. Each data reference resolves inside the case folder. A zero probability rejects an already selected eligible proposal. Excluding a pair from the structural mask removes it from the selection population. The table author supplies any intended detailed-balance or thermodynamic justification.

- `kind="physical"` takes a symmetric `pair_matrix` or `bond_scale` (`Ea`, with like pairs at `-Ea/2` and unlike pairs at zero). Physical extensions for Newman–Barkema include `shells` (additive forward displacements and pair matrices), `edge_overrides` (replacements on named physical edges) and `site_energies`. Site and edge override rows use public site coordinates. [Regular inputs](regular-local-exchange.md)
- `kind="delta_h"` takes signed final-minus-initial energy changes in the given energy unit. Use `values="FILE"` and `layout`. Metropolis conversion uses the run temperature.
- `kind="probability"` takes the complete probability conditional on selecting an eligible bond. Declare `applies_at_kBT` equal to the run value or `temperature_independent=true`. A physical or regular signed-energy law can also use supported local `mobility` data with its `stencil`. A complete probability already includes any mobility factor.

| Table layout | Public values file |
|---|---|
| `fcc_binary_counts_v1` | 15 signed-count entries, or the supported union-count form. The result records the resolved count layout. [Count ordering](fcc-exchange-inputs.md) |
| `fcc_species_counts_v1` | FCC signed-count records for 3–5 species. [Record format](fcc-count-exchange-probabilities.md) |
| `fcc_binary_positions14_v1`, `fcc_binary_positions18_v1` | A flat file of values in the specified native bit order. The manifest supplies the width. Omit the native width header in this public format. An 18-position law reads all 262,144 supplied values and uses the positional key during evolution. [Slot ordering](positional-exchange-input.md) |
| `regular_positions_v1` | Supply `stencil="FILE"` and values in the order of the canonical endpoint labels followed by ordered spectators. For S species and K spectators, supply S^(2+K) entries. [Stencil and mobility file formats](regular-local-exchange.md) |

For example, an explicit probability array for the supplied phase-separation case uses this replacement for its `law` line:

```toml
law = { kind = "probability", layout = "fcc_binary_positions18_v1", values = "p18.dat", applies_at_kBT = 0.5 }
```

## What a run returns

- **`resolved.json`** records the normalized description, input hashes, initial labels in site order by hash and counts, active schedules, the native `selection`, and the `worker` and `tools` identities. Use a successful `--validate` run to obtain it with the chosen worker before advancing.
- **`run.json`** gives the operation's status, its output paths and, after a completed run, the terminal observation. Read `run.json["outputs"]` relative to the result directory. The `resolved_configuration` and `native_directory` entries locate the model and staging files. A simulation also reports `observations`, with `frames`, `events`, `restarts` and `profile` as applicable. For ordinary runs, `evolution_seconds` is the native evolution timer. `process_seconds` includes the complete native process, including its checkpoint I/O. `prepare_seconds`, `export_seconds` and `end_to_end_seconds` describe the case reader and writer. The latter ends immediately before writing the receipt. The receipt also reports `advance_seconds` spent inside the advancement loop during this worker invocation. The evolution roll-up also includes in-memory frame materialization and synchronization for a requested packed checkpoint. Native initialization, scalar and raw frame I/O, packed checkpoint serialization and Python conversion are outside the advance-only timer. The full external adapter wall time includes the entire invocation.
- **`observations.csv`** gives the requested and actual time, cumulative counts and inventories. For Newman–Barkema, selected eligible proposals, accepted exchanges, eligible edges and unlike edges have separate columns. Exact-clock rows include original attempted trials. The mean clock can cross an observation target slightly.
- **`occupations.u8`**, when requested, is a concatenation of one-byte species codes in site-ID order. Read `site_count` bytes for one frame. In a batch run the frame for `run.json["frames"]["targets_mcs"][i]` starts at byte `i * site_count`. Scalar rows coinciding with frames carry `frame_offset_bytes`. Other rows have an empty offset if a frame series exists. The `native` directory contains the staged input and diagnostic scalar rows. Exact restart files appear only at declared restart targets.

The ordinary command keeps the input case immutable. It diagnoses invalid model/method combinations and records failure in its newly created result directory. Use a fresh output name for a rerun.

The `initial.site_ordered_u8_sha256` in `resolved.json` fingerprints the exact initial occupation bytes ordered by public site ID. `input_sha256` fingerprints the manifest and referenced files. `native_input.files_sha256` records the generated native inputs before the worker updates any schedule records. `exchange.forward_vectors`, `allowed_mask`, `degree` and `undirected_bonds` describe the effective graph and permissions. `observe` records each resolved schedule. `worker.sha256` identifies the executable, `worker.profiling` states its compiled capability and `tools` maps companion filenames to hashes. The selector and output schemas are shared by the installed executable and Python API.

## Independent outputs and tracking

For an exact-clock batch through 30 MCS, this schedule records scalar rows at 0, 10, 20 and 30, two frames, and a restart at 12. The engine advances the same initialized model across all targets. A frame contains one occupation byte per site. Scalar-only runs stage the initial labels as `native/initial.u8` and do not serialize any packed checkpoints.

```toml
observe = { every = 10, frames_at = [7, 20], restart_at = [12] }
```

Newman-Barkema cases accept independent booleans `run.particle_tracking` and `run.accepted_events`, both false by default.

- **Particle identities.** Each initial site gives its occupant its initial particle ID. On acceptance the two IDs exchange sites. Requested exact checkpoints include the site-to-particle permutation in the version-1 `.attempt` sidecar. On the qualified Windows x64 format, read four newline-terminated ASCII lines (version, identity/counts, counters/time and engine). The fourth and fifth integers on the second line give the active-key and particle counts. Skip four bytes per active key, then read one little-endian unsigned 32-bit particle ID per tracked site in site order. Identity tracking requires a convention for insertion or replacement before it can support controller edits.
- **Accepted events.** The native sink streams `accepted_events.csv` in commit order with one row per accepted exchange. `sequence` starts at 1 per invocation and breaks ties in the MCS column. `first_site`, `second_site` use public site IDs. The `first_before`, `second_before`, `first_after`, `second_after` columns hold zero-based species codes. `attempt` is the absolute original opportunity on the exact clock and empty on the mean clock. `mcs` is the reached clock coordinate. Event recording can be enabled independently of occupation frames and particle IDs. Controller edits, rejections and proposals that never reach acceptance produce no accepted-exchange records. A sampled proposal trace would require a separately specified format.

### Restarting a declared checkpoint

Each entry of `run.json["restarts"]` identifies a completed target and its files. At target 12, `native/output/bit/00000012.zip` carries the packed occupation and geometry, `00000012.attempt` carries version-1 exact continuation data, and `00000012.row` is the completed native schedule row. To resume, use an empty working directory with the same `nanokmc.in` and the geometry, model and law input files it references. Create `output/bit` there and copy the three checkpoint files. Write the saved row as the first line of `output/CalcData.csv`. Append fresh rows using the original field count with the new target in the first column and zero payload fields. Write `observations.dat` with the same increasing targets and four space-separated integer columns: target, scalar flag, frame flag and restart flag. Its first target is 12. Launch that directory using the [native archive environment](input-output.md#running-a-native-folder-with-the-windows-package) and the same seed, model, clock and particle tracking option. The native driver restores the engine, pending wait, active-key order, counters and any particle identities. Reuse of a packed mean-clock occupation starts a newly seeded trajectory. Legacy native schedules and paired version-1 exact artifacts remain readable by the native command.

## Coupling a controller

For a Newman–Barkema case on `exact_mcs`, import `CaseSession` from `nanokmc_case_session` (in the selected installation’s `bin/nanokmc_io`). The controller works in absolute integer attempts. At each of the manifest's MCS boundaries it receives the state after attempts through that target and before subsequent controller edits.

```python
from nanokmc_case_session import CaseSession

with CaseSession(executable, case_dir, new_result_dir,
                 controller={"name": "reservoir", "seed": 31}) as run:
    run.advance_to(7)
    original = run.read([0, 1])
    run.apply([(0, 1)])  # set site 0 to species code 1
    run.advance_to(run.stats()["sites"])  # one complete MCS
```

Set `until` to at least one MCS for this example. The controller owns its RNG and schedule. Invalid edit batches are atomic. A final edit at the same attempt index as a scheduled observation produces a separate terminal observation. Closing before the requested horizon records `stopped`. The editable session supports independent scalar and frame targets and optional accepted events. Its frame metadata lists the exact `actual_attempts` for each stored frame. With the original `fields=["occupations"]` shorthand, a terminal controller observation includes a frame. An explicit `frames_at` list limits frames to its targets, including a second frame after a valid nonempty edit followed by close at that target. Native restart checkpoints and particle identity tracking require a batch run. Saving a controller's private state or RNG remains the controller's responsibility.
