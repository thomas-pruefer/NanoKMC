# Reading an existing NanoKMC result

The Stage12 offline reader uses the Python 3.10+ standard library. Run these commands from the extracted candidate directory in the same PowerShell session as the [first calculation](../docs/stage12-quickstart.md). That calculation saves its result under `$out\run`. Each export needs a new filename in an existing directory.

```powershell
$env:BCC_RESULT = Join-Path $out 'run'
python -B .\offline\nanokmc_results.py inspect "$env:BCC_RESULT"
python -B .\offline\nanokmc_results.py scalars "$env:BCC_RESULT"
python -B .\offline\nanokmc_results.py frames "$env:BCC_RESULT"
python -B .\offline\nanokmc_results.py export "$env:BCC_RESULT" "$out\bcc-all.xyz" --bcc-display
python -B .\offline\nanokmc_results.py export "$env:BCC_RESULT" "$out\bcc-two.xyz" --bcc-display --frames 0 3 --species A V
python -B .\offline\nanokmc_results.py export "$env:BCC_RESULT" "$out\bcc-final.xyz" --bcc-display --target 100
```

`inspect` returns the receipt, original input fingerprints, resolved selection, worker identity, seed, model, clock and product index. Paths in the index resolve relative to the result directory. A missing declared file is flagged as missing. An unrequested product is absent. Known model/worker restrictions are marked unsupported. Exact restart entries preserve their target/file groups in the original output index. Events and profiling tables are indexed as files. The [case interface](../docs/case-interface.md) explains their fields.

## FCC frame counts

For a completed public FCC result with full occupation frames, run the following from the directory containing `offline`. The destination directory must exist. Choose a fresh output file outside all source case and result directories.

```powershell
python -B .\offline\fcc_frame_counts.py ".\fcc-result" ".\fcc-counts.json"
```

The tool uses the shared result reader and the 12 distinct periodic nearest neighbours of each fixed FCC site. It needs at least two conventional cells in every direction. The graph includes all sites and contacts, including an explicitly named vacancy and contacts across frozen or exchange-ineligible sites. Each frame contains one row per declared species code and label, including absent species.

| Field | Counting rule |
|---|---|
| `internal_bonds` | Each unordered like-species nearest-neighbour pair contributes one to its species. The legacy native directed-incidence unit counts the pair twice. |
| `clustered_sites` | Sites with at least one like neighbour, the historical predicate behind `surfaceatoms`. Interior sites qualify. |
| `interface_sites` | Sites with at least one unlike neighbour, counted once each. An isolated site qualifies. |
| `isolated_sites` | Sites with zero like neighbours. Together with clustered sites these exhaust the species inventory. |
| `unlike_edges` | Each unordered unlike-species pair contributes once to the frame total. Adding all species’ internal bonds gives six times the site count. |

The JSON metric version is `fcc_frame_counts_v1`. It records source and occupation SHA-256 digests, the worker identity, integer half-grid dimensions, frame ordinal and byte offset, requested and reached MCS, and actual attempts as supplied by the reader. An unknown value remains null. The tool processes stored occupations, independently of display basis, and requires a complete schema-1 result. Scalar-only results and partial XYZ exports cannot supply the missing contacts. The counts measure discrete sites and bonds. A physical surface area requires a separate definition.

## Python

```python
from pathlib import Path
import os
import sys

sys.path.insert(0, str(Path("offline").resolve()))
from nanokmc_results import RunResult

run = RunResult(os.environ["BCC_RESULT"])
rows = run.scalars()
last = run.frames[-1]
codes = run.occupations(last.ordinal)
print(run.metadata["method"], run.metadata["evaluator"], run.metadata["clock"])
print(rows[-1]["actual_mcs"], rows[-1]["actual_attempts"], rows[-1]["accepted_exchanges"])
print(dict(zip(run.species, (codes.count(i) for i in range(len(run.species))))))
for site, (position, code) in enumerate(zip(run.geometry("bcc-display").positions(), codes)):
    if site == 0:
        print(site, position, run.species[code])
        break
```

`scalars()` returns the CSV column names, typed schema-1 numbers, original observation phases and `None` for blank fields. `selected_proposals` counts structurally eligible selections on Newman–Barkema. `actual_attempts` counts original trials where the worker records them. `accepted_exchanges` counts committed exchanges. Each method retains its own native clock and available fields.

## Frame order and time

The public format is one byte per lattice site per saved frame in stable zero-based site order. An ordinal identifies a saved state. A site ID identifies one lattice location in all frames. Occupants can change sites or be edited. Use the model legend for species semantics. For the supplied BCC vacancy case, the case identifies V as its vacancy. The reader gives no special meaning to V in other cases.

| Field | Meaning |
|---|---|
| `ordinal`, `offset` | Zero-based index in the stored series and byte offset in the declared frame file |
| `target_mcs` | Scheduled frame boundary associated with this time, when present. Used for target lookup |
| `requested_target_mcs` | Requested target of this snapshot. A controller-close snapshot has a null request |
| `reached_mcs` | Observed boundary from the scalar row with a matching byte offset, or the exact attempted-clock boundary |
| `actual_attempts` | Recorded original attempts, or exact batch target times the site count under the exact-clock contract |

On the mean clock, a frame-only target has unknown reached MCS. The manifest returns null and the XYZ comment omits that attribute. In the Stage12 FCC test, OVITO 3.17.2 supplied a numeric 0.0 for this missing frame attribute. Use the manifest's explicit null for that frame. A shared scalar/frame target returns its measured crossing. The values are in native MCS. Exchange trajectories, tracer displacements and physical seconds require information beyond these saved site occupations.

The reader supports complete schema-1 batch outputs and closed exact-clock editable sessions (completed or stopped). A validated or failed receipt is inspectable. Its data accessors report the recorded status. An unclosed directory without a final receipt is incomplete. For stopped sessions, frame attempts are authoritative. After an edit followed by close at a scheduled boundary, two frames can share both target and actual attempt. Inspect the list and select an ordinal to choose the pre-edit or post-edit state. `frame_at(target, actual_attempts=None)` refuses an ambiguous match. A close between scheduled targets has a null target and an exact reached MCS.

## Geometry and display

The public `site_coordinates` convention from the Stage11 case adapter is reproduced in one isolated offline geometry iterator. This avoids importing the case compiler, its TOML dependencies or the worker. The ordinary and instrumented adapters remain private to their original bundles.

| Mapping | Position of public site (x,y,z) |
|---|---|
| Default physical | x b1 + y b2 + z b3, using the three declared basis rows and declared length unit |
| `--index-space` | (x,y,z) in explicitly dimensionless index coordinates |
| `--bcc-display` | Dimensionless primitive BCC embedding with b1=(-½,½,½), b2=(½,-½,½), b3=(½,½,-½) |
| `--display-map FILE` | User-specified display basis and unit, recorded in the manifest |

A display-map JSON example is `{"basis":[[1,0,0],[0.25,1,0],[0,0,1]],"unit":"display_unit"}`. This makes the display choice explicit. A reader cannot recover a physical length or determine shear from graph connectivity. Missing basis or unit data require a display choice.

All public coordinates begin at zero, with z varying fastest. FCC uses even parity and twice the conventional-cell repeats on each axis. SC, primitive BCC and custom use primitive repeats. The three periodic cell vectors equal the corresponding public extent times each basis row. Views share this order and the original origin. The BCC display uses a conventional cube of unit side and retains its nonorthogonal primitive cell.

## Extended XYZ and its companion manifest

`export` streams one saved frame at a time. The default includes every recorded frame and every lattice site. For a named selection, specify original labels as separate arguments. Quote labels containing spaces. Original site IDs survive selection. The order of an explicit ordinal list is the exported frame order. The sidecar filename appends `.json` to the full XYZ filename. Keep both files together.

| XYZ field | Meaning and recovery |
|---|---|
| `Lattice`, `pbc`, `pos` | Three consecutive cell vectors and periodic flags. Positions retain 17 significant digits. The first lattice site is the origin |
| `site_id` | Stable original lattice-site number. A consumer can rename or sort this property |
| `species_code` | Original numeric species code. Use this field and the manifest legend to recover the original string |
| `species` | Portable display token. If all labels are simple ASCII names beginning with a letter and continuing with letters, digits or underscores, they appear verbatim. Otherwise every token becomes Type0, Type1, etc. The manifest keeps the original labels unchanged |
| `ordinal`, time fields, `clock`, `length_unit` | Frame identity, native clock and display units. Missing values are omitted from the comment and explicitly null in JSON. A nonprintable unit uses the header token see_manifest. Quoted printable unit names escape quotes and backslashes |
| Manifest | Source receipt/XYZ/frame hashes, geometry and origin, worker, seed, method, source input hashes, selection, original legend, full populations and exported count per frame |

Viewers may auto-assign element colors or reorder their type-number table. Use the original model-code property and an explicit color map for scientific comparisons. Each XYZ describes periodic fixed sites with changing labels and declares no bonds. Native public frames and raw scalar rows remain the scientific sources for these conversions.

All products must stay inside their declared result directory. An export refuses occupied destinations, case/result directories, missing frames, invalid species codes, inconsistent dimensions, unsupported schemas, invalid scalar offsets and truncated/extra frame bytes. A complete-looking XYZ appears only when its data and accompanying manifest have been written successfully. The source receipt does not supply a cryptographic signature for every occupation. Verifying arbitrary changes that happen to preserve the index, valid codes and inventory requires an independent trusted source hash.
