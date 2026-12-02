# Your first BCC calculation

For the 1.0.0 source checkout, use the [portable first calculation](quickstart.md) and [build guide](reproducibility.md). Commands that name the private researcher ZIP describe the archived binary distribution.

Extract the Windows x64 candidate and open PowerShell in the folder containing `bin`, `examples` and `offline`. Choose a location where you can also create a sibling results folder. The case launcher and checkpoint wrappers need a 64-bit Python named `python` on PATH. Python 3.11 and later include the TOML reader. For Python 3.10, install `tomli` into that interpreter. Only the optional plot below needs Matplotlib.

## Validate and run

```powershell
$case = (Resolve-Path '.\examples\case_bcc_vacancy').Path
$worker = (Resolve-Path '.\bin\nanokmc.exe').Path
$out = Join-Path (Split-Path -Parent $PWD.Path) ('BCC results ' + [guid]::NewGuid().ToString('N'))
python --version
& $worker --worker-info
& $worker case $case --validate --output "$out\check"
if ($LASTEXITCODE) { throw 'BCC validation failed' }
& $worker case $case --output "$out\run"
if ($LASTEXITCODE) { throw 'BCC calculation failed' }
$run = Get-Content -Raw "$out\run\run.json" | ConvertFrom-Json
$run.outputs
Import-Csv (Join-Path "$out\run" $run.outputs.observations) | Select-Object -Last 1
```

The shipped input allows A-vacancy and B-vacancy exchanges on 210 primitive BCC sites. The ordinary 0.2.0-rc.1 worker selects the Generic Newman–Barkema variation and `regular_local_law` evaluator. Seed 7 gives 1,171 accepted exchanges in 21,000 original attempts. At both the requested and reached boundary of 100 MCS, the inventory is 101 A, 99 B and 10 vacancies. This is a fixed-seed tutorial result.

| Find | What to read |
|---|---|
| Outcome, inputs and configuration | Read `run.json` for status and result-relative output paths. Open its declared `resolved_configuration` for worker identity, input hashes, schedules and evaluator. Validation alone produces a `validated` receipt. |
| Scalar observations | Read the declared CSV. Each row gives requested and reached MCS, counts and applicable counters. With Newman–Barkema, a selected eligible proposal can still be rejected. |
| Saved occupations | The tutorial records 210 bytes per frame at 0, 1, 10 and 100 MCS. Frame ordinal 3 starts at byte 630. One byte gives the species at one fixed public site. |
| Optional products | Declare `observe.frames_at` for a separate frame schedule. Declare `observe.restart_at` for full exact-clock checkpoints. This tutorial records frames only alongside its scalar rows. Events and profiling also require explicit requests. |
| A failed calculation | Inspect `run.json` when the result directory exists and use the native console log when available. Invalid inputs produce a nonzero exit. Choose a fresh output path for the next attempt. |

## Read and export the saved frames

```powershell
python -B .\offline\nanokmc_results.py inspect "$out\run"
if ($LASTEXITCODE) { throw 'Result inspection failed' }
python -B .\offline\nanokmc_results.py export "$out\run" "$out\bcc.xyz" --bcc-display
if ($LASTEXITCODE) { throw 'Frame export failed' }
```

The tutorial declares primitive coordinates without a physical basis or length unit. The explicit BCC display option supplies a dimensionless, nonorthogonal embedding. Preserve the accompanying XYZ manifest with the file. Each row represents a lattice site, including sites occupied by V. The four frames show changes in occupation at these sites. [Select saved frames and species](../offline/RESULTS.md) · [Choose a viewer](stage12-viewers.md)

## Change a probability

In the original endpoint table, the symmetric B–V and V–B entries are both 0.25. Change both entries on a copy, using the same initial occupations, seed and worker.

```powershell
$variant = Join-Path $out 'higher BV probability'
Copy-Item -LiteralPath $case -Destination $variant -Recurse
$table = Join-Path $variant 'p.dat'
[IO.File]::WriteAllText($table, [IO.File]::ReadAllText($table).Replace('0.25','0.50'))
& $worker case $variant --output "$out\changed"
if ($LASTEXITCODE) { throw 'Modified BCC calculation failed' }
Import-Csv "$out\changed\observations.csv" | Select-Object -Last 1
```

The changed table gives 1,469 accepted exchanges at 100 MCS. Compare `input_sha256` in the two resolved descriptions to identify the changed file. The count measures the response to the supplied conditional exchange probabilities in this example.

## Run the installed Python interface

The installed Python API calls the same worker. In the same PowerShell session, pass the package and workspace locations to Python.

```powershell
$env:NANOKMC_EXAMPLE = $case
$env:NANOKMC_RESULTS = $out
$env:NANOKMC_BIN = (Split-Path -Parent $worker)
```

```python
from pathlib import Path
import os
import sys

binary = Path(os.environ["NANOKMC_BIN"])
sys.path.insert(0, str(binary / "nanokmc_io"))
from nanokmc_case_run import run_case, validate_case

case = Path(os.environ["NANOKMC_EXAMPLE"])
results = Path(os.environ["NANOKMC_RESULTS"])
validate_case(binary / "nanokmc.exe", case, results / "python-check")
receipt = run_case(binary / "nanokmc.exe", case, results / "python-run")
print(receipt["terminal_observation"]["accepted_exchanges"])
```

## Plot recorded observations

Use a separate analysis Python with Matplotlib installed. Qualification used Matplotlib 3.10.9 and NumPy 2.2.6. The script plots the recorded scalar points and prints the last saved frame's species inventory when frames are available.

```powershell
python -B .\offline\plot_observations.py "$out\run" "$out\bcc-observations.png"
if ($LASTEXITCODE) { throw 'Plotting failed' }
```

## Continue an exact state or start again from site occupations

The bundled example runs three short calculations and writes the comparison to a new directory. Run it from the package root.

```powershell
python -B .\examples\stage12_bcc_restart.py "$out\restart example"
if ($LASTEXITCODE) { throw 'Restart comparison failed' }
Get-Content -Raw "$out\restart example\comparison.json" | ConvertFrom-Json | Select-Object cut_mcs,fresh_seed,fresh_clock
```

**Exact continuation.** The copied BCC input enables particle tracking and requests checkpoints at 10, 50 and 100 exact MCS. At 10 MCS the example copies the declared `.zip`, `.attempt` and `.row` from the uninterrupted run into a fresh native folder with the same model, tables, seed and worker. The first native schedule row is the saved row. New targets follow it in both `output/CalcData.csv` and the scalar/frame/restart flags in `observations.dat`. The matching archive wrappers and `NANOKMC_CASE_NATIVE` point the new worker process to this folder. It resumes with ten original attempts remaining in its sampled wait. At 50 and 100 MCS the example compares public occupations, packed members, RNG, counters, pending wait, active-list order and the tracked site-to-particle map.

**Fresh initialization.** A separate copy reads the 100-MCS frame and writes its species bytes in public site order to `sites.csv`. It explicitly selects seed 29 and the mean clock. The first scalar has zero elapsed MCS, selected proposals and accepted exchanges. The example checks the resolved initial SHA-256, initial frame bytes and inventory against the saved frame.

An occupation frame, extended XYZ or packed mean-clock state supplies site labels only. Exact native continuation requires the compatible full checkpoint from a supported exact-clock Newman–Barkema batch run. The four comparison methods retain their native clock restrictions. A controller must preserve its own state and random stream when exact continuation involves controller logic. [Native checkpoint contract](native-observations.md) · [Case interface](case-interface.md) · [Exact attempted clock](exact-attempt-clock.md) · [Detailed profiling on the separate instrumented worker](profiling.md)
