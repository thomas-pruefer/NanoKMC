# Run a case with the installed worker

The small BCC example has 101 A atoms, 99 B atoms and ten vacancies on 210 sites. Its manifest permits A–vacancy and B–vacancy exchanges with different probabilities. The exact clock reaches 21,000 original trial opportunities at 100 MCS. This example uses the ordinary worker.

## Select the installation and input

Start in the repository root after following the [source build and install instructions](reproducibility.md#normal-software-build). Keep the compiler runtime on PATH and the installed helpers beside the executable. Use Python 3.11+ or Python 3.10 with `tomli`.

```powershell
$bin = (Resolve-Path '../nanokmc-install/bin').Path
$examples = (Resolve-Path './source/examples').Path
$py = (Get-Command python -CommandType Application | Select-Object -First 1).Source
& $py --version
$worker = Join-Path $bin 'nanokmc.exe'
$case = Join-Path $examples 'case_bcc_vacancy'
$out = Join-Path $PWD ('results/bcc-' + [guid]::NewGuid().ToString('N'))
& $worker --worker-info
& $worker case $case --validate --output "$out/check"
if ($LASTEXITCODE) { throw 'Case validation failed' }
& $worker case $case --output "$out/run"
if ($LASTEXITCODE) { throw 'Case execution failed' }
(Get-Content -Raw "$out/run/resolved.json" | ConvertFrom-Json).selection
(Get-Content -Raw "$out/run/run.json" | ConvertFrom-Json).outputs
Import-Csv "$out/run/observations.csv" | Select-Object -Last 1
```

Validation prepares the case and initializes the selected native model, including its evaluator and input tables. A full run writes observations on the declared schedule. Keep each result directory outside the input case. Inside a run, paths in `outputs` are relative to that result directory. If a setup fails after the result directory is created, inspect `run.json` and any native log.

## Change a model parameter

Copy the case into the fresh work folder and change both directions of the B–vacancy conditional probability from 0.25 to 0.50. The species order A, B, V fixes the row and column order in this endpoint table. Temperature independence is declared in this example.

```powershell
$variant = Join-Path $out 'bcc-modified-input'
Copy-Item -LiteralPath $case -Destination $variant -Recurse
$p = Join-Path $variant 'p.dat'
(Get-Content -Raw -LiteralPath $p).Replace('0.25','0.50') | Set-Content -LiteralPath $p -Encoding ascii
& $worker case $variant --validate --output "$out/changed-check"
if ($LASTEXITCODE) { throw 'Modified case validation failed' }
& $worker case $variant --output "$out/changed-run"
```

Compare the probability-file and worker hashes in the two resolved descriptions. The input hash changes and the executable hash stays the same. To select another supported lattice or law, start with an appropriate case and supply matching occupations and table dimensions. [Available cases](../examples/README.md) · [Input domains](case-interface.md)

## Run from Python

In the same PowerShell session expose the selected installation to the example, then invoke Python. Import the helpers matching the selected executable.

```powershell
$env:NANOKMC_BIN = $bin
$env:NANOKMC_EXAMPLE = $case
$env:NANOKMC_RESULTS = $out
```

```python
import json
import os
import sys
from pathlib import Path

binary_dir = Path(os.environ["NANOKMC_BIN"])
sys.path.insert(0, str(binary_dir / "nanokmc_io"))
from nanokmc_case_run import run_case, validate_case

worker = binary_dir / ("nanokmc.exe" if os.name == "nt" else "nanokmc")
case = Path(os.environ["NANOKMC_EXAMPLE"])
results = Path(os.environ["NANOKMC_RESULTS"])
validate_case(worker, case, results / "python-check")
run_case(worker, case, results / "python-run")
receipt = json.loads((results / "python-run/run.json").read_text(encoding="utf-8"))
print(receipt["outputs"])
```

Use a separate result path when repeating either command. An exact-clock controller can also open a case with `CaseSession`, advance in integer original attempts and edit selected sites at declared boundaries. [Editable session example](case-interface.md#coupling-a-controller)

## Build options

See the [source build guide](reproducibility.md) for the normal and frozen compiler policies. The [profiling build](../../docs/replay-workers.md) uses the same source with `NANOKMC_COMPONENT_PROFILE=ON`.
