# Output-feature example

This case uses `KMCActiveFilteredBinaryNN` and enables the following native output features in the legacy FCC interface.

```text
Benchmark ClusterDistribution AxialCompositionProfile CylindricalCompositionProfile SphericalCompositionProfile ProjectedCompositionXZ Rasmol OnefileRasmol BlenderSimple WriteCSV
```

From the extracted package root, follow the [native run-folder example](../../docs/input-output.md#running-a-native-folder-with-the-windows-package). It copies this case and prepares its archive wrappers before starting the worker.

Expected outputs include:

- `evaluation/Benchmark.csv`
- `evaluation/clusters_S0.csv`, `clusters_S1.csv`
- `evaluation/surfaceatoms_S*.csv` and `clusterbonds_S*.csv`
- `evaluation/AxialCompositionProfile/axis_X.csv`
- `evaluation/CylindricalCompositionProfile/axis_X.csv`
- `evaluation/SphericalCompositionProfile/profile.csv`
- `evaluation/ProjectedCompositionXZ/projection.csv`
- `evaluation/Rasmol/*.xyz` and `*.rsm`
- `evaluation/OnefileRasmol/*.xyz` and `*.rsm`
- `evaluation/BlenderSimple/*.xyz`
- `evaluation/CSV/*.csv`
- `output/bit/data.zip`

See `docs/output-features.md` for conventions and scope.


The example uses the X axis for both axial and cylindrical profiles:

```text
AxialCompositionProfileAxis="X";
CylindricalCompositionProfileAxis="X";
```

The profile outputs are tidy semicolon-delimited CSVs with headers and per-bin species fractions.

## Plot the generated outputs

After the native run finishes, stay in the same PowerShell session at the extracted package root. The run-folder example above sets `$run` to the completed copy. Install the optional plotting dependencies once with `python -m pip install -r docs/requirements-plotting.txt`. Create a new plot directory beside the run.

```powershell
$plots = "$run-plots"
New-Item -ItemType Directory -Path $plots -ErrorAction Stop | Out-Null
python -B .\docs\examples\plot_output_features.py "$run" --outdir "$plots"
if ($LASTEXITCODE) { throw 'Output-feature plotting failed' }
```

The helper writes six PNG files. The morphology figure shows the latest native `OnefileRasmol` XYZ checkpoint. See the [output guide](../../docs/output-features.md) for its site selection and the cluster histogram bins.
