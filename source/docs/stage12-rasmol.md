# Inspect a saved state in RasMol

Use a prepared single-model view when two species must stay aligned. Each XYZ row represents the same fixed site at every saved frame. The viewer script colors that site with its recorded occupancy. RasMol and the view helper are optional and run after the calculation.

From the extracted package, use the BCC result produced by the quickstart. Choose a new view name for each run. This example assigns gray to the vacancy V declared by this specific model. The primitive BCC display basis and scale are dimensionless.

```powershell
python -B .\offline\rasmol_view.py "$out/run" "$out/BCC view" --ordinal 3 --geometry bcc-display --color A=E64432 --color B=2369CA --color V=888888
if ($LASTEXITCODE) { throw 'RasMol view preparation failed' }
$raswin = 'C:\Program Files (x86)\RasWin\raswin.exe'
$shortScratch = Read-Host 'Path to an existing short writable scratch directory'
if ([string]::IsNullOrWhiteSpace($shortScratch) -or !(Test-Path -LiteralPath $shortScratch -PathType Container)) {
    throw 'Select an existing directory for the temporary RasMol profile.'
}
python -B .\offline\open_rasmol.py "$out/BCC view" --app $raswin --profile-parent $shortScratch
if ($LASTEXITCODE) { throw 'RasMol launch failed' }
```

Enter a short path outside case and result directories. The launcher creates a private temporary profile there and reports an error if it cannot write. The tested RasWin installation crashed with long profile paths. Set `$raswin` to the actual application location on your machine. A welcome dialog titled **About RasMol** can appear at startup. Close it with **OK**. Closing the viewer ends the launcher. Keep the script, XYZ and legend together. The launcher runs `raswin.exe -noconnect -script view.rsm` from the view directory with a short child-process PATH, so the script can load its relative XYZ filename even when the directory contains spaces.

For a second saved state, change the ordinal and view directory. `rasmol_view.py` requires a color for each original label, includes every site and refuses existing destinations. Use the default physical geometry for a case with a declared basis and length unit. Choose `--geometry index-space` explicitly to inspect raw lattice indices. A unit of `model_length` retains that name. RasMol uses its own numeric display coordinates. The view uses scale 1, the original zero origin, the startup viewing orientation and a common sphere radius of 55 RasMol units (0.22 XYZ coordinate units). The `--radius` option changes only that display radius.

The four-column XYZ uses C as a placeholder. All scientific labels and colors are defined by the legend and script. The script addresses the zero-based XYZ row serial, equal to the public site ID because it includes the full frame in recorded order. Distances, chemistry, trajectories and actual elapsed seconds cannot be inferred from those display tokens. The `-noconnect` option suppresses automatic bond creation and the script disables wireframes. RasMol's XYZ does not store the periodic cell or unit. `legend.json` preserves cell, origin, PBC, unit, selection, frame ordinal and requested/reached MCS, including an unavailable reached time.

### What was verified

Windows RasWin 2.7.5.2 opened two saved public FCC frames through the script in separate directories with spaces. The real application's exported scene retained all 256 site centers and the RGB assigned at each center in both states, including 58 sites with changed occupancy. Its coordinate readback and camera also matched across frames. The validation checked the script engine's exported scene; interactive mouse controls and screenshot appearance were outside that check.

In a later Windows check, the installed application exported all 210 BCC sites using a short view directory and a short test profile containing the matching RasWin executable, help and initialization files. A separate scripted launch with an empty short profile exited with an access violation. The interactive launcher also reached the unattended test timeout. A short path alone does not guarantee startup on this installation.

### Legacy native FCC products

These products use integer FCC half-grid x/y/z in a periodic box. The coordinate CSV and XYZ files omit the physical length and cell declaration. They use native traversal order, which can change across states. Match by coordinate and keep the original species dictionary. Here `f` is the number of same-species nearest neighbors (0–12).

| Product | Selection and field meaning | Evidence and limitation |
|---|---|---|
| Native coordinate CSV | Enabled species in native order. Semicolon-separated x, y, z, numeric species, trailing delimiter. | Source-checked and parsed. 2,048 rows with both labels enabled, 424 at the initial boundary with only A enabled. |
| Separate RasMol XYZ + RSM | One file per species, selected rows `name x y z 0`. RSM loads each enabled file, applies its configured RGB, radius and a −90° z rotation. | Source-checked, parsed and executed. The disabled B file declared 1,624 sites and wrote zero rows. An enabled unused species declared zero and wrote zero. Do not load disabled files. The real application exported only the current 1,624 blue points from the native two-load scene; simultaneous alignment through that script remains unverified. |
| OnefileRasmol | Enabled sites with `1 ≤ f ≤ 11`; first token is species name. Fifth field is numeric species when multiple labels are enabled, otherwise `13-f`. | Source-checked and parsed. Native example gives 1,192 rows at 100 MCS. RasMol's XYZ reader treats a fifth numeric token as charge and scales it into a temperature field. It reads the first token as an atom type and assigns zero-based serials by row. Never use the fifth column as an implicit palette. |
| BlenderSimple | Enabled sites with `f ≤ 11`; first token is always Si. Fifth field is numeric species when multiple labels are enabled, otherwise `12-f`. | Source-checked and parsed. 1,944 / 1,652 / 1,196 points at 0 / 10 / 100 MCS. The inspected Atomic Blender XYZ reader groups by first token and ignores the fifth. These subsets cannot represent all-site fixed-row occupancy. |
| Benchmark, cluster statistics and profiles | Benchmark contains counters/populations, cluster tables bin connected sites, axial/cylindrical/spherical profiles aggregate by position, and XZ projection integrates over y. Profile coordinate units and denominators vary by product. | Source/manual-checked, with fresh native files indexed. These are aggregate observations; individual fixed-site colors require the public occupations or a suitable coordinate export. |

Counts above refer to `examples/output_features` and its fixed seed. The accepted Stage11 worker reproduced the original Stage06 all-enabled writer counts. The disabled and unused species tests used separate initial-boundary copies. See the [native output manual](output-features.md) for independent native products and [the first-run workflow](quickstart.md) for the public result.

RasMol credits include Roger Sayle and Herbert J. Bernstein. The 2.7.5.2 application ships its own GPL and RasMol license notices. The candidate distributes the NanoKMC view recipe. Obtain RasMol separately. [RasMol downloads](https://sourceforge.net/projects/openrasmol/files/RasMol/) · [XYZ reader source inspected in the original review](https://github.com/rasmol/rasmol/blob/edecc41ab65d95d7df92a79068ada695b733c731/src/infile.c#L1404-L1485)
