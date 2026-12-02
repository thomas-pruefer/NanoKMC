# Display saved site occupations

Each frame records the model label occupying each fixed lattice site. Ordinals start at zero. A display frame has no duration in seconds. Site IDs persist when an exchange changes the label at a site. The public occupation series alone cannot identify individual particles.

## Blender

Use background Blender with a completed run that contains occupation frames. The script uses Blender's bundled Python and the adjacent NanoKMC result reader. Continue in the PowerShell session from the BCC quickstart, with the extracted candidate as the current directory and the results in `$out\run`. Each invocation needs a fresh destination.

```powershell
$blender = 'C:\Program Files\Blender Foundation\Blender 5.2\blender.exe'
& $blender --background --factory-startup --disable-autoexec --threads 4 --python-exit-code 1 --python .\offline\blender_occupancy.py -- "$out\run" "$out\bcc-display" --frames 0 1 2 --bcc-display
```

The BCC example records primitive coordinates and omits a metric. The explicit `--bcc-display` option uses dimensionless vectors (−½, ½, ½), (½, −½, ½), (½, ½, −½). For a run declaring a metric and a length unit, omit this option. For explicit integer index coordinates use `--index-space`. All three modes retain the declared periodic spans.

Open `occupancies.blend` and step the timeline one frame at a time. The numbered PNGs provide the same occupancy sequence as still images. Linked sphere geometry represents all sites, including the model's vacancy sites. Only visibility switches between species materials. No bond inference is enabled. The default palette follows the run's species-code order. Supply `--palette palette.json` for an explicit label-to-linear-RGB dictionary with values between zero and one for every label.

The output `receipt.json` records each ordinal, native clock, target/reached MCS, units, cell, origin, fixed world positions, model-label palette, rendered image hashes and the source run hash. The camera uses orthographic projection and the cell wireframe uses the basis spanning vectors. A missing reached MCS appears as JSON null.

Blender 5.2.1 LTS on Windows x64 rendered the three-frame FCC qualification sequence without an extension. Reopening the saved scene verified all 256 site positions and their material codes in each frame. The occupancy changed at 81 sites across the sequence.

## OVITO

The extended-XYZ file and its adjacent `.xyz.json` sidecar are the scientific interchange inputs. The sidecar supplies the original model-label legend, numerical codes, clock semantics, source identity, selection and null times. The supplied helper uses OVITO's Python XYZ reader with automatic column mapping and sorting disabled. It checks site IDs, numerical codes, type names, the periodic cell, counts and time attributes. Its JSON receipt records the recovered fields. A qualification fixture can supply `--oracle` to check every site and position.

From the same extracted candidate and BCC quickstart session, point `$ovitoPython` at the Python executable of your separate OVITO environment. The first command prints its import version. The second imports all saved BCC frames and renders the last one, including every vacancy. It needs fresh PNG and receipt names. The Stage12 test used OVITO 3.17.2 with CPython 3.14.4 on Windows x64.

```powershell
& $ovitoPython -B -c "import ovito; print(ovito.version_string)"
& $ovitoPython -B .\offline\ovito_occupancy.py "$out\bcc.xyz" --receipt "$out\bcc-ovito.json" --image "$out\bcc-ovito.png"
```

Real imports mapped `species` to Particle Type and `pos` to Position. OVITO retained `site_id` and `species_code` as independent numerical properties. In the FCC fixture OVITO assigned B type ID 1 and A type ID 2. Their original model codes were 1 and 0, respectively. The helper sets display colors directly from model codes and preserves vacancy sites. The optional image uses OVITO's CPU Tachyon renderer with orthographic projection, the recorded cell and no inferred bonds. The receipt records the palette, sphere radius and camera. Length units and the meaning of model labels come from NanoKMC.

For the FCC frame saved at requested 1 mean MCS, NanoKMC did not record a reached time. OVITO 3.17.2 returned `reached_mcs=0.0` for that frame although its XYZ header omitted the attribute. The helper records the raw OVITO value and resolves the reached time to the authoritative sidecar null. Across 13 FCC, SC, primitive BCC and custom skew frames the checks recovered 2,868 site positions and occupations, with maximum position error zero. Two images were rendered through the Python API. A desktop GUI session was not required for these routes.

## Historical BlenderSimple

The native FCC BlenderSimple writer emits a selected environment-dependent subset and uses Si as the first token. The original Atomic Blender PDB/XYZ 1.9.1 import routine ran in Blender 5.2.1 LTS with unit coordinate scale and no centering. The 100-MCS Stage06 output contained 1,196 `Si` records. Its fifth tokens comprised 396 model code 0 and 800 code 1 records. The actual imported collection contained 1,196 Silicon instances with a single Silicon material. All world coordinates matched the XYZ positions. The extension's global registration and GUI were outside this check. The historical subsets contain 1,944, 1,652 and 1,196 rows at 0, 10 and 100 MCS. Use the shared-reader workflow above for fixed-site multispecies sequences.

## Dependencies and attribution

- Blender, Blender Foundation. Version 5.2.1 LTS, Windows x64, build `9e2066aef7ef`. The installed distribution's copyright file specifies GPL-2.0-or-later. [Blender](https://www.blender.org/)
- Atomic Blender PDB/XYZ, Clemens Barth and contributors. Version 1.9.1 was used only for the historical import test. Its extension manifest lists GPL-3.0-or-later, and the individual XYZ importer carries GPL-2.0-or-later. [Atomic Blender](https://extensions.blender.org/add-ons/atomic-blender-pdb-xyz/)
- OVITO Python 3.17.2, OVITO GmbH, MIT license. The tested Windows CPython 3.14 environment contained NumPy 2.5.5, PySide6-Essentials 6.12.0, shiboken6 6.12.0 and Traits 7.3.0. Install the optional Python package in a separate compatible analysis environment. [OVITO Python](https://www.ovito.org/python/) · [XYZ reader](https://docs.ovito.org/reference/file_formats/input/xyz.html)
