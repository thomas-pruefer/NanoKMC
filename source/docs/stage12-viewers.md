# Choose a viewer for saved occupations

For a first result, run the [BCC vacancy calculation](stage12-quickstart.md). Keep its result directory and generate visualizations in a separate directory. Each saved byte gives the model label at a fixed site. A site can change color when an exchange occurs. The [reader and export manual](../offline/RESULTS.md) covers selection, geometry, clock metadata and the Python interface. See the [optional dependencies and credits](stage12-dependencies.md) for installation sources.

| Task | Input and route | Interpretation |
|---|---|---|
| Inspect the complete cell and site data | Use the offline reader to export extended XYZ and keep its JSON manifest. The [OVITO and Blender recipes](../offline/viewer-workflows.md) describe each route and its verification status. | The periodic cell comes from the basis and public extents. Use `site_id` and `species_code` to recover original identities, and the manifest for label, length and clock conventions. |
| Display saved states in RasMol | Use the [RasMol workflow](stage12-rasmol.md) for an explicit display palette and consistent axes. | Display symbols identify model labels by the declared mapping. The native legacy exports use different subsets and can interpret a fifth token as charge. |
| Render the change in species at a site | The [Blender workflow](../offline/viewer-workflows.md) reads saved occupations, assigns materials to fixed sites and renders a short sequence. | Keep the same view and cell across frames. A vacancy label can be shown explicitly. Intermediate particle positions and paths cannot be recovered from these frames. |
| Plot the recorded evolution or continue a calculation | The [BCC workflow](stage12-quickstart.md) uses observations for the plot and a full native checkpoint for exact continuation. | The recorded clock is in MCS. A frame alone can seed a new calculation. |

Native morphology products retain their original FCC selections, axis conventions and counters. See the [native output manual](output-features.md) before comparing their point counts to a complete public occupation frame.
