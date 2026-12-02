# Stage12 dependencies and credits

The original Stage12 researcher ZIP contained the two Stage11 workers. In the historical 0.2.0-rc.1 Windows package, `release.json` identifies the ordinary and instrumented builds and their bound helpers. The reader and extended-XYZ writer use Python's standard library. Optional viewers run after simulation. [Running a case](quickstart.md) · [Bundled runtime notices](../THIRD_PARTY_NOTICES.md)

| Software | Use | Source and terms |
|---|---|---|
| CPython | The case launcher needs Python on PATH. Python 3.11+ includes TOML parsing. The offline tools support Python 3.10+. | [Python Software Foundation](https://www.python.org/), PSF License and included third-party notices. |
| Matplotlib 3.10.9, NumPy 2.2.6 | Optional analysis interpreter used for the observation plot. | [Matplotlib](https://matplotlib.org/) uses its PSF-derived license. [NumPy](https://numpy.org/) uses BSD-3-Clause and includes notices for bundled components. |
| Blender 5.2.1 LTS | Fixed-site material assignment, stills and short sequences. This workflow uses Blender's bundled Python. | [Blender Foundation](https://www.blender.org/). The installed copyright notice gives the GNU GPL and identifies component licenses in its license directory. |
| Atomic Blender PDB/XYZ 1.9.1 | The legacy compatibility diagnostic calls the previously archived importer directly. The main occupancy recipe requires no extension. | [Atomic Blender extension](https://extensions.blender.org/add-ons/atomic-blender-pdb-xyz/). See its extension manifest and original source notice. |
| RasMol for Windows (RasWin) 2.7.5.2 | Optional legacy point display with explicit label colors. | [RasMol](https://www.rasmol.org/). The installation includes GPL.txt, RASLIC.txt and NOTICE.txt with the alternative license terms. |
| OVITO Python 3.17.2, Windows x64 wheel for CPython 3.14 | Optional scientific importer. See the [viewer workflows](../offline/viewer-workflows.md) for the tested field mappings, sidecar and dependencies. | [OVITO](https://www.ovito.org/) and the [Python package](https://pypi.org/project/ovito/). The supplied 3.17.2 wheel declares MIT. The desktop distribution and optional libraries supply their own terms. |

Viewer applications, optional Python packages and the archived extension are separate installations. The first-run guide identifies the versions used in qualification. The underlying local-exchange method and solver attribution are documented in the [literature notes](literature.md).
