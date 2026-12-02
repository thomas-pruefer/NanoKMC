# <img src="assets/nanokmc-sample-1.png" width="900" alt="NanoKMC — Numerical Algorithms for Non-equilibrium Dynamics using Highly Optimised Kinetic Monte Carlo. A teal crystalline N with amber accents on white.">

*From local exchanges to evolving structures*

NanoKMC combines a C++ simulation engine with command-line and Python interfaces for lattice kinetic Monte Carlo studies. Define which neighbours can exchange places and what makes an exchange likely. The same case determines what you can follow, from a single vacancy retracing its steps to a million-site crystal separating into domains.

**[NanoKMC 1.0.0](docs/access-and-support.md#get-the-source)** · [Get started](#get-started) · [Explore the examples](examples/README.md) · [Documentation and help](#documentation-and-help)

## Watch structure emerge

<picture>
  <source media="(max-width: 600px)" srcset="assets/binary-narrow.webp">
  <img src="assets/binary.webp" alt="The same randomly mixed FCC crystal and its cold and warm endpoints. Whole-volume views and matching central sections show many small cold clusters and fewer, larger warm ones.">
</picture>

*A common start, then cold (T\* = 0.5) and warm (T\* = 1.0) endpoints after 30,000 mean Monte Carlo steps. Each A atom is coloured by its number of B neighbours, from graphite for zero through blue for one to red for twelve. The sections use the full three-dimensional neighbour count. The 5 nm bars use an illustrative lattice constant of 0.5 nm.*

Both runs start with the same 209,715 A atoms. Changing only the temperature leaves **320 resolved clusters in the cold crystal and 64 in the warm one**. More A atoms remain isolated in the warmer matrix. The example reads scheduled occupation frames, joins neighbours across periodic faces and counts groups of twelve or more A atoms. That cutoff defines a measurement. It does not establish thermodynamic stability.

[E01 · Binary FCC phase separation](examples/E01_BinaryFCC/README.md) · [Reproduce the study](examples/E01_BinaryFCC/README.md#try-it-yourself)

## What can you configure?

| Part of a case | Available choices |
|---|---|
| Lattice and species | FCC, simple cubic, primitive BCC or a custom Bravais lattice whose periodic integer translations form a simple regular graph. Generic supports 2–16 species, including an explicit vacancy label. |
| Local exchanges | Permit selected unlike species pairs. Supply pair energies or a supported local transition table. Physical models can also include site energies and additional energy-neighbour shells. |
| Interfaces | Run a case manifest from the CLI or through the matching Python helpers. An editable exact-clock session lets a Python controller change site occupations at an attempt boundary. |
| Observations and continuation | Schedule scalars and occupation frames independently. Supported batch cases can record particle identities and accepted swaps. Exact attempted-clock Active-Filtered checkpoints retain the state needed to continue a trajectory. |
| Analysis and visualisation | Read and export saved frames offline. Each scientific example supplies its own measurement and figure scripts, including any external controller it uses. |
| Solvers and profiling | Generic and BinaryNN share one filtering method. BinaryNN caches counts on compatible two-species models. Four comparison solvers cover the binary FCC reference workload. The instrumented worker counts work in summary mode and samples phases in detailed mode on Windows. |

The **Active-Filtered** method follows Newman and Barkema’s exchange-list idea. It keeps a list of permitted unlike-neighbour pairs, draws a pair uniformly and applies the configured acceptance rule. When a swap succeeds, it updates the affected neighbourhood so the next draw uses the new configuration. [Solver guide](source/docs/solvers.md) · [Scientific attribution](source/docs/literature.md) · [Supported model and output combinations](source/docs/known-limitations.md)

## Follow the motion inside the material

<picture>
  <source media="(max-width: 600px)" srcset="assets/transport-narrow.webp">
  <img src="assets/transport.webp" alt="An unwrapped three-dimensional vacancy path and the two sites visited by a fast B atom. A second panel compares vacancy and B tracer correlation factors for two hop-frequency ratios at ten percent B.">
</picture>

*The path follows one vacancy (teal) and one tagged B atom (orange) at 5% B and a B-to-A hop-frequency ratio of 100. The second panel compares two ratios at 10% B. Each point uses six independently prepared histories and the bars give one standard error.*

The tagged atom jumps five times between just two sites. A fast atom can repeatedly swap back into the vacancy it just left, travelling little despite all those jumps. At 10% B, increasing the frequency ratio from 10 to 100 lowered the measured vacancy correlation factor from **0.667 to 0.154**. In this case, the input permits only atom–vacancy exchanges. The example reconstructs unwrapped paths from accepted swaps and measures transport over 1,024-hop windows. The slow tracer still shows sensitivity to window length.

[E03 · Vacancy-mediated diffusion](examples/E03_VacancyMediatedDiffusion/README.md) · [Reproduce the study](examples/E03_VacancyMediatedDiffusion/README.md#try-it-yourself)

## Give each component its own interactions

<picture>
  <source media="(max-width: 600px)" srcset="assets/ternary-narrow.webp">
  <img src="assets/ternary.webp" alt="Exterior faces and matched sections of three ternary cubes. Ochre and teal polymer domains go from winding bands to separate compact regions as pale-green solvent becomes more abundant.">
</picture>

*Exterior faces and central sections of three 32³ periodic cubes at 4,800 selected-proposal iterations. Ochre and teal are polymers. Pale green is solvent, occupying 10%, 40% and 80% of the starting mixtures on average.*

In the Generic case’s pair-energy matrix, a direct polymer–polymer contact between unlike species costs four times as much as a polymer–solvent contact. Winding bands give way to separated domains as solvent becomes abundant. The example measures their extent from spatial correlations. At 80% solvent, the three 32³ histories and one 48³ control still give shorter endpoint lengths than the published 128³ measurement. Bulk convergence remains open.

[E08 · Ternary morphology](examples/E08_TernaryMorphology/README.md) · [Reproduce the study](examples/E08_TernaryMorphology/README.md#try-it-yourself)

## Make the surface part of the model

<picture>
  <source media="(max-width: 600px)" srcset="assets/wetting-narrow.webp">
  <img src="assets/wetting.webp" alt="Three turquoise liquid ridges on sand-coloured substrates. A ridge on a weakly attractive smooth wall beads up. Ridges at higher attraction spread over smooth and rough floors.">
</picture>

*The largest connected liquid body (turquoise) on the actual substrate cells (sand) after 600,000 original MCS. The panels show a smooth floor at relative attraction 0.3, a smooth floor at 0.7 and a rough floor at 0.7.*

The amount of liquid stays fixed in this closed-cell wetting study. The input specifies the wall geometry, spatially varying attraction and additional energy-neighbour shells. At attraction 0.7, an offline fit to the density boundary gave late angles of **60.2° on the smooth floor and 51.5° on the rough floor**. Time dependence and differences between starting shapes leave equilibrium unresolved. At rough-wall attraction 0.9, spreading prevents a compact-ridge angle measurement. For surface growth, [E05 couples native diffusion to a Python deposition controller](examples/E05_SurfaceIslandGrowth/README.md).

[E09 · Closed-cell surface wetting](examples/E09_SurfaceWetting/README.md) · [Reproduce the study](examples/E09_SurfaceWetting/README.md#try-it-yourself)

## See where the computation goes

<picture>
  <source media="(max-width: 600px)" srcset="assets/phases-narrow.webp">
  <img src="assets/phases.webp" alt="Six horizontal bars partition instrumented advancement time in seconds. Selection dominates the long Classical bar; local upkeep occupies nearly all of the much shorter Exact-Class bar.">
</picture>

*Instrumented advancement time on one Windows host for six variants on 16,384 FCC sites, 20% A, reduced temperature 0.5 and 30,000 common MCS. Each bar uses the measured duration of its intervals and phase samples from an observer on a second physical core.*

Classical spent **13.34 s selecting proposals** in 18.11 s of advancement. Exact-Class kept a catalogue ready to draw from and spent **1.27 s on local upkeep** in 1.39 s. E10 connects those differences to operation counts, including the effort of updating a neighbourhood after an accepted swap. It measures ordinary execution separately, with three timing repeats per method and condition. The coloured bars describe the instrumented run.

[E10 · Where does NanoKMC spend its time?](examples/E10_SolverProfiling/README.md) · [Reproduce the study](examples/E10_SolverProfiling/README.md#try-it-yourself)

## Get started

From the repository root, build and install the ordinary worker. Use a C++17 compiler, CMake and Ninja. On Windows, put MSYS2 UCRT64 on PATH. The CLI uses Python 3.11+ or Python 3.10 with `tomli`. Use a fresh results directory. [Build guide](source/docs/reproducibility.md#normal-software-build)

```powershell
cmake -S source -B ../nanokmc-build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build ../nanokmc-build
cmake --install ../nanokmc-build --prefix ../nanokmc-install
../nanokmc-install/bin/nanokmc.exe case source/examples/case_bcc_vacancy --output ../nanokmc-bcc-results
```

The example puts 101 A atoms, 99 B atoms and ten vacancies on 210 sites. A successful `run.json` records `completed`. In `../nanokmc-bcc-results/observations.csv` the fourth row of data reaches 100 exact MCS and 21,000 original trial opportunities. The directory also contains `resolved.json` and the four saved occupation frames. [Inspect or continue this run](source/docs/quickstart.md) · [Use the installed Python interface](source/docs/quickstart.md#run-from-python)

### Inside the case

This **excerpt** from the [complete BCC manifest](source/examples/case_bcc_vacancy/case.toml) permits A–vacancy and B–vacancy exchanges. The probability table supplies the local rule. The final line requests occupations at four observation times.

```toml
species = ["A", "B", "V"]
units = { energy = "model_energy" }
lattice = { preset = "bcc", primitive_cells = [5, 6, 7], boundary = "periodic" }
initial = { occupations = "sites.csv" }
exchange = { neighbours = "first", allowed = [["A", "V"], ["B", "V"]] }
law = { kind = "probability", layout = "regular_positions_v1", stencil = "stencil.dat", values = "p.dat", temperature_independent = true }
run = { method = "newman_barkema", clock = "exact_mcs", until = 100, kBT = 1.0, seed = 7 }
observe = { at = [0, 1, 10, 100], fields = ["occupations"] }
```

For a source build, keep the supplied `source/` and `tools/` together. The build requires C++17 and CMake 3.16 or later. Independent Linux tests of the 0.2.0-rc.1 repository passed both registered suites. Release 1.0.0 was tested on Windows. [Build guide](source/docs/reproducibility.md) · [Windows/MSYS2 instructions](source/docs/windows-msys2.md) · [Platform evidence](source/docs/platform-support.md)

## Documentation and help

- **Learn.** [Walk through a first calculation](source/docs/quickstart.md) or [explore all ten scientific studies](examples/README.md), from spin relaxation to single-file transport.
- **Configure and run.** [Physical models](source/docs/physics-model.md) · [Regular lattices and local laws](source/docs/regular-local-exchange.md) · [CLI and Python case interface](source/docs/case-interface.md).
- **Inspect results.** [Offline result reader](source/offline/RESULTS.md) · [Checkpoints and continuation](source/docs/case-interface.md#restarting-a-declared-checkpoint) · [Profiling](source/docs/profiling.md). Open saved configurations in [OVITO](source/offline/viewer-workflows.md#ovito), [RasMol](source/docs/stage12-rasmol.md) or [Blender](source/offline/viewer-workflows.md#blender).
- **Check or improve a calculation.** [Validation](source/docs/validation.md) · [Reproducibility](source/docs/reproducibility.md) · [Report a problem](docs/access-and-support.md#report-a-problem) · [Contribute](source/CONTRIBUTING.md).

[Cite NanoKMC](CITATION.cff) · [Software authorship](source/AUTHORS.md) · [Acknowledgments](source/ACKNOWLEDGMENTS.md) · [BSD-3-Clause licence](LICENSE) · [Third-party notices](source/THIRD_PARTY_NOTICES.md)
