# Scientific examples

Each study uses the shared NanoKMC engine. Build the [ordinary worker](../source/docs/reproducibility.md#normal-software-build), install the example's Python dependencies, then run its **Try it yourself** commands from its directory. E10 also uses a [profiling-capable build](../docs/replay-workers.md) and two permitted physical cores on Windows.

Quick runs exercise the model and analysis on a small case. Scientific figures use the archived measurements, with separately supplied frames for E01 and E02. New runs record their actual executable and check their scientific inputs and results. Add `--check-reference` to an acquisition when testing historical trajectory agreement. Reference hashes describe their original runs.

## Structure, transport and computational work

| Study | Scientific question |
|---|---|
| [E01 · Binary FCC phase separation](E01_BinaryFCC/README.md) | How do two temperatures change cluster sizes and interfaces in the same initially mixed million-site crystal? |
| [E03 · Vacancy-mediated diffusion](E03_VacancyMediatedDiffusion/README.md) | How much transport survives when a vacancy repeatedly retraces its steps around fast atoms? |
| [E08 · Morphology in a ternary mixture](E08_TernaryMorphology/README.md) | How does adding solvent change polymer domains, and how closely do finite cubes follow the published domain lengths? |
| [E09 · Surface wetting in a closed cell](E09_SurfaceWetting/README.md) | How do wall attraction and roughness change the shape of a pure-liquid ridge during the observed time window? |
| [E10 · Where does NanoKMC spend its time?](E10_SolverProfiling/README.md) | How does demixing shift work between drawing proposals, accepting exchanges and maintaining local data in six implementations? |

## Further studies

| Study | Scientific question |
|---|---|
| [E02 · Spinodal decomposition and domain coarsening](E02_UniversalDomainCoarsening/README.md) | How does a characteristic domain length grow after a quench on a simple-cubic lattice? |
| [E04 · Asymmetric Ostwald ripening](E04_AsymmetricRipening/README.md) | What happens when effective silicon and oxide exchange the roles of host and minority phase under strongly asymmetric local mobility? |
| [E05 · Surface island growth during deposition](E05_SurfaceIslandGrowth/README.md) | How does competition between arrival, diffusion and detachment set the monomer and island densities at 10% coverage? |
| [E06 · Magnetization relaxation in a kinetic Ising chain](E06_GlauberRelaxation/README.md) | Can exchanges of complementary labels reproduce Glauber’s single-spin relaxation law for an ensemble of chains? |
| [E07 · Single-file diffusion and anomalous transport](E07_SingleFileTransport/README.md) | How does a tracer spread when its neighbours can move but cannot pass it in a one-dimensional channel? |

[Back to NanoKMC](../README.md) · [First calculation](../source/docs/quickstart.md) · [Supported models and clocks](../source/docs/known-limitations.md)
