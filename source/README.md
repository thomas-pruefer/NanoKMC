# NanoKMC 1.0.0

**Numerical Algorithms for Non-equilibrium Dynamics using Highly Optimised Kinetic Monte Carlo**

NanoKMC simulates conserved pair exchanges on a periodic lattice. A case folder contains a TOML manifest and its input data. The same installed worker accepts changes to the supported lattice, species labels, exchange permissions, interactions, temperature, seed and observation schedule. Each successful validation or run records the resolved model and the identity of the worker that initialized it.

[Build and install from the repository root](docs/reproducibility.md#normal-software-build). The [first case and Python walkthrough](docs/quickstart.md) uses the BCC inputs from this checkout and the helpers installed beside the selected worker.

## Methods and models

The Newman–Barkema method selects uniformly among the current structurally eligible bonds, evaluates conditional acceptance and updates the affected neighbourhood after an exchange. A positive probability and structural eligibility have different meanings. Each step uses the declared exchange graph and clock.

| Method or variation | Native identifier | Scope |
|---|---|---|
| Newman–Barkema | `KMCNewmanBarkema` | FCC, SC, primitive BCC or declared periodic translations. The case can request automatic or explicit evaluator selection. |
| Generic | `KMCActiveFilteredGeneric` | Two to sixteen species. Supports symmetric physical interactions and the documented local tables. |
| BinaryNN | `KMCActiveFilteredBinaryNN` | Two species. Uses cached neighbour counts on compatible models. The resolved evaluator identifies the actual calculation. |
| Classical | `KMCClassical` | Blind original proposals on the binary FCC reference model. |
| Partial filter | `KMCPartialFilterOptimized` | Partially filtered proposals on the reference model. |
| Rate category | `KMCRateCategoryOptimized` | Coarse rate categories and residual rejection on the reference model. |
| Exact class | `KMCExactClassOptimized` | Weighted selection from finite rate classes on the reference model. |

Use the ordinary executable for production. A separately installed instrumented executable provides per-segment work counters in summary mode and phase sampling on a second physical core in detailed mode on supported Windows hosts. The observed cost depends on the model and worker. [Support matrix](docs/known-limitations.md) · [Solver reference](docs/solvers.md) · [Profiling and measured limits](docs/profiling.md)

## Observing and continuing a run

Scalar rows, occupation frames and exact restart checkpoints have independent schedules. Ordinary observations preserve the live RNG, clock and structural-list order. Frames support analysis. An exact attempted-clock checkpoint additionally carries the state needed to continue the trajectory, including the pending wait. A fresh mean-clock start from saved occupations initializes the generator from the configured seed. Particle identity tracking follows individual occupants. The separate accepted-event stream records completed swaps in order. [Observation and restart contract](docs/native-observations.md) · [Editing an exact-clock simulation](docs/case-interface.md#coupling-a-controller)

## Source and provenance

Thomas Prüfer is the original software author, principal developer and maintainer. The credit records identify scientific collaborators, development assistance and licensed third-party components. [Authors](AUTHORS.md) · [Acknowledgments](ACKNOWLEDGMENTS.md) · [Third-party notices](THIRD_PARTY_NOTICES.md)

The tested Windows builds and the evidence for other platforms are documented in the [platform support matrix](docs/platform-support.md).

The release candidate identifies itself through `--version` and `--worker-info`. The package includes `release.json` and `MANIFEST.sha256`. Keep the executable and adapter hashes in each run with the inputs. The source snapshot uses C++17 and CMake. NanoKMC v0.1.0 has a separate archival DOI for the earlier manuscript software. [Quickstart](docs/quickstart.md) · [Manuals](docs/README.md) · [Scientific provenance](docs/literature.md) · [Historical v0.1.0 archive](https://doi.org/10.5281/zenodo.22916915) · [Current citation record](CITATION.cff) · [License](LICENSE)

## Long-term research directions

| Direction | Starting point and future question |
|---|---|
| High-performance numerical algorithms and parallelisation | Current simulations use one numerical worker thread. A research goal is to develop parallel evolution algorithms and verify their stochastic dynamics and scaling. Detailed profiling already uses a separate sampling thread on supported Windows hosts. |
| Different KMC methods and adaptive solver selection | Six solver variants are available. Case initialization can select a compatible Newman–Barkema evaluator. Choosing or switching between KMC methods adaptively during a calculation is a future research direction. |
| Real-time simulations and digital twins | The existing session API permits a controller to edit site occupations at exact attempt boundaries. Real-time operation and digital twins would also require a calibrated relationship to physical time and observations. |
| AI-assisted prediction and surrogate modelling | Future work could use qualified trajectories to train and validate predictive models for observables. The current KMC workers compute exchanges using their specified numerical models. |
| Model calibration and coupling | Users can supply supported model parameters and drive an editable session. Parameter inference from experimental data and validated coupling with other simulation methods remain research goals. |
