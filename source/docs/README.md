# NanoKMC documentation

**Numerical Algorithms for Non-equilibrium Dynamics using Highly Optimised Kinetic Monte Carlo**

Start with the [quickstart](quickstart.md) to validate and run one case using the installed CLI and Python. The [case reference](case-interface.md) lists the schema, physical units, law layouts, output paths and editable session. The [support matrix](known-limitations.md) gives the model, clock, method and platform limits.

| Topic | Guide |
|---|---|
| Inputs and numerical behavior | [Benchmark Hamiltonian](physics-model.md), [regular periodic inputs](regular-local-exchange.md), [solver methods](solvers.md), [exact attempted clock](exact-attempt-clock.md) |
| Output and reuse | [Observations, frames and restarts](native-observations.md), [external session edits](exchange-session.md), [legacy native input](input-output.md), [morphology and visualization](output-features.md) |
| Measurement | [Profiling](profiling.md), [reproducibility](reproducibility.md), [scientific validation](validation.md) |
| Implementation | [Architecture](architecture.md), [extension and profiling contracts](extending.md), [scientific provenance](literature.md), [Windows build](windows-msys2.md) |

## Documentation figures

The [output-feature example](../examples/output_features/README.md#plot-the-generated-outputs) shows how to plot a completed copy of the native case into a fresh directory. The [output guide](output-features.md) explains the quantities and site selections in the gallery.
