# Source access and help

## Get the source

Use the [NanoKMC repository](https://github.com/thomas-pruefer/NanoKMC). Check the version in CITATION.cff when selecting a checkout. For 1.0.0, [build from source](../source/docs/reproducibility.md#normal-software-build), then [run the first case](../source/docs/quickstart.md). The [worker build guide](replay-workers.md) covers the optional profiling build used by E10.

## Report a problem

Report reproducible problems in [GitHub Issues](https://github.com/thomas-pruefer/NanoKMC/issues). Include the following details.

1. Give the worker identity from `--worker-info`, the platform and the Python version. For a source build include the compiler and build mode.
2. Include the command, the smallest case that reproduces the problem, and the expected and observed behaviour. Keep the seed, solver, clock and observation targets if the discrepancy concerns a trajectory.
3. Attach `run.json`, `resolved.json` and the relevant observation or log excerpt when available. For a failure before a run directory exists, include the terminal message.

For a proposed change, describe the scientific use and the affected models. The contributor guide explains which tests and invariants apply. [Feature request](../.github/ISSUE_TEMPLATE/feature_request.yml) · [Contribution guidance](../source/CONTRIBUTING.md) · [Validation](../source/docs/validation.md)
