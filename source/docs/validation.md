# Validation and reproducibility

## Maintained test entry point

Configure each worker in its own writable build directory outside the source checkout,
with `BUILD_TESTING=ON`. For scientific qualification, make Python available when
configuring, for example with `-DPython3_EXECUTABLE=/path/to/python`. Use the ordinary
Python execution mode with assertions enabled. Build all targets, including the
production-linked probes. Inspect the registered **names** for each worker before
running its suite.

```sh
cmake --build BUILD
ctest --test-dir BUILD -N
ctest --test-dir BUILD --output-on-failure
```

Replace `BUILD` with the configured directory. The expected inventory for this version
uses the prefix `nanokmc_` for every name below.

| Registration group | Test names after the common prefix |
|---|---|
| Both workers, independent of Python discovery (6) | `metropolis_threshold`, `legacy_parameters`, `help`, `version`, `list_solvers`, `lifecycle` |
| Instrumented worker only (1) | `profile_extension_binding` |
| Python-enabled science checks (6) | `general_model_replay`, `fcc_count_table`, `box_geometry`, `pair_energy_oracle`, `regular_local_inputs`, `regular_lattice_inputs` |
| Python-enabled workflow and continuation checks (6) | `profile_estimator`, `checkpoint_failures`, `case_interface`, `case_session`, `sparse_attempt_clock`, `session_reservoir` |
| Python-enabled input, repository and output checks (7) | `site_energy_input`, `repository_contract`, `solver_smoke`, `output_smoke`, `profile_axis_smoke`, `rate_category_limits`, `input_validation` |

With Python available, the ordinary configuration registers **25** tests and the
instrumented configuration (`NANOKMC_COMPONENT_PROFILE=ON`) registers **26**.
Without a discovered interpreter, CMake can still configure and the corresponding
inventories are **6** and **7**. Report a successful reduced run as native-only
testing. For a full scientific CTest result, check the expected inventory and the
execution result of every registered test. Record the worker mode, interpreter,
test list, pass/fail/skip counts and any filter used when reporting a subset.

Registered tests allocate private fixture directories under the build or the temporary
directory. The archive runner `scripts/test_with_project_archives.py --build-dir BUILD`
also isolates CTest's own log directory per launch.

The [public quickstart](quickstart.md) checks a particular case with the selected installed worker. A successful case validation confirms its prepared model initializes. Scientific reference trajectories and independent oracles provide separate evidence for numerical behavior.

Run the individual checks below from the repository root after the [ordinary build](reproducibility.md). Replace the executable path if you chose a different build directory. Windows uses `nanokmc.exe`.

## Smoke validation

```bash
python source/validation/run_smoke.py --exe ../nanokmc-build/nanokmc
```

The smoke campaign checks all six public solvers and requires:

- successful completion;
- internal structural unlike-bond count equals an independent FCC recount at checkpoints;
- species conservation;
- `KMCClassical` structural bond count equals the independent FCC recount;
- exact-class selected events equal executed events;
- `KMCActiveFilteredGeneric` and `KMCActiveFilteredBinaryNN` give identical same-seed non-timing benchmark fields for the bundled symmetric binary Hamiltonian.

The last check is stronger than the scientific requirement (statistical equivalence) and is used as a release regression test. Future harmless changes to internal list ordering could remove same-seed trajectory identity without changing the stochastic method.

## Input/parser validation

```bash
python source/validation/run_input_validation.py --exe ../nanokmc-build/nanokmc
```

This regression test checks release-hardening behavior that is easy to break without affecting normal examples:

- `Seed` preserves the full `uint64_t` range without 32-bit truncation;
- parameter names are matched exactly (`T` is distinct from `kT`);
- blank lines in `CalcData.csv` are ignored rather than becoming extra zero checkpoints;
- invalid packed-FCC dimensions such as `knx=1` fail safely with a clear diagnostic;
- checkpoint MCS values must be non-negative and nondecreasing.

## Output-feature smoke validation

```bash
python source/validation/run_output_smoke.py --exe ../nanokmc-build/nanokmc
```

This runs the small `examples/output_features` case and requires non-empty benchmark, cluster-distribution, axial/cylindrical/spherical composition-profile, XZ projection, RasMol/XYZ, BlenderSimple/XYZ, coordinate-CSV and packed snapshot outputs. It additionally checks that per-bin species counts reproduce the bin population and the composition fractions sum to one.

Axis configurability is independently regression-tested with:

```bash
python source/validation/run_profile_axis_smoke.py --exe ../nanokmc-build/nanokmc
```

This test runs the axial profile on `Y` and the cylindrical profile on `Z`.

## Manuscript compiler setting

For GCC/Clang, `NANOKMC_PAPER_BUILD=ON` applies:

```text
-O1 -DNDEBUG
```

Use this mode only when reproducing benchmark timings tied to that compiler policy. General NanoKMC use can use the normal Release build.

## Internal comparison benchmark

```bash
python source/benchmark/run_internal_comparison.py --exe ../nanokmc-build/nanokmc --k 5 --output-dir /path/to/results/fcc-k5
python source/benchmark/run_internal_comparison.py --exe ../nanokmc-build/nanokmc --k 6 --output-dir /path/to/results/fcc-k6
```

Choose a new result directory outside the checkout. These commands compare the six solvers contained in this repository.

## Rate-category architecture limits

`validation/run_rate_category_limits.py` checks both controlled ends of the category-resolution spectrum. With `RateCategoryCount=8`, every exact class is its own category and the solver must match the exact-class trajectory apart from diagnostic probability-evaluation counters and timing. With `RateCategoryCount=1`, all structurally active bonds share one majorant category and the solver must retain residual energetic rejection without structural null proposals.
