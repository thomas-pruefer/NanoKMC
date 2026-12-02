# Validation scripts

The Python scripts in this directory back the CTest release suite.

From the repository root, after the [normal Release build](../docs/reproducibility.md):

```bash
ctest --test-dir ../nanokmc-build --output-on-failure
```

Individual checks can also be run directly, for example:

```bash
python source/validation/run_smoke.py --exe ../nanokmc-build/nanokmc
python source/validation/run_output_smoke.py --exe ../nanokmc-build/nanokmc
python source/validation/run_profile_axis_smoke.py --exe ../nanokmc-build/nanokmc
python source/validation/run_rate_category_limits.py --exe ../nanokmc-build/nanokmc
python source/validation/run_input_validation.py --exe ../nanokmc-build/nanokmc
```

See [`../docs/validation.md`](../docs/validation.md) for the scientific invariants and scope of each check.

The optional offline-reader check generates four small cases and an edited session from the exported inputs. From the repository root, after installation, use two fresh output directories:

```bash
python -B source/validation/stage12/make_fixtures.py source/examples ../nanokmc-install/bin/nanokmc ../nanokmc-reader-fixtures
python -B -S source/validation/stage12/check_offline.py source/offline/nanokmc_results.py ../nanokmc-reader-fixtures ../nanokmc-reader-check
```

On Windows, append `.exe` to the worker path. The receipt names the fixtures covered. Its optional six-solver archive check is marked `not_run` in this portable workflow.

## Scientific targets and prerequisites

Configure with `BUILD_TESTING=ON`, select a Python interpreter with TOML support, and build the project before running CTest. The general-model replay depends on both the worker and the `core_policy_probe` executable. The probe links the same solver objects as the worker. The FCC count-table check builds `test_fcc_count_exchange_table` and generates its ternary input with Python. The explicit box-geometry oracle runs the selected worker. The lifecycle and legacy-reader tests have native targets. The profiling extension contract test is available in an instrumented build. The synthetic phase-estimator fixture requires Python. CTest registers these targets when their prerequisites are available.

The public case adapter and Windows archive companions are copied next to the built worker and installed together. For the legacy native-directory tests on Windows put the matching `nanokmc_io/tools`, the selected Python interpreter and the compiler runtime on PATH. Compatible `zip` and `unzip` commands are required on other systems. Use a writable build directory outside the checkout. Each native smoke driver accepts an optional `--work-dir PARENT`, creates a unique fixture directory, prints its location and retains failed cases. Registered checks use the build or temporary directory. Separate CTest launches should use distinct build directories or the archive runner’s private CTest log directories.
