# Example inputs

Choose a complete case folder and pass it to the installed worker. Copy the folder before editing a parameter or a data file. A result goes into a fresh directory outside the case. [Validate, run and inspect a case](../docs/quickstart.md)

| Case | Geometry and model | Outputs |
|---|---|---|
| [case_bcc_vacancy](case_bcc_vacancy/case.toml) | 210 primitive BCC sites, 3 labels, only A–V and B–V exchanges, endpoint probability table | Four scalar rows and frames through 100 exact MCS |
| [case_sc_delta_h](case_sc_delta_h/case.toml) | 210 SC sites, 3 labels, masked exchanges, signed energy change and local mobility | Scalar rows and frames at 0, 1 and 6 exact MCS |
| [case_sc_probability](case_sc_probability/case.toml) | Same SC occupations and permissions with an equivalent complete local probability | Same observation schedule, suitable for checking the two law encodings |
| [case_fcc](case_fcc/case.toml) | 131,072 periodic FCC sites, 26,214 A and 104,858 B, binary physical pair energies | Eight scalar rows and frames through 30,000 mean MCS |

For a quick FCC exercise, select [small_fcc/auto.toml](small_fcc/auto.toml) by file path. Its 256 sites run through 20 mean MCS. The same directory provides Generic and all four comparison methods as named manifests. For scalar-only output on the larger case select [case_fcc/scalar.toml](case_fcc/scalar.toml).

Use the [BCC detailed manifest](case_bcc_vacancy/detailed.toml) with the instrumented worker to exercise the second-core observer. [Profiling example](../docs/profiling.md)

## Native run-directory examples

The `classical`, `active_filtered_generic`, `active_filtered_binary_nn`, `partial_filter_optimized`, `rate_category_optimized` and `exact_class_optimized` directories exercise the six native solver implementations on their common FCC benchmark model. The [ternary example](ternary_pair_energies/README.md) supplies initial species sampling fractions and a symmetric matrix. The [output example](output_features/README.md) demonstrates the legacy FCC morphology and visualization products.

To use the legacy entry point, copy the native run directory to a writable work area and launch it with the matching [archive environment](../docs/input-output.md#running-a-native-folder-with-the-windows-package). The native schedule in `output/CalcData.csv` is updated as rows finish. The copy's `CalcData.template.csv` under `output` gives the original schedule. [Native input and output](../docs/input-output.md)
