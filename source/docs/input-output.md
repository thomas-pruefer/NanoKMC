# Native input and output reference

Use a [case manifest](case-interface.md) for new workflows. Its installed case reader prepares the native files described below. The native compatibility entry point `nanokmc DIRECTORY` reads `nanokmc.in` and `output/CalcData.csv` from that directory. This entry point also serves archived inputs, legacy FCC morphology and declared exact restarts. [FCC table formats](fcc-exchange-inputs.md) · [Configured periodic graphs and local laws](regular-local-exchange.md)

## Running a native folder with the Windows package

In PowerShell at the package root, set `$run` to the absolute path of a writable copy of the native input. The public `case` command sets up archive access automatically. For a direct native invocation, use the matching archive wrappers and designate that exact working directory. For example:

```powershell
$run = Join-Path $PWD ('output-run-' + [guid]::NewGuid().ToString('N'))
Copy-Item -LiteralPath '.\examples\output_features' -Destination $run -Recurse
$env:PATH = (Resolve-Path '.\bin\nanokmc_io\tools').Path + ';' + $env:PATH
$env:NANOKMC_CASE_NATIVE = (Resolve-Path $run).Path
.\bin\nanokmc.exe $run
if ($LASTEXITCODE) { throw 'Native run failed' }
```

For a direct restart set `NANOKMC_CASE_NATIVE` to the new continuation folder before invoking the worker. Keep Python on PATH. Archive operations use the packaged wrappers.

## Minimal run-directory layout

```text
run/
  nanokmc.in
  output/
    CalcData.csv
    CalcData.template.csv      # optional convenience copy
    bit/                       # created/used for packed snapshots
  evaluation/                  # generated checkpoint analyses
```

The `examples/` tree contains ready-to-run cases.

## `nanokmc.in`

The native scalar real parameters accept a complete finite decimal with an optional sign and a signed `e`, `E` or uppercase Fortran `D` exponent. For example, `1D-123` uses the full exponent. Integer parameters such as `NSpecies` and the FCC size exponents accept signed decimal integers. A legacy uppercase `D` suffix on such an integer must scale it to an exact, representable integer. Text following a number, nonfinite values and out-of-range results produce an input error. The separately typed `Seed` retains its unsigned decimal syntax. Omission of `RateCategoryCount` selects four categories. An explicit value must resolve to 1, 2, 4 or 8.

The public release supports the following fields.

| Field | Meaning | Typical value / constraint |
|---|---|---|
| `SystemID` | public solver selection | method or explicit solver ID listed below |
| `Seed` | `std::mt19937_64` random seed | integer `0 .. 18446744073709551615` (`uint64_t`) |
| `NSpecies` | number of lattice species represented by the packed lattice | `2..16` for Generic, exactly `2` for BinaryNN and the four comparison methods |
| `knx`, `kny`, `knz` | FCC half-grid exponents used by the lattice builder | each must be `>=2`; practical maximum is memory/platform dependent |
| `lc` | lattice-coordinate scale used by visualization/evaluation helpers | e.g. `0.4338` |
| `kT` | thermal-energy scale | must be `>0` |
| `Ea` | homogeneous NN interaction parameter used by the bundled model | validated examples use `1.0` |
| `PairEnergiesFile` | optional homogeneous symmetric nearest-neighbour bond-energy matrix for Generic and BinaryNN | e.g. `"pair_energies.txt"` in the run directory |
| `SpeciesFractions` | optional label probabilities for a randomly initialized homogeneous lattice | e.g. `"0.375 0.25 0.375"` for three labels, in numeric order |
| `clvl` | bundled homogeneous initializer's species-0 fraction | `0 <= clvl <= 1` |
| `dev` | retained compatibility parameter of the homogeneous initializer | current bundled initializer does not use it beyond logging |
| `SpeciesName(i)` | output label for species `i` | e.g. `"A"`, `"B"` |
| `SpeciesColor(i)` | RasMol color command | e.g. `"[255,0,0]"` |
| `RasmolSpeciesPlot(i)` | include species in visualization/CSV outputs | `0` or `1` |
| `EvalParam` | space-delimited checkpoint output tokens | e.g. `" Benchmark AxialCompositionProfile "` |
| `SysEvalParam` | solver-specific validation tokens | normally left as supplied by examples |
| `AxialCompositionProfileAxis` | direction used by `AxialCompositionProfile` | `X`, `Y`, or `Z`; default `X` |
| `CylindricalCompositionProfileAxis` | cylinder axis used by `CylindricalCompositionProfile` | `X`, `Y`, or `Z`; default `X` |
| `RateCategoryCount` | coarse category count for `KMCRateCategoryOptimized` | `1`, `2`, `4`, or `8`; default/validated comparison value `4` |
| `Index`, `T`, `EB`, `dE`, `E01`, `f01`, `Fluence` | compatibility metadata retained by the folder/output workflow | keep the example values unless adapting the metadata workflow |

Supported public `SystemID` values include the model-selecting method and explicit solver identifiers.

```text
KMCNewmanBarkema
KMCClassical
KMCActiveFilteredGeneric
KMCActiveFilteredBinaryNN
KMCPartialFilterOptimized
KMCRateCategoryOptimized
KMCExactClassOptimized
```

The public examples also contain `SeedStart`, `SeedEnd` and `SeedStep` fields inherited from older batch workflows. The current executable seeds one invocation from `Seed`; the other three fields do not control the RNG of that invocation.

### Species note

The lattice storage and `KMCActiveFilteredGeneric` support `2..16` species labels. On a fresh start, `SpeciesFractions` supplies one non-negative label probability per species, summing to one. Each site gets an independent label draw, so small systems can differ noticeably from the input proportions. For an exact initial arrangement, a case supplies site-ordered or coordinate-addressed occupations. The native scheduled reader accepts `InitialOccupationsFile` or a compatible saved packed state. The legacy `clvl` initializer creates labels `0` and `1`. The other five solver implementations require exactly two species.

For the two Active-Filtered solvers, `PairEnergiesFile` accepts a matrix of `NSpecies` whitespace-separated finite bond energies on each of `NSpecies` rows. The axes are species labels 0 through `NSpecies-1`; both triangles must match. Its entries use the energy units of `kT`. When the option is absent, the default bond energy is `-Ea/2` for like species and zero for unlike species. See the [ternary pair-energy example](../examples/ternary_pair_energies/README.md) for a runnable input and a binary matrix example.

## `output/CalcData.csv`

`CalcData.csv` is the checkpoint schedule and progress record. The public examples ship a matching `CalcData.template.csv`; copy the template back before repeating a completed run.

For `NSpecies=2`, the current row layout is:

```text
requested_mcs ; bond_number ; record_count ; legacy_time_ms ; jumps_in_record ; atom_count_0 ; atom_count_1 ;
```

Important notes:

- column 0 is the requested common-MCS checkpoint; values must be non-negative and nondecreasing;
- column 1 being non-zero marks a previously completed checkpoint in the resume workflow;
- blank lines are ignored rather than interpreted as extra zero-valued checkpoint rows;
- column 3 holds the legacy process-time field in milliseconds;
- solver-independent benchmark timing is written to `evaluation/Benchmark.csv`.

### Reusing a native run directory

After validating the schedule and initializing the system, the worker preserves prior native evaluation products in the first available sibling directory named `evaluation.previous-1`, `evaluation.previous-2`, and so on. It regenerates the requested products in `evaluation/`. Other files, including notes inside native export directories, stay in place. Profiling retains its exclusive output directory, and a live session retains its exclusive accepted-event log. Keep the earlier directory when comparing results. Use separate run directories for concurrently executing workers.

On the supported Windows build, a packed checkpoint filename represents whole MCS from 0 through 4,294,967,295 inclusive. Native legacy schedule rows and scheduled exact checkpoints must fit before the worker creates files or extracts archives. A scheduled scalar or frame alone needs no packed filename. The existing exact-clock batch advance also enforces the worker filename-width limit and its independent integer attempt-count limit. A scheduled mean-clock scalar/frame target alone may exceed the filename width. Requested legacy products are checked through file close. On a write failure the worker reports the path and exits with an error. Earlier completed outputs and any partial products from that failed record remain available for inspection.

## `evaluation/Benchmark.csv`

Enable with:

```text
EvalParam=" Benchmark ";
```

The file contains, at each checkpoint:

- requested checkpoint and internal common-MCS coordinate;
- internally maintained unlike-bond count;
- independent FCC unlike-bond recount;
- interface density;
- proposal/selected and accepted/executed event counters;
- structural-null and probability-evaluation counters;
- Active-Filtered/list-update counters where relevant;
- cumulative KMC advancement and view synchronization time;
- total lattice size and species populations.

Frame materialization and synchronization of the legacy view contribute to the evolution roll-up. Scheduled native scalars also report advance-only time. [Timer boundaries](native-observations.md#timer-boundaries-and-legacy-evaluations)

## Packed snapshots and restart semantics

In a legacy recorded-row run, each requested checkpoint writes a packed lattice. At completion its checkpoints are consolidated into the following archive. Public scheduled runs export frames and exact restart checkpoints independently. [Scheduled products](native-observations.md)

```text
output/bit/data.zip
```

With the default clock a new process reloads the packed lattice and initializes its random engine from `Seed`. Generic and BinaryNN can also use `AttemptClock="exact";`. This mode records a continuation file for each packed lattice in the archive. To continue the same exact-clock trajectory, keep the model inputs, archive and completed rows of `output/CalcData.csv`, append the new checkpoint rows and run the same executable again. [Exact clock and checkpoint ordering](exact-attempt-clock.md)

## Optional output tokens

The release-validated output tokens are grouped as follows.

Simulation / morphology observables:

```text
Benchmark
ClusterDistribution
AxialCompositionProfile
CylindricalCompositionProfile
SphericalCompositionProfile
ProjectedCompositionXZ
```

State / visualization exports:

```text
Rasmol
OnefileRasmol
BlenderSimple
WriteCSV
```

For example:

```text
EvalParam=" Benchmark ClusterDistribution AxialCompositionProfile CylindricalCompositionProfile SphericalCompositionProfile ProjectedCompositionXZ Rasmol OnefileRasmol BlenderSimple WriteCSV ";
AxialCompositionProfileAxis="X";
CylindricalCompositionProfileAxis="X";
```

See [`output-features.md`](output-features.md) for exact files, conventions and validation status.

## Output timing

Output/evaluation work can be much more expensive than the solver step for small systems. For performance comparisons, use the benchmark timer and keep output policy controlled. The included `benchmark/` helper compares only the six in-code solvers.
## Optional particle tracking for the two active-filtered solvers

`KMCActiveFilteredGeneric` and `KMCActiveFilteredBinaryNN` accept an optional `ParticleTracking` setting in `nanokmc.in`.

| Input value | Behaviour |
|---|---|
| `ParticleTracking="auto";` or omitted | Track particles for the existing WriteCSV, Rasmol, OnefileRasmol and BlenderSimple exports to preserve their row ordering. Use site occupations alone for benchmark, profile, cluster and packed-configuration outputs. |
| `ParticleTracking="off";` | Track species at fixed sites. Coordinate exports visit sites in fixed order and apply the usual species and output filters. Rows represent sites. They cannot be used to follow a tagged particle. |
| `ParticleTracking="on";` | Track the identity of each particle during evolution. Preserve particle traversal order for coordinate exports. |

For phase separation with site-resolved CSV output, use `ParticleTracking="off";` together with the existing `WriteCSV` option. A run with only morphology or benchmark outputs uses this mode automatically. The log records the resolved mode. The legacy packed checkpoint stores occupation; restarting it reconstructs the initial particle numbering for the restarted segment. The four other solver routes keep their existing state conventions and accept no tracking override.
