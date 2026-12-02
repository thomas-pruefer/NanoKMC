# Reproducibility guide

Six native implementations share the binary FCC phase-separation benchmark. Newman–Barkema Generic and BinaryNN also support the periodic regular exchange models listed in the case interface. Preserve the case, referenced data, resolved description, outputs and worker/tool hashes. The archived manuscript release and external benchmark remain distinct evidence for the earlier code. [Current case format](case-interface.md) · [Supported models](known-limitations.md)

## 1. Choose a worker and a working directory

Run the build commands below from the repository root, which contains `source/CMakeLists.txt` and the sibling `tools/` directory. CMake 3.16+, a C++17 compiler and a generator are required. The commands shown use Ninja. Python 3.11+ includes the TOML reader used by the case interface; Python 3.10 needs `tomli`. Expose the selected interpreter as `python` on Windows or `python3` on POSIX. POSIX native archive workflows require `zip` and `unzip`. On Windows use the UCRT64 toolchain and keep its runtime DLL directory on PATH when running a source-built worker.

Use fresh external build, installation and results directories. The two build modes below produce separate trees. The private Windows researcher ZIP contains separately qualified workers compiled with the frozen policy and ships their runtime libraries.

## 2. Build modes

### Normal software build

```bash
cmake -S source -B ../nanokmc-build -G Ninja -DCMAKE_BUILD_TYPE=Release -DNANOKMC_PAPER_BUILD=OFF -DBUILD_TESTING=ON
cmake --build ../nanokmc-build
```

This uses the toolchain's normal Release optimisation policy. Once the tests below pass, install the executable and its matching Python helpers together.

```bash
cmake --install ../nanokmc-build --prefix ../nanokmc-install
```

From the repository root, run the BCC case in a fresh directory:

```bash
../nanokmc-install/bin/nanokmc case source/examples/case_bcc_vacancy --output ../nanokmc-bcc-results
```

Windows uses `../nanokmc-install/bin/nanokmc.exe`. The source install contains the worker and its bound helpers; the example inputs, offline reader and documentation live in this checkout. With absolute executable, case and output paths the command also works from another directory. To use the [installed Python interface](quickstart.md#run-from-python), set `NANOKMC_BIN` to the absolute installed `bin` path, `NANOKMC_EXAMPLE` to the absolute checkout path of `source/examples/case_bcc_vacancy`, and `NANOKMC_RESULTS` to a fresh writable output directory outside the checkout. The private researcher ZIP instead supplies its example inputs and offline tools beside `bin/`.

### Frozen manuscript compiler policy

```bash
cmake -S source -B ../nanokmc-paper -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DNANOKMC_PAPER_BUILD=ON
cmake --build ../nanokmc-paper
```

For GCC/Clang this explicitly selects `-O1` and `NDEBUG`. Performance values should be compared only with compiler/toolchain and host metadata recorded for the corresponding benchmark campaign.

## 3. Randomness and checkpoints

NanoKMC uses `std::mt19937_64` with an explicit `uint64_t` seed. The accepted input range is the full `0 .. 2^64-1` range. The code uses custom rejection sampling for integer indices and a fixed 53-bit conversion for unit-uniform doubles rather than implementation-defined standard-library distributions.

Each simulation owns its generator. Independent instances using the same seed start the same random sequence. Scheduled observations use the same live simulation throughout an advance series, preserving both the RNG and the mean-clock remainder or exact pending wait. The legacy recorded-row driver explicitly transfers the run's generator when it reconstructs the solver. A fresh mean-clock run initialized from saved occupations starts at the configured seed. Exact discrete-attempt continuation also restores the saved engine, pending wait, active-list order, counters and optional particle mapping from the matching sidecar. [Exact attempt restarts](exact-attempt-clock.md)

Same-seed identity is used as a strong regression test when two code paths are expected to consume randomness in the same order. It is not a universal requirement for scientifically equivalent solver implementations.

## 4. Validation

From the repository root, list and run the complete ordinary suite. A Python-enabled ordinary build registers 25 tests. On Windows follow the [UCRT64 test command](windows-msys2.md), which sets PATH for the native archive wrappers.

```bash
ctest --test-dir ../nanokmc-build -N
ctest --test-dir ../nanokmc-build --output-on-failure
```

The registered tests cover:

- CLI availability;
- all six public solvers;
- structural unlike-bond recounting;
- species conservation;
- Active-Filtered Generic/BinaryNN same-seed non-timing equivalence;
- exact-class rejection-free execution;
- rate-category limiting cases;
- native output generation and profile normalization;
- configurable profile axes;
- full `uint64_t` seed parsing;
- exact input-key matching;
- blank-line-safe checkpoint parsing and nondecreasing checkpoint schedules;
- safe rejection of invalid packed-lattice dimensions.

The source includes a CI configuration for sanitizer checks. The local binary release qualifies the Windows x64 build and workflows identified with the release.

## 5. Timing boundary

In scheduled runs, `advance_seconds` measures the native advancement loop. Comparative `evolution_seconds` also includes requested in-memory frame materialization and state synchronization. File serialization, public export, native initialization and observation formatting remain outside advancement. The native process and external adapter wall have wider, nested boundaries. Capture end-to-end wall around the entire adapter process when comparing throughput. The process-time column in native `CalcData.csv` is compatibility metadata.

Use the ordinary worker for production timings, pin comparable serial runs and record the build and output schedule. Instrumented collection-off and enabled modes have measured costs. Detailed samples attribute elapsed time of instrumented advancement. [Profiling boundaries and measured limits](profiling.md)

## 6. Scientific invariants

A refactor must not silently change:

- solver proposal/selection semantics;
- Active-Filtered structural eligibility;
- the distinction between structural preselection and post-selection energetics;
- common-MCS mappings;
- the bundled Hamiltonian when running the validated examples;
- output/evaluation non-interference with subsequent KMC evolution.

If a change intentionally alters one of these, it is a scientific method/model change and should be documented and revalidated as such.

## 7. Identifying the software

Record the source version, build options, toolchain, `--worker-info` output and run receipt. The receipt includes the actual executable digest. Cite version 1.0.0 when using this release. Historical acquisition records identify the executable that produced each archived dataset.
