# Platform support

NanoKMC 1.0.0 was built and tested on Windows x86-64 with MSYS2 UCRT64 GCC 16.2.0, using normal Release settings. The ordinary and profiling-capable workers were built separately from the same source. No 1.0.0 binary is supplied in this source checkout.

An independent Linux review tested the assembled **0.2.0-rc.1** repository with GCC 14.2.0, CMake 4.5.1, Ninja 1.13.2 and Python 3.12.16, using normal Release settings. All 25 ordinary and 26 instrumented CTests passed, as did CLI and Python first use and summary profiling. This is supplementary evidence for the RC source. Linux and macOS builds of 1.0.0 have not been qualified here.

### Earlier platform evidence

| Target | Source and build route | Recorded compilation | Scientific and workflow evidence | Public candidate binary |
|---|---|---|---|---|
| Windows x86-64, GCC/MSYS2 UCRT64 | C++17, CMake and Ninja. Both worker modes have native Windows launch and archive paths. | Both modes built with GCC 16.2.0 under the accepted paper policy. | The accepted readability parent passed 25 ordinary and 26 instrumented CTests, bounded six-solver comparisons, exact continuation and an extracted-package CLI/Python workflow. | None. A private Windows review ZIP is available in the development project. |
| Linux x86-64, GCC | C++17 and POSIX process/archive paths. The repository workflow describes an ordinary GCC paper build. | An independent discussion-environment test reported a successful ordinary Linux build of the unchanged readability parent using GCC 14.2.0. The report gives no separate CPU architecture receipt. | All 25 registered CTests reportedly passed in that build. This supplementary result covers that parent and ordinary configuration. The primary build log, executable digest and test-name receipt were not supplied with the report. | None |
| Linux x86-64, Clang | Ordinary Release and a separate Debug sanitizer configuration are specified in the workflow. | Unverified for this candidate. | No candidate Clang scientific qualification recorded. | None |
| macOS Intel (x86-64), Apple Clang | Candidate source-build route through the POSIX branches. | Unverified. | No Intel macOS scientific or installed CLI qualification recorded. | None |
| macOS Apple Silicon (arm64), Apple Clang | Same source route. Architecture and toolchain require a separate build record. | Unverified. | No native arm64 macOS scientific or installed CLI qualification recorded. | None |
| Other Unix-like systems | Potential ordinary source builds on targets with the required C++17 library, POSIX process calls, shell and archive utilities. | Unverified. | Requires a named OS, architecture and compiler and a successful suite on that combination. | None |

### Source-build prerequisites

Keep the snapshot's `source/` and `tools/` directories together. Run CMake from the directory containing `CMakeLists.txt`; it requires version 3.16 or later and C++17. For a scientific CTest run, enable testing and check the Python-enabled test inventory. The case launcher calls `python` on Windows and `python3` on POSIX. Python 3.11+ provides standard-library TOML support. Python 3.10 requires the documented TOML fallback. Plotting and viewer packages are separate dependencies. [Build guide](reproducibility.md) · [Validation inventory](validation.md) · [Case and Python quickstart](quickstart.md)

The installed worker checks the digest of its companion bundle. Windows builds bind six Python helpers plus the three Windows archive helpers. POSIX builds bind the six Python helpers and invoke the host's `zip` and `unzip` through a child shell. Install each worker with its own adjacent `nanokmc_io/`. For macOS or another system without `/proc/self/exe`, invoke the installed worker by its actual absolute path. The launcher falls back to the absolute form of `argv[0]`; a bare command on PATH or a symlink can lead it to search for companions in a different directory.

The conditioning check uses the target compiler's `long double` precision. Legacy packed checkpoint filename coordinates must fit the target's `unsigned long`. Record these properties when qualifying a new architecture. Qualify same-seed continuation on each target using its matched worker and helpers. [Physical input limits](physics-model.md) · [Restart files](native-observations.md)

### Profiling

The ordinary build omits the collector. An instrumented build adds a thread dependency and requires a lock-free atomic phase label. Summary mode records counters and segment timings. On POSIX the summary code leaves CPU assignment unmeasured. Summary on a new platform still needs an executed test.

Detailed sampling is implemented only for Windows. It binds the worker and observer to separate permitted physical cores in processor group zero and uses a high-resolution waitable timer. Other platforms explicitly reject detailed mode. Passing the instrumented extension-binding CTest does not exercise a live observer. A Windows detailed-mode claim requires a run on hardware that satisfies the affinity and timer requirements. [Profiler modes and measurement limits](profiling.md)
