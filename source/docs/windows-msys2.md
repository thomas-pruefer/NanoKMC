# Windows / MSYS2

For the 1.0.0 source checkout, use the [portable first calculation](quickstart.md) and [build guide](reproducibility.md). Commands that name the private researcher ZIP describe the archived binary distribution.

Start in the repository root, with the supplied `source/` and `tools/` directories alongside each other. These instructions use MSYS2 UCRT64 with GCC, CMake and Ninja. Have Python 3.11+ on PATH as `python`, or Python 3.10 with `tomli`. To run the distributed Windows binaries directly, see the [package quickstart](quickstart.md).

The optional convenience helper searches for MSYS2 under `C:\msys64` and `D:\msys64`, then configures, builds and runs the CTest suite with CMake/Ninja. It prints a fresh build location under the writable Windows temporary directory. Each launch owns its build, fixtures and CTest log.

Standard Release build:

```text
source\scripts\windows\build_and_test.bat
```

Paper compiler-policy build (`NANOKMC_PAPER_BUILD=ON`):

```text
source\scripts\windows\build_and_test.bat paper
```

The same operations can always be run directly from an MSYS2 UCRT64 shell:

```bash
cmake -S source -B ../nanokmc-build -G Ninja -DCMAKE_BUILD_TYPE=Release -DNANOKMC_PAPER_BUILD=OFF -DBUILD_TESTING=ON
cmake --build ../nanokmc-build
export PATH="$(cygpath -u "$PWD/../nanokmc-build/nanokmc_io/tools"):$PATH"
ctest --test-dir ../nanokmc-build -N
ctest --test-dir ../nanokmc-build --output-on-failure
cmake --install ../nanokmc-build --prefix ../nanokmc-install
```

Benchmark and validation helpers are Python scripts and are documented in the [internal comparison guide](../benchmark/README.md) and [validation guide](validation.md); separate batch wrappers are intentionally not maintained.
