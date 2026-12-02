# Build ordinary and profiling workers

Both workers come from the same NanoKMC 1.0.0 checkout. Start in its root with the [normal Release prerequisites](../source/docs/reproducibility.md#normal-software-build). Keep the same compiler, build type and optimisation policy across the pair. In PowerShell:

```powershell
cmake -S source -B ../nanokmc-build -G Ninja -DCMAKE_BUILD_TYPE=Release -DNANOKMC_COMPONENT_PROFILE=OFF
cmake --build ../nanokmc-build
cmake --install ../nanokmc-build --prefix ../nanokmc-install
cmake -S source -B ../nanokmc-profile -G Ninja -DCMAKE_BUILD_TYPE=Release -DNANOKMC_COMPONENT_PROFILE=ON
cmake --build ../nanokmc-profile
cmake --install ../nanokmc-profile --prefix ../nanokmc-install/profiling
$env:NANOKMC_HOME = (Resolve-Path ../nanokmc-install).Path
$env:NANOKMC_WORKER = Join-Path $env:NANOKMC_HOME 'bin/nanokmc.exe'
$env:NANOKMC_PROFILE_WORKER = Join-Path $env:NANOKMC_HOME 'profiling/bin/nanokmc.exe'
```

The ordinary build supports `off`. The profiling-capable build supports `off`, `summary` and, on supported Windows systems, `detailed`. The case adapter verifies the selected executable's protocol and its adjacent helpers. Keep the toolchain runtime on PATH. The [profiling guide](../source/docs/profiling.md) explains measurement modes and core requirements.

E10's shipped measurements identify the 0.2.0-rc.1 workers and frozen compiler policy used for those runs. A new measurement records the identities of the two supplied workers. See the [E10 study](../examples/E10_SolverProfiling/README.md).
