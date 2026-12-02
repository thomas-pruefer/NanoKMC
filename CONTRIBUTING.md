# Contributing to NanoKMC

The development reference for this source is identified in `CITATION.cff`. Changes should preserve
scientific correspondence, documented interfaces, and reproducibility before
optimizing convenience or performance.

## Before submitting a change

From the repository root, configure the CMake project under `source/` with Python available.
Use fresh build directories outside this checkout. List the registered tests before
running them. Check the expected inventory for the build mode in [scientific validation](source/docs/validation.md).

```bash
cmake -S source -B ../nanokmc-build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build ../nanokmc-build
ctest --test-dir ../nanokmc-build -N
ctest --test-dir ../nanokmc-build --output-on-failure
```

When a change may affect manuscript benchmark timings, additionally test the
frozen benchmark compiler policy:

```bash
cmake -S source -B ../nanokmc-build-paper -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DNANOKMC_PAPER_BUILD=ON
cmake --build ../nanokmc-build-paper
ctest --test-dir ../nanokmc-build-paper --output-on-failure
```

On Windows/MSYS2, `source\scripts\windows\build_and_test.bat` builds/tests the normal
release and `source\scripts\windows\build_and_test.bat paper` selects the frozen
benchmark compiler policy. See the [Windows build instructions](source/docs/windows-msys2.md) for UCRT64 tool and test prerequisites.

## Scientific invariants

Changes to the six public solvers should preserve their documented proposal/
selection semantics, acceptance rule, and common-MCS mapping. In particular:

- `KMCClassical` must remain a blind random site-neighbour proposal baseline;
- the two Active-Filtered backends must share the same structural candidate
  population and selection/clock semantics;
- Active-Filtered structural selection must not use energetic information;
- `KMCPartialFilterOptimized`, `KMCRateCategoryOptimized`, and
  `KMCExactClassOptimized` are literature/reference architectures and should
  not be reframed as NanoKMC inventions;
- output/evaluation code must not mutate the subsequent KMC trajectory.

If a change intentionally alters one of these invariants, document it as a
method/model change rather than a refactor.

## Performance changes

Do not infer solver speed rankings from parallel batch wall time. Parallel
launchers are useful for correctness and trajectory generation, but controlled
performance timing should use sequential single-core runs on a documented host.

A performance optimization should be accompanied by a correctness regression
check. When deterministic list/RNG ordering is unchanged, same-seed comparison
is useful; otherwise statistical/observable correspondence is the scientific
criterion.

## Literature and comments

Comments should explain non-obvious algorithmic invariants, data-structure
intent, extension boundaries, and scientific provenance rather than restating
C++ syntax. New claims about algorithmic novelty should be checked against
`source/docs/literature.md` and the associated literature.

## Public interface

The installed executable and Python case helpers share the manifest, validation, model-selection and output contracts. The six native solver identifiers and legacy run-directory reader serve existing cases and validators. Test changes to either interface against its consumers. [Case interface](source/docs/case-interface.md) · [Native extensions](source/docs/extending.md)

## Conventions for scientific source changes

- Use the checked-in C++17 and EditorConfig settings on the passage being maintained. The
  native style uses four spaces, left-aligned pointer declarations and a 100-column target.
  Keep stencil directions, table dimensions and counter groups readable together. Review
  whitespace changes independently of arithmetic or control-flow changes.
- Name the quantity at its boundary. A fixed site ID indexes an occupation. A tracked
  particle ID follows a particle through exchanges. Distinguish original opportunities,
  selected proposals and accepted exchanges. Give a clock value its unit, and specify
  whether it is a requested target, reached coordinate or pending wait.
- Document a cache at the update that owns it. State which occupations the hook sees,
  which entries it repairs, and what must survive a restart. Preserve the order of
  random draws, dense rows and floating-point operations when working on seeded paths.
- For reported work, identify the measurement window and whether the quantity was
  counted, derived from an invariant or estimated from samples. Cite the applicable
  model and profiling mode. An absent value in a sparse observation has scientific meaning.
- Keep Python interface documentation close to its public entry point. State the
  supported layout, units, output location and missing values. The installed case,
  session, estimator and archive helpers are hashed into the worker identity. Editing
  even a docstring there requires a fresh bundle identity and matching worker.
- Match verification to the change. Execute an edited recipe in a fresh working directory.
  For a plotted observable, exercise its units, selections and last bin. For a native
  comment change, check preprocessing under both actual worker configurations, including
  line-sensitive diagnostics, before reusing scientific or performance evidence.

The [architecture guide](source/docs/architecture.md) follows the factory through selection,
acceptance and local repair. The [extension guide](source/docs/extending.md) identifies who
owns mutable state and how to trace it into a session, checkpoint or offline result.

Report reproducible issues or propose a change through [NanoKMC Issues](https://github.com/thomas-pruefer/NanoKMC/issues).
