# Changelog

## 1.0.0

The source release includes the six solver variants, CLI and Python interfaces, integrated optional profiling, and ten scientific examples. Examples record the selected build and can compare archived trajectories explicitly. Published example measurements retain their original executable provenance.

## 0.2.0-rc.1 · Private release candidate

- The C++ worker and matching Python case interface accept species, lattice, exchange mask, interaction law, clock and observation schedule from the same case description. The Generic backend supports 2–16 species on supported regular periodic lattices. BinaryNN uses cached counts on compatible two-species models. [Model support](source/docs/known-limitations.md)
- Scalar observations and occupation frames have independent schedules. Supported batch cases can record particle identities and accepted swaps. Exact attempted-clock Active-Filtered checkpoints preserve the random generator, structural list and pending wait for continuation. [Outputs and restart](source/docs/case-interface.md)
- A separate instrumented worker records work counters and segment times. Detailed phase sampling on Windows uses a second permitted physical core. The production timings in the profiling example come from the ordinary worker. [Profiling study](examples/E10_SolverProfiling/README.md)
- This source checkout includes ten reproducible scientific studies, the offline result reader, visualisation tools and the registered native and Python tests. The examples describe their external dependencies, compact reference data and longer calculation requirements. [Example collection](examples/README.md) · [Validation](source/docs/validation.md)
- Private Windows x86-64 researcher binaries use the frozen compiler policy. A normal Release source build uses the toolchain's Release defaults. The separate runtime-source companion is paired with the qualified binary archive. [Source builds](source/docs/reproducibility.md) · [Private access](docs/access-and-support.md) · [Runtime notices](THIRD_PARTY_NOTICES.md)

## 0.1.0 — 2026-09-23

First public research-software release of NanoKMC, including the validated
configuration used for the accompanying manuscript study.

Highlights:

- Six public FCC exchange-KMC solver architectures: Classical, Active-Filtered
  Generic, Active-Filtered BinaryNN, Partial-Filter, Rate-Category, and
  Exact-Class.
- Extensible Generic Active-Filtered local-environment interface for richer
  local Hamiltonians and multi-species extensions.
- Full `uint64_t` random-seed parsing with deterministic custom sampling from
  `std::mt19937_64`.
- Hardened input validation for packed-FCC dimensions, species count, thermal
  parameter, composition fraction, exact parameter-name matching, and
  checkpoint schedules.
- Blank lines in `CalcData.csv` are ignored safely instead of creating implicit
  zero-valued checkpoints.
- Reproducible CMake/C++17 build with a separate frozen manuscript-benchmark
  compiler-policy option.
- Regression validation for solver invariants, rate-category limits, input
  parsing, and documented output features.
- Example inputs, internal benchmark helper, scientific provenance, citation
  metadata, GitHub CI, cross-compiler validation, and sanitizer validation.
- Cleanup of demonstrably unused legacy members/debug fragments while retaining
  the validated lattice/storage and output machinery.
