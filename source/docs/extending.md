# Extending NanoKMC

For a supported topology, species set, symmetric mask, physical Hamiltonian or tabulated local law, supply the corresponding data in the case. Code changes are needed for a new evaluator, trial procedure or event family. The shared filtered engine owns candidate selection, RNG advancement, exchanges and structural-list repair. [Supported input models](case-interface.md)

## Following a case through the source

To trace an existing case before choosing an extension, follow these ownership boundaries.

| Question | Where to look |
|---|---|
| Which implementation received the case? | The factory in `src/main.cpp` resolves the method, variation, geometry and law. The public run receipt records the concrete evaluator. The [factory walkthrough](architecture.md) explains branches that share a public solver ID. |
| Who owns the live state? | `SystemClass` holds the simulation RNG, counters and packed storage. `SystemKMCActiveFilteredBase` owns the active rows, reverse map and live site occupations. The selected evaluator owns any additional descriptors. |
| What happens at an observation? | Follow the schedule in `src/main.cpp` into advancement, scalar sampling, frame materialization or checkpoint publication. Only the exact attempted-clock route serializes the pending wait and active-row order for pathwise continuation. [Observation and restart contract](native-observations.md) |
| How do session edits reach those same data? | The protocol handler in `src/NanoKMCSession.cpp` decodes a complete command. `SessionApply` in `src/SystemKMCSessionEdits.cpp` validates the batch and refreshes affected edges using the final labels. A controller owns its separate intervention schedule and RNG. [Session API](exchange-session.md) |
| How does saved state reach an analysis? | The [result reader](../offline/nanokmc_results.py) joins scalar rows to occupation frames by byte offset. Site IDs stay fixed across frames. A frame ordinal distinguishes edit snapshots taken at the same original attempt. The [reader contract](../offline/RESULTS.md) defines the time, geometry and units supplied to exporters. |

## New local Hamiltonians

A public case takes a symmetric `law.pair_matrix`; a legacy native directory accepts `PairEnergiesFile`. For a custom FCC evaluator that reads current occupations directly, derive from `WithoutOccupationCache<SystemKMCActiveFilteredGeneric>`, register the derived class in the solver factory, and override the following method.

```cpp
double AcceptanceProbabilityFromEnvironment(
    const LocalPairEnvironment& env) override;
```

`LocalPairEnvironment` contains the two selected sites/species, selected bond direction, and ordered nearest-neighbour site/species arrays around both endpoints. A derived evaluator can therefore distinguish arrangements having the same composition but different directional patterns.

The shared structural engine lists the permitted unlike exchange edges and selects a row uniformly. The evaluator reads the endpoints and their environment after selection. A rejected proposal returns before either labels or evaluator descriptors change.

## Multi-species models

The built-in Generic solver accepts 2–16 species with a symmetric pair-energy matrix. Use `SpeciesFractions` to sample an initial random composition, or load a compatible packed occupation to specify a spatial arrangement. The [three-species example](../examples/ternary_pair_energies/README.md) runs from ordinary text inputs. The other five shipped solvers require exactly two species.

## New optimized acceptance backends

For a model with a mutable occupation-dependent descriptor, derive directly from `SystemKMCActiveFilteredBase`, its ordered FCC environment extension `SystemKMCActiveFilteredGeneric`, or the configured-geometry extension `SystemKMCLocalHamiltonian`. Implement the acceptance law and the following cache lifecycle on the individual simulation instance.

```cpp
void InitializeAcceptanceState() override;
void BeforeAcceptedLabelSwap(std::uint32_t first, std::uint32_t second,
                             int oldFirst, int oldSecond, int direction) noexcept override;
void BeforeExternalRelabel(std::uint32_t site, int oldLabel, int newLabel) noexcept override;
```

Initialization builds caches from the loaded occupations, topology and parameters. The exact checkpoint loader then restores active-list order, counters, pending wait, particle identities when enabled, and the RNG. Occupation-derived caches need no separate serialization when they can be reconstructed exactly from those inputs.

An accepted swap calls `BeforeAcceptedLabelSwap` once while both endpoint occupations still contain the supplied old labels. The engine commits the labels and repairs both endpoint neighbourhoods. The evaluator owns its descriptor updates. The engine owns identities, occupations, candidate membership and counts. Evaluation and cache hooks consume no additional random draws.

An external edit validates the entire batch, sorts it by site and drops unchanged labels before committing. For each effective site in ascending order, `BeforeExternalRelabel` sees that site's old occupation and any earlier committed sites. The engine then updates inventory and the label. After the final edit, the engine repairs membership for affected bonds using the final labels and discards the old waiting time. Empty and ineffective batches preserve the pending wait and list order. Both mutation hooks must complete without allocation or failure once the commit begins.

The fixed-FCC and configured BinaryNN evaluators maintain species-1 neighbour counts on both update paths. Evaluators that read occupations directly can opt into `WithoutOccupationCache`, including models with immutable cutoff tables or topology stencils initialized once per run. The two no-op mutation hooks in this policy are final.

## Profiling a custom implementation

In a profiler-capable build, a concrete type binds the enabled native trial once at an advancement boundary. A new evaluator retaining the shared filtered trial may explicitly return `BindFilteredTrial<MyConcreteType>(mode)` from `BindProfileTrial(nkprofile::Mode mode) const`. A class overriding the whole ordinary `JumpAttempt()` must bind its own equivalent trial for each enabled mode, with the same RNG draws, clock bookkeeping, labels and acceptance behavior. Use `RequireProfileTrialOwner<MyConcreteType>()` when binding a type that can be further derived. An unrecognized derived implementation is rejected during setup if profiling is requested. Exercise ordinary, instrumented-off, summary and detailed behavior before describing an extension as profile-compatible.

Work credits describe operations performed by that implementation. The validated fixed-FCC cached binary implementation derives 24 endpoint incidences, 22 exterior bond tests and 16 cache writes per accepted exchange. These identities require the unrestricted, nondegenerate fixed geometry, the exact endpoint scans and the matching cache hook. A subclass with a different descriptor or update algorithm must count its actual work and verify progress prefixes and restart baselines. [Phases, counters and output](profiling.md)

## Geometry and event families

SC, primitive BCC, FCC and configurable periodic forward translations already use the shared selection procedure. Their degree and site count determine the filtered clock mapping. A different event type, a changing graph, or structural eligibility depending on remote sites requires a definition of the underlying proposal population and a complete affected-set repair rule. A vacancy exchanging with a neighbour is representable today as a site label with a symmetric exchange mask. [BCC vacancy example](../examples/case_bcc_vacancy/case.toml)
