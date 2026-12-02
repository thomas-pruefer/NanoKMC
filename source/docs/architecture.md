# Architecture

## Public solver architecture

| Component | Responsibility |
|---|---|
| [Native factory](../src/main.cpp) | `UseBinaryVariation` and `CreateSystem` map validated inputs to a method, variation and concrete evaluator. The worker logs the resolved tuple after initialization. |
| [SystemClass](../src/SystemClass.cpp) | Owns the simulation generator, packed lattice and advancement boundary. The clock determines which state an observation sees. |
| [Filtered base](../src/SystemKMCActiveFilteredBase.h) | Owns fixed-site labels, the canonical eligible list, its reverse index and the filtered trial. Each evaluator owns its acceptance descriptors. |
| [Generic](../src/SystemKMCActiveFilteredGeneric.cpp) and [BinaryNN](../src/SystemKMCActiveFilteredBinaryNN.cpp) | Read or cache local descriptors of a structurally selected bond. The evaluator map below covers the fixed-FCC, table and configured routes. |
| [Classical](../src/SystemKMCClassical.cpp) and [Partial-Filter](../src/SystemKMCPartialFilterOptimized.cpp) | Classical draws a site and a neighbour from the full FCC lattice. Partial-Filter draws a maintained eligible A particle and then one of its neighbours. Both can draw a structurally null proposal. |
| [Rate-Category](../src/SystemKMCRateCategoryOptimized.cpp) and [Exact-Class](../src/SystemKMCExactClassOptimized.cpp) | Select an energetic category or class followed by a member. The coarse method applies a residual test. The exact-class method commits each selected event. See their catalogue-based clocks in the [solver guide](solvers.md). |

The native factory resolves the requested method and variation against the geometry, species count and law, returning the concrete evaluator identity. The homogeneous fixed-FCC Generic pair model is one branch. The factory also selects configured regular, masked, local-table and cached binary evaluators. CLI, Python and sessions share this native decision.

## Active-Filtered structural engine

The shared engine implements the Newman-Barkema structural-filtering procedure. Newman and Barkema (1999) are the namesake reference. Paul, Puri and Rieger (2005, section III A) give an exchange-list application. The [literature guide](literature.md) identifies these sources and the corresponding time-normalization assumptions.

1. The chosen exchange graph is built once, using the fixed-FCC path or the configured regular translations.
2. A dense canonical list holds all exchange edges whose current endpoint labels are unlike and permitted by the mask.
3. A bond is selected uniformly from that list.
4. The compatible evaluator checks the model’s conditional acceptance.
5. On acceptance, `BeforeAcceptedLabelSwap` updates evaluator caches while both endpoint labels still have their old values. The engine then swaps the labels, repairs the incident edges and publishes the new population.
6. The mean clock credits `z/(2B)` MCS per selected proposal, using regular degree `z` and the eligible count `B` **before** the trial. On FCC this gives `6/B`. Rejections also consume this increment. The [exact clock](exact-attempt-clock.md) counts original trials, retaining the residual geometric wait across observation boundaries.

Every eligible key is equally likely regardless of the order of the rows. The actual row sequence determines which bond a given index draw selects. `RemoveActiveKey` moves the last key into the vacated row and fixes its inverse address. An exact checkpoint therefore saves the row sequence together with the RNG and pending wait.

## Precomputed FCC topology

For each fixed lattice site `q`, the engine stores the 12 NN site indices. Runtime neighbor lookup therefore becomes a contiguous integer lookup rather than repeated periodic-coordinate arithmetic.

SC, primitive BCC and custom periodic translations use the configured graph and the same structural procedure. The actual degree and endpoint neighbourhood determine how much maintenance each route performs.

## Differential active-set refresh

For an unrestricted FCC NN exchange, only bonds incident on either endpoint can change structural activity. Their shared bond stays unlike. The update visits the remaining 22 edges. In a binary system all 22 change membership. With additional species, only neighbours whose label matches one of the exchanging species require an update.

## Acceptance backends

### Generic

On unrestricted fixed FCC, the mutual bond and four common neighbours cancel from the exchange energy of a homogeneous symmetric pair law. The seven exclusive neighbours on each side determine the conditional acceptance. These physical branches apply to the Generic variation with no mask file, edge/site overrides or regular-local inputs. Packed storage supports 2 through 16 species.

| Physical input | Resolved evaluator | Origin of the conditional acceptance |
|---|---|---|
| Two species, default law or explicit pair matrix | `fcc_binary_spectator_counts` | The signed difference in exclusive species-1 counts, oriented by the first endpoint label, indexes 15 thresholds. |
| Three through five species, explicit pair matrix | `fcc_species_count_table` | At initialization the matrix and thermal energy generate thresholds for reachable count differences. The endpoint species pair and the first S-1 differences identify the entry for S species. |
| Six through sixteen species, explicit pair matrix | `fcc_species_spectator_counts` | Sum precomputed pair-energy differences over the exclusive neighbours, then apply Metropolis. |
| Three through sixteen species, default equal-bond law | `fcc_species_spectator_counts` | The change in equal-bond count indexes thresholds prepared at initialization. |

A supplied three-to-five-species [count table](fcc-count-exchange-probabilities.md) also resolves to `fcc_species_count_table`. Here the worker reads complete probabilities or converts signed energy changes to thresholds. A supplied binary [union-count table](fcc-exchange-inputs.md) selects `fcc_union_counts`, or `fcc_binary_spectator_counts` when its cutoffs reduce to the signed difference alone. A binary [ordered positional table](positional-exchange-input.md) selects `fcc_ordered_positions`. These native FCC tables require one supplied law without an explicit mask, pair matrix, site energy or edge energy.

The factory handles other Generic inputs before the fixed-FCC physical branches.

| Generic inputs | Resolved evaluator |
|---|---|
| Regular shells, stencil, local tables or mobility | `regular_local_law` in [SystemKMCCoreModels.cpp](../src/SystemKMCCoreModels.cpp). The [regular-local guide](regular-local-exchange.md) gives supported combinations. |
| Edge/site energies, or configured SC, BCC or custom geometry with a pair law | `incident_pair_energies` evaluates affected incident terms. Shared-neighbour cancellation assumes homogeneous interactions. |
| Native FCC with a mask file and a pair law | `fcc_masked_pair_energies`. The configured trial calls the ordered full-shell probability evaluator for each permitted candidate. |

`SystemKMCActiveFilteredGeneric::AcceptanceProbabilityFromEnvironment` reads the ordered endpoint shells. It also supplies an independent full-shell comparison for the reduced physical pair evaluator's audit. The concrete [count-table model](../src/SystemKMCFccCountModel.h) has its own setup and audit calculation. See the existing [physical input conditioning limits](physics-model.md).

### BinaryNN

`SystemKMCActiveFilteredBinaryNN` accepts a homogeneous symmetric two-species pair matrix, with the benchmark bond law as default. It stores a one-byte count of species-1 neighbours at each site. On the unrestricted nondegenerate fixed-FCC path, after an accepted exchange the two endpoint counts and seven further counts on each side change, for 16 updates. The difference of the two endpoint counts determines a signed energy class from −7 to +7. A 15-entry probability table handles either sign of the effective interaction and the zero-interaction case.

The count cache supplies the conditional acceptance after structural selection. The evaluator updates occupation-dependent counts on accepted exchanges and external session edits. Configured regular geometry has its own binary evaluator. Use the worker's resolved evaluator name when identifying the actual calculation.

## Classical baseline

`SystemKMCClassical` implements blind Kawasaki proposals without an active-event catalogue: select a site uniformly, select one of its 12 FCC neighbours uniformly, reject equal-species pairs, then apply the same Metropolis rule to unlike pairs. Its common clock is `1/N` MCS per proposal. The implementation computes the binary nearest-neighbour energy class directly from local coordination counts.

## Coarse rate-category reference architecture

`SystemKMCRateCategoryOptimized` shares only the fixed-topology/eight-rate utility base with the exact-class solver and occupies the rate-informed intermediate region between structural-only Active-Filtered selection and exact finite-rate classes. It stores each active bond only in one **coarse** category. Categories are selected with weight `N_g * p_hat_g`, a member is selected uniformly, and the selected bond is accepted with `p_exact / p_hat_g`. The default four-category partition of the eight binary FCC Metropolis classes is `{0,1}`, `{2,3}`, `{4,5}`, `{6,7}`.

The common-MCS increment is `6/Qhat`, where `Qhat = sum_g N_g p_hat_g`. `RateCategoryCount=1,2,4,8` is supported for controlled validation; the default validated setting is `4`.

## Provenance boundary

Dense lists, reverse addressing, local maintenance, partial filtering and finite rate classes have published precedents. NanoKMC's Newman-Barkema implementation maintains the complete structurally eligible population. The four reference solvers retain their own selection, rejection and time conventions. [Scientific provenance](literature.md)

## Diagnostic and observation boundaries

At a validation point, `ValidateBaseStateOrAbort` compares fixed-site labels with the synchronized packed lattice, checks tracked identities when enabled, recounts eligible edges, checks reverse row addresses and calls the evaluator's audit. `ActiveFilteredAudit`, `OptimizationAudit` and explicit live-session validation reach this path. A mismatch in the base checks prints context to standard error and calls `std::exit(2)`. The fixed-FCC Generic pair and binary cache audits also use this process-level diagnostic. Automatic objects in active frames are not unwound. Invalid model input normally travels through an exception, and some configured evaluator audits use `CoreModelInputError`. Embedding callers must account for both failure paths.

`FinishEvolutionInterval` synchronizes the packed lattice from the fixed-site labels and updates any tracked particle back-references. Scalars, occupation frames and restart products have distinct schedules and consumers. Follow the [observation contract](native-observations.md), [exact restart](exact-attempt-clock.md), [extension hooks](extending.md) and [profiling phases](profiling.md) when changing an observation boundary.
