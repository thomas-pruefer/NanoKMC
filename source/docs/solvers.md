# Solver reference

## `KMCClassical`

**Family:** blind/random proposal Kawasaki KMC.

**Proposal population:** all oriented site-neighbour proposals. A lattice site is selected uniformly, followed by one of its 12 FCC nearest neighbours.

**Structural nulls:** same-species pairs are rejected immediately.

**Post-selection:** unlike pairs use the same binary symmetric NN Metropolis rule as the other benchmark solvers.

**Clock:** `1/N` common MCS per proposal, so one MCS is `N` random site-neighbour attempts.

Classical supports the binary, fully occupied periodic FCC benchmark law with power-of-two half-grid extents and the mean clock. The native trial reads the packed site labels. For an unlike pair the mutual bond stays unlike and the four common neighbours cancel in the exchange energy. Seven exterior neighbours at each end determine the signed Metropolis class and the change in the unlike-bond count. A zero or downhill class uses unit probability. The method maintains no eligible-bond list or neighbour-count cache.

Select `method = "classical"` in a compatible public case. The shared batch interface supports independently scheduled scalars and occupation frames, as well as optional profiling on the instrumented worker. The [supported models table](known-limitations.md) describes input and continuation limits.

## `KMCActiveFilteredGeneric`

**Family:** NanoKMC Active-Filtered.

**Candidate population:** all exchange edges whose two endpoint labels form a permitted unlike pair on the declared graph.

**Selection:** uniform over active bonds.

For the homogeneous fixed-FCC pair energy the Generic backend reads seven exclusive neighbours on each side of the bond and applies Metropolis. Other geometries, site/edge/shell energies and ordered tables select their compatible evaluator. The initialized worker reports that evaluator in `resolved.json`.

**Clock:** `z/(2B)` mean MCS for coordination `z` and the pre-proposal eligible bond count `B`, giving `6/B` on FCC. Exact attempted time counts original opportunities and preserves the remaining wait at observations. [Exact clock](exact-attempt-clock.md)

Generic accepts 2–16 species. A symmetric `PairEnergiesFile` sets the energy of each pair of labels. Without it, like-species bonds have energy `-Ea/2` and unlike bonds have energy zero. `SpeciesFractions` samples a fresh multi-species mixture. See the [ternary example](../examples/ternary_pair_energies/README.md).

## `KMCActiveFilteredBinaryNN`

**Family:** same NanoKMC Active-Filtered method.

**Candidate population / selection / clock:** identical to Generic.

**Post-selection:** compatible homogeneous binary NN models use a cached coordination descriptor. An explicit binary variation with an ordered positional or heterogeneous law executes that law's compatible evaluator.

BinaryNN accepts exactly two species and the same homogeneous symmetric pair-energy input as Generic. It indexes precomputed Metropolis probabilities by the signed change in the unlike-bond count divided by two, covering ordering and phase-separating interactions.

This is the performance-oriented binary specialization of the Active-Filtered method.

## `KMCPartialFilterOptimized`

**Family:** intermediate partial structural filtering.

**Literature anchor:** Bortz, Kalos & Lebowitz (1975), especially the Appendix-A binary-alloy procedure. See [`literature.md`](literature.md).

Set `run.method = "partial_filter"` for the binary, fully occupied periodic FCC benchmark law. The solver draws one eligible species-0 (A) atom uniformly from a dense list, then one of its twelve neighbors uniformly. The mean clock credits `1/(2 M_A)` for each proposal using the eligible A population before the draw. A same-species partner produces a structural null. An unlike partner receives the binary Metropolis test. The native identities follow the moving atoms.

After an exchange the moving A stays eligible beside the exchanged B. The two endpoint neighbor counts change and the four shared neighbors keep their counts. The solver updates seven exterior sites per endpoint, retaining the original site visitation order for additions and swap-deletions. Enabled profiling credits 16 actual count writes, 14 exterior discovery incidences and the number of unique A identities queued for list refresh. Each queued identity changes membership. The Refresh phase includes count writes and threshold tests. Affected resolves the crossing sites to eligible-list edits, which are applied during Refresh. Binary occupations, temperature, energy scale, allowed rectangular box dimensions and batch scalar/frame schedules are selected through the common case interface.

This solver is included as a controlled in-code comparison architecture, not as another NanoKMC Active-Filtered backend.

## `KMCRateCategoryOptimized`

**Family:** rate-informed intermediate / coarse rate-category rejection.

**Literature anchors:** Schulze's inverted-list rejection architecture and the Saum–Schulze–Ratsch rate-category study. See [`literature.md`](literature.md).

The bundled binary FCC NN benchmark has eight exact Metropolis classes. The release setting `RateCategoryCount=4` groups these as `{0,1}`, `{2,3}`, `{4,5}`, and `{6,7}`. Each category stores only active bonds whose exact rate lies in that group and is assigned the upper probability `p_hat_g` of the group.

A category is selected with weight `N_g p_hat_g`, a bond is selected uniformly inside it, and only then is the selected bond's exact class evaluated. The bond executes with residual probability `p_exact/p_hat_g`. Thus the solver maintains more energetic preselection information than NanoKMC Active-Filtered but less than `KMCExactClassOptimized`, and it deliberately retains rejection.

The common-MCS increment is `6/Qhat`, with `Qhat = sum_g N_g p_hat_g`. Supported `RateCategoryCount` values are `1`, `2`, `4`, and `8`; `4` is the default validated comparison setting. `M=1` is the single-majorant limit, while `M=8` becomes the exact-class rejection-free limit for the bundled eight-class model.

After an accepted exchange, a method-local stencil in the periodic box visits the affected canonical bonds in their original order. The solver updates the 16 net-changing zero-neighbour counts and refreshes a bond when an endpoint changes species, or when its endpoint count increments differ and it was previously active. Four common neighbours keep their counts. Category insertion, swap-delete removal, floating majorant update order and the periodic 65,536-accept re-sum retain their original conventions.

For enabled profiling, `cache_updates` counts writes to cached neighbour counts, `incidence_visits` counts precomputed geometrically eligible bond entries visited, and `affected_items` counts bonds passed to the differential category refresh. The latter includes tested bonds whose category remains unchanged. `reclassifications` counts transfers between two active categories. `energy_evaluations` counts the selected proposal's residual rate decision.

This is a controlled literature/reference architecture, not a NanoKMC method.

## `KMCExactClassOptimized`

**Family:** exact finite-rate-class / rejection-free event selection.

**Literature anchors:** BKL/n-fold, Sadiq's active-bond exact-class construction, and finite-rate-class/list implementations such as Schulze (2002). See [`literature.md`](literature.md).

Current unlike bonds are assigned to one of eight exact Metropolis-rate classes for the symmetric binary FCC benchmark. A class is selected with weight `N_c p_c`, then a bond uniformly within the class. The selected event executes without a subsequent Metropolis rejection. The mean common-MCS increment is `6/Q` with `Q = sum_c N_c p_c`.

The engine keeps one fixed-site table of 12 neighbours and six ordered incidence plans, one per canonical bond orientation. An exchange updates the 16 zero-neighbour counts with a net change. The four shared neighbours keep their counts. A fixed-label unlike bond needs a new exact class only if its endpoint count increments differ. Every bond touching an exchanged label is also checked. The retained order preserves swap-delete class rows, append order, and the sequence of floating-point updates to `Q`. A full resummation every 65,536 accepted moves bounds drift. The neighbour table uses 96 bytes per site on the qualified Windows x64 build.

### Weighted mean-clock support

Exact-Class and Rate-Category require finite `Ea >= 0`, finite `kT > 0` and a
representable positive rate for each of the eight physical classes, including
unoccupied classes. Rate-Category takes its upper probabilities directly from
that table. A numerically zero rate for a nonempty catalogue is an error.
An empty catalogue with zero weight and zero credit remains absorbing.

At initialization and before each proposal, the worker checks the cached
credit with the current fractional clock balance. It accepts at most 1,000,000
whole-MCS crossings per proposal, computed after floating-point addition of
the credit and carried remainder. The whole-step counter must have room for
all crossings. This operational limit bounds the work of draining one proposal.
An unsafe proposal raises an error before selection. An admitted proposal
receives its entire original credit, including overshoot of an output target
and credit for a rejected Rate-Category proposal.

## Scientific naming policy

The words `Optimized` in the literature/reference solvers describe implementation optimization inside this common benchmark code base. They do **not** imply that the underlying literature algorithm families were invented by NanoKMC. Likewise, `Generic` and `BinaryNN` are two acceptance backends of one Active-Filtered structural method, not two different KMC families.
