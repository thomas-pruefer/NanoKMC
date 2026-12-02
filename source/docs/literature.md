# Scientific provenance and literature

NanoKMC implements and tests established exchange-KMC methods. Its implementation contribution is a shared structural-filtering procedure with input-defined exchange and acceptance models, compatible evaluator specializations and measured comparisons under specified clocks and workloads.

## Structural filtering and published implementations

Newman and Barkema, *Monte Carlo Methods in Statistical Physics* (1999), §10.3.1, pp. 279–280, describe the procedure behind NanoKMC's `newman_barkema` method name. They list anti-aligned nearest-neighbour pairs, select one uniformly, test the exchange, credit time using the list population before the exchange, and repair the list after a swap. Their following section (§10.3.2) also removes energetic rejections. NanoKMC retains conditional acceptance after structural selection. [Oxford, chapter 10](https://academic.oup.com/book/54894/chapter-abstract/422704998)

Paul, Puri and Rieger applied the list procedure to a two-dimensional random-bond Ising lattice. Section III A gives a credit of `1/n_t` per selected anti-aligned pair and cites Newman and Barkema in reference 28. To compare times across implementations, specify how many underlying bond opportunities constitute one unit of time. NanoKMC uses one original proposal per site as its common MCS. [Published application](https://doi.org/10.1103/PhysRevE.71.061109)

Shumovskyi's `PNAS-Dissipation` v1.0 archive includes `kawasaki2.c` in the simulation material linked by Longo and colleagues. It is a public specialist-code precedent. The archive listing establishes availability. Equivalence of a particular Hamiltonian, clock or implementation and its relative runtime each require separate evidence. [Archived source](https://doi.org/10.5281/zenodo.7058886)

## Related methods and normalization

### Bortz, Kalos & Lebowitz (1975) — BKL / n-fold way and partial filtering

A. B. Bortz, M. H. Kalos, J. L. Lebowitz, "A new algorithm for Monte Carlo simulation of Ising spin systems," *Journal of Computational Physics* **17** (1975) 10–18. DOI: `10.1016/0021-9991(75)90060-1`.

Relevance to this repository:

- foundational rate-class / rejection-free Monte Carlo construction;
- dense class populations and reverse/cross-addressing are established prior art;
- Appendix A describes an intermediate binary-alloy procedure that maintains A sites having at least one B neighbour, then chooses a neighbour and retains residual rejection.

`KMCPartialFilterOptimized` is a controlled modern reference implementation of this **partial structural-filter design point** for the present FCC benchmark. It is not presented as a new NanoKMC method.

### Sadiq (1984) — active bonds with exact energetic classes

A. Sadiq, "A new algorithm for the Monte Carlo simulation of spin-exchange kinetics of Ising systems," *Journal of Computational Physics* **55** (1984) 387–396. DOI: `10.1016/0021-9991(84)90028-7`.

Relevance:

- maintains structurally active unlike exchange bonds;
- additionally assigns active bonds to exact energetic/rate classes;
- performs rate-weighted selection so the selected move executes without a subsequent Metropolis rejection;
- locally maintains both activity and energetic class information.

`KMCExactClassOptimized` occupies this neighbouring **active-bond + exact finite-rate-class** design point for the symmetric binary FCC benchmark. It is a controlled in-code reference architecture, not a claim of a new exact-class family.

### Shida & Henriques (1997) — filtered-pair normalization/correctness boundary

C. S. Shida and V. B. Henriques illustrate the bias that arises if each unlike-pair selection is treated as one ordinary attempt. Their forward and reverse example has different counts of selectable pairs. Comparing states at equal counts of filtered proposals can therefore change the observed equilibrium distribution. [1997 preprint](https://arxiv.org/abs/cond-mat/9703198)

For Generic and BinaryNN, let `N` be the number of fixed sites, `z` their common degree and `M = Nz/2` the number of undirected exchange opportunities. In a given state, `B` counts the undirected unlike pairs permitted by the exchange mask. A uniform original proposal reaches this set with probability `B/M`. The solver selects a row from the set uniformly and applies its conditional acceptance law, which can be physical Metropolis or a supplied local probability.

Under the **mean clock**, one selected proposal represents `M/B` original trials on average while the system is in that state. Each proposal receives `M/(NB) = z/(2B)` MCS using its **pre-proposal** count, including on rejection. On FCC this is `6/B`. For unrestricted unlike exchange, `B` equals the total number of unlike bonds. With a mask it counts only permitted unlike bonds. At `B = 0` the closed exchange system reaches the requested observation without a trial.

The **exact attempted clock** retains the geometric waiting law in integer original attempts. Its unit is discrete proposal time. A conversion to physical seconds would require a separate model and calibration. [Waiting law and continuation](exact-attempt-clock.md)

### Schulze (2002) — exact classes and minimal searching

T. P. Schulze, "Kinetic Monte Carlo simulations with minimal searching," *Physical Review E* **65** (2002) 036704. DOI: `10.1103/PhysRevE.65.036704`.

Relevance:

- finite rate classes;
- list-based event storage;
- reverse-addressed local reclassification;
- avoiding global searches when the set of possible local rates is finite.

These are important prior-art boundaries for the data-structure and exact-class aspects of the repository.

### Schulze (2008) — inverted lists and rejection trade-offs

T. P. Schulze, "Efficient kinetic Monte Carlo simulation," *Journal of Computational Physics* **227** (2008) 2455–2462. DOI: `10.1016/j.jcp.2007.10.021`.

Relevance:

This work explicitly explores the trade between maintained preselection information and residual rejection using inverted-list approaches. That trade is central to interpreting the solver set in this repository.

### Saum, Schulze & Ratsch (2009) — coarse rate categories and residual rejection

M. A. Saum, T. P. Schulze, C. Ratsch, "Inverted List Kinetic Monte Carlo with Rejection Applied to Directed Self-Assembly of Epitaxial Growth," *Communications in Computational Physics* **6** (2009) 553-564. [Published article](https://doi.org/10.4208/cicp.2009.v6.p553)

Relevance:

- partitions accessible events into coarse rate categories with category upper bounds;
- selects a category using category population times its upper bound;
- selects a member uniformly within the category;
- retains residual rejection using exact rate divided by the category bound;
- varies category resolution and demonstrates the rejection-versus-bookkeeping trade-off directly.

`KMCRateCategoryOptimized` is a controlled same-physics realization of this **coarse rate-category rejection design point** for the present eight-class binary FCC benchmark. It is not a claim that the present source code reproduces the cited implementation line-for-line.

## How the six public solvers should be interpreted

| Solver | Scientific role |
|---|---|
| `KMCClassical` | Blind random site-neighbour Kawasaki/Metropolis baseline. |
| `KMCActiveFilteredGeneric` | Newman-Barkema structural filtering with explicit local-environment evaluation after structural selection. |
| `KMCActiveFilteredBinaryNN` | Optimized binary-NN backend of the same structural-filtering procedure. |
| `KMCPartialFilterOptimized` | In-code literature/reference architecture representing partial structural filtering with residual rejection. |
| `KMCRateCategoryOptimized` | In-code Schulze/Saum-style reference architecture representing coarse rate categories with residual rejection. |
| `KMCExactClassOptimized` | In-code literature/reference architecture representing active bonds with exact finite-rate classes and rejection-free selection. |

These methods share established ingredients, including active lists, reverse addressing, local updates and class selection. Software and timing comparisons apply to the stated case, implementation and clock. The release-candidate version is recorded in the [software citation](../CITATION.cff).

## Profiling literature

The [profiling guide](profiling.md#method-attribution) maps five sources to the observable each informs. NanoKMC's phase boundaries, counters and segment estimator are specified alongside its implementation and qualification evidence.
