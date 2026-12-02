# Vacancy-mediated diffusion in binary alloys

How far does an empty lattice site travel when one kind of atom moves a hundred times faster than the other? In a random FCC alloy a vacancy can exchange repeatedly with the same fast atom, undoing its last jump. A high jump count can then produce remarkably little transport. We follow individual atoms and vacancies and compare their paths with the correlation factors measured by Van der Ven, Yu, Ceder and Thornton.

![An unwrapped three-dimensional vacancy path and tagged B atom, alongside their squared displacements during 192 successful exchanges](./figures/vacancy_paths.webp)

*Figure 1. One vacancy (teal) and one fast B atom (orange) in a 5% B alloy at $w_B/w_A=100$. The 192 successive vacancy jumps visit 35 distinct unwrapped sites. Thicker segments were used more often. The open circle and cross mark the vacancy’s start and finish. The tagged B atom jumps five times between just two sites. The right panel follows this individual history. Lengths are in conventional FCC lattice constants $a$.* [Path coordinates](./reference/main/paths.csv)

## Correlation factors across the alloy

A correlation factor of one describes a walk whose squared displacement, on average, equals the sum of its squared jump lengths. A lower value means some motion cancels. The three species respond differently as the fraction of fast B atoms increases.

![Two composition panels comparing the three measured correlation factors with the published markers for frequency ratios 10 and 100](./figures/correlation_factors.webp)

*Figure 2. Filled symbols show E03's primary finite-window estimates from blocks of 1,024 successful vacancy hops, with one standard error across realizations. Open squares are readings from the original Figure 7 panels. Both panels share the pure-host controls, where the factors are independent of the overall rate scale. The absent tracer has no endpoint estimate. Lines connect sampled compositions.* [Ensemble results](./reference/main/factors.csv) · [Published symbol centres](./fig7_readings.csv)

At **10% B**, increasing the frequency ratio from 10 to 100 lowered the vacancy factor from **0.667 to 0.154** in the primary measurement. The B tracer factor fell from **0.317 to 0.061**. At 100:1 the vacancy factor passes through a pronounced minimum among the sampled points around 10% B and rises to **0.984** at 90% B.

| At $x_B=0.10$ | A tracer | B tracer | Vacancy |
|---|---:|---:|---:|
| NanoKMC, $w_B/w_A=10$ | 0.818 ± 0.003 | 0.317 ± 0.001 | 0.667 ± 0.021 |
| Published Fig. 7(a), nearby marker | 0.807 | 0.309 | 0.729 |
| NanoKMC, $w_B/w_A=100$ | 0.853 ± 0.002 | 0.061 ± 0.001 | 0.154 ± 0.009 |
| Published Fig. 7(b), nearby marker | 0.812 | 0.049 | 0.161 |

Uncertainties are one standard error across six independent preparations. At 5% B with a 100:1 rate ratio, **59.7%** of consecutive vacancy hops immediately retraced the preceding step. The corresponding pure-A value was **8.3%**, close to the one-in-twelve probability for an FCC vacancy with twelve equally likely neighbours. This follows the published picture of vacancies retracing hops around isolated fast atoms and travelling farther when more fast neighbours are available. The grid does not locate a percolation threshold. [Matched literature measurements](./reference/main/comparison.csv) · [Reversal counts](./reference/main/checks.csv)

Across 39 matched markers, the primary mean absolute differences were 0.030 for A, 0.026 for B and 0.031 for V. All 26 matched atomic-tracer estimates lie above the corresponding published markers. The curves demonstrate the composition dependence in the specified finite cell and measurement window. A quantitatively converged reproduction requires longer tracer histories, as examined below.

In the pure 500-site hosts, the atomic factors were **0.7825 ± 0.0013** for A and **0.7841 ± 0.0019** for B, close to the dilute FCC reference of **0.78146**. The vacancy factors were **0.989 ± 0.043** and **0.986 ± 0.040**, consistent with an unbiased vacancy walk. Increasing the single-vacancy cell to 2,048 sites gave a pure-A tracer factor of **0.7831 ± 0.0016**. [Pure and finite-size controls](./reference/main/factors.csv)

## One empty site, twelve neighbours

![The same FCC neighbourhood immediately before and after a B atom exchanges with its neighbouring vacancy](./figures/exchange.webp)

*Figure 3. In event 259 of the trajectory in Figure 1, tagged B atom 136 exchanges with vacancy 477. The vacancy is the open ring. The next accepted event reverses this exchange. Both panels show the same thirteen sites at the same scale and orientation.* [Witness](./reference/main/witness.json) · [Local coordinates and labels](./reference/main/shell.csv)

Every atom–vacancy edge offers one possible hop. An A atom hops at relative frequency $w_A$, a B atom at $w_B$. All fixed-composition arrangements have the same chemical energy. Backtracking occurs because the fast atom remains a neighbour after an exchange and can readily exchange again.

| Model choice | E03 calculation |
|---|---|
| Crystal | Periodic FCC with twelve first neighbours and squared jump length $\ell^2=a^2/2$ |
| Primary geometry | $5^3$ conventional cells, 500 sites and one persistent vacancy, $x_V=0.002$ |
| Alloy composition | $x_B=N_B/N$ counts **all** sites. Interior fractions are 0.02, 0.05, 0.10, 0.20, 0.40, 0.70 and 0.90. |
| Elementary exchanges | A–V and B–V, with $w_B/w_A=10$ or 100. Species counts are conserved. |
| Preparation | Independent uniformly shuffled A, B and V labels at fixed counts |
| Controls | Pure A and pure B, a larger single-vacancy host, and a 2,048-site alloy with four individually tracked vacancies |

NanoKMC's Generic solver restricts proposals to permitted unlike bonds. In a mixture it accepts a selected A-V edge with probability $1/\rho$ and a B-V edge with probability one, where $\rho=w_B/w_A$. Conditional on a hop occurring, the probability of choosing edge $e$ is $w_e/\sum_j w_j$. This gives the weighted sequence of successful exchanges required by the study. The worker counts original discrete bond trials exactly. The paper expresses rates in continuous time. The measured correlation factors use hop counts. No diffusivity per second is inferred. [Event and clock verification](./METHODS.md)

For each persistent identity we add its signed nearest-neighbour steps across the periodic faces. Within a window, atom and vacancy receive opposite increments at every exchange. For species $X$ the measured factor is

$$
f_X=\frac{\sum_{\rm windows}\sum_{i\in X}|\Delta\mathbf r_i|^2}
           {\ell^2\sum_{\rm windows}\sum_{i\in X}n_i},
$$

where $n_i$ is the number of successful hops of identity $i$. Squaring each particle’s displacement separately measures tracer transport. The vacancy has its own identity and its own factor.

## How long must a tracer be followed?

At 100:1 and 40% B, many vacancy jumps can occur between successive jumps of the same slow atom. A short observation window omits correlations with jumps outside that window. Repeating the measurement over longer portions of the existing ensemble reveals how much the omission matters.

| Successful hops per vacancy in a window | Mean absolute difference, A | B | V |
|---:|---:|---:|---:|
| 1,024 (primary) | 0.0303 | 0.0258 | 0.0312 |
| 4,096 | 0.0213 | 0.0102 | 0.0717 |
| 16,384 | 0.0149 | 0.0046 | 0.1037 |
| 32,768 | 0.0194 | 0.0052 | 0.1052 |

These are the same 13 published markers per species at each window, spanning both rate ratios. The atomic factors generally move towards the published values, particularly for B. At the longest window only 6–10 complete displacements remain per mixture across six vacancy trajectories. The median vacancy standard error rises from 0.031 to 0.135. This limits the usefulness of the longest windows across the whole sweep. Figure 2 retains the original primary estimates. [All six measurement windows and every sampled mixture](./WINDOW_CONVERGENCE.md)

Four longer, independently seeded trajectories at 40% B and 100:1 examine the atomic factors at this composition in more detail.

![A and B tracer factors versus observation-window length at 40 percent B, compared with the relevant published symbols](./figures/measurement_window.webp)

*Figure 4. Each series uses the same saved paths at several window lengths. Error bars show variation across independent runs. The long trajectories have sixteen times the planned duration of the composition sweep. Dotted lines mark the corresponding published readings.*

In those longer runs, increasing the window from 1,024 to 262,144 successful hops lowered $f_A$ from **0.983 to 0.899 ± 0.015** and $f_B$ from **0.406 to 0.304 ± 0.005**. The published markers are **0.894 and 0.302**. The B factor changes little between the two longest windows. The A estimate still falls, and its uncertainty grows.

At 90% B and 100:1, the longest windows in the original sweep contain only 0.73 A jumps per atom on average. Even in the extended trajectories, the 262,144-hop windows contain only 5.71 A jumps per atom on average. No A identity accumulates 64 of its own hops over an entire extended trajectory. The near-unity A factor is therefore a finite-window estimate with unresolved long-time convergence.

The independent particle-replay and probability checks, together with the pure-host limits and the window study, support the implemented diffusion model. The project owner's independent standalone FCC simulation also reproduced the NanoKMC atomic factors closely at its tested conditions. The exact historical Figure 7 cell, composition grid, initial samples and averaging protocol remain unresolved. This study establishes a qualified finite-window comparison and demonstrates the importance of correlation convergence. [Long-window results](./reference/long/factors.csv) · [Estimator sensitivity and source details](./METHODS.md)

## Computational record

| Acquisition | Runs | Accepted exchanges | Native evolution | Public worker commands |
|---|---:|---:|---:|---:|
| Initial checks | 4 | 28,592 | 0.04 s | 1.32 s |
| Composition sweep and size controls | 108 | 8,639,860 | 14.55 s | 43.24 s |
| Targeted duration controls | 8 | 8,388,664 | 12.35 s | 14.47 s |

Runs used the ordinary Windows x86-64 NanoKMC **0.2.0-rc.1** researcher distribution, GCC 16.2.0 with the accepted compiler policy, and an Intel Core i9-9900K. Cases ran serially with profiling off. Public-command times include the adapter and export. The 108 main trajectories ran for 32,768–1,098,136 attempted MCS. Offline transport analysis took 22.78 s for the main ensemble and 18.44 s for the longer runs. Regenerating the four figures took 2.51 s including Python startup. The complete event tables occupy about 827 MB before compression. The compact example carries the measured factors, checksums and figure data. [Runtime totals](./reference/computational_record.csv) · [Software and executable identities](./reference/provenance.json)

**Scientific reference.** A. Van der Ven, H.-C. Yu, G. Ceder and K. Thornton, “Vacancy mediated substitutional diffusion in binary crystalline solids,” *Progress in Materials Science* **55**, 61–105 (2010), Section 2.5.1 and Figure 7(a,b). [Journal article](https://doi.org/10.1016/j.pmatsci.2009.08.001) · [Authors’ PDF](https://ceder.berkeley.edu/publications/Van_der_Ven_Ceder_2010_substitutional_diffusion.pdf) · [Comparison protocol](./METHODS.md)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the simulation command.


From this example directory, install the pinned packages with 64-bit CPython 3.10. To redraw all four figures and regenerate the window comparison from the shipped results, run:

~~~powershell
python -m pip install -r requirements.txt
python -B reproduce.py --mode figures --output generated/figures-only
~~~

For a real simulation, select the ordinary executable in your NanoKMC installation. The quick workflow runs the four pilots, checks every event, and compares an independently reconstructed permutation with the native checkpoint. The full workflow also generates all production inputs, runs the ensembles and long controls, measures transport and redraws the figures.

~~~powershell
$worker = Read-Host 'Path to the installed ordinary NanoKMC executable'
python -B reproduce.py --mode quick --worker "$worker" --output generated/quick
python -B reproduce.py --mode full --worker "$worker" --output generated/full
~~~

To remeasure the complete paths without running the solver, extract the separately supplied **E03_CompleteResearchEvidence.zip** and pass the directory that contains the pilots, production and long checks. Each invocation needs a fresh output directory.

~~~powershell
python -B reproduce.py --mode replay --data ../E03_ResearchData --output generated/replay
~~~
