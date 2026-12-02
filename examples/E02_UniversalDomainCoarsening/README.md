# Spinodal decomposition and domain coarsening on a simple-cubic lattice

Cool a randomly mixed crystal and atoms of the same kind begin to gather. In a 50:50 mixture, both species have room to form broad, winding domains. Here we follow their growth in three dimensions and ask when a single length can describe the pattern. Twelve NanoKMC trajectories revisit the simple-cubic Kawasaki–Ising experiment of Majumder and Das.

![Copper-coloured A sites and central sections of the same periodic cube at three times after the quench](./figures/coarsening.webp)

*Figure 1. One 32³ crystal at 0, 1,000 and 100,000 Monte Carlo steps per site (MCS). Each column pairs a 3D view of the A sites with a central section showing both species. Copper is A and pale blue is B. The display opens the periodic cell at its faces. All three views use the original occupations and the same orientation and scale.* [Frame rendering](./figures/render.py)

## One length for a changing pattern

Imagine starting at an A site and looking a few sites away. Early in the run, knowing the first site tells you little about the second. After the quench, nearby sites increasingly share a species. We call the distance at which that excess association first disappears the **domain length** $\ell$. It measures both interwoven phases in lattice spacings.

| Time after quench | $\ell$ in a 16³ box | $\ell$ in a 32³ box | $\ell$ in a 64³ box |
|---|---:|---:|---:|
| 100 MCS | 3.32 | 3.32 | 3.34 |
| 1,000 MCS | 5.18 | 5.16 | 5.03 |
| 5,000 MCS | 6.89 | 7.28 | 7.22 |

The three boxes give nearly the same length at 100 MCS. By 5,000 MCS the domains in the smallest box span a larger fraction of its width. In the 64³ box the four-realization estimate is 7.22 lattice spacings, with a descriptive bootstrap interval of 7.13–7.31. The 32³ and 64³ histories agree closely here. Later, the 32³ lengths exceed three readable values in the published curve by 5.5–9.4%. [Ensemble measurements](./analysis/reference/growth.csv) · [Publication readings and comparison](./analysis/reference/fig11a_comparison.csv)

## What moves, and what gets measured?

Two neighbouring atoms can exchange places. Every exchange conserves both species. Assign each A atom spin $+1$ and each B atom spin $-1$. The energy $H=-J\sum_{\langle i,j\rangle}s_i s_j$ counts each nearest-neighbour bond once. Forming like neighbours lowers the energy. An exchange that raises it by $\Delta H$ can still occur, with probability $\exp[-\Delta H/(k_BT)]$. An exchange with $\Delta H\leq0$ is accepted. These local moves transport material along and between domains.

| Model choice | E02 calculation |
|---|---|
| Geometry | Periodic simple cubic, six nearest neighbours, spacing taken as one |
| Preparation | Exactly 50% A and 50% B, randomized independently at each size and seed |
| Quench | From a disordered mixture to $T/T_c=0.6$, using $k_BT_c/J=4.51$, hence $k_BT/J=2.706$ |
| Pair energies | $E_{AA}=E_{BB}=-J$, $E_{AB}=+J$ |
| Dynamics and clock | Nearest-neighbour Kawasaki exchange, Metropolis acceptance, $L^3$ attempted bonds per MCS |
| Sampling | Four independent histories per size. The two smaller boxes reach 100,000 MCS and the largest reaches 5,000 MCS. |

![Raw and majority-filtered sections of the same crystal beside their two radial spin correlations](./figures/measurement.webp)

*Figure 2. At 1,000 MCS an outlined A–B bond in the raw section marks a possible exchange. The middle panel labels each site by the majority of its original spin and its six three-dimensional neighbours. The curves use the full cube. The open circle locates the filtered first zero in this one realization.* [Measurement procedure and controls](./analysis/README.md)

The filter suppresses isolated thermal fluctuations when measuring the snapshots. NanoKMC evolves the raw spins throughout. We average spin products over periodic pairs at each radial separation, subtract each realization’s squared mean spin, average the resulting correlations across the four realizations, then interpolate their first zero. On the 64³ lattice at 10 MCS, filtering changes the measured length from 1.98 to 2.45. By 1,000 MCS the same two estimates are 5.00 and 5.03. At the random start, a crossing of noise has no useful domain-length interpretation.

## Comparing growth with the published curves

For diffusive coarsening the late-time prediction is $\ell\propto t^{1/3}$. Tiny early domains already have a finite width. In their Figure 11, Majumder and Das account for this initial length using $\ell_0=2.5$ at $t_0=10$ MCS. With their trial exponent 0.35, a constant $Y=(\ell-2.5)/(t-10)^{0.35}$ indicates growth with the chosen power.

![Domain length for three box sizes with published measurements, and compensated growth versus elapsed time](./figures/growth.webp)

*Figure 3. Ensemble first zeros and compensated lengths. Shading gives descriptive 95% intervals from resampling whole trajectories. Published points are figure readings with finite coordinate precision. The horizontal guide is the paper’s reported growth amplitude, 0.24. Curves end where the run ends or where a first zero can no longer be measured within half a box.* [Growth estimates](./analysis/reference/growth.csv) · [How the paper was read](./METHODS_LITERATURE.md)

| 32³ box, time (MCS) | Published $\ell$ (approx.) | E02 $\ell$ | Difference |
|---|---:|---:|---:|
| 46,000 | 12.6 | 13.79 | +9.4% |
| 67,000 | 13.9 | 15.07 | +8.4% |
| 86,000 | 14.8 | 15.62 | +5.5% |

The E02 values interpolate between adjacent observations in log time. Each published reading has an estimated resolution of ±3,000 MCS and ±0.15 lattice spacings. The differences exceed those reading ranges. Four independent histories and an incompletely specified original filtering procedure leave the cause unresolved. The 64³ observations end before the first clearly readable marker at that size.

In the 64³ box, $Y$ reaches 0.240 at 5,000 MCS. Reconstructing the paper’s Figure 11(b) also requires a terminal domain length $\ell_{\max}$ for each box. The primary measurement uses periodic displacements out to $L/2$. For the 16³ box, it loses its first zero by 30,000 MCS. At 100,000 MCS the 32³ first zero is 15.83, already close to the 16-spacing measuring limit. None of the three boxes passes the preset plateau test with this estimator, so the data cannot independently locate the published onset of finite-size effects near $0.7\ell_{\max}$. Extending the measurement into the corners of the periodic cube yields a 16³ plateau of 7.83 spacings. The published value is about 10.8. The extra directions recover a plateau but leave a substantial discrepancy. [Finite-size analysis](./analysis/README.md) · [Radial-range sensitivity](./analysis/reference/radial_sensitivity.csv)

## How sensitive is the growth exponent?

Figure 12 of the paper asks what an observer would infer after subtracting different initial lengths. For each $\ell_s$ we estimate the slope $\alpha_i=\mathrm{d}\log(\ell-\ell_s)/\mathrm{d}\log(t-10)$ using observations on either side of the plotted time. At short times a small change in the length subtracted can change the slope substantially.

![Local exponents of the largest box for three length offsets, in the published coordinate window and across the full measured range](./figures/exponents.webp)

*Figure 4. Local slopes for the 64³ ensemble. Diamonds sample the published solid curve for $\ell_s=2.5$. Dashed lines use the paper’s Eq. (37) and $\alpha=0.34$. The wider view includes early measurements outside the published axes.* [Local slope table](./analysis/reference/alpha.csv)

For $\ell_s=2.5$ the fitted 64³ slope falls from **0.462** over 100–1,000 MCS to **0.395** over 300–3,000 MCS. At 3,000 MCS the local estimate is **0.376** (descriptive interval 0.366–0.387). At inverse shifted lengths of 0.30 and 0.35, the E02 slopes are 0.395 and 0.383. The corresponding readings from the published curve are 0.360 and 0.358. Both comparisons use the same two bracketing E02 observations. The pattern coarsens and its amplitude approaches the published value, but there is still measurable time-window dependence. The asymptotic exponent remains unresolved in this ensemble. [Window and filter sensitivity](./analysis/reference/fits.csv) · [Direct comparison with Figure 12](./analysis/reference/fig12_comparison.csv)

## Computational record

The ordinary BinaryNN worker sampled the exact attempted-bond clock. At any configuration the probability that a uniformly chosen bond connects unlike spins is the fraction of all bonds that are unlike. The worker samples the wait to such a proposal and selects an eligible bond uniformly. Elapsed MCS therefore include like-pair trials and energetic rejections, as in the original dynamics. MCS have no material-specific conversion to seconds. The wall times below describe computation.

| Box | Sites | Frames across four runs | Native evolution (s) | Public command (s) |
|---|---:|---:|---:|---:|
| 16³ | 4,096 | 88 | 14.47 | 15.70 |
| 32³ | 32,768 | 88 | 112.82 | 114.36 |
| 64³ | 262,144 | 60 | 108.04 | 111.56 |

The twelve serial runs accumulated 19,988,480,000 original trials and 733,256,972 accepted exchanges. Each requested observation saved scalar counts and all site occupations. Public-command times include the adapter and export. Separately, offline ensemble analysis took 2.34 s including interpreter startup, and rendering four figures took about 2 s after loading the plotting libraries. The host used an Intel Core i9-9900K, Windows x86-64, GCC 16.2.0 and the ordinary NanoKMC 0.2.0-rc.1 worker with profiling disabled. [Run-by-run timings](./simulation/runtime.csv) · [Compiler, worker and dependency identities](./simulation/provenance.json) · [Figure sources](./figures/README.md)

A separate 4³ control replayed all 612 accepted exchanges, checked local energy changes against the full Hamiltonian, and recovered the same occupations with the Generic and BinaryNN evaluators. Across the production ensemble, an independent periodic bond count agreed with the native output in all 236 frames. A direct pair enumeration also checked the correlation measurement on small lattices. [Model check](./simulation/model_check.json) · [Acquisition checks](./simulation/acquisition_check.json) · [Estimator checks](./analysis/validate.py)

**Scientific reference.** S. Majumder and S. K. Das, “Diffusive domain coarsening: Early time dynamics and finite-size effects,” *Physical Review E* **84**, 021110 (2011). E02 follows the three-dimensional conserved-order-parameter model in Section III.B. The authors’ random streams, full 3D observation schedule and precise filtering and differentiation settings are unavailable. [Original paper](https://doi.org/10.1103/PhysRevE.84.021110) · [Open manuscript](https://arxiv.org/abs/1101.4524) · [U01 and figure-by-figure methods](./METHODS_LITERATURE.md)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the simulation command.


Open a terminal in this example folder. Use CPython 3.10 and the pinned scientific packages for the reference replay. For a fresh simulation, point to the ordinary executable in your NanoKMC installation, alongside its supplied helpers and runtime libraries. Use a fresh output directory for each command.

~~~powershell
python -m pip install -r requirements.txt
$worker = Read-Host 'Path to the installed ordinary NanoKMC executable'
python -B reproduce.py --mode quick --worker "$worker" --output generated/quick
~~~

The quick run generates a 16³ crystal and checks its eight observations through 100 MCS. To reproduce all twelve trajectories, the analysis and the four figures, run the full workflow. It checks generated inputs, exact clocks, exchange and bond counts and the population of each saved frame.

~~~powershell
python -B reproduce.py --mode full --worker "$worker" --output generated/full
~~~

To reproduce the figures without running a simulation, extract the optional **E02_Coarsening_Frames.zip** and give the program its extracted data directory, or use `--data generated/full/acquisition/runs` after a full run. This route needs the twelve saved trajectories. The lean example carries the reference curves, hashes and web figures. Each workflow writes its measured elapsed times to its output directory.

~~~powershell
python -B reproduce.py --mode figures --data ../E02_frames --output generated/replay
python -B analysis/validate.py
~~~

[Configuration and seed generation](./simulation/README.md) · [Reference frames and counters](./reference/production_frames.json) · [Offline measurement and error estimates](./analysis/README.md)
