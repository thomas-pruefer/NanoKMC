# How a million-site FCC alloy separates into A-rich clusters

Start with one A atom for every four B atoms, scattered through a periodic crystal. Allow neighbouring atoms to exchange places, and the same initial arrangement develops two different morphologies at two temperatures. Colouring each A atom by its number of B neighbours reveals a boundary layer around the domains and individual atoms dispersed between them.

![The shared random start and the cold and warm endpoints, each shown as a complete three-dimensional crystal and a central section with the same open-bond colours](./figures/primary.webp)

*The cold and warm columns show 30,000 mean Monte Carlo steps (MCS). Each dot is A. Graphite marks an A atom surrounded by A, blue marks one B neighbour, and red marks twelve. B fills every site unoccupied by A. The lower row cuts a single (001) plane at 16 nm; colours there still use all twelve three-dimensional neighbours. All columns share the same camera, scale and particle radius. The 5 nm bars use the illustrative lattice constant $a=0.5$ nm.* [Rendering method](./METHODS.md)

## Which A atoms belong together?

![Warm-trajectory morphology and component-count distributions at four observation times](./figures/timeline.webp)

*The warm trajectory at 1, 10, 1,000 and 30,000 mean MCS. Each column pairs a full three-dimensional view with a distribution from the same saved frame. A atoms are coloured by periodic connected-component size; the bars use the same colours and count components in each size class. The count axis is linear from zero to one and logarithmic thereafter. A connected component can cross a displayed box boundary. Colours describe size classes, not persistent cluster identities. B atoms are hidden.* [Exact histogram](./reference/cluster_histogram.csv) · [Plotted counts](./reference/warm_cluster_timeline.csv) · [Figure script](./results_figures/timeline.py)

At early times much of the A population belongs to one extended connected component. Later snapshots show many separate resolved components. By the final observation there are 64 components of at least 12 A atoms, alongside 2,451 isolated A atoms. These snapshots describe connectivity, rather than following the birth or lifetime of individual clusters.

## What changes when two neighbours trade places?

An A atom in the interior of a domain enjoys twelve like neighbours. At a boundary, it can have any mixture of A and B neighbours. A swap conserves both species but changes the bonds to the neighbours of the two exchanging sites. Each like bond contributes $-0.5$ energy units and each unlike bond contributes zero. If $B_{AB}$ counts unlike bonds once, then the crystal's energy is $H=-\tfrac12(6N-B_{AB})$. Two fewer A–B bonds lower $H$ by one energy unit.

![FCC first-neighbour shell and one local exchange witness](./figures/exchange.webp)

*The twelve-member shell and one hypothetical A–B exchange. The arrow joins the central A atom and its outlined B neighbour. Some sites overlap in projection. The A atom has five A neighbours before the exchange and two afterwards, so the move costs three energy units. This is one of 106 validated witnesses from the smaller study.* [Geometry and witness](./METHODS.md) · [Prüfer, dissertation, §4.1.2 and Fig. 4-3](https://nbn-resolving.org/urn:nbn:de:bsz:14-qucosa2-709797)

Given an unlike pair, the Metropolis acceptance probability is $P=\min(1,\exp[-\Delta H/(k_BT)])$. The pictured uphill exchange has probability **0.00248** at the cold setting and **0.04979** at the warm setting. Its reverse is accepted with probability one in both. Warmer trajectories can therefore both rearrange domains and populate the surrounding matrix through energetically uphill moves.

| Model choice | E01 calculation |
|---|---|
| Geometry and population | $64^3$ conventional FCC cells, four sites per cell, periodic in three directions, no vacancies. There are $6N=6{,}291{,}456$ distinct nearest-neighbour bonds. |
| Interactions | Nearest-neighbour energies $e_{AA}=e_{BB}=-0.5$, $e_{AB}=0$. The exchange-energy scale $2e_{AB}-e_{AA}-e_{BB}=1$ gives $k_BT=0.5$ or $1.0$ in model units. |
| Dynamics and clock | Conserved nearest-neighbour Kawasaki exchange. BinaryNN samples unlike bonds uniformly. One eligible proposal advances the **mean** clock by $6/B_{AB}$ MCS using the pre-proposal count, including on rejection. One common MCS represents $N$ blind attempts in expectation. |
| Sampling | One fixed random occupation, the same kinetic seed (1) at both temperatures, 15 observations per temperature through 30,000 mean MCS. The lattice constant sets length, volume and area; a conversion from MCS to laboratory seconds would require a kinetic calibration. |

[Inputs, clock and references](./METHODS.md)

## Two endpoints from the same crystal

The cube spans **32 nm** on each side under this length convention. Its **1,048,576 occupied sites** contain 209,715 A atoms and 838,861 B atoms. The table counts a connected group of **12 or more A atoms** as a resolved cluster.

| Observable                          | Shared start | Cold, $T^*=0.5$ | Warm, $T^*=1.0$ |
| ----------------------------------- | -----------: | --------------: | --------------: |
| Resolved A clusters                 |        1,913 |             320 |              64 |
| Mean resolved size (A atoms)        |         79.8 |           655.3 |         3,233.9 |
| Mean equivalent-sphere radius (nm)  |        0.628 |           1.549 |           2.698 |
| Dissolved A in the matrix (at. %)   |      6.36333 |         0.00334 |         0.32593 |
| All A–B interface (nm²)             |     88,934.9 |        19,294.0 |        14,565.9 |
| Resolved-cluster interface (nm²)    |     62,036.8 |        19,281.0 |        13,125.1 |
| Native evolution to 30,000 mean MCS |            — |        243.63 s |        395.99 s |

Five times as many clusters remain in the cold crystal. The warm crystal puts nearly the same amount of A into fewer, larger domains, yet it also leaves many more individual A atoms dispersed through B. In the sections, interior atoms and atoms at the edge of a cluster appear in different colours even though they are the same species. [Exact frame measurements](./reference/metrics.csv)

## How did the cluster population evolve?

![Four time histories for the two temperatures showing the count and mean radius of resolved clusters, resolved cluster boundary area and dissolved A concentration](./figures/evolution.webp)

*Each point measures a saved three-dimensional frame. Time is linear through one MCS and logarithmic thereafter, exposing the early rearrangement. The number and mean radius give equal weight to each resolved component. The interface panel sums the boundary of those components. The final panel counts A atoms in components smaller than twelve.* [Underlying counts and concentrations](./reference/metrics.csv) · [Figure sources](./METHODS.md)

The two area definitions move in opposite directions during the first MCS. Total interface falls from 88,935 nm² to 79,305 nm² in the cold crystal and 81,067 nm² in the warm one. Yet the resolved-cluster area initially rises at both temperatures as more A belongs to components above the cutoff. The cold cluster count also changes direction: 1,913 at the start, 546 at 10 MCS, 763 at 100 MCS and 320 at the endpoint. Counting connected objects alone would miss much of this rearrangement.

Even the random start has a 41,613-site connected component. By 10 MCS the largest components contain 187,215 A atoms in the cold case and 185,004 in the warm one. These transient connected structures are much larger than any endpoint cluster. A large connected component early in a run is therefore weak evidence of a compact, long-lived droplet.

For a component of $n$ sites we assign $V_n=n a^3/4$ and $R_n=\left(\frac{3V_n}{4\pi}\right)^{1/3}$. The radius is that of a sphere of equal volume, even for an irregular domain. The mean in the figure is the arithmetic mean of the individual $R_n$. Component labels measure connectivity afresh at each frame. Inferring which domains grew, split or merged would require additional tracking.

| End-of-run inventory, cutoff 12 | Cold | Warm |
|---|---:|---:|
| Monomers (components of one A) | 19 | 2,451 |
| Dimers (components of two A) | 0 | 130 |
| Small aggregates (components of 3–11 A) | 1 | 10 |
| A atoms in these small aggregates | 9 | 32 |
| All unresolved A atoms, $U$ | 28 | 2,743 |
| Matrix population, $N_B+U$ | 838,889 | 841,604 |
| A atoms in resolved components | 209,687 | 206,972 |
| Combined volume of resolved components (nm³) | 6,552.72 | 6,467.88 |
| A atoms in the largest component | 3,312 | 13,576 |

The operational B-rich matrix includes all B atoms and the A in subthreshold components. With $U$ such A atoms, its dissolved A concentration is $x_A^{\mathrm{matrix}}=U/(838{,}861+U)$. Dimers contribute two A atoms apiece. All B sites enter the denominator, even where A surrounds them. At finite time this is a population statistic; establishing an equilibrium solubility would require additional evidence.

| Minimum resolved size | Cold clusters | Warm clusters | Cold matrix A (at. %) | Warm matrix A (at. %) |
|---:|---:|---:|---:|---:|
| 6 | 321 | 64 | 0.00226 | 0.32593 |
| 8 | 321 | 64 | 0.00226 | 0.32593 |
| 12 | 320 | 64 | 0.00334 | 0.32593 |
| 24 | 320 | 63 | 0.00334 | 0.32746 |
| 48 | 309 | 63 | 0.04885 | 0.32746 |

The warm endpoint has no components of sizes 6 through 11, so cutoffs of 6, 8 and 12 give identical populations. The cold endpoint contains a nine-atom aggregate; raising the cutoff from 8 to 12 reassigns those nine atoms to the matrix. At 48 the cold matrix population reaches 410 A atoms. Both the reported concentration and its cutoff belong with a dissolution result. [Complete size-threshold curves](./figures/cutoff_profile.webp) Choosing twelve sets an operational resolution for the analysis. It carries no thermodynamic stability criterion. [All cutoffs at every observation](./reference/sensitivity.csv) · [Counting conventions](./METHODS.md)

The interface in the plots is a lattice-cell boundary. Each A–B nearest-neighbour bond corresponds to one FCC Wigner–Seitz face of area $a^2/(4\sqrt{2})$. The resolved-cluster area counts only faces belonging to A components of at least 12 sites. This geometric measure does not define a unique smooth surface. [Geometric derivation](./METHODS.md)

At the endpoint, the warm trajectory has larger resolved domains, lower total interface area and a higher dispersed A concentration. These are individual finite-time trajectories. They do not establish an equilibrium solubility, a universal growth exponent or a material-specific rate.

## Computational record

The unmodified ordinary NanoKMC **0.2.0-rc.1 BinaryNN** worker ran the two cases sequentially, with profiling disabled, on an Intel Core i9-9900K under Windows x64. Native evolution and outer public-command wall time measure different intervals. The latter also covers input preparation, native startup and export of 15 complete one-byte-per-site frames per case. The saved frames are the source for every larger-crystal figure. [Worker, DLL and compiler identity](./reference/worker.json) · [Per-case timings and frame hashes](./reference/acquisition.json)

| Trajectory | Accepted exchanges | Selected proposals | Native evolution | Full command |
|---|---:|---:|---:|---:|
| Cold ($T^*=0.5$) | 75,011,759 | 2,617,133,778 | 243.63 s | 248.13 s |
| Warm ($T^*=1.0$) | 433,105,149 | 2,083,353,485 | 395.99 s | 400.42 s |

On a fresh replay from the archived frames, cluster measurement took 5.16 s, the opening plate 2.67 s, the scientific result plots 4.26 s and the theory illustrations 1.82 s. These wall times include each Python process and file I/O. [Methods and independent checks](./METHODS.md)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the simulation command.


Run the original 100-MCS quick demonstration with 64-bit Python and a NanoKMC installation built from this checkout. Each command writes to a fresh directory.

```powershell
python -m pip install -r requirements.txt
$dist = Read-Host 'Path to the NanoKMC installation prefix'
python -B reproduce.py --mode quick --distribution "$dist" --output generated/quick
```

For the million-site study, regenerate the deterministic inputs and both 30,000-mean-MCS trajectories. The program checks inventories, clocks and frame geometry before rendering the figures.

```powershell
python -B reproduce.py --mode full --distribution "$dist" --output generated/full
```

To redraw the figures directly, supply the optional E01 research-frame ZIP (or its extracted directory) with `--data`. A previously generated `generated/full/trajectories` directory is also suitable. Add `--cutoff 24` with a fresh output directory to examine a different cluster threshold. [Data identity, requirements and verification criteria](./METHODS.md)

```powershell
python -B reproduce.py --mode figures --data ../E01_BinaryFCC_ResearchFrames.zip --output generated/figures
```
