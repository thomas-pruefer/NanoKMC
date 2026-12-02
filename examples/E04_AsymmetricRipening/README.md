# Asymmetric Ostwald ripening in silicon and oxide

Exchange the identities of the matrix and the minority phase, and the same random mixture develops two different morphologies. At 1373 K, effective oxide volumes move readily through silicon. Silicon moves so slowly through oxide that even a large number of exchange attempts can leave the initial dispersion almost intact. How far does that difference take the two systems towards a population of nanocrystals?

![Two three-dimensional FCC boxes at the same attempted time. Si in oxide remains dispersed, while oxide in Si has collected into compact clusters.](figures/morphology.png)

**Figure 1.** The same 640 minority sites started at identical positions in two periodic 8.676 nm cubes. After 160,000 attempted Monte Carlo steps (MCS), 507 Si sites remained isolated on the left. Only eight oxide sites remained isolated on the right. Grey spheres are monomers. Blue and copper spheres have at least one minority neighbour. Both views use the same camera and length scale. The matrix is hidden. The image is rendered from NanoKMC occupation frames. [Frame analysis](measure.py) · [Rendering code](figures.py)

## How much of the minority phase finds a cluster?

In the **26.90 nm reference-volume calculation**, the initial minority mask contained 19,066 sites, including 15,002 monomers. By 4,000 MCS the oxide population had made **12,938,598 exchanges** and only 651 oxide monomers remained. The complementary Si population made **six exchanges** over exactly the same number of original trials. It ended with one more monomer than it started with.

| At 4,000 attempted MCS | Si in oxide | Oxide in Si |
|---|---:|---:|
| Resolved clusters (at least two sites) | 1,864 | 1,162 |
| Number per nm³ | 0.0958 | 0.0597 |
| Mean equivalent radius | 0.219 nm | 0.412 nm |
| Largest cluster | 6 sites | 54 sites |
| Dissolved minority in the matrix | 1.581% | 0.0696% |

A lower cluster count can accompany stronger aggregation. Oxide has fewer clusters, yet they contain 18,415 of its 19,066 sites. In the first 20 MCS of the smaller oxide system, the accepted-event record shows 371 captures of an isolated label and 210 emissions of a label back into isolation. Growth and dissolution can both be active while the matrix loses minority material. These event counts refer to individual labels. [Event-replay checks](reference/checks.json)

![Cumulative distributions of the absolute and scaled cluster radii for the two phase assignments.](figures/radii.png)

**Figure 2.** Number-weighted distributions at 4,000 MCS in the 26.90 nm cube. A step gives the fraction of resolved clusters at or below that radius. The left panel preserves physical size. The right divides each radius by its own phase’s mean. The large Si step comes from nearest-neighbour dimers in a nearly unchanged random mixture. Rescaling the horizontal axis cannot make these two populations equal in maturity. [Component counts](reference/cluster_counts.csv) · [Binned scaled densities](reference/scaled_radius.csv)

## Why does the matrix matter?

A site represents an equal volume of Si or oxide. Two unlike nearest neighbours can trade places. The eighteen other sites touching the exchange pair determine its mobility. A Si-rich neighbourhood lowers the activation barrier towards 2.59 eV. In an oxide-rich neighbourhood it approaches 4.69 eV. The associated endpoint prefactors increase the mobility contrast to **$2.49\times10^8$**. An uphill exchange pays a further energetic penalty.

![FCC exchange pair and its shared neighbours alongside the calculated exchange probabilities in different environments.](figures/exchange.png)

**Figure 3.** Seven bystanders belong exclusively to each endpoint and four are shared. Pale blue, violet and ochre mark geometric memberships. The curves show probabilities for the constant 0.24 eV interaction case. A curve ends where its neighbour-count difference becomes geometrically impossible. [Table generator](model.py) · [Integer thresholds](reference/thresholds.csv)

Let $q$ count Si in the union of the bystanders. Let $d$ be the number of Si neighbours the exchanging Si volume loses, counting gains with the opposite sign. With local attempt time $\tau_0$, the normalized probability is

$$
K(q,d)=\frac{w(q)}{w(18)}\min\!\left[1,e^{-dE_{NN}(q)/(k_BT)}\right],
\qquad w(q)=\frac{e^{-E_A(q)/(k_BT)}}{\tau_0(q)}.
$$

| System quantity | Value used here |
|---|---|
| Geometry and composition | Closed periodic FCC, $a=0.4338$ nm, about 2% minority. Both label populations conserved. |
| Reference-volume box | 62 conventional cells per side, 953,312 sites, 26.8956 nm. |
| Smaller paired box | 20 cells per side, 32,000 sites, 8.676 nm. |
| Temperature and diffusivity prefactors | 1373 K. Oxide-rich endpoint 0.046 cm²/s, Si-rich endpoint 0.224 cm²/s. |
| Interaction energies | $E_{NN}(0)=0.16,0.24,0.32$ eV in the smaller-box sweep. $E_{NN}(18)=0.24$ eV throughout. Central 0.24 eV case in the larger box. |
| Dynamics and clock | BinaryNN, supplied FCC union-count probabilities, exact attempted MCS. |

The example interpolates the activation barrier, pair energy and attempt time using $q/18$ to preserve their endpoints. This is a declared interpretation of the printed equations. With a variable pair energy, forward and reverse probabilities specify a local kinetic law. Establishing a global equilibrium Hamiltonian would require a separate consistency argument. [Model and clock derivation](METHODS.md)

## A distribution at a common radius

![Mean cluster radius rises and dissolved minority falls for oxide in Si. Both observables barely change for Si in oxide.](figures/history.png)

**Figure 4.** Single paired trajectories in the **8.676 nm cube** at the central interaction energy. Markers are saved configurations. The time axis is linear through one MCS and logarithmic thereafter. A resolved cluster contains at least two connected minority sites. The mean gives each cluster equal weight. The dissolved percentage counts monomers among all sites outside resolved clusters. These are finite-time concentrations. [Measured series and cutoff sensitivity](reference/series.csv)

Prüfer’s Figure 4-18 gives model annealing times of about **47 hours for Si** and **0.35 seconds for oxide** at comparable mean size. Figure 4-19 compares six distributions at a common mean radius of **1.2 nm**. The Si distributions are described as narrower and more asymmetric, and the oxide distributions as broader. The comparison with diffusion-controlled and interface-controlled limiting theories concerns this later stage. [Dissertation, §4.3.4, Figs. 4-18 and 4-19](https://tud.qucosa.de/api/qucosa%3A70979/attachment/ATT-0/#page=82)

We followed one oxide trajectory in the **26.90 nm cube** through both readings of the published 0.35 s. Its 520 resolved clusters had a mean radius of **0.545 nm at 77,795 native MCS**. At **155,590 MCS**, 428 remained and the mean had grown to **0.581 nm**. These two horizons arise because the native selection gives a fast isolated label two incident proposals per MCS on average, while the dissertation calibrates one fastest hop per MCS. The historical selector remains unresolved. [Clock derivation and tracer test](METHODS.md)

**None of the saved trajectories reached a mean radius of 1.2 nm.** The observations establish asymmetric early aggregation and depletion of the oxide minority from the Si matrix. They cannot establish late-stage size-distribution shapes, a growth exponent or the rate-controlling mechanism of either phase. The operational cutoff has a large effect on the unaged Si distribution. The full-volume slow branch also faces a different computational scale. [First-passage results](reference/passage.csv) · [Feasibility and scientific decision](FEASIBILITY.md)

## Computational record

The runs used the accepted ordinary NanoKMC 0.2.0-rc.1 Windows x86-64 worker on an Intel Core i9-9900K. The Stage12a build used MSYS2 UCRT64 GCC 16.2.0 and the accepted final `-O1` setting. Runs were serial, profiling was off and CPU affinity was left to the operating system. Native evolution and elapsed public-command time have separate boundaries.

| Trajectory, central energy | Attempted MCS | Selected unlike proposals | Accepted | Native evolution | Public command |
|---|---:|---:|---:|---:|---:|
| 953,312 sites, Si | 4,000 | 149,497,156 | 6 | 16.13 s | 18.44 s |
| 953,312 sites, oxide | 4,000 | 102,177,306 | 12,938,598 | 14.97 s | 17.22 s |
| 953,312 sites, oxide extended | 155,590 | 2,690,958,222 | 73,052,717 | 254.58 s | 256.87 s |
| 32,000 sites, Si | 160,000 | 200,824,387 | 2 | 10.06 s | 10.44 s |
| 32,000 sites, oxide | 160,000 | 91,623,029 | 2,451,141 | 4.99 s | 5.33 s |

Each longer run reproduces the overlapping saved states of its shorter path. Only the diagnostic cases request accepted-event histories. Main runs write scalar observations and byte occupation frames. Python performs input generation, cluster analysis and rendering outside evolution. [Run records and hashes](reference/runs.csv) · [Computational details](FEASIBILITY.md)

## References

The material law and target morphologies come from Thomas Prüfer’s dissertation, *Formation of Si Nanocrystals for Single Electron Transistors by Ion Beam Mixing and Self-Organization – Modeling and Simulation*, Chapter 4. Lifshitz–Slyozov and Wagner provide the limiting theories used there for comparison. [References and primary source](REFERENCES.md)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the simulation command.


Use Python 3.10 or later with NumPy, Matplotlib and Pillow. From this folder, the first two commands install the plotting dependencies and redraw all four figures from the compact scientific records. The quick simulation checks the native table route and the small energy sweep. Each command needs a fresh output directory.

```powershell
python -m pip install -r requirements.txt
python -B reproduce.py figures --out work/figures-only
$worker = Read-Host 'Path to the installed ordinary NanoKMC executable'
python -B reproduce.py quick --worker "$worker" --out work/quick
```

To regenerate the bounded study, including the longer oxide calculation, use the same worker in your NanoKMC installation. The program regenerates inputs and checks the resulting trajectories against the model and conservation rules. On the recorded host, allow several minutes. To reanalyse existing runs instead, supply the directory containing the acquisition groups from the separate research-data archive.

```powershell
python -B reproduce.py study --worker "$worker" --out work/study
python -B reproduce.py replay --data PATH_TO_E04_ResearchData --out work/replay
```
