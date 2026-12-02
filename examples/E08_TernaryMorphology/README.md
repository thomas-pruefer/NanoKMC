# How solvent changes the shape of a three-component mixture

Two polymers in a common solvent can lower their energy by separating. A direct contact between them costs four times as much as a contact with solvent. Start from a random mixture and allow all three components to move. With little solvent the polymers form winding bands. With abundant solvent the same exchange rule produces rounded polymer-rich domains separated by solvent.

![Three measured ternary cubes with matched interior sections](figures/solvent-domains.png)

*Figure 1. Exterior faces and central sections of three 32³ periodic cubes after 4,800 paper iterations. Ochre and teal are the two polymers. Pale green is solvent. Every colour represents an occupied lattice site. The three panels use the same view and scale and the first, preselected realization at each composition. They correspond to the morphology comparison of Cirillo et al., Figs. 2–4.*

## How far does a domain extend?

At 10% solvent, a displacement of about five sites along an axis is enough to lose most of the initial compositional correlation at the endpoint. At 80%, the typical crossing occurs farther away. The published lattice study combines the three axial crossings into one length, $R$. We measured it on the paper’s selected-proposal clock.

![Domain length against selected-proposal time with the original lattice measurements](figures/domain-growth.png)

*Figure 2. Open circles are the published 128³ lattice measurements. Filled circles and shading show the mean and observed range of three 32³ trajectories. At 40% solvent and iteration 3,200 the shaded range and aggregate line break. The open diamond shows the mean of the two defined lengths; the third trajectory had no x-axis crossing. Crosses trace one 48³ control per composition. The reference extends beyond the simulated endpoint.* [Matched sizes and number of defined crossings](reference/size_comparison.csv) · [Published markers](reference/figure14.csv)

| Solvent probability | 32³ mean at 4,800 (sites) | Range of three 32³ runs | 48³ single run | Published 128³ marker |
|---:|---:|---:|---:|---:|
| 0.1 | 8.48 | 8.12–8.66 | 8.66 | 8.49 |
| 0.4 | 15.85 | 14.46–18.00 | 15.65 | 15.82 |
| 0.8 | 17.57 | 16.31–19.65 | 17.97 | 20.10 |

Increasing the side from 32 to 48 preserved the ordering at 4,800 iterations. All three 48³ endpoint lengths fall inside the corresponding three-run ranges. The larger solvent-rich control also runs below the published markers at iterations 1,200, 2,000 and 3,200. At 4,800 its deficit is 2.13 sites (10.6%), compared with 2.53 sites (12.6%) for the 32³ mean. The observed size change therefore explains little of this gap in these trajectories. A modest volume effect and seed-to-seed variation remain compatible with the evidence. Replicated 128³ solvent-rich trajectories would test whether the deficit persists at the original volume. The available 128³ feasibility run ends at iteration 5.

## Why does solvent collect between the polymers?

Each site carries a label $s=-1,0,+1$. Solvent has label zero. NanoKMC exchanges unlike nearest neighbours and accepts an uphill move with probability $\exp(-\beta\Delta H)$, using

$$H=J\sum_{\langle i,j\rangle}(s_i-s_j)^2.$$

One direct minus–plus bond costs $4J$. A solvent site inserted between those labels replaces that contact along the line with two bonds costing $J$ each. The full exchange decision also includes the other neighbours of both sites.

![Direct polymer contacts and interaction energy versus iteration](figures/contact-energy.png)

*Figure 3. Counts of unordered minus–plus bonds and total energy, divided by the number of sites and averaged over three independent 32³ starts. The curves include the initially mixed state. Both quantities were counted offline from the saved labels.*

## Reading a length from a fluctuating mixture

We shift the configuration along one axis and measure how often its signed polymer pattern still agrees with itself. Solvent contributes zero to the spin product. For each axis we keep the first integer lag where the normalized correlation is strictly below 0.2. The three lengths give $R=\sqrt{r_x^2+r_y^2+r_z^2}$.

![Three directional correlations and their first threshold crossings](figures/axial-length.png)

*Figure 4. Directional correlations of the 80% solvent specimen in Figure 1. The marked points show the first sampled lags below the dotted threshold. Differences between axes survive in a finite cubic box. A missing crossing through half the box is recorded explicitly.* [Per-frame lengths, inventories and hashes](reference/growth.csv)

| Quantity | This study |
|---|---|
| Graph and preparation | Periodic simple cubic. Independent site draws with polymer probabilities $(1-c_0)/2$ each |
| Dynamics | Three conserved labels, Generic physical pair energies, $J=1$, $k_BT=1$ |
| Paper clock | $3L^3$ selected unlike-bond proposals per iteration, including energetic rejections |
| Main trajectories | Three starts at each of three compositions, 32³ sites, 4,800 iterations |
| Size checks | One 48³ run per composition through 4,800 iterations |
| Scope | Discrete lattice morphology. Domain lengths are in lattice spacings. Connectivity in the sections is descriptive. |

## Computational record

The revised twelve-trajectory study contains 9,024,307,200 selected proposals and 1,174,185,542 accepted exchanges. This extension ran only the three 48³ controls. Replaying from their original inputs took **390.2 s elapsed** on the i9-9900K. The three overlapping path times sum to 1,156.8 s, including 1,149.6 s in native advance calls with communication and 2.35 s reading frames. All fifteen earlier control observations matched in labels, counters, energy and lengths. The nine 32³ histories were reused. [Seed and timing record](reference/timing.json) · [Requested and achieved targets](reference/completion.json) · [Methods](METHODS.md)

Emilio N. M. Cirillo, Nicklas Jävergård, Rainey Lyons, Adrian Muntean and Stela Andrea Muntean, *3D morphology formation in a mixture of three differently averse components* (2025), Sec. 2 and Fig. 14. [Published article](https://doi.org/10.1088/1361-651X/ade4e6)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the full simulation command.


Install the dependencies and point `NANOKMC_WORKER` at the ordinary worker in your 1.0.0 installation. Use a fresh output directory for each command. The first command after installation draws the reported figures from the included measurements. The quick run has its own smaller box and horizon.

```powershell
python -m pip install -r requirements.txt
python -B reproduce.py figures-only --out generated/figures
$env:NANOKMC_WORKER = Read-Host 'Path to the installed ordinary NanoKMC executable'
python -B reproduce.py validate --out generated/check
python -B reproduce.py quick --out generated/quick
python -B reproduce.py full --out generated/full
```
