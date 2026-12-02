# Magnetization Relaxation in a Kinetic Ising Chain

How does a magnet lose its alignment when all its atoms stay in place? In this idealized one-dimensional model, each fixed site carries a magnetic moment that points up or down. Neighbouring moments favour alignment, while thermal fluctuations can reverse individual spins. Start every spin pointing up and watch the same 64 sites over time. One ring fluctuates. The average over many rings follows a decay law that Glauber calculated exactly.

![Four snapshots of one 64-spin ring. All arrows initially point up. Patches of downward arrows appear at the same fixed sites over time.](figures/spin-rings.png)

*Figure 1. One saved trajectory, read left to right across each row. Amber arrows point up (+1) and indigo arrows point down (−1) along a common magnetic axis. Site 0 is at the top and the sites run clockwise in every panel. Bending the chain into a ring shows how the last site connects to the first. The perspective is schematic. The labels give model time in units of $1/\alpha$. [Saved configurations](reference/space_time.npz)*

## From one fluctuating ring to Glauber’s decay law

At $\alpha t=16$, **39 of the 64 spins** in Figure 1 point up and **25** point down. That ring still has magnetization $m=(39-25)/64=0.21875$ per site. At the same instant, the mean of **512 independent 64-spin trajectories** is only **0.0254 ± 0.0086** (standard error). A single ring can retain appreciable alignment even when the ensemble has nearly lost its memory of the starting state.

![Mean magnetization of 64- and 256-spin rings against the exact exponential, alongside the deviations and their uncertainty.](figures/magnetization.png)

*Figure 2. Left, Glauber’s exact mean and NanoKMC estimates from 512 independent trajectories **per ring size**. The illustrated path in Figure 1 was saved separately. Right, differences from the exact curve at selected times, with pointwise bars of ±1.96 trajectory standard errors. Consecutive times share the same trajectories.*

For a ring prepared entirely up, Glauber’s zero-field solution is

$$
\langle m(t)\rangle=e^{-\alpha(1-\gamma)t},\qquad
\gamma=\tanh\!\left(\frac{2J}{k_BT}\right).
$$

At the chosen coupling $J/(k_BT)=0.5$, the predicted half-life is $\alpha t_{1/2}=2.907$ for either ring size. At $\alpha t=4$ the two measured means bracket the exact value of **0.3853**. The longer chain also gives a more precise estimate at the same number of trajectories.

| Model time $\alpha t$ | Exact mean | 64 spins, mean ± SE | 256 spins, mean ± SE |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 |
| 1 | 0.7879 | 0.7898 ± 0.0043 | 0.7844 ± 0.0021 |
| 2 | 0.6208 | 0.6327 ± 0.0061 | 0.6213 ± 0.0030 |
| 4 | 0.3853 | 0.3907 ± 0.0075 | 0.3842 ± 0.0037 |
| 8 | 0.1485 | 0.1408 ± 0.0085 | 0.1570 ± 0.0045 |
| 16 | 0.0220 | 0.0254 ± 0.0086 | 0.0211 ± 0.0044 |

The largest absolute deviations across all 33 recorded times were 0.01193 and 0.00897. The rate scale was fixed before simulation. At the final time the remaining signal is small enough that the absolute uncertainties matter more than a percentage error. [Full series](reference/relaxation.csv)

## What makes a spin reverse?

Look at sites 13, 14 and 15 early in the illustrated trajectory. Site 14 points down between two up neighbours. One thermal reversal brings it into alignment with both. The arrows change at a fixed location.

![Site 14 changes from down to up. Sites 13 and 15 stay up throughout the illustrated interval.](figures/single-spin-reversal.png)

*Figure 3. Two consecutive saved observations of the same three sites in Figure 1. The native accepted-exchange counter increased by one between them. The centre spin reversed and its two neighbours kept their orientations.*

The energy of this zero-field ferromagnetic chain is a sum over neighbouring pairs. Each aligned pair contributes $-J$ and each opposed pair contributes $+J$, with $J>0$ and periodic closure $s_N=s_0$. The reversal in Figure 3 lowers the energy by $4J$.

$$
H=-J\sum_{i=0}^{N-1} s_i s_{i+1},\qquad
w_i=\frac{\alpha}{2}\left[1-\frac{\gamma}{2}s_i(s_{i-1}+s_{i+1})\right].
$$

Here $w_i$ is the **rate** at which spin $i$ reverses. For the down spin in Figure 3 the rate is $0.8808\alpha$. After the reversal the same spin can flip back at $0.1192\alpha$. If its neighbours point in opposite directions, the rate is $\alpha/2$. This gives domains a way both to form and to break up.

## How NanoKMC represents the same reversal

NanoKMC advances **exchanges of occupation labels**. The example encodes one physical spin with a pair of labels. Reading from top to bottom, A–B represents up and B–A represents down. Swapping the pair represents a logical spin reversal. Each column keeps its own A and B throughout the run.

![Three occupation columns before and after the central B–A pair swaps to A–B. Outlined upper labels of the neighbouring columns are read to determine the exchange probability.](figures/paired-spin.png)

*Figure 4. The same event as Figure 3 in the computational representation. Each column has one allowed A–B exchange. The double arrow marks the selected column. Teal outlines mark the two spectator labels read for this proposal. Grey squares are immobile padding.*

The Generic solver reads the first occupation in each neighbouring column, uses those spectators and the ordered central pair to look up $w_i/\alpha$, and tests the exchange. There are three native edges per column. Only the edge joining A and B is eligible. Sampling all $3N$ edges at total Poisson rate $3N\alpha$ gives each spin the prescribed opportunity rate, including skipped and rejected attempts. [Input template](case.toml.in) · [Table and decoder](model.py) · [Clock derivation and validation](METHODS.md)

| System | Scientific choice |
|---|---|
| Physical geometry | Periodic one-dimensional ring, 64 or 256 logical spins |
| Native geometry | Custom periodic grid of $N\times3\times1$ sites, one permitted bond per logical spin |
| Primary preparation | All spins +1, zero field, $K=0.5$, $\alpha=1$ per model time unit |
| Clock | Independent Poisson counts at intensity $3N\alpha$, exact native attempted clock |
| Main observations | 33 equally spaced observations through $\alpha t=16$ |

## How magnetic domains forget their initial pattern

To follow a particular spin, read one horizontal line in Figure 5 from left to right. To see the whole chain at one instant, read a vertical column. A **domain** is a consecutive run of spins that point the same way, including across the periodic boundary. In the upper history, small reversed domains appear inside the initially aligned chain. Their boundaries move as neighbouring spins turn. In the lower history, the regularly spaced domains visible on the left lose their original spacing.

![Space–time maps for an initially aligned ring and a ring prepared in four-up, four-down domains. Each horizontal row follows a fixed spin.](figures/spin-histories.png)

*Figure 5. Time runs horizontally and site position runs vertically. Amber is up and indigo is down, as in Figure 1. The upper map is the complete sampled history behind the four opening snapshots. The lower map follows a second prespecified trajectory. Each column is one saved observation, spaced by $1/16$ in $\alpha t$. A site can flip more than once between observations.*

The second preparation starts with zero net magnetization, even though its pattern is strong. The Fourier component with wavelength eight measures how much of that initial pattern survives. Glauber’s finite-ring solution predicts a decay rate of $1-\gamma\cos(\pi/4)=0.46147$ in units of $\alpha$, nearly twice the uniform-mode rate of 0.23841.

![Normalized period-eight Fourier component over time, and the negative-spin distribution in an independent-spin control.](figures/mode-and-fluctuations.png)

*Figure 6. Left, the initial pattern’s fundamental Fourier component, averaged over 192 independent 64-spin paths, with pointwise ±1.96 SE. Right, a different experiment switches off the interaction. The histogram counts negative spins across 384 independent 64-spin paths at $\alpha t=1$. The line gives the exact binomial probabilities.*

At $\alpha t=4$ the measured pattern amplitude was **0.1646 ± 0.0114 SE**, against **0.1579** analytically. At late times the mode falls below the sampling precision. The independent-spin control checks fluctuations as well as mean decay. At $\alpha t=1$, the mean negative-spin count was 20.10 and its variance was 14.04, compared with exact values 20.23 and 13.83. [Histogram and distribution checks](reference/binomial.json)

## Computational record

The two primary ensembles used 1,024 paths. Including the validation ensembles and the two illustrated histories, production comprised 1,794 native trajectories, 8,772,032 nominal attempts and 917,680 accepted flips. Acquisition took **81.0 s** with five concurrent sessions on an Intel Core i9-9900K. The private NanoKMC 0.2.0-rc.1 ordinary worker ran with profiling disabled. The rate scale defines model time and has no material-specific calibration. [Timing boundaries and executable provenance](COMPUTATION.md)

The scientific comparison concerns the analytical zero-field finite ring. It covers its mean relaxation, one spatial mode and selected distributional limits. The clock, finite-temperature transition law and encoding were checked independently of agreement with the decay curve. [Scientific checks](reference/scientific_checks.json) · [Qualification](reference/qualification.json)

## Scientific reference

R. J. Glauber, “Time-Dependent Statistics of the Ising Model,” *Journal of Mathematical Physics* **4**, 294–307 (1963). Equations 9–10 and 17 specify the local law. Equations 30 and 47–51 give the first moments and finite-ring modes. The chain sizes, seeds and observation schedule here are choices for evaluating that analytical result. [Original paper](https://doi.org/10.1063/1.1703954) · [Reference notes](REFERENCES.md)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the simulation command.


From the extracted example directory, install the pinned Python dependencies and render all six figures from the included scientific records. This route needs only the Python dependencies. [Spin illustrations](spin_illustrations.py) · [Figure-generation script](figures.py)

```powershell
python -m pip install -r requirements.txt
python -B reproduce.py figures --out generated/figures-only
```

With NanoKMC built and installed, point the command at your worker. The quick run executes 22 paths, including both illustrated trajectories, and checks their clocks, spin parity and final observations. Use a fresh output directory for each command.

```powershell
$env:NANOKMC_WORKER = (Resolve-Path 'PATH/TO/ordinary/bin/nanokmc.exe').Path
python -B reproduce.py quick --out generated/quick
python -B reproduce.py validate --out generated/validation
python -B reproduce.py full --out generated/full
```

The full command regenerates the ensembles, analyses all 1,794 paths, recomputes the scientific comparisons and renders the figures. [Archive replay and file guide](COMPUTATION.md)
