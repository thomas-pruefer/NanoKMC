# Single-file diffusion: how far can a particle go when it cannot pass?

Mark one particle in a narrow channel and follow it. It can hop left or right into an empty site. So can its neighbours, but none can squeeze past another. The marked particle below moves two sites to the left and later returns to its starting point. Its two nearest neighbours stay on their original sides throughout. This simple constraint changes how far a tracer can explore, even though its microscopic hopping rate stays the same.

![Three snapshots of the same single-file channel above the unwrapped trajectories of its tracer and neighbours.](figures/single-file-channel.png)

*Figure 1. Three views of the same 23 sites on a periodic one-dimensional chain. Red marks the tracer, teal and purple its immediate neighbours, and small dots empty sites. At times 0, 8 and 64 the tracer occupies sites 0, −2 and 0. Below, each line follows one particle on the unwrapped chain. The lines connect observations every 1/8 model time unit. The identities were independently recovered from all 1,055 accepted hops.*

## A tenfold wait buys roughly three times the variance

At half filling, increasing the observation time from 300 to 3,000 raised the tracer variance from **13.60 to 43.73 sites²**. An isolated particle would gain a factor of ten. The crowded particle gained a factor of 3.22, close to $\sqrt{10}$. At early times a tracer can still explore a nearby vacancy before repeated encounters with its neighbours constrain its motion.

![Tracer mean-square displacement at three densities and for an isolated particle, with the local variance exponent approaching one half.](figures/tracer-transport.png)

*Figure 2. Left, mean-square displacement of the designated tracer, with pointwise ±1.96 standard-error bars. Crosses are measured isolated-particle controls. Dashed lines give the density-dependent asymptotes. Right, the local logarithmic slope of the centered variance between adjacent observation times, plotted at their geometric midpoint. Shaded bands use the same uncertainty convention. This more precise estimate uses every particle in a ring as an equivalent origin and keeps each independent history together when estimating errors.*

For the infinite equilibrium file, the long-time prediction in these units is

$$
\operatorname{Var}X(t)\sim\frac{1-\rho}{\rho}\sqrt{\frac{2t}{\pi}}.
$$

The variance and mean-square displacement both grow approximately as $t^{1/2}$ when drift vanishes. The **root**-mean-square distance grows only as $t^{1/4}$. At half filling and $t=3000$, it is about 6.6 sites, compared with about 55 sites for an isolated tracer.

| Occupied fraction $\rho$ | Designated-tracer variance | All-origin variance | Infinite-file prediction | Measured exponent, $t=300$–3,000 |
|---:|---:|---:|---:|---:|
| 0.25 | 117.03 ± 4.90 | 128.92 ± 1.11 | 131.11 | 0.510 ± 0.004 |
| 0.50 | 45.56 ± 1.99 | 43.73 ± 0.31 | 43.70 | 0.507 ± 0.003 |
| 0.75 | 14.08 ± 0.72 | 14.51 ± 0.12 | 14.57 | 0.502 ± 0.004 |

*Variances are in sites² at $t=3000$ on 1,024-site rings. Uncertainties are one standard error across independent path blocks. The last column is the two-time slope of the all-origin variance. Its value was free to differ from one half.*

The designated tracer’s mean displacements were −0.226, −0.176 and +0.025 sites in order of increasing density. At quarter filling the single-tag variance falls about 11% below the asymptote. Averaging the equivalent particle origins on those same histories reduces the discrepancy to 1.7%. The averaged variance on independent 2,048-site rings was 128.29 ± 1.22, 44.27 ± 0.39 and 14.54 ± 0.14. The size comparison supports the crossover in this time window. The low-density estimates still show a finite-time departure. [All means, variances, mean squares and slopes](reference/transport.csv)

## What does the tracer find ahead of it?

A tracer that ends farther to the right tends to find more particles just ahead and fewer behind. To measure that connection, stand at the tracer’s final position, look $r$ sites away and ask whether a bath particle is there. The first cross-cumulant $C_1$ is the covariance of that yes-or-no answer with the tracer’s signed displacement. A positive value means occupancy at that offset is associated with a larger rightward displacement.

![Signed first-order tracer–density covariance with the exact profile, and forward residuals for both system sizes and the published numerical curve.](figures/tracer-density.png)

*Figure 3. Counterpart of the first-order curve in Grabsch et al., Fig. 2(a), at $\rho=0.5$ and $t=3000$. The dark curve is the analytical profile. Points average 12 adjacent sites on the same side of the tracer. Open points show every second bin from the designated tracer to keep the figure legible. Filled points use all equivalent origins. The two sides were measured separately on the same histories, without reflection averaging. Right, residuals from the bin-averaged theory and readings of the published simulation curve. Bars are pointwise ±1.96 standard errors.*

With $v=r/\sqrt{2t}$, the theory gives $\Phi_1(v)=\tfrac{1-\rho}{2}\operatorname{sgn}(v)\operatorname{erfc}(|v|)$. Across the nearest 12 sites, we measure **+0.2267 ± 0.0023 ahead** and **−0.2263 ± 0.0022 behind**, against **±0.2264**. Across all 32 signed bins the root-mean-square difference from theory is 0.00174. For 15 matched positive-distance bins, it is 0.00150 against the numerical line drawn in the paper. These comparisons use the analytical hop-rate convention throughout. [Matched literature readings](reference/figure2_comparison.csv) · [Unbinned signed profiles](reference/profiles.csv.gz)

## The model and the clock

| Quantity | E07 choice |
|---|---|
| Channel | Periodic ring of 1,024 sites, independent controls at 2,048 sites, lattice spacing 1 |
| Occupations | One tracer, $M-1$ bath particles, $N-M$ empty sites, $M=\rho N$ |
| Initial state | Tracer at 0, uniformly sampled subset of bath sites, fresh preparation and RNG streams per history |
| Motion | Bath–empty and tracer–empty exchanges between nearest neighbours. Each permitted hop has rate $w=1/2$ per direction. |
| Interactions | Hard site exclusion, zero interaction energy, identical particle mobilities |
| Sampling | 17 fixed model times from 0 to 3,000. Main paths by density: 1,024, 1,536 and 1,024. Size controls: 384 per density. |

NanoKMC’s Generic solver uses the one-dimensional custom lattice and an exchange mask. Adjacent particles cannot exchange, so particle order is conserved even across the periodic seam. The external clock independently draws the number of nominal bond attempts in each observation interval from a Poisson law with mean $Nw\Delta t$. The exact native session includes structurally skipped attempts. Reading a frame preserves the unspent part of a waiting interval.

The paper’s analytical generator fixes $w=1/2$. Its numerical Methods describe picking one of $M$ particles and one direction, with a total attempt rate $N$. Read literally, that gives $w=N/(2M)$. The authors’ actual Figure 2 implementation and ring length remain unresolved. Our comparison uses the analytical convention without fitting a time factor. Model time has no material calibration. [Clock derivation, order proof and finite-size limits](METHODS.md)

## Which displacements contribute to the mean?

![Measured probability masses of the designated tracer displacement at three observation times.](figures/displacements.png)

*Figure 4. Signed displacement of the designated tracer at half filling, across 1,536 independent histories on 1,024-site rings. Each point of support is an integer lattice displacement. The probabilities retain the measured asymmetry of the sample.*

The narrow early peak includes particles that finish where they started, including those that hopped out and back. The distribution broadens in both directions. Retaining the full distribution lets us distinguish the mean square $\langle X^2\rangle$ from the centered variance $\langle X^2\rangle-\langle X\rangle^2$. Both can be reconstructed from the compact counts. [Displacement distributions](reference/distributions.csv)

## How much of the higher-order signal is visible?

The second cross-cumulant asks how local occupancy varies with the **size** of a centered displacement. The third asks about an additional association with its signed cube, after subtracting the contribution already explained by the first covariance and the displacement variance. That subtraction makes the third-order profile sensitive to rare displacements.

![Second-order density correlations at three densities and the third-order profile at half filling, with uncertainties and literature comparisons.](figures/higher-orders.png)

*Figure 5. Counterparts of Fig. 2(b) and the third-order part of Fig. 2(a), at $t=3000$. Points show all-origin estimates in forward signed bins with pointwise ±1.96 standard errors. Dashed curves give bin-averaged analytical predictions. Thin solid curves join matched readings of the published numerical lines. The underlying data include both signs of $r$.*

The second-order estimates resolve density dependence. At quarter filling the first two forward bins give −0.550 ± 0.067 and −0.700 ± 0.071. The depression away from the tracer is visible, although its precise depth and position remain uncertain. At half filling, the nearest-bin third-order estimate changed from −0.222 to +0.145 to +0.403 as the sample grew from 384 to 768 to 1,536 histories. Its final standard error is **0.274**, compared with a predicted signal of **0.377**. The first-order profile is resolved. The available third-order data cannot establish the detailed shape of the published curve. [Sampling convergence](reference/convergence.csv)

## Computational record

The six production ensembles completed 4,736 independent histories in **244.6 s** on an Intel Core i9-9900K with five concurrent ordinary workers and profiling disabled. They consumed 9,043,935,170 nominal attempts and accepted 3,837,215,249 hops. Production retained block-level moments, histograms and per-path observation hashes. A separate native identity-tracked run verified the compact reconstruction against every accepted hop and the final checkpoint. [Timing boundaries, software identity and workflows](COMPUTATION.md) · [Validation results](reference/validation.json)

## Scientific reference

A. Grabsch, A. Poncet, P. Rizkallah, P. Illien and O. Bénichou, “Exact closure and solution for spatial correlations in single-file diffusion,” *Science Advances* **8**, eabm5043 (2022). The principal targets are Fig. 2(a,b) and the asymptotic profiles in the supplementary information. [Original article](https://doi.org/10.1126/sciadv.abm5043) · [Reference editions and curve extraction](REFERENCES.md)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the simulation command.


From the extracted example directory, reproduce the five figures from the supplied data.

```powershell
python -m pip install -r requirements.txt
python -B reproduce.py figures --out generated/figures-only
```

To run NanoKMC, point the example at the ordinary worker in your installation. The quick route runs 48 independent paths and the illustrated channel and checks particle order and displacement. Use a fresh output directory for each command.

```powershell
$env:NANOKMC_WORKER = (Resolve-Path 'PATH/TO/ordinary/bin/nanokmc.exe').Path
python -B reproduce.py quick --out generated/quick
python -B reproduce.py validate --out generated/validation
python -B reproduce.py full --out generated/full
```

The full command reproduces the six ensembles, verifies their integer block data and redraws the scientific figures. The optional research archive supports a complete offline replay. [Reproduction guide](COMPUTATION.md)
