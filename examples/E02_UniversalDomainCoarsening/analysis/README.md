# Measuring coarsening from saved occupations

Majumder and Das used the first zero of the spin correlation for the three-dimensional curves in Figs. 11–12. The domain length here is the separation at which an A or B site loses its positive spatial association with sites of the same species. It is measured in units of the simple-cubic spacing. Every time point samples the fixed attempted-MCS clock. [Primary study, §II.A and §III.B](https://arxiv.org/pdf/1101.4524)

## From a snapshot to a length

The input gives site labels 0 and 1 on a periodic $L^3$ lattice, reshaped with $z$ fastest. Assign spins $+1$ and $-1$. Before processing, check that each frame is balanced, arrives at its requested MCS, has the correct byte offset and reproduces the worker's unlike-bond count in a fresh six-neighbour graph. For $J=1$, this count $B$ gives $H/N=-3+2B/N$.

The U01-P1 convention uses one synchronous majority pass over the central spin and its six first neighbours. The old frame provides all seven votes. An isolated minority spin disappears in the measurement, while a flat interface survives. The original paper describes majority filtering and permits different iteration counts or neighbourhoods according to noise level. Its exact three-dimensional settings are unavailable. The raw trajectory is saved separately.

For the resulting field $q$, let $m=N^{-1}\sum_i q_i$. Measure the real-space product sum over all periodic origins at each displacement by an FFT autocorrelation and aggregate the integer pair sums in radial bins. Displacements use the minimum-image convention, with $|\mathbf d|\leq L/2$. Bin $r$ spans $[r-0.5,r+0.5)$, clipped to that ball. Each displacement carries its actual multiplicity. For each replica,

$$C(r)=\frac{\sum_{i,\mathbf d\in r}q_i q_{i+\mathbf d}}{N\,n_r}-m^2,$$

where $n_r$ is the number of displacement vectors in the bin. Average $C(r)$ across complete independent replicas, then linearly interpolate the first transition from a positive bin to a nonpositive bin. A missing crossing gives a blank length. The raw balanced case has $m=0$. Filtering can introduce a small $m$, so the files also retain the filtered product average without subtraction, as written in the paper's Eq. (11). The half-box cutoff, radial binning and averaging order are explicit analysis choices for this comparison.

## Comparing sizes and slopes

The three-dimensional Fig. 11(b) coordinates use the supplied offsets $t_0=10$ MCS, $\ell_0=2.5$ sites, trial exponent $\alpha=0.35$ and $x_0=5$. Define $Y=(\ell-\ell_0)/(t-t_0)^\alpha$, $x=(\ell_{\max}-\ell_0)/(t-t_0)^\alpha$ and $X=x/(x+x_0)$. A descriptive estimate of $\ell_{\max}$ is admitted only if all lengths are finite and their range over the final factor of at least three in time is within 5% of their mean, with at least three saved samples and a final horizon of at least 3,000 MCS. The window starts with the last point at or before one third of the terminal time. Its mean supplies the estimate and its start appears in the table. Blank $X$ values mean saturation was not established under this rule. A short nearly horizontal segment alone cannot demonstrate thermodynamic equilibration. The authors report a finite-size onset near $0.7\ell_{\max}$ and difficulties collapsing their smallest box.

Figure 12 uses $\ell'=\ell-\ell_s$ for $\ell_s=0,2.5,5$ and $t'=t-10$. Our $\alpha_i$ is the centred secant between the neighbouring observations in $\log\ell'$ versus $\log t'$ and is plotted against $1/\ell'$ at the middle time. Only positive shifted times and lengths enter. Numerical differentiation and averaging details in the original plot are unresolved. Finite-window fits independently regress $\log(\ell-2.5)$ on $\log(t-10)$ at the common design windows 100–1,000 MCS (primary), 50–500 MCS and 300–3,000 MCS. A full window with at least three finite, positive lengths is required. Taking raw, filtered and uncentred curves through the same analysis exposes protocol sensitivity. The longest eligible window at the smallest size can already reflect finite-size effects.

The uncertainty columns show exploratory 95% percentile intervals from 1,000 resamples of whole replica histories (seed base 2602 plus $L$). Each draw recomputes the ensemble correlation and first zero, then its growth and slope statistics. Sampling keeps correlations across time. The $X$ interval is conditional on the selected plateau window. Estimates with fewer than two histories, or with fewer than 95% defined bootstrap estimates, have blank limits. With four replicas, interval endpoints are coarse and do not include uncertainty in the source protocol, binning or published plot readings.

## Reproduce the measurement

From the E02 example directory, choose a fresh output directory and pass the run directory containing each completed Lxxx_rxx case.

```powershell
python -B analysis/validate.py
python -B analysis/analyze.py --runs ../research-data/runs --output ../fresh-measurements
```

The optional flag `--evidence ../fresh-pair-sums` saves every replica's raw and filtered ordered spin-pair sum, pair count, magnetization and energy for every sampled time and shell. [Estimator](./analyze.py) · [Independent ordered-pair, majority and synthetic controls](./validate.py)

| Table | Contents |
|---|---|
| [Growth](./reference/growth.csv) | Ensemble first zero, interval, length divided by box side (`m_over_L`), plateau and finite-size coordinates. |
| [Radial correlation](./reference/correlation.csv) | Untransformed ensemble correlation as a function of size, time, filter convention and integer radius. |
| [Local exponent](./reference/alpha.csv) | Shifted finite log-time derivative, inverse length, interval and differentiation window. |
| [Fixed-window fits](./reference/fits.csv) | Log–log slope with fixed published offsets, interval and number of observations. |
| [Analysis summary](./reference/summary.json) | Sampling counts and estimator parameters. |
| [Same-size comparison](./reference/fig11a_comparison.csv) | Figure 11(a) plot readings, length differences at matched times and sensitivity to the horizontal reading range. |
| [Published local slopes](./reference/fig12_comparison.csv) | Figure 12 plot readings and comparable local slopes from the largest box at matched inverse shifted lengths. |
| [Radial-range sensitivity](./reference/radial_sensitivity.csv) | Same frames measured with the primary spherical range and with every minimum-image displacement of the periodic cube. |

## What controls the comparison?

At 10 MCS in the largest box, filtering increases the measured first zero from 1.980 to 2.450 spacings. By 1,000 MCS these estimates are 4.996 and 5.030. Subtracting the filtered magnetization squared changes the length by at most 0.002 spacings across all three sizes from 10 MCS onwards wherever both definitions have a crossing. First zeros of the random initial state fluctuate strongly because the true long-range correlation is near zero. The initial snapshots document the preparation and their tabulated zeros should not be read as pre-existing domains.

The largest-box finite-window slope changes from 0.632 (50–500 MCS) to 0.462 (100–1,000) to 0.395 (300–3,000). At 5,000 MCS its $Y=0.2397$ is close to the paper’s reported growth amplitude of approximately 0.24. Agreement of one amplitude at one time does not establish an asymptotic exponent. At 100,000 MCS, the $L=32$ mean-function crossing at 15.835 is close to the maximum observable radius of 16. Only 942 of the 1,000 resampled curves cross, so the interval is withheld. For $L=16$, the ensemble curve loses its measurable crossing from 30,000 MCS. The published small-box plateau lies beyond the chosen radial cutoff. No size satisfies the predeclared saturation check, leaving the full Figure 11(b) collapse unresolved.

The [source marker readings](../references/fig11a_readings.csv) include a horizontal reading uncertainty and a vertical reading range. Match only the same box size and interpolate the measured connected length linearly in log(time) between adjacent finite saved lengths. The resulting CSV also gives the measured length at each edge of the source time-reading interval where available. Rows outside the simulated horizon or lacking a resolvable local crossing are marked explicitly. Reproduce this comparison with the following command.

```powershell
python -B analysis/compare_publication.py --growth ../fresh-measurements/growth.csv --output ../fresh-measurements/fig11a_comparison.csv
python -B analysis/compare_fig12.py --alpha ../fresh-measurements/alpha.csv --output ../fresh-measurements/fig12_comparison.csv
```

For $L=32$ the Figure 11(a) markers at 46,000, 67,000 and 86,000 MCS read approximately 12.6, 13.9 and 14.8 spacings. The interpolated NanoKMC lengths are 13.79, 15.07 and 15.62, respectively. Their positive differences of 5.5–9.4% exceed the stated graphical reading ranges. The small ensemble, radial estimator near the box limit and unavailable source implementation constrain interpretation.

An additional sensitivity calculation uses every minimum-image displacement in the cube. Beyond $L/2$, shells have incomplete angular coverage, and the last bin of the primary measurement can acquire extra vectors even when the interpolated zero lies slightly inside $L/2$. This gives a measurable terminal $L=16$ plateau of 7.83 spacings over 30,000–100,000 MCS. The published small-box plateau is approximately 10.8. Including the outer vectors alone therefore does not account for the difference. Neither larger box meets the plateau criterion with the extended range. This separate diagnostic uses the same primary time windows and original frames.

```powershell
python -B analysis/radial_sensitivity.py --runs ../research-data/runs --growth ../fresh-measurements/growth.csv --output ../fresh-measurements/radial_sensitivity.csv
```
