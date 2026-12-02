# From an exchange graph to Glauber’s continuous-time ring

## Which site carries the spin?

The custom cell with coordinates $(x,y,0)$ has number $3x+y$. Periodic closure in $y$ and a single canonical offset $(0,1,0)$ give each triplet three **undirected** edges. Only labels A and B may exchange. Every reachable triplet contains one A, one B and one padding site fixed at $y=2$. The sole permitted edge is always the canonical edge $(x,0)\to(x,1)$. The spin is +1 when the first endpoint carries A. Coordinates $x-1$ and $x+1$ wrap in the physical chain, including at the seam. The first-endpoint labels at those coordinates enter the probability table in left, right order. The native graph offers no exchange along $x$. [Input generation](model.py)

The complete table index orders first endpoint, second endpoint, left spectator, right spectator, using three species per position. Of 81 entries, eight are reachable. The others have value zero. With the thermal energy set to one in the input, $K$ enters the dimensionless probability table directly. The aligned zero-temperature test supplies $\gamma=1$ as an exact limiting table. The worker receives a positive thermal-energy input in that control.

## The physical clock

Write $M=3N$ and consider one native nominal attempt. Each physical spin has one eligible edge among $M$ edges. Its probability of flipping on this attempt is $w_i/(M\alpha)$. For the logical generator $Q$ the native one-attempt kernel is therefore $P=I+Q/(M\alpha)$. The exact native clock represents the intervening ineligible attempts by a geometric wait with success probability $N/M$. It chooses uniformly from the eligible list and applies the local acceptance probability. A rejected selection still consumes its attempt.

For a fixed observation interval $\Delta t$, an independent Poisson draw of mean $M\alpha\Delta t$ supplies its number of original attempts. The sample advances to the **cumulative integer** count, and the occupations are read there. Summing over the Poisson count gives the continuous-time transition matrix,

$$
\sum_{k\ge0}e^{-M\alpha\Delta t}
 \frac{(M\alpha\Delta t)^k}{k!}P^k
 =e^{M\alpha\Delta t(P-I)}=e^{\Delta tQ}.
$$

Counts in disjoint intervals are independent. If the count is zero the previous state persists. An unfinished geometric wait belongs to the native session and survives a read. The driver performs no population edits in scientific trajectories. A native MCS equals $3N$ nominal attempts. The expected native MCS at time $t$ is $\alpha t$, but its realized value fluctuates. The fixed-time observations are exact in distribution for the represented table, up to native acceptance thresholds, clock arithmetic and pseudorandom number generation. Each path gets separate streams for its native seed and Poisson draws. Equilibrium preparation has a third seed namespace. [Trajectory acquisition](simulate.py) · [Protocols](ensemble.py)

## Small-ring qualification

1. **Generator.** Enumerate all 256 configurations of the eight-spin ring. Construct one generator from all swaps allowed by the actual input table and a second from total periodic bond energies before and after each of 2,048 single flips. The independent heat-bath expression is $1/(1+\exp(\Delta H/k_BT))$ in model units. Its forward/reverse ratio is $\exp(-\Delta H/k_BT)$. The largest matrix-entry difference, including the diagonal sums, was $2.22\times10^{-15}$. Detailed balance with the full Gibbs distribution held to $1.74\times10^{-18}$ in pairwise probability flux.
2. **Native event witness.** Run the ordinary worker for 65,000 exact attempts, replay all 7,030 accepted exchanges, and reconstruct occupations at split targets. For each of the eight ordered triplets, accumulate its expected event count over the pre-event dwell times using total-energy differences. Standardize the count discrepancy by its predictable Bernoulli standard deviation. The largest absolute standardized discrepancy was 1.17. These diagnostics share exposures and are descriptive. All eight triplets flipped, including fully aligned ones.
3. **Order and conservation.** A separate deliberately asymmetric table admitted only a positive left and negative right spectator. Repeated one-attempt native tests triggered exactly the two predicted positions. Post-flip restoration in this diagnostic exercises both complementary labels. Each observed scientific frame passed complement and padding checks. Native validation and the terminal inventory confirmed $N$ labels of each species. Magnetization from a signed sum agreed with $1-2n_-/N$ across the full small ring state space. Adjacent-pair estimators agreed with direct periodic bond counts.
4. **Clock partition.** The same seeded worker traversed 65,000 attempts in one advance and in a partition containing short and repeated target indices. The accepted-event files matched byte for byte, the reconstructed state agreed at every observation, and repeated targets left all counters unchanged. The fraction of proposals selecting an eligible pair was within 0.52 standard deviations of $1/3$. In the $\gamma=1$ aligned control there were 355 attempts, 106 eligible selections and zero flips.

[Executable tests](qualify.py) · [All eight rates, exposures and results](reference/qualification.json)

## Estimators and statistical controls

Each independent trajectory contributes one $m=N^{-1}\sum_i s_i$ and one $C_1=N^{-1}\sum_i s_i s_{i+1}$ per observation. The arithmetic mean and its standard error use the sample variance **between trajectories**. Time points within a path and sites within a coupled ring can be correlated. The compact records also retain sitewise means and standard errors. The residual checks flag discrepancies above five trajectory SE as diagnostics. Pointwise plot intervals use 1.96 SE and carry no simultaneous-coverage claim. [Reduction code](analysis.py)

- **Independent spins.** At $K=0$, a spin reverses at rate $\alpha/2$ regardless of its neighbours. Starting up, its probability of ending down is $p=(1-e^{-\alpha t})/2$. The negative count has distribution $\mathrm{Binomial}(64,p)$. At times 1, 2 and 4, adjacent count bins were pooled using only theoretical probabilities (at least ten expected per group). A 9,999-draw multinomial check of Pearson discrepancies gave Monte Carlo $p$ values 0.522, 0.229 and 0.541.
- **Equilibrium.** For $v=\tanh K$, differentiating the finite-ring partition sum yields $C_1=(v+v^{N-1})/(1+v^N)$. Exact enumeration at $N=8$, $K=0.5$ gave 0.46564925. Another 192 paths started from independent exact Gibbs draws and advanced to $\alpha t=4$. The measured correlation was 0.4792 ± 0.0215 SE initially and 0.5052 ± 0.0234 SE at the endpoint. The finite-ring correction over $\tanh K$ is resolved by enumeration. These relatively wide stochastic intervals cannot distinguish that small correction.
- **Spatial mode.** The Fourier eigenvalue at wave vector $k$ is $\alpha(1-\gamma\cos k)$. Project the signed spins on $\exp(-{\rm i}\pi x/4)$, divide by the complex amplitude of the initial pattern, and take the real part. This isolates the fundamental from the higher harmonics of the four-up/four-down square wave. The ensemble’s mean magnetization remains zero by symmetry. Its mode amplitude has its own sampling error.

The physical model is zero-field, nearest-neighbour and one-dimensional. The exact solution is the comparison standard. Material-specific parameters, historical Monte Carlo paths and late-time precision beyond the available statistical resolution lie outside this comparison.
