# Model, observation and estimators

## One bond clock per edge

Let $L$ be the continuous-time generator on occupations and the tagged position. With lattice spacing one, each occupied site can hop into either empty nearest neighbour at rate $w=1/2$. Every such directed hop corresponds to exactly one of the $N$ undirected edges. A nominal attempt chooses an undirected edge uniformly. An occupied–empty edge changes state with probability one. An edge with two particles or two vacancies leaves the state unchanged. Thus the original-attempt transition kernel is $P=I+L/(Nw)$.

The custom lattice has one forward vector $(1,0,0)$ and $N$ sites. The accepted worker’s exact clock uses the number of sites times the number of canonical directions as its opportunity count. If $B$ edges are eligible, it geometrically skips failures with success probability $B/N$ and samples an eligible edge uniformly. An empty catalogue consumes requested nominal time without jumps. At zero bond energy all eligible selections pass acceptance. Each trajectory verifies this equality from native counters.

For a fixed interval $\Delta t$, independently sample $K\sim\mathrm{Poisson}(Nw\Delta t)$. Then $E[P^K]=\exp(\Delta t L)$. The public session advances to the **cumulative absolute integer** attempt index at each requested time. Zero-count intervals repeat the state. Partial geometric waits survive intermediate reads. One native MCS contains $N$ nominal opportunities, so its expected value at model time $t$ is $wt=t/2$. The realized index fluctuates. The initialization, Poisson increments and worker seed are separate child streams. [Model and deterministic input](file_model.py) · [Native session driver](observe.py)

The published particle-selection paragraph uses total rate $N$ with $M$ occupied sites. If applied literally, each allowed direction has rate $N/(2M)$. A printed time $t$ in that procedure corresponds to analytical-generator time $t/\rho$. Neither the actual historical clock implementation nor the Fig. 2 ring length was established. The comparison keeps the primary analytical clock and the nominal figure time throughout.

## Annealed preparation and limits

Place the tracer at site 0. Choose $M-1$ distinct bath sites uniformly among the other $N-1$. Repeat for every independent history, including its stochastic evolution. At a fixed time, the generator preserves the uniform fixed-count equilibrium marginal. Initially the probability that a particular neighbour is empty is $(N-M)/(N-1)$. The short-time variance therefore starts with derivative $2w(N-M)/(N-1)$. Interactions become visible as the tracer repeatedly encounters the same neighbours.

The source’s infinite-file equilibrium result uses Bernoulli occupations conditioned on a tracer at zero. Fixing $M$ introduces weak global anticorrelations. The collective diffusion length used for the profiles is $\sqrt{2t}=77.46$ sites at the final time, compared with circumferences 1,024 and 2,048. The sampled windows extend to $|r|=192$ and never overlap their periodic copies. The independent size comparison probes the combined sensitivity to circumference and fixed count. It does not extrapolate to infinite size. At sufficiently long times a finite ring can move collectively and cross over again.

## Exact unwrapping from compact reads

Order the occupied sites clockwise starting at the tracer. Their ranks are physical particle identities as long as every accepted move swaps a particle with a vacancy. Let $p_j$ be the previous ordered, **unwrapped** positions. For a new observation, let $b_j$ start at the wrapped tracer position and increase clockwise for one turn around the ring. Every order-preserving lift consistent with this observation has the form $b_j+kN$ with one common integer $k$.

If there were $H$ hops, then $\sum_j|b_j+kN-p_j|\le H$. Two different lifts are separated by at least $MN$ in that sum-of-distances metric. Consequently $2H<MN$ guarantees uniqueness. The code inserts extra reads when necessary, limiting the **nominal attempts** in any interval to $\lfloor(MN-1)/2\rfloor$. This bounds the accepted hops even on an exceptionally mobile trajectory. The unique winding is the nearest integer to $\sum_j(p_j-b_j)/(MN)$. Each read checks the total displacement budget, the parity of the residual hop count, the tracer and occupied populations, and the number of eligible native edges. No assumption about a typical displacement or shortest path around the seam is required. [Unwrapping code](file_model.py)

The public exact-attempt session can read occupations at arbitrary integer attempts. Its particle-tracking option is available in ordinary batch runs. The production session therefore tracks the distinguished tracer by species and the other particles by cyclic rank. The independent **batch** witness records native identities and accepted events. The final identity checkpoint agrees with explicit event replay. This avoids billions of production event rows. The illustrated chain retains its entire event trace in the local archive.

## Cumulants with a moving origin

At a fixed model time let $X$ be the unwrapped displacement and $\eta_r$ the bath occupancy at the final tracer site plus signed offset $r$. The source profile is $w_r(\lambda)=E[\eta_r e^{\lambda X}]/E[e^{\lambda X}]$. Its derivatives at zero couple density to successive displacement fluctuations. For $r\ne0$, total and bath occupancy agree. At $r=0$ the tracer is present and the bath occupancy is zero. We exclude that site.

Write $d=X-\bar X$ and $u_r=\eta_r-\bar\eta_r$, using the **measured** means for that density, time and origin convention. The finite-sample plug-in estimates are

$$
C_1=\overline{u_r d},\qquad C_2=\overline{u_r d^2},\qquad
C_3=\overline{u_r d^3}-3C_1\overline{d^2}.
$$

The pooled variance uses the second moment minus the squared sample mean. The MSD is the uncentered second moment. Each independent block retains integer sums of $X^k$ for $0\le k\le4$ and $\eta_r X^k$ through third order, separately by origin and observation. All raw sums are combined before centering. The estimators have ordinary finite-sample plug-in bias. At third order, two much larger terms can nearly cancel. The code compares the moment expansion against direct centered products, including a nonzero shift of every displacement. Histograms separately reproduce the published mean, MSD and variance. [Block statistics](blocks.py) · [Reduction](analysis.py) · [Checks](verify.py)

**Two origin conventions.** The designated tracer begins at site 0. A second estimator successively treats every physical particle as the origin on that same trajectory. Under uniform fixed-count preparation, choosing a uniform particle and translating it to site 0 gives the same tagged initial law. This follows by sampling a uniform occupied subset of the ring and then choosing its uniformly marked member. Translation invariance and identical particle hop rates preserve the equivalence during evolution. For an auxiliary origin, the originally marked particle is an ordinary bath particle. At nonzero offsets an occupied site supplies the correct indicator in either convention. Integer circular cross-correlations evaluate the all-origin sums. A direct signed-offset loop checks the orientation and weights. All particles on one simulated ring remain in the same statistical block.

**Uncertainty and resolution.** Main blocks contain 32 independent histories. Size-control blocks contain 16. Each figure uses a delete-one-block jackknife, with the entire time series, signed offsets and particles of a block deleted together. Binned errors come from deleting blocks before calculating the bin mean. Local exponents are differences of log centered variance over differences of log time. The reported decade exponent uses the fixed endpoints 300 and 3,000. Averages over same-side spatial bins use widths 4 at $t=300$ and 12 at $t=3000$. Theory is evaluated at each integer offset and averaged identically. Positive and negative bins remain distinct. The prefix convergence diagnostic uses the first quarter, half and all blocks, with no uncertainty comparison treating these nested estimates as independent.

## Native qualification

| Independent control | Outcome |
|---|---|
| Enumerate all directed hops and all canonical edges on a six-site ring with two bath particles and one tracer | 60 states, 216 directed off-diagonal channels. The scaled one-attempt kernel equals the continuous-time generator. |
| Identity-tracked run | All 32,192 accepted events replayed. Every move was a unit hop into a vacancy. Cyclic order and lifted displacements agreed at every hop, including 904 tracer seam crossings each way. All endpoint identity labels matched the native checkpoint. |
| Observation partition | Split, repeated and unsplit target schedules produced byte-identical accepted-event logs. At every observed target the count matched the event prefix. |
| Fixed-time distribution | 4,000 independent Poisson intervals at $t=0.8$ from a common small-ring state, checked against a matrix exponential. All 367 zero-count intervals preserved the state. The largest standardized discrepancy among states with at least eight expected observations was 2.10 or less. |
| Isolated tracer | Translation invariance gives independent increments in disjoint time segments. Across 1,536 segments the measured variances at times 1, 4, 16 and 64 were 1.043, 3.821, 15.363 and 62.845, against $2wt=t$. |
| Full occupancy | Both species populations were conserved and no hop occurred while the nominal attempted clock advanced. |

[Native and analytical qualification records](reference/validation.json) · [Unbinned signed-offset results](reference/profiles.csv.gz)
