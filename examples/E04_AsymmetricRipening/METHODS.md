# From a local exchange to a radius distribution

## What the dissertation fixes

Thomas Prüfer’s dissertation uses a lattice site to represent a volume of Si or oxide. The single FCC lattice represents both environments. Each nearest-neighbour exchange transports two equal volumes in opposite directions and conserves both populations. Section 4.3.4 starts with random 2% minority phase in a nominal 27 nm cube. Figure 4-18 compares annealing morphologies. Figure 4-19 compares distributions at a common mean radius of 1.2 nm over 50 reaction pathways for each phase and three choices of the uncertain oxide-end bond parameter. The diffusivities and simulated annealing times have their own calibration uncertainty. [Dissertation, Chapters 4.1–4.3](https://tud.qucosa.de/api/qucosa%3A70979/attachment/ATT-0/)

| Reported condition | E04 realization or outstanding question |
|---|---|
| Closed system, FCC, 0.4338 nm, 1373 K | Periodic closure and 62 conventional cells give 26.8956 nm, 953,312 sites and 19,066 minority sites. The exact historical integer cell and outer boundary remain open. |
| Initially homogeneous 2% minority | Uniform fixed-count selection without replacement, rounded to the nearest integer. Python seed 41819. Complement the same set of site IDs for each phase. Worker seed 41903. |
| Bulk activation barriers and prefactors | Tables 1–2 and Eqs. 49–55. Silicon in oxide uses 4.69 eV and 0.046 cm²/s. Effective oxide in Si uses the O-in-Si calibration of 2.59 eV and 0.224 cm²/s. |
| Interface law | Chapter 4.1, Eqs. 38–46, and Eq. 60. Our interpolation choice and normalization are explicit below. |
| Scaled distribution at 1.2 nm | The thesis defines the radius ratio and unit-integral density. Cutoff, bin edges, pathway weighting, exact crossing rule and original per-path radii remain unresolved. |
| Different material times at comparable size | Store native attempted MCS. The two candidate clock conversions have different physical interpretations. Historical selector and accelerated clock bookkeeping remain unresolved. |

The local design follows the v0.4 *U03 — Matrix-dependent mobility: closed-system Ostwald ripening of nanocrystal ensembles* card. U03-P1 described possible geometry, rate, observation and analysis choices. Here the acquisition has hard caps and a single paired start per box size. The relevant card assumptions are specified on this page so the example can be reproduced independently.

## Species, orientations and rates

NanoKMC receives species in the literal order `["oxide","Si"]`. For an unlike pair, let $i$ be the Si site and $j$ the oxide site. Count Si among the eleven other neighbours of each endpoint, giving $n_i$ and $n_f$. Four sites occur in both lists. Their union has eighteen distinct sites and contains $q$ Si labels. The difference $d=n_i-n_f$ depends on seven exclusive sites on each side. Reversing the physical move preserves $q$ and negates $d$. Swapping the order in which the same physical pair is passed to the evaluator preserves both descriptors.

For each endpoint let $\tau_0=a^2/(12D_0)$, using $a$ in centimetres. Its values are $3.40910\times10^{-15}$ and $7.00083\times10^{-16}$ s. At each integer $q$, interpolate $E_A$, $E_{NN}$ and $\tau_0$ linearly between their endpoints with fraction $q/18$. Interpolating $\tau_0$ before taking its reciprocal matters. The printed Eqs. 42–44 multiply the endpoint difference by $z$ while describing an environment count up to 18. Literal multiplication by this count makes the attempt time negative for part of the range. The endpoint interpolation here is physically admissible. Historical implementation of that interpolation is unconfirmed.

$$
w_q=\tau_0(q)^{-1}\exp[-E_A(q)/(k_BT)],\qquad
K(q,d)=\frac{w_q}{w_{18}}\min\!\left(1,\exp[-dE_{NN}(q)/(k_BT)]\right).
$$

$k_BT=0.1183159857$ eV and $w_{18}=444541.63$ s$^{-1}$. For a fixed environment the ratio of forward to reverse probabilities is $\exp[-dE_{NN}(q)/(k_BT)]$ before integer quantization. At constant $E_{NN}$, $H=-E_{NN}\sum_{\langle u,v\rangle}\eta_u\eta_v$ at fixed composition gives exactly this exchange energy, with $\eta=1$ for Si and each bond counted once. When $E_{NN}$ varies with $q$, the construction establishes the local transition law. A proof of cycle consistency would be needed to infer a global equilibrium Hamiltonian.

The public case uses `fcc_binary_counts_v1`, rows $q=0,\ldots,18$ and columns $d=-7,\ldots,7$. The ordinary worker reports `fcc_binary_union_19x15`, evaluator `fcc_union_counts`, explicit `binary_nn` and `exact_mcs`. All 285 cells are supplied. Only 173 satisfy $|d|\le\min(q,18-q)$. The worker represents $0<K<1$ by $\lfloor 2^{64}K\rfloor$ after parsing binary64 and treats unity as unconditional. Across the three tables, the smallest reachable probability was $2.19\times10^{-13}$ and the largest reachable relative loss from integer flooring was $9.39\times10^{-8}$ or less. Even the smallest geometrically unreachable corner survived with 444 integer units. All 855 integer cutoffs were checked using the accepted C++ header, independently of the scalar high-precision reference. [Table entries and integer cutoffs](reference/thresholds.csv) · [Verification results](reference/checks.json)

## Which clock?

Every attempted MCS contains $N$ original trials. On a periodic FCC lattice there are $6N$ undirected nearest-neighbour edges. The native exact clock skips ineligible opportunities by sampling geometric waiting times. Conditional on an eligible trial, it selects uniformly from unlike edges and applies the supplied probability once. Each isolated tracer has twelve incident edges, hence $2K$ mean accepted hops per native MCS. The jump length is $a/\sqrt{2}$.

| Mapping | Seconds per MCS | Interpretation |
|---|---:|---|
| Dissertation calibration | $1/w_{18}=2.24951\times10^{-6}$ | Fastest isolated label makes one jump per source MCS in the diffusivity calibration. |
| Native two-incidence tracer calibration | $2/w_{18}=4.49902\times10^{-6}$ | A native fastest tracer makes two jumps per MCS on average. This conversion recovers the endpoint diffusivity from $D=\langle r^2\rangle/(6t)$. |

On 500 sites the fast tracer made 16,358 hops over 8,192 MCS. With 511 complete 32-hop blocks its unwrapped MSD was 1.020 times $32a^2/2$. The isolated slow tracer accepted zero of 200,271 eligible proposals over 100,000 MCS. At $K(0,0)=4.02\times10^{-9}$ the expected accepted count was only 0.000805. Its diffusivity ratio is supported by the endpoint law and integer threshold. The bounded sample cannot measure a slow-tracer MSD slope. We apply neither clock conversion to the native record. An independently recovered historical selection and time-accounting rule would settle which comparison is appropriate.

## Reading the clusters

Connect nearest-neighbour minority sites across periodic boundaries and count every site exactly once. For a component of size $n$, $V=n a^3/4$ and $R=(3V/4\pi)^{1/3}$. Primary summaries include $n\ge2$ and use the arithmetic mean of the individual radii. A dimer is a resolved pair under this rule. Thermodynamic critical size is a separate question.

Number density is $N_{\mathrm{cl}}/(La)^3$ for $L$ conventional cells. The operational dissolved fraction is the number of minority sites outside resolved components divided by all sites outside resolved components, including all majority sites. For cutoff two the numerator counts monomers. The denominator shrinks as minority sites enter clusters. This counts finite-time matrix occupancy. Equilibrium solubility requires an equilibrated system. An edge crossing a displayed face is included in connectivity. The analysis tests for wrapping cycles and retains any winding component.

For $\rho=R/\bar R$, the density per bin of width 0.05 is $N_k/(N_{\mathrm{cl}}\,0.05)$. At $\rho\ge3$ store overflow as probability mass. The displayed cumulative distribution gives equal weight to each resolved cluster within its own snapshot. There is one pathway per setting. The evidence includes every component size and cutoff sensitivity for 1, 2, 3, 5 and 10 sites, allowing different scientifically justified choices. At 4,000 MCS in the nominal box, moving the cutoff from 2 to 5 changes the Si mean from 0.219 to 0.295 nm and the count from 1,864 to 15. For oxide the mean changes from 0.412 to 0.421 nm and the count from 1,162 to 1,107. This sensitivity matters most for the almost immobile random mixture. [All sizes](reference/cluster_counts.csv) · [Cutoff sensitivity](reference/series.csv) · [Scaled histograms](reference/scaled_radius.csv)

A first hit means the first *saved* mean radius at or above 1.2 nm. Discrete observations cannot exclude an unobserved short crossing. Retain all administrative non-hits. A single sphere of radius 1.2 nm requires about 355 effective sites. The 20-cell box has only 640 minority sites, so even complete segregation can support at most one resolved particle on average at that radius if the arithmetic mean reaches it. The nominal box contains enough material for at most 53 at that mean. At a future matched-radius gate, retain each pathway’s first-hit time and its normalized histogram, list the proportion of non-hits and specify whether the ensemble weights pathways or individual clusters. [Passage register](reference/passage.csv)

An accepted move of an isolated minority label into contact with a cluster counts as capture. A move from one or more like neighbours to none counts as emission. Contacts exclude the two exchanged endpoints. These local events distinguish attachment from detachment even when the frame-level resolved population is increasing. Tracking the lifetime or individual fate of an entire crystal through mergers and splits would require an additional lineage convention.
