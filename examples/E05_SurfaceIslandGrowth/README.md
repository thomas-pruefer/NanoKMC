# How far can an adatom travel before an island catches it?

On a growing surface, a newly deposited atom may stay isolated, meet another atom or join an existing island. Its mobility changes as soon as it forms a bond. This study follows a single adsorption layer on a square lattice and asks how the balance between arrival, diffusion and detachment sets the density of islands at 10% coverage.

![Four square-lattice occupation maps show a sparsely populated surface developing connected, ramified islands as coverage grows.](figures/arrival-to-islands.png)

**Figure 1.** One simulated surface at 650 K and bond energy 0.4 eV, following the first row of Oliveira and Aarão Reis’s Fig. 1. Each pixel is one site. Colour counts occupied nearest neighbours, including neighbours across the periodic boundary. The same 100 × 100 field is shown throughout. The original paper shows a crop of this width from a larger system. The density comparison below uses the paper’s separate 1.0 eV condition. [Saved maps and rendering](figures.py) · [Scientific references](REFERENCES.md)

## More diffusion, fewer islands

Across a twentyfold increase in $R=D/F$, the island density in the 80 × 80 simulations fell from **0.00497 to 0.00180 islands per site**. Mobile atoms increasingly reach existing islands before they meet another free atom to start a new one. The fitted island exponent was **−0.338** with a 95% path-bootstrap interval of **−0.350 to −0.326**. The paper reports −0.33(1) over a wider interval of $R$.

![Island and monomer densities at ten percent coverage, with data from the published figure and NanoKMC results from three system sizes.](figures/density-scaling.png)

**Figure 2.** Counterpart to the main plot and inset of published Fig. 2(a). Open triangles trace the 1.0 eV source markers. Circles show independent 80² path means and 95% bootstrap intervals. Diamonds are the 120² endpoint checks. Blue squares are the means of two 512² paths per setting. The axes use the original $R$ values throughout. Over the five simulated ratios the island densities are within **5.2%** of log-interpolated source readings. [Source markers](reference/figure2a.csv) · [Means, sampling errors and comparisons](reference/densities.csv)

The monomer curve tells a different story. The paper reports a slope of −0.67(3), close to the dilute nucleation prediction of −2/3. Our small-box slope was **−0.103** (95% interval **−0.163 to −0.039**). At the high end of the sweep, an entire 80² patch contained only about one isolated atom at the observation. This makes the instant at which the surface is counted consequential.

| $R$ | 80² paths | Islands per site | Monomers per site |
|---:|---:|---:|---:|
| 500,000 | 40 | 0.004969 | 0.0002305 |
| 1,000,000 | 40 | 0.003980 | 0.0001758 |
| 2,000,000 | 40 | 0.003305 | 0.0001523 |
| 5,000,000 | 64 | 0.002324 | 0.0001563 |
| 10,000,000 | 64 | 0.001804 | 0.0001636 |

An island is any periodic four-neighbour component with at least two adatoms. A monomer has no occupied nearest neighbour. Each fit uses the logarithm of the ensemble mean, including contributions from paths with zero monomers. Dropping one endpoint in turn gives island slopes from −0.349 to −0.326 and monomer slopes from −0.165 to −0.023. The literature comparison supports the island scaling in the admitted window. The primary data do not reproduce the published monomer scaling. [Fit windows and bootstrap intervals](reference/slopes.csv)

## What the last arrival contributes

Every 80² surface is observed immediately after its 640th **successful** deposition. An atom landing away from an island adds one monomer at that instant. Its density contribution is $1/6400=0.00015625$, already larger than the paper’s high-$R$ monomer density. We can measure the effect directly because the controller records where each arrival lands.

![Mean monomer density just before and immediately after the final deposition on three substrate sizes.](figures/last-arrival.png)

**Figure 3.** Filled markers and solid lines give the observed endpoint. Open markers and dashed lines give the state immediately before that same insertion, reconstructed from its site and the endpoint frame. At $R=10^7$, 56 of 64 final arrivals on the 80² surface had four empty neighbours. The mean monomer count rose from **0.172 to 1.047** in that single insertion. Both states belong to the same history and differ by one occupied site. [Path-level measurements and frame hashes](reference/paths.csv)

On the 512² surface, one newly isolated atom contributes only $3.81\times10^{-6}$ per site. At $R=500{,}000$ the two paths had 18 and 23 monomers. At $R=2{,}000{,}000$ they had 10 and 4. Those mean densities are 18% and 25% below the corresponding source readings. The island means at the same two settings agree with the readings to within 0.3%. Two paths per ratio cannot determine a large-system monomer exponent. The 2013 paper establishes fixed coverage but does not specify the exact within-arrival observation order for its published curves.

## How a bond changes the next hop

For a departing atom with $m$ occupied nearest neighbours, the total hopping rate is

$$D(m)=D_0\exp[-(E_s+mE_N)/(k_BT)]=D\epsilon^m,\qquad \epsilon=\exp[-E_N/(k_BT)].$$

Under the declared total-rate convention, one specified empty direction has rate $D\epsilon^m/4$. Landing on an occupied substrate site blocks a deposition attempt. Hops move atoms between sites and preserve their number. Each successful deposition adds exactly one. This is a one-layer model of effective adatoms with reversible detachment.

![A native one-bond detachment before and after the hop, alongside accepted hop counts by departure coordination.](figures/detachment.png)

**Figure 4.** A cyan adatom leaves its sole bonded neighbour in an actual recorded exchange. The two grids show the same five-by-five patch. The chart counts departures in a separate 32² trajectory at 900 K and 0.4 eV. Of 193,360 native hops, 1,154 took a singly bonded atom into isolation and 42 did the same for a doubly bonded atom. No triply bonded departure occurred in this path. Its table entry remained positive. These counts depend on the abundance of each environment as well as its hopping rate. [Event reconstruction](trace.py) · [Measured transition counts](reference/event_study.json)

| Quantity | Principal density calculation |
|---|---|
| Surface | Initially empty, single-layer square lattice, site exclusion, four nearest neighbours, periodic boundaries |
| Incident flux $F$ | 0.1 s⁻¹ per substrate site, including blocked arrivals |
| Prefactor and energies | $D_0=10^{13}$ s⁻¹, $E_s=1.3$ eV, $E_N=1.0$ eV |
| Temperature and coverage | 789–936 K across five simulated ratios. Stop after the insertion reaching $\lceil0.1L^2\rceil$ atoms. |
| Sizes and sampling | 248 independent 80² histories, 16 checks at 120², four at the published check size 512² |
| Native model | Custom square translations, Generic solver, ordered local probability table, exact original-attempt clock |
| Controller | Independent Poisson arrivals. Poisson-distributed original diffusion trials between arrivals. |

The full published fit starts at $R=5\times10^4$. At the three proposed low-$R$ settings through $2\times10^5$, the finite probability for detaching a triply bonded atom falls below the accepted worker’s 64-bit resolution. We excluded those settings to keep **every detachment channel open** on the simulated surfaces. At the lowest admitted ratio the three-bond probability still has a 22.3% relative quantization error. The one-bond channel responsible for the first stage of detachment is much better resolved. The rate table, directional convention, source ambiguities and independent qualification are documented together. [Physical and numerical methods](METHODS.md) · [Precision by neighbour count](reference/precision.csv)

## Computational record

The accepted ordinary NanoKMC **0.2.0-rc.1** worker ran the diffusion process. Python proposed arrivals and committed single-site edits through the installed `CaseSession` interface. On a lattice of $N$ sites, a native original trial samples one of $2N$ edges. A Poisson intensity of $ND/2$ gives the required $D/4$ per edge. The native worker accounts for skipped and rejected proposals before each arrival. In 5,000 small-system trials the distribution after the first arrival agreed with an independently enumerated combined generator. [Interleaving derivation and controls](METHODS.md)

The 248 primary sessions accumulated **370.15 billion original trials** and **44.47 million accepted hops**. Their elapsed acquisition times sum to **1,068 s** across concurrent paths. The sum of child CPU time measured across diffusion advances was **1,006 s**. Calls for reads, edits and requested snapshots occupied **13.3 s** of controller wall time, and the Python loop outside timed session calls took **6.6 s**. The serial calibration gave approximately **20–24 µs per no-work protocol round trip**. These measurements use different boundaries and some overlap. Summed elapsed times are not the duration of a parallel batch.

The host was a Windows x86-64 Intel Core i9-9900K. The worker used the accepted MSYS2 UCRT64 GCC 16.2.0 build with effective `-O1`, profiling off and operating-system affinity. Complete coupled restart is unavailable. Each trajectory is independently reproducible from its native and controller seeds. [Timing boundaries and costs](COMPUTATION.md) · [Worker provenance](reference/environment.json)

## References

T. J. Oliveira and F. D. A. Aarão Reis, *Scaling in reversible submonolayer deposition*, Physical Review B **87**, 235430 (2013). Clarke and Vvedensky’s underlying growth model and the historical evidence for directional normalization are listed with the primary source. [References and digitization](REFERENCES.md)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the simulation command.


Use Python 3.10 or later. These commands regenerate all figures from the compact records and run a quick coupled simulation on 40² sites. Point to the ordinary executable in your NanoKMC installation, alongside its supplied `nanokmc_io` directory. Each command needs a fresh output directory.

```powershell
python -m pip install -r requirements.txt
python -B reproduce.py figures --out work/figures
$worker = Read-Host 'Path to the installed ordinary NanoKMC executable'
python -B reproduce.py quick --worker "$worker" --out work/quick
```

The first command below runs the independent scientific controls. The second reproduces the bounded scientific study, including the 512² cases. To remeasure existing trajectories instead, extract the optional research-data ZIP and pass the folder containing the acquisition groups. No other example or unpublished input is required.

```powershell
python -B reproduce.py validate --worker "$worker" --out work/checks
python -B reproduce.py study --worker "$worker" --jobs 4 --out work/study
python -B reproduce.py replay --data PATH_TO_E05_ResearchData --out work/reanalysis
```
