# How far can the material model be followed?

## What was measured

Three clock/orientation controls precede the material study. A six-case sweep holds the initial minority sites and native seed fixed in the 20-cell box. The two 62-cell cases test the thesis-scale volume. Only the central interaction energy has longer trajectories. Every run had a finite MCS horizon and a wall-clock cap. The longer oxide path was capped at 155,590 MCS regardless of the radius. The 50-pathway ensembles from the source remain outside this acquisition.

| $E_{NN}(0)$ in the 20-cell box | Si accepted at 4,000 MCS | Oxide accepted | Oxide resolved count | Oxide mean radius |
|---:|---:|---:|---:|---:|
| 0.16 eV | 0 | 519,078 | 35 | 0.420 nm |
| 0.24 eV | 0 | 428,240 | 38 | 0.419 nm |
| 0.32 eV | 0 | 361,018 | 40 | 0.412 nm |

The three Si paths gave identical configurations over this interval. Their nearly frozen initial states provide little information about eventual sensitivity to the bond energy. The oxide values are correlated single-start observations. They cannot establish an energy ordering for an ensemble at fixed radius. At 160,000 MCS in the central small-box oxide run, the twelve resolved components ranged from 18 to 109 sites. Two moves occurred on the complementary Si path. [Complete run inventory](reference/runs.csv) · [Counts by component size](reference/cluster_counts.csv)

At the full-volume 4,000-MCS cap, the worker processed 9.27 million selected proposals per native second for Si and 6.83 million for oxide. Acceptance among selected proposals was $4.01\times10^{-8}$ and 0.1266. The reduced active catalogue removes like pairs, but a rejected unlike proposal still incurs an evaluation. The full-volume central oxide extension made 73,052,717 accepted exchanges in 254.58 native seconds. At the two 0.35 s clock horizons its mean radius was 0.545 and 0.581 nm, respectively. Neither observation reached the requested radius.

The input-generation script writes the deterministic occupations and the complete 285-entry table. Public command time starts immediately before launching `nanokmc case` and ends at return. It includes adapter preparation, native startup, evolution and export. It excludes example-local generation, analysis and plotting. The long oxide run recorded 11 byte frames (10,486,432 bytes) and 148,325,814,080 original trials. Its adapter recorded 1.88 s of preparation and 0.004 s in its export measurement. Native observation work is included in the applicable native boundaries. No Python controller interleaved moves. [Scientific identities and timings](reference/runs.csv) · [Recorded environment and offline costs](reference/environment.json)

## The expensive branch

Under the source calibration, 47 h implies **75.2 billion MCS**. Reading the same duration with the native two-incidence tracer calibration implies **37.6 billion MCS**. Both exceed the Windows worker’s 32-bit unsigned MCS coordinate for a single exact-clock run. At the measured full-box early Si rate (16.13 native seconds per 4,000 MCS), holding the workload fixed would give **about 9.6 or 4.8 years of serial evolution for one pathway**, respectively. The changing interface could change throughput significantly. These are cost scenarios for two time labels. The actual first-passage time is unknown. A change of physical-time label by itself cannot bring the observed oxide radii to 1.2 nm.

The smallest Si-rich particles already present in the random initial state dominate the operational number average. This makes the historical lower size threshold and ensemble weighting important for comparison. Even if a single large component appeared, it would not by itself satisfy a *mean*-radius criterion. All endpoints, including those with no accepted exchange, remain in the data. [Passage register](reference/passage.csv)

## What would reducing the contrast change?

As a feasibility calculation, keep the energy factor and use $[w(q)/w(18)]^\alpha$, with $\alpha=\log C/\log(2.4878\times10^8)$ for a chosen endpoint contrast $C$. The two phases retain different local mobility, and the mobility cancels from each local forward/reverse ratio. This compression changes the relative speeds of different environments within a trajectory. A global clock multiplier cannot restore the original kinetics.

| Endpoint contrast | Initial accepted exchanges per MCS, Si in oxide | Oxide in Si |
|---:|---:|---:|
| Material, $2.49\times10^8$ | 0.000226 | 28,112 |
| Hypothetical 1,000 | 38.0 | 30,736 |
| Hypothetical 100 | 362.8 | 31,540 |

The calculation enumerates all 224,288 unlike bonds of the actual initial 953,312-site box and sums their conditional probabilities divided by six. These are instantaneous expectations for the *initial state*. Later rates, first-passage times and distributions require simulations. At the material setting the initial mean waiting time for the very first Si exchange is about 4,434 MCS. Neither reduced row represents an acquired trajectory. [Exact initial-state sums](reference/initial_hazards.csv)

**Recommendation for review.** Retain E04 as an example of how matrix-dependent kinetics changes clustering at fixed attempted time, with an explicit feasibility boundary for the published comparison. A separate decision can authorize a contrast-1,000 pilot if the scientific question becomes how ripening responds to an adjustable mobility asymmetry. Such a study would lose the material-time comparison. Recovering the historical cluster definition, interpolation code and selector would be the most informative step towards the dissertation target.

## Independent tests

- Every saved frame was checked against scalar counts and the attempted clock. Event logs were replayed at every saved observation in the diagnostic cases. The negative and positive signed-difference columns are distinguished by a deliberately asymmetric 0/1 table. All 5,545 observed validation exchanges belonged to enabled classes. Fifty direct full-graph Si–Si energy differences agreed with the descriptor.
- A separate 60-digit decimal evaluation checked all three local tables. A standalone C++ probe read the identical text through the accepted `FccExchangeProbabilities.h` and returned all 855 native thresholds. Exhaustive combinatorial enumeration covers all $2^{18}$ assignments and 173 reachable descriptor classes. The rare slow endpoint survives the native integer conversion.
- The independent graph check uses all pairwise minimum-image distances of the 640 tracked sites. Its components match the local-neighbour traversal on both initial and final small-box configurations. Synthetic boundary and winding fixtures check periodic connectivity. Scaled histogram masses integrate to unity including overflow.
- A scalar observation with zero accepted exchanges is retained as a scientific observation. Replayed prefixes with different observation schedules and event logging reproduce the saved occupations and scientific counters on common coordinates. Repeated prefixes do not increase the number of independent paths.

[Verification results](reference/checks.json) · [Numerical law checks](verify_law.py) · [Event replay and geometry checks](checks.py)

The optional native probe can be rebuilt in an empty working directory against the original accepted `source/src` headers. A C++17 compiler is required for this extra check. The ordinary example workflow uses the stored probe verification and independently recomputes the cutoffs with Python integer arithmetic. An optional `--probe PATH_TO_PROBE` on the replay or study command additionally repeats the native decoding. The ordinary NanoKMC executable is supplied separately and has SHA-256 `ec7b01b8c0bf3b764bec275a81049d2fdce4e22194fc0e897b7b9dee74b5a2b6`.

```powershell
$headers = Read-Host 'Directory containing the accepted FccExchangeProbabilities.h'
New-Item -ItemType Directory -Force work/probe | Out-Null
g++ -std=c++17 -O1 -I "$headers" threshold_probe.cpp -o work/probe/threshold_probe.exe
```
