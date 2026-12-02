# Where does NanoKMC spend its time?

In a freshly mixed alloy, an A atom usually has several B neighbours it could swap with. As A-rich domains form, many of those opportunities disappear. A solver can keep drawing random neighbours, keep a list of unlike bonds, or go further and keep lists weighted by the chance of an exchange. We followed six implementations through the same amount of simulated time to measure what each choice saves and what it costs.

![Three-dimensional views of the mixed alloy, emerging A-rich domains and the demixed endpoint](figures/demixing.png)

*Figure 1. One BinaryNN trajectory at 20% A and reduced temperature 0.5. Each sphere is an A atom, coloured by its number of B nearest neighbours in the full periodic FCC lattice. B atoms are hidden to reveal the interior. The unlike-bond count fell from 31,482 to 6,864. The views show actual occupation frames at the indicated observation targets. Each solver follows its own trajectory.* [Saved frames](reference/specimen.npz)

## Where the time goes

Classical spent **13.34 s selecting proposals** in an 18.11 s detailed run. Exact-Class accepted every proposal it selected, yet spent **1.27 s of its 1.39 s** discovering and refreshing affected entries. These are two different bills for reaching the same horizon. One solver repeatedly looks for a useful pair. The other pays to keep a useful pair ready to draw.

![Elapsed instrumented advancement time by phase for six solver variants](figures/phase-time.png)

*Figure 2. First detailed cost block at 20% A, $T^*=0.5$, through 30,000 common MCS. The bar length is measured advancement time. Each coloured width uses the sampled phase fractions within each of four intervals. Local upkeep combines discovery, cache repair and list or class maintenance where applicable. Weakly sampled contributions are shown separately. The ordinary-worker timings appear in Figure 4.* [Phase measurements](reference/phases.csv) · [Sampling coverage](reference/coverage.csv)

| Solver | Selected proposals, millions | Post-selection energy decisions, millions | Accepted exchanges, millions |
|---|---:|---:|---:|
| Classical | 491.520 | 41.332 | 1.194 |
| Generic | 41.874 | 41.874 | 1.188 |
| BinaryNN | 41.874 | 41.874 | 1.188 |
| Partial-Filter | 121.825 | 41.900 | 1.209 |
| Rate-Category | 2.264 | 2.264 | 1.137 |
| Exact-Class | 1.160 | 0 | 1.160 |

Classical discarded 450.19 million same-species draws. Partial-Filter starts from an eligible A atom, but its neighbour choice still produced 79.93 million structural rejections. Generic and BinaryNN selected directly from the unlike bonds and made exactly the same 41,873,630 decisions in this case. Their backends explain an important difference in Figure 2. Generic reads the local neighbourhood for the energy test. BinaryNN uses cached counts. The sampled energy-and-acceptance time was **0.96 s for Generic and 0.40 s for BinaryNN**. BinaryNN’s 1,188,342 accepts imply exactly 19,013,472 count-cache writes under the fixed-FCC update rule. [Method-specific counters](reference/work_totals.csv)

Rate-Category still tested the residual acceptance probability of each selected bond. Exact-Class folded that energetic decision into weighted selection and class repair. Its zero in the middle column coexists with **48.75 million bonds tested for a class update** and **22.13 million transfers** between active classes. Only Classical observes an original-trial count on these clocks. The selected-proposal column uses each method’s own draw convention.

## As the domains grow, the work changes

![Selected proposals per unit progress and changes in sampled phase allocation during demixing](figures/changing-work.png)

*Figure 3. Left, exact segment proposal counts divided by actual reached MCS in the cold 20% runs. The Generic and BinaryNN curves coincide. Right, the change in sampled time share from the first 5,000 to the final 15,000 MCS, in percentage points. The two early intervals are combined by elapsed time. A dash means the phase is absent or had fewer than 20 hits in either window. Small changes are descriptive. The complete segment data retain all phases and actual coordinates.* [Interval counters](reference/segments.csv) · [Interval phase estimates](reference/segment_phases.csv)

Classical drew 16,384 proposals per MCS throughout. As the unlike-bond list shrank, Generic and BinaryNN dropped from **2,257 proposals per MCS** in the first interval to **1,228** in the last. Exact-Class dropped from **104 to 32**. Fewer proposals did not eliminate catalogue work. Local upkeep still accounted for about 91% of late Exact-Class advancement. On BinaryNN the corresponding sampled share fell from about 17% early to 11% late.

## Four conditions on the ordinary worker

![Three serial production repeats for each solver at two compositions and temperatures](figures/ordinary-runtime.png)

*Figure 4. Each cell has three runs from the same saved configuration and seed. Small points and horizontal spans give the individual measurements and observed range. Circles and open diamonds mark the native-evolution and end-to-end medians. Short ranges can be narrower than a marker. End to end includes the case adapter, native execution and export. These are technical repeats on one host.* [All timings](reference/runs.csv) · [Medians and ranges](reference/production.csv)

BinaryNN had the shortest median ordinary runtime in all four measured cells. In the cold 20% case its native median was **1.115 s** (1.111–1.119 s) and its end-to-end median was **1.403 s** (1.399–1.408 s). Warming that alloy increased the Exact-Class median from 1.37 to 6.65 s. The corresponding runs executed 1.16 million and 6.49 million exchanges, each requiring local repair. Classical’s native median instead moved from 17.57 to 17.11 s with the same number of original opportunities. Composition mattered too. At $T^*=0.5$, increasing A from 20% to 40% raised the Partial-Filter median from 4.75 to 7.19 s. These results concern this binary workload and its supported clocks.

## What does measurement cost?

Each entry below gives the **native / end-to-end** percentage change against the ordinary run in the same block. Each number is the median of three paired changes at 20% A and $T^*=0.5$. Every mode wrote the same five frames and scalar rows.

| Solver | Instrumented, off | Summary | Detailed |
|---|---:|---:|---:|
| Classical | 0.0 / −0.1 | +2.5 / +2.5 | +3.1 / +3.5 |
| Generic | +3.1 / +2.6 | +4.9 / +5.0 | +5.1 / +8.3 |
| BinaryNN | +0.5 / +0.3 | +8.3 / +7.4 | +9.2 / +13.5 |
| Partial-Filter | −2.4 / −2.3 | +3.1 / +3.5 | +3.5 / +4.7 |
| Rate-Category | +0.1 / −0.2 | +7.0 / +5.8 | +1.1 / +5.6 |
| Exact-Class | −2.6 / −1.7 | +1.9 / +2.0 | +5.2 / +8.9 |

The off column measures the change of executable. Using the instrumented-off run as the denominator isolates the additional collection cost. BinaryNN’s median native change on that basis was +7.2% for summary and +8.7% for detailed. Rate-Category’s detailed-versus-ordinary native measurements ranged from **−4.1% to +6.2%**. Three blocks leave its small median difference inconclusive. Detailed sampling also uses a second physical core, even where the increase in elapsed time is small. [Matched block ratios](reference/matched_cost.csv) · [Both timing boundaries and observed ranges](reference/cost_summary.csv)

## Computational record

| Quantity | Measurement |
|---|---|
| Workload | $k=5$, 16,384 periodic FCC sites. The nominal 20% and 40% starts contain 3,277 and 6,554 A atoms. Like bonds have energy −0.5 and unlike bonds zero. |
| Native methods | Classical, two Active-Filtered backends, Partial-Filter, four-group Rate-Category and eight-class Exact-Class. Simulation seed 1. |
| Horizon | Requested 30,000 common MCS. Reached progress ranged from 30,000 to 30,000.025112 across the profiles. Positive overshoot was retained. |
| Measurements | 72 sparse ordinary runs, 24 explanatory profiles and 72 matched cost runs. Six profiles also serve in the cost cohort. With warm-ups and scientific checks the full queue had 182 serial launches and took 18.2 minutes. |
| Host | Intel Core i9-9900K, Windows x64, accepted GCC 16.2.0 build. The advancing thread used CPU 2. Detailed sampling used CPU 4 on a separate physical core, with independent observer seed 24681357. |
| Coverage | 109,277 hits in 96 explanatory intervals spanning 151.85 s of instrumented advancement. All intervals received samples. The smallest had 62 hits and the longest gap was 72.2 ms. |

Each matched ordinary/instrumented comparison reproduced the occupations and scientific scalars at all five observation boundaries. The endpoints also matched all 24 accepted Stage12a occupation hashes. Generic and BinaryNN implement the active-pair method described by Newman and Barkema. The methods supplement explains the other architectures, clock denominators, scientific identity checks and sampling limits. [Methods and attribution](METHODS.md) · [Verified run records](reference/evidence_index.json)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the full simulation command.


For a figures-only replay, extract this example, open PowerShell in its directory and run the first two commands. For native runs, set `NANOKMC_HOME` to your Windows installation prefix. Keep each worker beside its bound helpers and runtime libraries. Use fresh output directories.

```powershell
python -m pip install -r requirements.txt
python -B reproduce.py figures-only --out generated/figures

$env:NANOKMC_HOME = Read-Host 'Path to the NanoKMC installation prefix'
$env:NANOKMC_WORKER = Join-Path $env:NANOKMC_HOME 'bin/nanokmc.exe'
$env:NANOKMC_PROFILE_WORKER = Join-Path $env:NANOKMC_HOME 'profiling/bin/nanokmc.exe'
python -B reproduce.py quick --out generated/quick
python -B reproduce.py full --out generated/full
```

Quick runs BinaryNN and Exact-Class through 300 MCS, checks ordinary versus detailed frames, and produces its own two smoke-test figures. Full runs the reported measurement programme, preserves receipts and traces, checks the deterministic scientific records, and draws figures from the new timings. Run it when the host is free of competing simulations. Detailed mode needs two permitted Windows group-0 CPUs on distinct physical cores. Use `--worker-cpu` and `--observer-cpu` to select an available pair if CPUs 2 and 4 are unsuitable.
