# Computational record and reproduction boundaries

## Acquisition

All 273 scientific paths use the accepted ordinary NanoKMC 0.2.0-rc.1 Windows x86-64 executable, SHA-256 `ec7b01b8c0bf3b764bec275a81049d2fdce4e22194fc0e897b7b9dee74b5a2b6`. The bound Python adapter is loaded from the selected executable's adjacent `nanokmc_io`. Source parent is Stage12a_AttributionAndLicensing. The qualified MSYS2 UCRT64 GCC 16.2.0 release build uses C++17 and effective `-O1`. No instrumentation or affinity pinning was enabled. Each process owns a separate session directory. The host was an Intel Core i9-9900K. [Machine, dependencies and offline times](reference/environment.json)

| Acquisition | Conditions | Sampling and timing |
|---|---|---|
| Feasibility | 40² at the two admitted endpoint ratios, 80² at the middle ratio | Three separate runs, 0.30, 2.53 and 2.07 s elapsed, respectively |
| Primary | 80², five admitted ratios, 10% coverage | 40, 40, 40, 64 and 64 paths, up to five concurrent, 1,068 cumulative worker-session seconds |
| Finite-size controls | 120², lowest and highest admitted ratio | Eight histories each, 191 cumulative session seconds |
| Published check size | 512², $R=500{,}000$ and $2{,}000{,}000$ | Two histories each, with up to two sessions concurrent. 49.5–49.9 s per low-$R$ history and 162–164 s per middle-$R$ history |
| Morphology | 100², 650 K, 0.4 eV | One surface to 30%, four saved coverage stages, 0.73 s |
| Event-resolved diagnostic | 32², 900 K, 0.4 eV | One surface to 10%, complete native event list, 0.86 s acquisition |

The bounded sessions reached all assigned coverage targets. The native result status reflects the session closing before its computational safety horizon. The example verifies the target count, terminal attempt, successful final arrival, entire arrival stream and both frame and table hashes. All monomer-zero realizations remain in the scientific sample. The infeasible low-$R$ settings appear in the arithmetic inventory without substituted trajectories. A first version of the generator goodness-of-fit report included empty expected-probability bins and consequently had an undefined statistic. The complete local evidence retains that diagnostic, its corrected independent check and its explanation. [Scientific paths](reference/paths.csv) · [Verification](reference/validation.json)

## What the timer measures

- **Native diffusion.** On Windows, sample cumulative native-child kernel plus user CPU time immediately before and after each `advance_to`. This measures native advancement CPU time including minimal command handling. Windows accounting has coarse resolution at individual-call scale. Aggregate many calls before interpreting this boundary. A run on another platform can still report advance wall time where child-CPU instrumentation is unavailable.
- **Session wait.** Time elapsed across `advance_to` includes the diffusion work, scheduling and pipe exchange. Read/edit/snapshot wall time includes actual data transfer, local list repair and reads of selected frames. The native protocol provides no exclusive internal wall timer for an editable interval.
- **Communication calibration.** On the same installed session, measure 9 blocks of 256 round trips each for a no-progress native advance, a one-site read and a one-site no-change edit. The serial median was 20.42, 23.82 and 22.89 µs per call, respectively. Applying those unit costs to the primary arrival/read/insert counts gives a protocol estimate of 11.03 cumulative seconds. This is a separate estimate of command overhead, including Python packing, native dispatch and pipe wait. It excludes bulk snapshot transfer. It is already present in the associated wall times.
- **Controller.** Loop wall time outside the timed session calls measures Poisson and site draws, bookkeeping, timing instrumentation and trace construction. This primary total was 6.58 s. Setup includes deterministic input generation, worker identification and session initialization. Final native validation and close are separate. Path receipt generation and archival compression occur after the acquisition timer.
- **Scientific analysis.** Endpoint component counting was measured per case. Complete replay from the original output, including deterministic arrival regeneration, all 273 scientific histories, the physical event trace and bootstrap fits, took 3.72 s on this host. Rendering all four figures from compact records took about 1.1 s outside simulation. Timings depend on software versions and simultaneous load.

For the 248 primary paths, native advance call wall time summed to 1,015.48 s and the corresponding child CPU estimate to 1,005.75 s. These boundaries measure different quantities. Do not add CPU time or the protocol estimate to total elapsed acquisition time. The 512² paths had 26,215 successful insertions each and reached coverage 0.1000023; the four public-command acquisition times sum to 425.31 s. [Timing table](reference/timings.csv)

## Files and optional research data

The public folder includes the case template, generation code, raw-curve readings, four scientific figures, compact per-path counters and SHA-256 identities, local validation scripts, bootstrap analysis, the event witness and selected occupancy maps. The complete **E05_CompleteResearchEvidence.zip** supplies native session results, incidence logs, generated tables, raw frames and all diagnostic results separately. The science workflow runs without this archive. Replay uses it in place of new calculations. The figures-only workflow needs only the supplied compact data.

The qualified interpreter was Python 3.10.11 with NumPy 2.2.6, Matplotlib 3.10.9 and Pillow 12.3.0. Use the versions in [environment.json](reference/environment.json) for exact graphical replay. New scientific runs require the accepted ordinary worker and its installed companion files. On this host the total measured acquisition effort was about 28 cumulative worker-minutes across all groups, before validation and replay. Parallel execution can shorten elapsed time but increases concurrent load. The quick verification is one 40² trajectory at the lowest admitted ratio.
