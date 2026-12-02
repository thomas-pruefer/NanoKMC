# Profiling a scheduled case

Both workers are built from the same source. The CMake option `NANOKMC_COMPONENT_PROFILE` controls inclusion of profiling support. At runtime, `run.profile` selects `off`, `summary` or `detailed` within the capabilities of that build. [Build both variants](../../docs/replay-workers.md)

The ordinary worker in `bin` is the production default. It records the native scalar work counters. The instrumented build adds the collector, profiling-specific work counters, phase publication and sampler. The instrumented worker in `profiling/bin` uses the same solver procedures. Choose that executable explicitly and request `profile = "summary"` or `profile = "detailed"` in the manifest's `run` table. An optional `profile_seed` affects only the observer.

The BCC vacancy example includes a [detailed manifest](../examples/case_bcc_vacancy/detailed.toml). After building both workers, from the repository root in PowerShell, with Python on PATH and at least two permitted physical cores, run the following. A short run can produce few or zero samples. The estimator retains that coverage information.

```powershell
$bin = (Resolve-Path '../nanokmc-install/profiling/bin').Path
$case = (Resolve-Path './source/examples/case_bcc_vacancy/detailed.toml').Path
$run = Join-Path $PWD ('results/profile-' + [guid]::NewGuid().ToString('N'))
& "$bin/nanokmc.exe" --worker-info
& "$bin/nanokmc.exe" case $case --output $run
if ($LASTEXITCODE) { throw 'Profiled run failed' }
python -B "$bin/nanokmc_io/nanokmc_profile_estimate.py" $run
```

Give the estimator the directory of a **completed detailed batch run**. Check that
`run.json` reports `status="completed"`, `profile.mode="detailed"` and that its
`profile.files` names both `native/evaluation/profile/segments.csv` and
`native/evaluation/profile/samples.csv`. Keep those two files from the same run in
those locations. Moving the whole run together preserves this layout. The estimator
opens these literal paths and uses the receipt's method and evaluator to interpret
the samples. It checks completion but does not resolve redirected file declarations
or verify the recorded mode. A stale trace at the original path could therefore yield
an estimate for the wrong data. Summary runs provide interval timings and counts in
`segments.csv`; only detailed runs also supply the samples for phase attribution.

On Windows, advanced users may pin the worker and observer using `NANOKMC_PROFILE_WORKER_CPU` and `NANOKMC_PROFILE_OBSERVER_CPU`, with permitted logical CPU IDs on distinct physical cores for detailed mode. The defaults use the process's allowed CPUs.

- `off` is the default. The instrumented worker selects the off policy at the beginning of advancement. Its off trial, RNG and list-update operations omit profiling tests and counter updates. No collector, observer or profile files are created in this mode. The compiled-out worker rejects an enabled request.
- `summary` records each native advancement interval and its operation counts, plus coarse output boundaries. On Windows the worker pins its advancing thread for each monitored interval, restores the prior thread affinity afterwards and records the CPU. Portable summary leaves the affinity fields unmeasured (-1) on other platforms.
- `detailed` adds independent observation of the current semantic phase during that interval. The Windows implementation uses a group-0 high-resolution waitable timer, a distinct permitted physical core, and a separate `std::mt19937`. The per-interval seed is the observer base seed XOR the low 32 bits of the requested target. Random waits are uniform integers in the inclusive range 400 to 1,600 microseconds. A process restricted to one physical core cannot perform this detailed measurement. Other platforms reject detailed sampling. When CPU overrides are absent, Windows chooses the first available worker CPU in the thread's permitted mask and an observer CPU outside that worker's physical core.

## Method attribution

| Measurement concept | Precedent and its use in NanoKMC |
|---|---|
| Count work and sample the current operation separately | Appel, Duba and MacQueen (1988, §2) counted function entries and set a current-function pointer for timer interrupts. NanoKMC records solver work counters and publishes the worker's active phase for an independent observer. A phase hit says which label the observer saw. [Princeton technical report CS-TR-197-88](https://www.cs.princeton.edu/~appel/papers/197.pdf) |
| Assign shared work to a named activity | Sansom and Peyton Jones (1995, §§2–3) used a current cost centre to assign time to a named part of a program. In NanoKMC the active phase determines where a helper's elapsed time is charged. For example, the filtered traversal can combine affected-bond discovery with membership repair. [POPL paper](https://doi.org/10.1145/199448.199531) |
| Sample application-defined concepts and interpret them offline | Andersen, St-Amour, Vitek and Felleisen (2019, §§4.2–4.3) sampled marked execution stacks on a separate thread and analysed the feature records offline. NanoKMC's observer reads one exclusive label per sample. The offline estimator allocates each advancement segment's measured duration by its own hit fractions. [TOPLAS paper](https://doi.org/10.1145/3275519) |
| Check measurement bias and perturbation | Mytkowicz, Diwan, Hauswirth and Sweeney (2010, §§5–7) showed how restricted sampling locations and profiling-induced optimization changes biased JVM profiles. In NanoKMC, report the actual gaps, phase support and ordinary/instrumented worker comparison. A stalled or descheduled worker can leave its last label visible. [PLDI paper](https://doi.org/10.1145/1806596.1806618) |
| HPC application annotations | Boehme et al. (2016) describe Caliper, which exposes application context to measurement services across software layers. It is a related HPC instrumentation design. NanoKMC implements its own phase vocabulary, collector and trace files. [SC paper](https://doi.org/10.1109/SC.2016.46) |

For a segment of duration `t` with `h > 0` retained samples, a phase with `k` hits receives `t*k/h` seconds. The estimator sums these allocations across segments. An unsampled segment keeps its duration unallocated. Five pooled hits is NanoKMC's minimum for marking a sampled phase supported, subject to coverage of applicable segments. That threshold is a reporting convention. It supplies no confidence interval. The KMC clocks and counters separately record how much the model advanced and what the solver did.

## Cost and interpretation

The Stage04a profiling-efficiency study measured median **native evolution overhead against the ordinary worker of the same stage**. Each result uses four paired blocks with identical inputs and outputs. BinaryNN (20% A, reduced temperature 0.5) cost +6.79% with instrumented collection off, +12.93% in summary and +17.99% in detailed. Generic (40% A, reduced temperature 1) cost +0.01%, +3.54% and +5.43%. These four-block, 2,000-MCS FCC probes characterize the Stage04a workloads and host. Stage06 reuses that historical evidence. Use the ordinary worker for production timing. Detailed phase estimates describe elapsed time in the instrumented execution, including worker publication and any coincident buffer writes. They cannot reconstruct an uninstrumented phase breakdown.

| Semantic phase | Sampled worker scope |
|---|---|
| Selection | Draw a proposal from the method's site/direction, active list, partial list, category or class. |
| StructuralTest | Explicit structural eligibility test on methods that perform one after selection. The complete filtered list maintains eligibility during updates. |
| EnergyAcceptance | Conditional evaluation of a selected proposal, including energetic rejections. Exact-Class incorporates its energetic weights in selection and maintenance. |
| Exchange | Commit the labels and any enabled identity permutation. |
| Refresh | On cached filtered paths the label covers entry to and execution of the descriptor repair hook with old endpoint labels. Comparison methods can publish their own catalogue updates. |
| Affected, AffectedRefresh | Where separable, gather affected items. The shared filtered endpoint traversal publishes the combined discovery and membership-update phase. |
| Other | Waiting, clock credit, loop control and advancement outside a more specific label. |

On Exact-Class, Selection includes the class-weight scan and the uniform member draw. Affected resolves the selected bond and the rows of its precomputed dependency plan. Exchange commits the labels and fixed-site species cache. Refresh applies the net count increments, visits eligible bond incidences, updates exact class membership and its weight, and refreshes the mean-clock increment. `cache_updates` counts count-cache writes, `incidence_visits` counts unique geometric bond entries visited, and `affected_items` counts entries actually passed to the exact-class calculation. This last field includes tests whose output class remains unchanged. `reclassifications` counts actual transfers between active classes. Selection incorporates energetic probabilities, so the per-proposal `energy_evaluations` field is zero.

## Output and units

For Partial-Filter, `segments.csv` measures `energy_evaluations` by subtracting the native count at segment entry from the count at segment end. This excludes the two evaluations per sampled unlike pair during initialization. The first scheduled native scalar includes those setup calls. Read the [native observation contract](native-observations.md#partial-filter-probability-evaluations) when comparing the two files.

`run.json` records the enabled mode, base observer seed and paths under `native/evaluation/profile`. Integer timestamps are nanoseconds on the process's steady-clock timeline. They support differences and interval membership. They are independent of civil time and simulated MCS.

| CSV | Contents |
|---|---|
| `segments.csv` | One row for each call to advance between scheduled targets. Active seconds use the two native timestamps of `advance_seconds`. Start/end MCS give the actual credited progress. Operation counts are deltas across that segment. `original_trials` is available for Classical and exact attempted-trial runs. It is empty for the filtered mean clock and rate-weighted comparison methods. Sampling fields remain empty in summary. A detailed segment with no hits records its whole duration in `max_gap_us`. |
| `boundaries.csv` | Each requested scalar, frame payload, restart, event flush, event close and final frame close is timed outside advancement. `synchronization_seconds` is the frame materialization or legacy synchronization already included in `evolution_seconds`. `exclusive_seconds` subtracts that nested contribution from `wall_seconds`. Frame stream creation and final process/adapter overhead remain outside these individual rows. |
| `samples.csv` (detailed) | Each retained observer timestamp, current phase and requested delay. `gap_us` measures elapsed time since the previous valid sample, starting at the beginning of the interval. Per-segment maximum gap includes the final interval to stop. The observer reads only the lock-free atomic label. |
| `progress.csv` (detailed) | Begin/end and actual progress seen at native integer clock crossings, using per-segment counters. An absorbing skip can advance directly to the requested end; only the realized crossing is recorded. Events are never interpolated across missing boundaries. |

On the validated unrestricted fixed-FCC BinaryNN route, each accepted exchange visits 24 endpoint incidences, examines 22 exterior bonds and writes 16 cached counts. The corresponding fields use the accepted-exchange prefix since the segment began, including in progress rows. Other routes use their applicable operations. Physical RNG words and individual list mutations are counted as they occur.

The observer starts and reports ready before the native begin timestamp. It stops and joins after the native end timestamp. Samples are filtered to the half-open interval. Raw sample vectors and detailed crossing records grow with the volume of eligible observations before they are written after the interval. Long intervals at high event or sample rates can use substantial memory. Each phase file belongs to the advancing system. The collector rejects an existing output directory, so restart a profiling segment in a fresh native output tree. It receives no profile counters, PRNG or labels from the scientific sidecar. Scientific counters already present at a positive-time restart are differenced against the first live values, preventing double counting. An initial-only horizon creates headers with zero active segments.

Sampled phase seconds partition the supported part of advancement. The frame/checkpoint synchronization added to `advance_seconds` gives Stage03's comparative `evolution_seconds`. Full event buffers drained during advancement contribute to its active phase. Explicit output-boundary event flushes and closes appear in `boundaries.csv`. Observer startup, join, profile result writes, observation, serialization, initialization and public preparation/export are included in end-to-end adapter wall as applicable. Published segment timings and phase estimates must not be added together as independent costs.

Collection is supported for scheduled native/public batch runs, including compatible positive-time exact continuations. The editable-session and legacy recorded-row protocols retain their own lifetime and boundary contracts and reject enabled collection. For comparisons retain the raw segments, progress records, samples, output-boundary timings and worker identity together.
