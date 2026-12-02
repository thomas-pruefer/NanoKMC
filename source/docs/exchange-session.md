# Controlling a running exchange simulation from Python

For manifest-driven editable runs use the public [CaseSession example](case-interface.md#coupling-a-controller), which stages inputs and records the resolved configuration and outputs. The lower-level Python class in the selected worker's `nanokmc_io/nanokmc_session.py` controls a persistent native Generic or BinaryNN worker. A controller can change the occupants of existing sites between intervals of bulk exchange. Multiple sessions can run concurrently in separate working directories. One controller owns each session.

Start from a writable copy of a normal run directory. The first row of `output/CalcData.csv` must specify zero MCS. A saved time-zero lattice and a newly generated starting lattice are both supported. Set `AttemptClock=exact;` and `ParticleTracking=off;` in `nanokmc.in`. Use the same native run dependencies as the ordinary CLI. For direct access on Windows, use the archive wrappers from that worker's `nanokmc_io/tools`. Obtain the subprocess environment with `from nanokmc_case_run import native_environment`, then pass `env=native_environment(executable, run_directory)` to `Session`. The packaged workers load their runtime DLLs from their own directories.

The native process resolves inputs and archives within its run directory. Put the selected executable's adjacent `nanokmc_io` directory on the Python import path. This example drives a two-species reservoir on an FCC face at the end of each MCS.

```python
from random import Random
from nanokmc_session import Session
from nanokmc_case_run import native_environment

bath_rng = Random(5742)
with Session(executable, run_directory, env=native_environment(executable, run_directory)) as run:
    n = run.stats()["sites"]
    face = [site for site, (x, y, z) in enumerate(run.coordinates(range(n))) if x == 0]
    for sweep in range(1, 21):
        run.advance_to(sweep * n)
        old = run.read(face)
        new = [int(bath_rng.random() < 0.2) for site in face]
        run.apply([(site, b) for site, a, b in zip(face, old, new) if a != b])
    final_occupations = run.read(range(n))
```

| Operation | Meaning |
|---|---|
| `advance_to(k)` | Complete all original exchange opportunities through absolute index `k`, including skipped and rejected trials. One MCS is `n` such opportunities. The clock can advance while there are zero eligible bonds. |
| `read(ids)` | Return species IDs in the requested order. Sites and species are zero based. |
| `apply(changes)` | Commit unique `(site_id, new_species_id)` pairs together. Invalid edits raise `ValueError` and preserve the current state. Consecutive calls at the same index execute in call order. |
| `coordinates(ids)`, `species_names()` | Return site positions and the species labels defined by the model. Native FCC coordinates are integer half-conventional-cell coordinates. Configured non-FCC grids use their logical integer axes. |
| `stats()` | Return the absolute attempt index, eligible bonds, selected bulk proposals, accepted bulk exchanges and lattice site count. External edits do not increment bulk exchange counters. |
| `validate()` | Recount the native state and check its active list and acceptance caches. Use outside timed intervals when measuring coupling overhead. |

The controller owns the intervention schedule, its random stream and any observations. Capture the final state or other measurements before leaving the context. Closing ends the live session. Exact continuation of a coupled model would also require the driver's state, fractional clock position, pending native wait, native random engine and list order. This version does not export such coupled restart files. Ordinary uncoupled simulations still use the existing CLI and checkpoint format.
