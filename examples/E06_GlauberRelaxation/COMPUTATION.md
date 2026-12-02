# Computational record and reproduction

The simulations used the accepted ordinary NanoKMC 0.2.0-rc.1 Windows x86-64 distribution. The worker ran the Generic Newman–Barkema route, the ordered local probability evaluator and the exact native attempted clock. Acquisition used five concurrent sessions, OS default affinity, profiling disabled, and an Intel Core i9-9900K. The Stage12a build used MSYS2 UCRT64 GCC 16.2.0 and the accepted release policy with effective `-O1`. The worker SHA-256 is `ec7b01b8c0bf3b764bec275a81049d2fdce4e22194fc0e897b7b9dee74b5a2b6`. The ordinary installation, its 12 companions and all 236 accepted source files matched the Stage12a manifests. [Identities and environment](reference/environment.json)

## Acquisition cost

| Protocol | Independent paths | Logical sites | Last model time | Nominal attempts | Accepted flips | Sum of path wall times |
|---|---:|---:|---:|---:|---:|---:|
| Aligned ring | 512 | 64 | 16 | 1,573,924 | 160,832 | 70.0 s |
| Aligned ring | 512 | 256 | 16 | 6,290,441 | 640,047 | 81.1 s |
| Independent spins | 384 | 64 | 4 | 294,278 | 49,198 | 45.8 s |
| Equilibrium | 192 | 8 | 4 | 18,398 | 1,971 | 22.7 s |
| Period-eight pattern | 192 | 64 | 16 | 588,958 | 64,943 | 26.4 s |
| Two dense illustrations | 2 | 64 | 16 | 6,033 | 689 | 0.39 s |

The concurrent acquisition took 80.96 s of elapsed wall time, including local output compression and CRC checks. Path wall time covers input generation, worker setup, advancement, frame reads, validation and close. In the 256-spin primary ensemble, advancing sessions occupied 2.72 s summed over paths, and reading occupations, decoding and querying counters occupied 13.80 s. Each advance measurement includes the native session round trip. The ordinary session provides no evolution-only timer at this boundary. Summed path timings overlap under concurrency. Offline reduction of all raw paths took 2.23 s and the original four-figure rendering took 1.02 s, after Python imports. [Complete timing and counters](reference/work.csv)

The pilot ran three serial paths at each main size with the full 33-observation schedule. Each took 0.092–0.112 s at 64 spins and 0.108–0.121 s at 256 spins. A planning estimate using the finite-temperature susceptibility scale gave late-time trajectory-mean SE near 0.009 and 0.005 with 512 paths. The actual values were 0.0086 and 0.0044. The path counts and plotted preparations were fixed before production. Seeds were checked for duplicates across all ensembles. The primary histories retain all 33 decoded frames, original attempts, selected proposals, accepted flips, prepared inputs and native terminal observations. The qualification event trace additionally records individual flips.

## Reproduction routes

Run from the extracted example with Python 3.10, NumPy 2.2.6 and Matplotlib 3.10.9. The pinned Windows worker needs its adjacent DLLs and bound helpers in their installed layout. Every command uses a new output directory. Set `NANOKMC_WORKER` or pass `--worker`. [Requirements](requirements.txt) · [Entry point](reproduce.py)

| Command after `python -B reproduce.py` | Inputs and output |
|---|---|
| `figures --out generated/plot` | Uses only the included compact records. Renders all six homepage figures, including the ring snapshots and the illustrated reversal. |
| `validate --out generated/check` | Runs the generator enumeration, native event and spectator tests, and limiting-state controls. Requires the worker. |
| `quick --out generated/quick` | Runs four paths per ensemble plus both full illustrated histories. Verifies 22 deterministic observation hashes. The small ensemble is a workflow exercise. |
| `full --out generated/full --jobs 5` | Regenerates all 1,794 native trajectories, verifies their hashes, reduces the full study and draws the figures. |
| `reanalyse --data PATH/TO/production --out generated/replay` | Reads the optional extracted research archive's `E06_ResearchData/production` directory. Verifies all path hashes and regenerates the scientific products without a worker. |

The template and generators specify all run inputs. Seeds and time grids are defined in [ensemble.py](ensemble.py). Each public hash covers a compact array file containing the time grid, full signed-spin history and the three native counters for that path. The file names in [trajectory_hashes.csv](reference/trajectory_hashes.csv) are represented by group and zero-based replica. Full output can be reanalysed with the same archive route. Wall times vary on replay.

The prospective public package supplies the two dense spin maps, outcome tables, histogram data, path hashes and scientific checks. The complete local archive also contains every native input and output, per-path compressed frames, pilots and qualification logs. Its `production/<group>/<replica>.zip` members can be inspected individually. The raw archived receipts may contain machine-local acquisition paths. The generators and public workflows use the extraction directory and supplied worker path.
