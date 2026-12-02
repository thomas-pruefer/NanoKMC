# Computational record and reproduction

## What the calculation cost

Production used the private ordinary NanoKMC 0.2.0-rc.1 Windows x86-64 worker. Each trajectory had an independent fixed-count initial draw, Poisson clock and native RNG seed. All 4,736 native seeds were distinct. The executable SHA-256 is `ec7b01b8c0bf3b764bec275a81049d2fdce4e22194fc0e897b7b9dee74b5a2b6`. The 236-file source manifest and the ordinary installation’s 12 companion files matched the accepted Stage12a identities. The original MSYS2 UCRT64 GCC 16.2.0 Release build used the accepted C++17 policy with effective `-O1`. Production used the Generic solver, exact attempted clock, native default affinity and disabled profiling. [Environment and identities](reference/environment.json)

| Ring | Density | Paths | Native nominal attempts | Accepted hops | Mean path wall time |
|---:|---:|---:|---:|---:|---:|
| 1,024 | 0.25 | 1,024 | 1,572,931,669 | 590,301,899 | 0.217 s |
| 1,024 | 0.50 | 1,536 | 2,359,241,124 | 1,180,856,669 | 0.242 s |
| 1,024 | 0.75 | 1,024 | 1,572,811,800 | 590,415,396 | 0.208 s |
| 2,048 | 0.25 | 384 | 1,179,675,050 | 442,611,668 | 0.307 s |
| 2,048 | 0.50 | 384 | 1,179,634,063 | 590,329,384 | 0.312 s |
| 2,048 | 0.75 | 384 | 1,179,641,464 | 442,700,233 | 0.272 s |

Elapsed acquisition time was **244.60 s** on an Intel Core i9-9900K with five concurrent sessions. Summed path wall time was 1,148.86 s, including 569.32 s for preparation, worker startup and session initialization, 373.84 s inside native advance calls including communication, and 135.92 s for reading frames, querying counters and lifting coordinates. Remaining path time includes validation and close. Online scientific accumulation took a further 17.46 s summed across paths. These summed times overlap under concurrency. The ordinary session has no separate evolution-only timer at this boundary. Reduction from completed block files took 2.38 s. Rendering the five figures from compact results took 2.72 s after imports. [Complete group measurements](reference/work.csv)

The initial half-filled serial timing pilots used 512, 1,024 and 2,048 sites. A subsequent 96-path pilot measured variance and profile uncertainty at all densities. The full campaign size, signed binning, finite-size controls and late exponent window were chosen before production. At half filling the pilot’s all-origin standard errors of the nearest positive bin were 0.016, 0.158 and 2.13 for the three cumulant orders. The corresponding production errors were 0.0023, 0.0216 and 0.274. The sample sizes are specific to this internal study. [Design](production.json) · [Convergence results](reference/convergence.csv)

## Run from the extracted public example

Use Python 3.10, NumPy 2.2.6 and Matplotlib 3.10.9 for reference replay. Scientific acquisition uses the selected ordinary NanoKMC installation with its bound Python helpers and accessible runtime libraries. Set `NANOKMC_WORKER` or pass `--worker`. Every command expects a fresh output directory. [Entry point](reproduce.py) · [Dependencies](requirements.txt)

| Action after `python -B reproduce.py` | What it reproduces |
|---|---|
| `figures --out generated/plot` | The five figures, using the included compact research records. |
| `quick --out generated/quick` | Eight fresh paths per group plus the illustrated channel. Checks 48 per-path observation digests and the illustrated frames; small-ensemble errors can be large. |
| `validate --out generated/check` | Independent generator, native checkpoint and event replay, free tracer, full occupancy, fixed-time propagation, signed-offset accumulation and centering. |
| `pilot --out generated/pilot` | Three serial size pilots and the 96-path statistical feasibility calculation. |
| `full --out generated/full --jobs 5` | All primary and size-control histories, the illustrated path, compact reduction, analytical comparisons and figures. It checks all per-path and block identities. The free-tracer control plotted in Figure 2 can be regenerated with `validate`. |
| `replay --data PATH/TO/E07_ResearchData --out generated/replay` | Reprocesses independently stored block sums and histograms from the extracted local research archive and verifies the scientific tables and figures. No worker is required. |

The custom lattice and closed model are defined in the [case template](case.toml.in). The [protocol generator](file_model.py) uses the group code, circumference, count and replica to generate streams. The [driver](observe.py) reads fixed-time states plus the extra reads required by the winding bound. Native event recording is enabled for the qualification controls and the illustrated channel. Each production session retains the designated tracer, validates its final inventory, and verifies its native receipt and helper identity before its transient run directory is released.

The public [per-path digests](reference/path_hashes.csv) cover the initial occupations and the unwrapped positions of all ranked particles plus the native counters at the scientific observation times. The archive stores 184 compressed block files, each with integer raw moments, signed mixed moments and discrete displacement counts. [Block SHA-256 manifest](reference/block_hashes.json) · [Archive reduction](analysis.py) · [Literature comparison](assessment.py)

The complete research archive also preserves the original pilot native directories, dense illustrated path and event log, identity-tracked checks, source reference, feasibility decisions and timing receipts. The public example regenerates its inputs and needs no files from another example.
