# Methods and reproduction

The [homepage](./README.md) reports binary phase separation on the periodic FCC lattice. The lean example contains the figures, scripts, configuration decks, compact histories and verification records. The full coordinate CSV is generated from seed 71020. The archived [worker record](./reference/worker.json) identifies the accepted private 0.2.0-rc.1 BinaryNN executable, compiler and adjacent dependencies. New calculations use the selected installation and record its actual identity.

## Reproducing the study

Follow the three commands at the end of the homepage. Use 64-bit Python 3.10 and the [pinned scientific packages](./requirements.txt). For a fast check of both the generated million-site input and its two model decks without launching the native worker, run `python -B reproduce.py --mode prepare --output generated/inputs`. The supplied [cold](./config/A20_T050_full.toml), [warm](./config/A20_T100_full.toml) and [quick](./config/quick.toml) configurations are runnable beside the matching generated sites.csv.

Full and quick modes create their own inputs, run the ordinary worker and check the scientific scalars at every target, including reached MCS, selected proposals, accepted exchanges, both population counts, eligible edges and unlike bonds. The optional `--check-reference` regression compares each scientific scalar, frame and concatenated stream with the archived result. Standard runs check schedule, inventory, eligibility and cumulative exchange counts. Wall times are recorded separately. [Fixed targets and reference digests](./reference/trajectories.json) · [Measured original timings and provenance](./reference/acquisition.json)

Figures mode reads either an external directory containing A20_T050 and A20_T100 or the optional `E01_BinaryFCC_ResearchFrames.zip`. Each case needs its public `run.json`, `resolved.json`, `observations.csv` and `occupations.u8`. Place the optional archive beside the example or pass its actual path. The file is identified by its [size and SHA-256](./reference/data_archive.json). The same checks of the scientific scalars, conserved populations and occupation hashes apply to archived or freshly simulated data. For an independent check of raw frames without plotting, use `--mode verify --data ...`.

With `--check-reference` at the default 12-site cutoff the offline workflow compares every row of the [metrics](./reference/metrics.csv), [histograms](./reference/cluster_histogram.csv) and [sensitivity table](./reference/sensitivity.csv) with the reference, with exact integer counts and relative floating-point tolerance of 10^-12 (absolute 10^-13). The analysis and rendering programs produce full-resolution images, individual component data and plotted values in the run output. Supplied homepage figures use web encodings of the accepted originals. [Web-figure reproduction](./figures/optimize.py)

## Quantities and geometry

Periodic nearest-neighbour connectivity defines each A component, including links across opposite faces. Monomers and dimers are components of one and two sites. A component containing at least 12 A sites is resolved. This cutoff is an analysis convention, not a thermodynamic stability criterion. The operational matrix contains all B sites and all A sites below the cutoff. Its reported A fraction is the number of these A atoms divided by the combined matrix population.

For a conventional FCC lattice constant $a$, each site occupies $a^3/4$. The equivalent sphere has the same volume as its component. Its radius is an interpretation of volume, including for irregular components. The numerical results use the illustrative value $a=0.5$ nm.

The Wigner–Seitz cell of FCC is a rhombic dodecahedron with twelve faces. For a face perpendicular to $(a/2,a/2,0)$, the four vertices are $(a/2,0,0)$, $(0,a/2,0)$ and $(a/4,a/4,\pm a/4)$. Its perpendicular diagonals have lengths $a/\sqrt{2}$ and $a/2$, so the face area is $a^2/(4\sqrt{2})$. Counting B neighbours of every A site counts each unlike face once. Restricting that sum to resolved A components yields their interface area. These are discrete lattice-cell areas. The calculation does not calibrate physical time or define a unique smooth surface.

The compact exchange illustration uses an archived hypothetical k=5 witness. The central A atom and its outlined B neighbour form the proposed exchange. The [renderer](./physics/render.py) reconstructs the witness and independently checks the geometry and four periodic interface controls. The [component analysis](./analysis/measure.py), [opening renderer](./opening/render.py), [result renderer](./results_figures/render.py) and [timeline renderer](./results_figures/timeline.py) consume the supplied data.

An independent periodic-graph calculation checked all 30 production frames and 139,466 component records against the saved observations. The figure reproduction checks the plotted data against the unbinned component records and independently verifies all 629,145 displayed A-site neighbour counts. The frame archive supplies the occupations. The analysis regenerates the per-component table.

## References

- T. Prüfer, *Formation of Si Nanocrystals for Single Electron Transistors by Ion Beam Mixing and Self-Organization — Modeling and Simulation*, TU Dresden, 2019. Section 4.1.2 and Fig. 4-3 discuss FCC swap energies and Metropolis acceptance. [Dissertation](https://nbn-resolving.org/urn:nbn:de:bsz:14-qucosa2-709797)
- M. E. J. Newman and G. T. Barkema, *Monte Carlo Methods in Statistical Physics*, 1999. Chapter 10 describes accelerated lattice Monte Carlo methods. [Publisher](https://academic.oup.com/book/54894/chapter-abstract/422704998)
- International Union of Crystallography, *Wigner–Seitz cell*. [Online dictionary](https://dictionary.iucr.org/Wigner-Seitz_cell)
- S. Majumder and S. K. Das, “Diffusive domain coarsening: Early time dynamics and finite-size effects,” *Physical Review E* 84, 021110 (2011). Their simple-cubic, equimolar protocol and length observable differ from this FCC demonstration. [DOI](https://doi.org/10.1103/PhysRevE.84.021110)
