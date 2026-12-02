# Output features

This guide describes the legacy FCC morphology and visualization evaluations performed at native recorded checkpoints. The public case interface separately supports scalar observations, occupation frames, exact restart checkpoints and accepted exchanges. [Scheduled outputs](case-interface.md#independent-outputs-and-tracking)

```mermaid
graph LR
    A[nanokmc.in] --> B[EvalParam]
    B --> C[Simulation / morphology observables]
    B --> D[State / visualization exports]
    C --> E[CSV analysis files]
    D --> F[XYZ / RasMol / coordinate CSV]
    A --> G[CalcData.csv checkpoints]
    G --> H[Packed lattice snapshots]
```

All output tokens listed on this page are exercised by `validation/run_output_smoke.py`. The configurable profile directions are additionally exercised by `validation/run_profile_axis_smoke.py`.

## Enabling outputs

Outputs are selected in the run input file. Tokens must appear in `EvalParam`:

```text
EvalParam=" Benchmark ClusterDistribution AxialCompositionProfile Rasmol ";
AxialCompositionProfileAxis="Z";
```

`EvalParam` answers **what** should be generated. Additional feature-specific fields, such as `AxialCompositionProfileAxis`, answer **how** that analysis is configured.

## Simulation / morphology observables

| `EvalParam` token | Output | Purpose |
|---|---|---|
| `Benchmark` | `evaluation/Benchmark.csv` | solver-independent bond recount, event counters, common-MCS coordinate, cumulative evolution time and species populations |
| `ClusterDistribution` | `evaluation/clusters_S*.csv`, `surfaceatoms_S*.csv`, `clusterbonds_S*.csv` | counts of nearest-neighbour components, clustered sites and directed internal-bond incidences for each species |
| `AxialCompositionProfile` | `evaluation/AxialCompositionProfile/axis_<X|Y|Z>.csv` | species composition versus position along a configurable Cartesian axis |
| `CylindricalCompositionProfile` | `evaluation/CylindricalCompositionProfile/axis_<X|Y|Z>.csv` | species composition versus axial position and radial distance from a box-centred cylinder axis |
| `SphericalCompositionProfile` | `evaluation/SphericalCompositionProfile/profile.csv` | species composition in concentric shells around the geometric box centre |
| `ProjectedCompositionXZ` | `evaluation/ProjectedCompositionXZ/projection.csv` | species composition projected onto the XZ plane by integrating over Y |

### `Benchmark`

**Purpose.** Provides the compact solver-independent benchmark and consistency stream used by the validation tooling.

**Enable.**

```text
EvalParam=" Benchmark ";
```

**Important fields.** `BondNumberInternal`, `UnequalBondCount`, `InterfaceDensityFCC`, event counters, `CommonMCSExact`, `EvolutionWallSecondsCumulative`, total sites and species populations. The evolution timer includes advancement, in-memory frame materialization and synchronization of the legacy view for a checkpoint. Scalars in scheduled runs also give advancement alone in `AdvanceWallSecondsCumulative`.

**Limitations.** It is a benchmark/performance record, not a complete morphology description. For publication timing, keep output policy controlled because the simulation and evaluation layers have intentionally separate timing semantics.

### `ClusterDistribution`

**Purpose.** Computes nearest-neighbour connected components independently for each species and groups the three observables by component size.

**Enable.**

```text
EvalParam=" ClusterDistribution ";
```

**Output.** `clusters_S0.csv`, `clusters_S1.csv`, ... use the native histogram layout. Bins 0–998 represent cluster-size upper bounds 10, 20, ..., 9990 sites; bin 999 collects clusters larger than 9990 sites. The routine is non-destructive: temporary traversal marks are restored before KMC evolution continues.

| Historical file stem | Quantity in each size bin |
|---|---|
| `clusters` | Number of connected components |
| `clusterbonds` | Directed like-species incidences inside those components. Each unordered internal bond contributes two. |
| `surfaceatoms` | Number of sites with at least one like-species neighbour. This includes fully surrounded interior sites and excludes isolated sites. A uniform lattice contributes all its sites although its interface-site count is zero. |

Stage12a Correction01 is the first corrected producer of the two auxiliary histograms. Stage12 and earlier workers could deposit another component’s counters in a bin. Keep their raw files with the original worker identity. Historical auxiliary histograms alone cannot recover the correct counts. For a saved public FCC occupation frame, use the separate [FCC frame counts](../offline/RESULTS.md#fcc-frame-counts) to obtain unique internal bonds, clustered sites, interface sites and isolated sites.

![Native cluster-distribution example](assets/cluster_distribution.png)

The example pictured has no clusters above 9990 sites. When that bin is populated, the plotting script displays its count separately at `>9990` on the same vertical scale.

**Limitations.** The native binning is intentionally preserved for backward compatibility. The paper benchmark may derive alternative cluster thresholds/binning from common snapshots.

### `AxialCompositionProfile`

**Purpose.** Reports the species fraction along one Cartesian direction. This is useful for composition gradients, segregation, slab/interface evolution and diffusion-front analysis.

**Enable and configure.**

```text
EvalParam=" AxialCompositionProfile ";
AxialCompositionProfileAxis="X";
```

Accepted axes are `X`, `Y`, and `Z`; invalid or missing values fall back to `X`.

**Definition.** Each occupied FCC half-grid plane perpendicular to the chosen axis forms one bin. Coordinates are reported as `0.5 * lc * coordinate_index`.

![Axial composition profile example](assets/axial_composition_profile.png)

**Output columns.** `checkpoint_mcs`, `axis`, `coordinate_index`, `coordinate`, `species`, `species_name`, `count`, `site_count`, `fraction`.

**Limitations.** This is a coordinate-resolved box profile. It does not recenter a translating morphology or remove the periodic-box seam.

### `CylindricalCompositionProfile`

**Purpose.** Reports species composition as a two-dimensional function of axial position and radial distance from a cylinder axis through the geometric box centre.

**Enable and configure.**

```text
EvalParam=" CylindricalCompositionProfile ";
CylindricalCompositionProfileAxis="Z";
```

Accepted axes are `X`, `Y`, and `Z`.

**Definition.** The selected axis supplies the axial coordinate. Radius is the Euclidean distance in the perpendicular stored half-grid plane from its geometric centre. Radial bins have one half-grid-index width and are reported at bin centres in `lc/2` units.

![Cylindrical composition profile example](assets/cylindrical_composition_profile.png)

**Output columns.** `checkpoint_mcs`, `axis`, `axial_index`, `axial_coordinate`, `radial_bin`, `radial_coordinate`, `species`, `species_name`, `count`, `site_count`, `fraction`.

**Limitations.** This is a spatial composition map, **not** a pair-correlation radial-distribution function `g(r)`. The radial origin is the geometric box centre and distances are not minimum-image recentered across periodic boundaries.

### `SphericalCompositionProfile`

**Purpose.** Reports species fraction in concentric shells about the geometric centre of the simulation box; useful for droplet/core-shell and radially segregated states.

**Enable.**

```text
EvalParam=" SphericalCompositionProfile ";
```

**Definition.** Shell index is the floored Euclidean distance in stored FCC half-grid coordinates from the geometric box centre. Reported shell coordinates use the shell centre in `lc/2` units.

![Spherical composition profile example](assets/spherical_composition_profile.png)

**Output columns.** `checkpoint_mcs`, `radial_bin`, `radial_coordinate`, `species`, `species_name`, `count`, `site_count`, `fraction`.

**Limitations.** This is a box-centred composition profile, not `g(r)`, and it does not automatically follow a translating precipitate or apply a minimum-image recentering operation.

### `ProjectedCompositionXZ`

**Purpose.** Produces a two-dimensional species-composition map in XZ by integrating occupancy over the Y direction.

**Enable.**

```text
EvalParam=" ProjectedCompositionXZ ";
```

**Definition.** Every valid lattice site with the same `(x,z)` index contributes to one projection bin. Fractions are calculated over all contributing Y sites.

![Projected XZ composition example](assets/projected_composition_xz.png)

**Output columns.** `checkpoint_mcs`, `x_index`, `x_coordinate`, `z_index`, `z_coordinate`, `species`, `species_name`, `count`, `site_count`, `fraction`.

**Limitations.** The projection intentionally discards Y-resolved information. It is a composition projection, not a direct rendering of individual lattice sites.

### Common profile CSV convention

The four spatial analyses use tidy semicolon-delimited CSVs with headers. Each occupied spatial bin contains one row per species. For every occupied bin:

- species counts sum to `site_count`;
- species fractions sum to one;
- coordinates use the existing lattice scale `lc/2` per stored half-grid index.

These invariants are checked automatically in the output smoke test.

## State / visualization exports

| `EvalParam` token | Output | Purpose |
|---|---|---|
| `Rasmol` | `evaluation/Rasmol/<checkpoint>_S*.xyz` + `.rsm` | per-species XYZ morphology export and RasMol script |
| `OnefileRasmol` | `evaluation/OnefileRasmol/<checkpoint>.xyz` + `.rsm` | combined XYZ morphology export and RasMol script |
| `BlenderSimple` | `evaluation/BlenderSimple/<checkpoint>.xyz` + `.rsm` | compact XYZ export suitable as an external-rendering input |
| `WriteCSV` | `evaluation/CSV/<checkpoint>.csv` | plain coordinate/species table for custom post-processing |

At 100 MCS the example's `OnefileRasmol` writer emitted 1,192 sites. Each point uses the XYZ row's first token as its species label. Positions are native FCC half-grid indices. The view includes enabled sites with one through eleven like-species nearest neighbours.

![OnefileRasmol morphology at 100 MCS, with 1,192 selected A and B sites](assets/onefile_rasmol_example.png)

### `Rasmol`

**Purpose.** Generates separate XYZ files for selected species and a small RasMol command script for rapid morphology inspection.

**Configure species.**

```text
SpeciesName(1)="A";
SpeciesColor(1)="[255,0,0]";
RasmolSpeciesPlot(1)=1;
```

`RasmolSpeciesPlot(i)` controls whether species `i` is exported.

### `OnefileRasmol`

**Purpose.** Writes the selected subset into one combined XYZ file plus a RasMol script. Isolated sites and sites with twelve like neighbours are absent.

### `BlenderSimple`

**Purpose.** Writes enabled sites with zero through eleven like neighbours. In the same 100 MCS example this gives 1,196 rows, each beginning with `Si`. With multiple species enabled the fifth field carries the species code. The [viewer guide](stage12-rasmol.md#legacy-native-fcc-products) describes how these native exports preserve or lose species information in the inspected readers.

### `WriteCSV`

**Purpose.** Provides the simplest machine-readable coordinate export for custom Python, MATLAB, ParaView or other post-processing workflows.

Each exported lattice site is written as:

```text
x;y;z;species;
```

### Packed checkpoint snapshots

Packed lattice checkpoint snapshots are always written for requested `CalcData.csv` checkpoints and consolidated into:

```text
output/bit/data.zip
```

They support resume/re-evaluation workflows and preserve the lattice state independently of visualization formats.

## Complete output example

The included `examples/output_features` case enables the full public output surface:

```text
EvalParam=" Benchmark ClusterDistribution AxialCompositionProfile CylindricalCompositionProfile SphericalCompositionProfile ProjectedCompositionXZ Rasmol OnefileRasmol BlenderSimple WriteCSV ";
AxialCompositionProfileAxis="X";
CylindricalCompositionProfileAxis="X";
```

Use the packaged worker with a writable [native run-folder copy](input-output.md#running-a-native-folder-with-the-windows-package). The example sets `$run` to that copy.

## Reproducing the documentation gallery

Use the [plotting commands in the output-feature example](../examples/output_features/README.md#plot-the-generated-outputs) with the completed run copy and a fresh plot directory. The script reads the native evaluation files and writes six PNGs. The morphology panel on this page was regenerated from the saved 100 MCS example export. The other five panels retain the original gallery images.

## Timing caution

Keep the output schedule fixed when comparing runs. Frame materialization and legacy-view synchronization contribute to the evolution total. Scalar counting, legacy morphology and checkpoint serialization are additional costs in native process time. Compare advancement, synchronized evolution or whole-process elapsed time according to the work being measured. [Native timing boundaries](native-observations.md#timer-boundaries-and-legacy-evaluations)
