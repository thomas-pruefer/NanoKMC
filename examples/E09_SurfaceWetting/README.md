# When does a liquid ridge wet a rough surface?

A drop beads up when it gains more by staying together than by spreading over the solid. Strengthen the attraction to the floor and its footprint grows. On a rough floor there is another choice: liquid can fill pits or bridge above them. These three-dimensional lattice simulations follow that competition in a closed cell with a fixed amount of liquid.

![Three measured liquid ridges on their smooth and rough substrates](figures/liquid-ridges.png)

*Figure 1. Instantaneous 3D configurations after 600,000 Monte Carlo steps per site. Turquoise shows the largest connected liquid body; sand shows the actual substrate cells. Disconnected vapour-phase liquid cells and the upper lid are hidden. The same scale and camera are used in each panel. Labels give wall attraction in units of liquid–liquid attraction. Each ridge continues through the short periodic direction.*

## How much does roughness change the contact angle?

At an attraction of 0.7, the ridge spread farther on the rough floor. Its late contact angle was **51.5°** there and **60.2°** on the smooth floor. The published Figure 4 gives approximately **56° and 66°**, respectively. The same paper discusses an individual smooth profile of about **75°** in Figure 3. Our ridges gave measurable angles, but their fluctuations and dependence on starting shape prevent an equilibrium comparison to within three degrees.

![Finite-time smooth and rough contact angles compared with published Figure 4](figures/contact-angle.png)

*Figure 2. Open circles and squares show geometry-valid finite-time estimates. Error bars give one standard error across four independent smooth histories or three independent rough maps, except at smooth 0.9 where three histories passed geometry. Each rough map contributes the mean of its tall and wide starts. Dashed curves are digitized Figure 4 data. Symbols are offset horizontally by 0.006 for visibility.* [Published curve readings](reference/figure4.csv)

| Relative wall attraction | Smooth angle, mean ± SE | Published smooth | Rough angle, mean ± SE | Published rough |
|---:|---:|---:|---:|---:|
| 0.3 | 117.3° ± 4.3° | 130° | 140.4° ± 3.2° | 145° |
| 0.5 | 90.2° ± 2.1° | 97° | 94.1° ± 2.0° | 97° |
| 0.7 | 60.2° ± 2.8° | 66° | 51.5° ± 2.0° | 56° |
| 0.9 | 31.6° ± 2.2° | 30° | No compact-cap estimate | 17° |

At attractions 0.3–0.7 the table uses the final 16 frames through 600,000 original MCS. All 30 histories had compact ridges throughout the three final windows. At each attraction, the smooth and rough angles remain finite-time estimates. Across the two kinds of floor the angle decreases with increasing attraction. Roughness increases the measured angle at 0.3 and decreases it at 0.7. [Condition-level checks](reference/conditions.csv)

At attraction 0.9 the original eight-frame window through 120,000 MCS is retained. The smooth-wall value describes three of four histories. On the rough floor the largest liquid body wrapped in the lateral direction in 23 of 48 frames, and none of the six histories met the compact-ridge screen throughout the window. A contact angle from these spreading configurations would depend on the periodic cell. [Frame-level geometry](reference/geometry.csv)

## Measuring an angle inside a fluctuating drop

Average the liquid occupation along the ridge and over a late observation window. The boundary of the liquid is the contour where this density reaches one half. Fit a circle to the upper boundary, then evaluate its tangent at the wall plane. This is the measurement used for the published Figure 3.

![Measured density fields with the half-density contours and fitted circles](figures/density-contours.png)

*Figure 3. The 0.7 profiles for the first smooth history and the first rough history. Black traces the measured half-density contour. Orange dashes show the fitted circle above the nominal substrate plane. The tangent and arc on the smooth panel mark the angle measured inside the liquid. Each density averages 16 frames from 525,000 to 600,000 MCS. Smooth frames are translated horizontally before averaging to follow a wandering ridge. Rough frames retain the coordinates of the same disordered floor.* [Fitted boundary coordinates](reference/fits.json) · [Fit sensitivity](reference/sensitivity.csv)

The model is a simple-cubic lattice gas. Let $l_i=1$ for liquid and zero for vapour. A liquid pair attracts at the first, second and third neighbour distances, with weights $1, 0.3, 0.05$. Liquid also feels a local field from bottom-substrate cells. The closed-cell Hamiltonian is

$$ H=-\epsilon_{ll}\sum_{\{i,j\}}c_{ij}l_i l_j +\sum_i\phi_i l_i,\qquad
\phi_i=-\epsilon_{wl}\sum_{j\,\mathrm{in\ substrate}}c_{ij}. $$

On a flat floor the first accessible layer feels $-2.4\epsilon_{wl}$. On a rough floor the neighbours beside a pit matter as well as those below it. NanoKMC’s extra energy shells supply the diagonal attractions. Liquid moves only by swapping with a nearest-neighbour empty cell.

| Quantity | Reproduction choice or source condition |
|---|---|
| Temperature and length | $k_BT/\epsilon_{ll}=1$, lattice spacing $\sigma$ |
| Primary periodic cell | $52\times10\times26$ sites including the immobile bottom and lid; fixed inventory of 1,320 liquid cells |
| Floor | Flat or independent column heights $0,+\sigma,-\sigma$ relative to the nominal floor, equally likely |
| Sampling per attraction | Four smooth histories; three independent rough maps with a tall and a wide start on each |
| Scientific scope | Closed, pure-liquid contact angles. Native MCS counts original attempts per site, including blockers. |

## Did the starting ridge have time to relax?

![Tall and wide preparations approaching their late angles at wall attraction 0.7](figures/start-relaxation.png)

*Figure 4. Independent fits to successive windows on the 0.7 walls. The first point shows the initial shape. The next two windows contain eight frames each and end at 80,000 and 120,000 MCS. Each subsequent point uses 16 frames over 80,000 MCS. The rough panel shows two histories on each of three maps.* [Window fits](reference/window_fits.csv)

We set a **3° equivalence margin** before extending the histories. Even at 600,000 MCS, the largest within-history angle spans over the three final windows were 13.3°, 9.5° and 10.6° for smooth attractions 0.3, 0.5 and 0.7. A small final difference between starts can also hide a much larger uncertainty. At smooth 0.7 the tall-minus-wide difference was −1.6°, but two histories per start could not pin it down to ±3°.

On the rough 0.3 floors the final tall-minus-wide differences were +14.0°, −5.6° and −7.1° on the three individual maps. Pooling those differences would hide the preparation dependence. No extended condition established both stationarity and preparation agreement at the declared precision. A failed equivalence test can reflect fluctuation, residual relaxation or insufficient sampling. The standard errors in the table quantify only variation between histories or maps. [Per-map changes and equivalence intervals](reference/map_checks.csv) · [Decision rule and fit sensitivity](METHODS.md)

A separate 120,000-MCS comparison uses the same tall preparation, replicate 10 and native seed 917010 throughout. The unchanged cell gave 63.6°. Against that baseline, the wider cell differed by −2.3°, the longer ridge by +0.1°, the higher lid by −0.4° and the increased liquid inventory by +7.2°. Each difference comes from one pair of runs at the same horizon. These controls describe sensitivity at 120,000 MCS only. The original paper’s dimensions, inventory, seeds and averaging windows remain unresolved. [Matched control measurements](reference/matched_controls.csv)

## Computational record

Thirty histories reached 600,000 original MCS by exact continuation from 360,000. The ten high-attraction histories and four original sensitivity controls were reused. The new matched baseline brings the scientific record to 45 distinct histories. The new calculations made 244,982,400,000 original attempts and 4,181,907,013 accepted exchanges on the ordinary Generic worker. The first acquisition spanned 778.6 s including the retry interval. The checkpoint continuations took 219.7 s elapsed. Summed native evolution was 3,270.8 s across concurrent runs on an Intel Core i9-9900K. The model clock counts attempted exchanges per site. It has no material time calibration. [Measured costs](reference/refinement_cost.json) · [Seeds, exact counts and timings](reference/timing.json)

C. Chalmers, R. Smith and A. J. Archer, *Modelling the evaporation of nanoparticle suspensions from heterogeneous surfaces* (2017), Sec. II and Figs. 3–4. [Journal article](https://doi.org/10.1088/1361-648X/aa76fd) · [Accepted manuscript](https://repository.lboro.ac.uk/articles/journal_contribution/Modelling_the_evaporation_of_nanoparticle_suspensions_from_heterogeneous_surfaces/9385163)

## Try it yourself

Use the [source-build instructions](../../docs/replay-workers.md) for native calculations. To test seeded agreement with the archived study, add `--check-reference` to the full simulation command.


Install the dependencies. Set `NANOKMC_WORKER` to the ordinary executable in your 1.0.0 installation for native runs. Use a fresh output directory each time. The figures-only workflow uses the included frames and profiles. The quick workflow runs a separate two-ridge smoke test. Full regenerates the 45 histories, applies the staged equivalence tests, continues unresolved conditions to 600,000 MCS and checks the scientific tables against the included records.

```powershell
python -m pip install -r requirements.txt
python -B reproduce.py figures-only --out generated/figures
$env:NANOKMC_WORKER = Read-Host 'Path to the installed ordinary NanoKMC executable'
python -B reproduce.py validate --out generated/check
python -B reproduce.py quick --out generated/quick
python -B reproduce.py full --out generated/full
```
