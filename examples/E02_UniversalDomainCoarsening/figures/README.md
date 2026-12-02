# Reading and reproducing the figures

The [opening image](./coarsening.webp) follows a preselected trajectory, replica 1 of the periodic $32^3$ system. Orange cubical cells show A. B is hidden in the orthographic views and pale blue in the central $xy$ sections ($z=16$, counting from zero). Lighting varies with face orientation. The same camera, section and scale are used throughout. The three front faces cut open a single period of the box. All states shown here are raw occupations.

The [measurement figure](./measurement.webp) uses the middle frame, at 1,000 attempted MCS. The two rings mark real neighbouring unlike sites that could exchange. They identify a possible move in a snapshot. The filtered slice uses the centre and all six neighbours in 3D, including the two out-of-plane votes. The curves use the complete volume. The circled crossing illustrates one realization. The ensemble curves use the first zero after averaging the correlations over four realizations. [Correlation estimator and measurement conventions](../analysis/README.md)

The [growth figure](./growth.webp) shows ensemble lengths from 10 MCS onwards and the compensated amplitude from the first observations after the paper's time shift. Shading shows 95% whole-replica bootstrap intervals where defined. Open diamonds are published Fig. 11(a) readings whose box size and time are covered by the corresponding run. Their bars represent uncertainty in reading the original figure. By the time of the smallest-box diamond, the E02 correlation shows no zero within the admitted range. The horizontal guide on the right is the paper's amplitude $A=0.24$. All three sizes lack a qualified plateau, so only the ordinate of the paper's Fig. 11(b) scaling construction is available. [Source readings](../references/fig11a_readings.csv) · [Ensemble results](../analysis/reference/growth.csv)

The [exponent figure](./exponents.webp) uses $L=64$. The left panel uses the [arXiv v1](https://arxiv.org/abs/1101.4524v1) Fig. 12 window, $0\le1/\ell'\le0.4$ and $0.2\le\alpha_i\le0.6$. The authors' Eq. (37) gives the dashed guides with $\alpha=0.34$ and $\ell_0=2.5$. Filled diamonds and their small reading-error bars come from the published $\ell_s=2.5$ trace. Open markers are local centred log-time slopes in E02. The right panel shows every defined E02 derivative, including the large slopes produced when $\ell$ is close to the shift of five sites. Complete replica uncertainty estimates and time windows accompany the data. [Published Fig. 12 readings](../references/fig12_readings.csv) · [Computed slopes](../analysis/reference/alpha.csv)

## Regeneration

The prospective public bundle contains the figures, plotting code and numerical summaries. To redraw from a saved ensemble, supply the optional extracted data directory containing the twelve run folders under `runs/`. The command below verifies every frame against the compact reference records before analysis and rendering. Choose a fresh output directory.

```powershell
python -B reproduce.py --mode figures --data ../research-data --output ../new-figures
```

The lower-level [renderer](./render.py) can use previously calculated ensemble tables. Run it from the example directory. [Dependencies](../requirements.txt)

```powershell
python -B figures/render.py --runs ../research-data/runs --analysis analysis/reference --output ../new-render
```

The [render manifest](./render_manifest.json) records the source frame hashes, the witness coordinates, the single-frame zero and the four web image hashes. Image bytes can vary with plotting-library and font versions. The scientific inputs have independent byte-level checks.
