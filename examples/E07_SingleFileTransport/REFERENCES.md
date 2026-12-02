# Scientific reference and figure provenance

A. Grabsch, A. Poncet, P. Rizkallah, P. Illien and O. Bénichou, “Exact closure and solution for spatial correlations in single-file diffusion,” *Science Advances* **8**, eabm5043 (2022). The article’s Figure 2(A) treats orders one and three at half filling. Figure 2(B) gives the second-order profiles at three densities. Both use model time 3,000. The published Methods report $10^8$ realizations and describe choosing a particle and a direction before advancing by an exponential time of rate $N$. The paper supplies no figure-specific circumference. [Journal article](https://doi.org/10.1126/sciadv.abm5043) · [Open-access publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC8956262/)

**Equation numbering.** The published caption cites S80–S81 for panel A and S80 for panel B. The caption of arXiv v2 still points to S79–S80. Its actual supplementary formulas are S37 and S80b for the first profile, S80c for the second and S81 for the third. S77 gives the rescaled variance. These locators were checked against the equations in the February 2022 manuscript and the journal caption. Project use-case card U32 v0.4 identified the rate-normalization issue and supplied the profile targets. [Author manuscript and supplement](https://arxiv.org/abs/2110.09269) · [Versioned PDF](https://arxiv.org/pdf/2110.09269v2)

For $v>0$ the mathematical references used here are

$$
\Phi_1(v)=\frac{1-\rho}{2}\operatorname{erfc}(v),\qquad
\Phi_2(v)=\frac{(1-\rho)(1-2\rho)}{2\rho}\operatorname{erfc}(v)
-\frac{2(1-\rho)^2}{\pi\rho}e^{-v^2}.
$$

At half filling, substituting $\rho=1/2$ into S81 gives

$$
\Phi_3(v)=\left(\frac14+\frac{3}{2\pi}\right)\operatorname{erfc}(v)
+\frac{3v}{\pi^{3/2}}e^{-v^2}
-\frac38\operatorname{erfc}\!\left(\frac{v}{\sqrt2}\right)^2.
$$

The odd-order theoretical functions change sign at negative $v$ and the even-order function is even. This parity is applied only to the analytical reference.

**Reading the authors’ numerical curves.** The optional extraction script reads the five coloured solid vector paths in Figure 2(a,b) on PDF page 3 of arXiv v2. Axis ticks calibrate plot coordinates. It linearly interpolates the drawn path at $v=r/\sqrt{6000}$ for every integer offset of each complete forward bin, then averages those readings. Fifteen bins per curve are covered. The first bin is omitted when its first offset falls outside the path. These graphical readings inherit drawing precision, curve interpolation and the authors’ sampling noise. They carry no independent author uncertainty estimates. The source PDF’s SHA-256 is `768a404f13fa1394d5f97e66288cc8e0201b33a2c711971c09cda9d8a8c54aac`. Rendering and replay use the included readings. To extract them again, install optional `pypdf==6.19.0` and run `python -B read_figure2.py PATH/TO/grabsch-v2.pdf NEW_OUTPUT.csv`. [Extraction code](read_figure2.py) · [Selected source readings](literature/figure2.csv) · [Matched simulation, analytical and literature values](reference/figure2_comparison.csv)
