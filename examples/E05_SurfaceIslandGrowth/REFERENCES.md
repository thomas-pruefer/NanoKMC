# Scientific sources

- T. J. Oliveira and F. D. A. Aarão Reis (2013), *Scaling in reversible submonolayer deposition*, Physical Review B **87**, 235430. Section II defines incident flux and coordination-dependent hopping. Figure 1 and its adjacent discussion specify the morphology comparison. Figure 2(a), its inset and Eq. 7 define the density comparison. The v2 PDF used for marker extraction has SHA-256 `0ce18e55e958eb9d8507adc11969e1ca22506da9afa8845305f9110ca8149829`. [Journal article](https://doi.org/10.1103/PhysRevB.87.235430) · [Open preprint](https://arxiv.org/pdf/1303.1044v2)
- S. Clarke and D. D. Vvedensky (1988), *Growth kinetics and step density in reflection high-energy electron diffraction during molecular-beam epitaxy*, Journal of Applied Physics **63**, 2272–2283. The 2013 paper cites this work for the underlying model. [Defining reference](https://doi.org/10.1063/1.341041)
- S. Clarke (1988), *Growth and recovery kinetics during molecular beam epitaxy: a simulation study*, University of London, Imperial College. Section 3.4.2, steps 1–3, describes atom-level testing followed by a randomly chosen neighbouring destination. This evidence supports the chosen directional convention and leaves the exact 2013 implementation open. [Institutional repository](https://hdl.handle.net/10044/1/47001)
- NanoKMC use-case specification U07, v0.4, *Reversible submonolayer deposition and surface island growth*. U07-P1 supplies an explicit total-hop convention. Its model, unresolved choices, finite-state tests and observation rules are reproduced in the [methods](METHODS.md).

To regenerate the approximate source readings, download the cited v2 PDF and install the optional `pypdf` dependency. The extraction uses the blue triangular series in both panels, including the inset’s own labelled axes. The packaged CSV is sufficient for all normal workflows.

```powershell
python -m pip install pypdf
python -B read_figure2.py PATH_TO_1303.1044v2.pdf figure2a_reextracted.csv
```
