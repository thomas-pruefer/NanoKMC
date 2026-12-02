# Physical model

The manuscript phase-separation benchmark uses the following periodic FCC model. The structural-filtered method also runs on SC, primitive BCC and configured regular translation graphs, with declared species permissions and local laws. [Current support](known-limitations.md)

- coordination number: `z = 12`
- conserved composition
- structural active event: unlike nearest-neighbour pair
- manuscript benchmark species: A and B
- homogeneous symmetric NN interaction scale: `Ea`
- thermal parameter: `kT`
- Metropolis acceptance: `min(1, exp(-DeltaE/kT))`

For the default benchmark model, an equal-species nearest-neighbour bond contributes `-Ea/2` and an unlike bond contributes `0`.

For a selected binary A-B FCC pair, the four shared neighbors cancel in the exchange-energy difference and only seven non-canceling external positions remain at each endpoint. The unfavorable Metropolis exponents reduce to the finite set `1 ... 7`, giving the eight factors

```text
1, exp(-Ea/kT), ..., exp(-7*Ea/kT)
```

used by `KMCActiveFilteredBinaryNN`, `KMCRateCategoryOptimized`, and `KMCExactClassOptimized`.

`KMCRateCategoryOptimized` groups the eight exact binary factors into coarse contiguous categories. With `RateCategoryCount=4`, the groups are `{0,1}`, `{2,3}`, `{4,5}`, and `{6,7}`. Each group uses its largest probability as the category majorant; the exact selected-bond probability is applied only in the residual acceptance test.

## Configurable pair energies

The two Active-Filtered solvers accept a homogeneous symmetric matrix `E` with one energy `E[a,b]` for each undirected nearest-neighbour bond between species `a` and `b`. For an exchange of `a` and `b`, a spectator of species `s` around the first endpoint contributes `E[b,s] − E[a,s]` to the energy change. A spectator around the second endpoint contributes the opposite difference. The mutual bond keeps its energy and each common neighbour contributes zero in total. Generic computes the exchange probability for this model with 2–16 species.

For a fully occupied regular lattice with two species and fixed populations, the entire exchange energy change equals `[E[A,B] − (E[A,A] + E[B,B])/2] × ΔN_AB`, where `ΔN_AB` is the change in the total count of unlike bonds. BinaryNN uses its two cached endpoint counts to obtain this signed change. Both select uniformly from the current permitted unlike bonds before the conditional energy test.

The [ternary example](../examples/ternary_pair_energies/README.md) specifies a matrix and initial species probabilities. Within the supported layouts, arrangement-dependent laws can be supplied as [ordered table data](case-interface.md#energy-and-probability). New native evaluators are described in [Extending NanoKMC](extending.md).

### Energy conditioning at initialization

Supply finite physical coefficients and finite positive thermal energy in the same unit. On physical routes that sum incident terms, the worker checks whether cancellation could obscure a small exchange energy at the specified temperature. It uses every declared species, including labels absent from the initial state. A conservative estimate above `1e-6` in units of `kT` stops initialization with an `energy conditioning` diagnostic. The diagnostic gives the resolved calculation, estimated ratio and arithmetic precision.

For an ordered energy sum, let each group have at most `n_i` old/new bond or site differences and coefficient span `R_i = max - min`. With `n = sum(n_i)`, the estimate is `(n+4) * eps * sum(n_i * R_i) / kT`, where `eps` is the long-double spacing at one. The homogeneous FCC check allows 22 incident differences. Regular graphs use two sets of exchange neighbours excluding the mutual bond, plus field and additional-shell differences where present. The physical FCC three-to-five-species count table compensates its sums and uses the smaller second-order cancellation estimate described below.

For example, on the distributed Windows worker, a six-species FCC matrix with entries 0, 1 and 0.0001 has span 1. At `kT = 1` its estimate is about `6.2e-17`. This mixed-scale matrix passes. Changing the common energy unit scales both energies and thermal energy equally and leaves the ratio unchanged, within representable ranges.

For the compensated table with `s` species and largest absolute entry `A`, the estimate is `2*(2*s*eps)^2 * 28*A/kT` on the distributed worker. A build with fewer than three spare significand bits above binary64 also allows for rounding of the integer-weighted products. The estimate addresses the residual lost during cancellation. Ordinary final rounding of an exchange energy or probability, thermal saturation and the RNG threshold convention still apply.

A refusal can arise from an extreme coefficient that the initial configuration never uses. Review the declared interactions, their units and the thermal scale together. Input coefficients and sampling arithmetic retain their supplied precision. User-supplied probability and signed-change tables and the specialized binary count calculations follow their own existing validation.
