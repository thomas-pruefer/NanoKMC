# Regular periodic lattices and local exchange

Both active-filtered solver IDs accept the following model inputs. Generic supports multiple species. BinaryNN requires exactly two. All displacements below use the same coordinate convention as the exchange vectors. SC, BCC and Custom use primitive integer coordinates. FCC and Packed use conventional half-cell units on the even-parity lattice. Check the actual box periodicity when specifying displacements.

## Physical energy shells

`EnergyShellsFile` adds pair interactions to the exchange-neighbour Hamiltonian. Each row supplies one forward displacement and its upper-triangular symmetric species-pair energies. For three species the column order is `dx dy dz E00 E01 E02 E11 E12 E22`. Each physical undirected bond at this displacement contributes once. Multiple rows may carry the same matrix to describe an isotropic shell. A distinct matrix per row specifies anisotropy. The exchange candidate list and clock depend on the exchange graph.

The ordinary `Ea` or `PairEnergiesFile` contribution continues to apply on exchange edges. Set the base energy scale or its pair matrix to zero if all pair interactions are supplied in the additional shells. The existing physical site fields and exchange-edge energy overrides can be combined with these shells. An extra interaction coinciding with a base exchange edge adds to its specified base energy. The reader rejects self images and repeated neighbours within the additional displacement list.

For example, on SC, these rows give independent energies to the two face diagonals of the xy plane:

```text
1  1 0   -0.2 0 -0.2
1 -1 0   -0.2 0 -0.2
```

## Site and edge data in a case

For `law.site_energies`, use rows `x y z species energy`. Each row gives the energy of placing that label at the stated site. An unspecified site/label term contributes zero. For `law.edge_overrides`, use `x y z forwardDirection speciesA speciesB energy`. This replaces the base pair energy for that unordered label pair on the specified exchange edge. Directions index `exchange.forward_vectors` in the resolved description starting at zero. Extra shells add their separate bond contributions. The case reader accepts the **public** coordinates in these two files, including primitive-axis coordinates on SC, BCC and custom graphs. The native staging step converts them to its internal indexing.

Coordinates must identify an existing site. Species and direction indices must be in range, each key can occur once, and energies must be finite and representable for the model's accumulation. The manifest gives the energy unit used by `run.kBT` and the physical or signed-energy values. The optional nonsingular length basis gives the three physical displacements per coordinate step for analysis. Supplying it requires `units.length`.

## Ordered local tables

`LocalStencilFile` names the spectator sites of each possible exchange direction. Each row consists of four integers `direction dx dy dz`. The direction is the zero-based canonical exchange direction from the topology. Its first endpoint is the origin and its second is the positive-direction neighbour. The displacement locates a spectator relative to the first endpoint. Rows for one direction are read in file order. All directions need the same number of spectators, and endpoints or wrapped duplicate spectators are invalid. An empty stencil describes an endpoint-pair-only table.

For a system with `S` species and `K` spectators, the table contains exactly `S^(2+K)` whitespace-separated values, in increasing key order. Blank lines and `#` comments are allowed. The key is the base-`S` number whose digits are the labels of the canonical first endpoint, second endpoint and then all ordered spectators. The first endpoint is the most significant digit. Include entries for every key even if its endpoint pair is structurally forbidden. For example, with two species and two spectators, endpoint labels 1 and 0 followed by spectators 1 and 1 give key 11 (binary 1011).

| Input | Value at each key | How the trial uses it |
|---|---|---|
| `ExchangeEnergyChangesFile` with `ExchangeTableLayout=local-positions` | Signed energy change | Setup applies Metropolis at the run temperature. |
| `LocalPositionProbabilitiesFile` | Complete conditional acceptance in [0,1] | The trial constructs the ordered key and reads its acceptance. |
| `LocalMobilityFile` with physical energies or signed exchange changes | Multiplicative mobility in [0,1] | Multiplies the Metropolis probability, including on a downhill exchange. For supplied changes this product is prepared once. |

Selecting a local position table always uses the complete positional key. The regular-lattice layout includes the two endpoint labels and is general across the supported Bravais graphs. The native binary FCC 14- and 18-bit conventions have their own slot and endpoint ordering, documented in [the FCC specification](positional-exchange-input.md). A table must use the convention its model declares.

The table or mobility represents the scientist's local rule, including any desired exchange symmetries. The reader validates dimensions, sites and numeric range. Whether a supplied law satisfies a desired equilibrium or kinetic constraint depends on its values.
