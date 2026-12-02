# Native FCC exchange inputs

Both public active-filtered solvers select a structurally eligible exchange and apply the model's conditional acceptance probability. Choose a single input for a homogeneous, one-shell native FCC run. File paths are relative to the run directory. Each option uses the syntax shown in the example.

```text
LocalExchangeProbabilitiesFile="acceptance.dat";
```

| Input | Supported systems | File contents |
|---|---|---|
| Existing `PairEnergiesFile` | Generic and BinaryNN on the supported homogeneous native FCC model | Symmetric physical pair-energy matrix. At fixed temperature the native unrestricted FCC evaluator generates 15 cutoffs for two species or a full count table for three to five species. Larger homogeneous systems retain direct pair-difference evaluation. |
| `ExchangeEnergyChangesFile` with `ExchangeTableLayout` | Same species and native FCC geometry as the selected layout below | One signed energy change for each represented environment. At startup the solver converts it to a Metropolis threshold at the run temperature. |
| `LocalExchangeProbabilitiesFile` | Binary systems, either solver | One row of 15 probabilities, or 19 rows of 15 probabilities. |
| `CountExchangeProbabilitiesFile` | Three to five species, Generic | One record per reachable exchange pair and signed count vector. |
| `PositionalExchangeProbabilitiesFile` | Binary systems, either solver | A width of 14 or 18 and a probability per ordered arrangement. [Coordinate convention and file format](positional-exchange-input.md) |

Each supplied probability is finite and in [0, 1]. The solver treats it as the complete probability conditional on proposing that bond. Prepare it for the run's temperature and energy parameters. Supply each probability file on its own for unrestricted binary or multi-species native FCC as appropriate. The solver rejects combinations with an explicit pair-, edge- or site-energy file, an exchange mask, or another probability file. Native FCC accepts the default lattice or its validated `Packed` vectors. Omitting all these inputs preserves the benchmark model.

## Binary count input

For the phase-separation model with equal-pair energy −0.5 and unlike-pair energy zero, the three input quantities have concrete meanings. A symmetric pair matrix supplies those physical bond energies. An energy-change file for this model contains the row shown below. A complete-probability file for the same model contains 15 values obtained by applying Metropolis at the chosen positive thermal energy. All three produce a signed-count lookup during evolution.

```text
ExchangeEnergyChangesFile="delta.dat";
ExchangeTableLayout="binary-counts";
```

```text
-7 -6 -5 -4 -3 -2 -1 0 1 2 3 4 5 6 7
```

The other values of `ExchangeTableLayout` are `species-counts` and `positions`. The former uses the [canonical multispecies count format](fcc-count-exchange-probabilities.md). The latter uses the [ordered-site format](positional-exchange-input.md). In every energy-change file each scalar normally occupied by a probability instead contains a finite signed exchange energy, defined as final minus initial energy in the same units as `kT`. A nonpositive change always passes the energy test. A positive change has acceptance `exp(-delta/kT)`. An energy change describes an energy contribution; supply complete probabilities when additional kinetic factors are folded into the entries. The framework validates the file layout and numerical properties. Consistency of supplied differences with the intended Hamiltonian, including reverse moves and sums around cycles, belongs to the supplied model.

Energy files can be reused in separate fixed-temperature runs for a temperature-independent Hamiltonian. The solver converts and retains cutoffs at startup, including when a saved occupation is used to start a new run. A within-run temperature schedule would require a timed refresh of that conversion and of any temperature-dependent coefficients or kinetic factors. Single-temperature compression of a table also needs reassessment at each new temperature.

Columns correspond to signed differences from -7 to +7. Count species 1 around the endpoint occupied by species 1, subtract its count around the endpoint occupied by species 0, and exclude both exchanging sites. Each side has seven exclusive neighbours. Four additional sites are shared and cancel in this difference.

With 19 rows, the row index from 0 to 18 counts species 1 across all 18 distinct spectators. Enter probabilities for every row and column. For each signed difference the solver compares the integer cutoffs at every reachable population. If they agree, the run uses the 15-entry lookup. Otherwise it reads both counts at each proposal. One-row input directly supplies the 15 classes. Whitespace separates values and `#` starts a comment.

## Multi-species count input

For each unordered pair of exchanging species `a < b`, define each count difference as the number of that species among the seven exclusive neighbours of the `a` endpoint minus the corresponding number at the `b` endpoint. Use a whitespace-delimited row in the following order.

```text
a b d0 d1 ... d(S-2) probability
```

The last difference is minus the sum of all the others. Each difference lies between -7 and +7. A vector is reachable exactly when the sum of its positive differences, including the inferred last difference, is at most seven. Supply each reachable vector exactly once for every allowed unlike pair. Input row order is arbitrary and `#` introduces a comment. For example, in a three-species file the row `0 2 1 -3 0.25` gives an exchange of species 0 and 2 a probability of 0.25 when the count differences are (1,-3,2).

## Validating a supplied table

Use the public case validation command with the actual worker to initialize the evaluator and read the tables before evolution. The maintained validation suite includes signed-energy, count and positional-table checks. [Public validation workflow](quickstart.md) · [Validation and reproducibility](validation.md)
