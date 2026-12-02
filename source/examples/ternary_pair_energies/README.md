# Three species with distinct pair energies

Run this example to exchange A, B and C on a 256-site periodic FCC lattice. The initial distribution assigns each site to A, B or C with probabilities 0.375, 0.25 and 0.375. Each accepted move exchanges two neighbouring species and conserves all three populations. In this model an A–C bond has energy −1.0 and an A–B bond has energy +0.25. The energy change for an exchange depends on all the bonds it affects.

## Run the example

In PowerShell at the extracted package root, with Python on PATH, run the following commands.

```powershell
$run = Join-Path $PWD ("ternary-run-" + [guid]::NewGuid().ToString("N"))
Copy-Item -LiteralPath .\examples\ternary_pair_energies -Destination $run -Recurse
$env:PATH = (Resolve-Path '.\bin\nanokmc_io\tools').Path + ';' + $env:PATH
$env:NANOKMC_CASE_NATIVE = (Resolve-Path $run).Path
.\bin\nanokmc.exe $run
```

`SpeciesFractions` gives the label probabilities in A, B, C order. `Seed=1;` fixes the assignment on a fresh start. The solver writes five checkpoints through 100 common MCS. With these inputs, `AtomNumber0`, `AtomNumber1` and `AtomNumber2` in `evaluation/Benchmark.csv` stay at 94, 75 and 87. `evaluation/CSV/` contains each checkpoint's site occupations.

## Change the interactions

`PairEnergiesFile="pair_energies.txt";` in `nanokmc.in` selects a matrix in the run directory. Supply one row per species, with one whitespace-separated finite energy per species in each row. Both axes use numeric label order starting at 0. In this example the order is A, B, C. The full matrix must be symmetric. Entries have the same energy units as `kT` and describe one undirected nearest-neighbour bond. The matrix supplies all pair energies. Omitting the option selects the original model with energy `-Ea/2` for like species and zero for unlike species.

| Bond to | A | B | C |
|---|---:|---:|---:|
| A | −0.75 | +0.25 | −1.0 |
| B | +0.25 | −0.375 | +0.125 |
| C | −1.0 | +0.125 | −0.25 |

Generic supports 2–16 species labels with this homogeneous, direction-independent pair law. It evaluates the energy change around the selected unlike bond and uses the Metropolis acceptance probability at `kT`.

## Use a binary matrix

Start with a fresh copy of `examples/active_filtered_binary_nn`, whose `SystemID` is `KMCActiveFilteredBinaryNN` and whose `NSpecies` is 2. Add the same `PairEnergiesFile` setting and save the following two-species matrix as `pair_energies.txt` in that run.

```text
-0.75   0.25
 0.25  -0.50
```

For binary conserved exchanges on a fully occupied regular lattice, the coefficient `E_AB − (E_AA + E_BB)/2` multiplies the change in the number of unlike bonds. A positive coefficient favours like neighbours and a negative coefficient favours unlike neighbours. BinaryNN uses this relation and its cached neighbour counts to evaluate the same matrix model as Generic.
