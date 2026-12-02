# Internal solver benchmark helper

`run_internal_comparison.py` runs the six public NanoKMC solver paths sequentially for one common binary FCC state. From an external working directory, it defaults to `benchmark/results/` beneath that directory. When launching from the source checkout, give it a fresh external destination.

Example from the repository root after the [ordinary build](../docs/reproducibility.md):

```bash
python source/benchmark/run_internal_comparison.py \
  --exe ../nanokmc-build/nanokmc \
  --k 6 --mcs 30000 --xa 0.20 --kt 0.75 --seed 12345 \
  --output-dir /path/to/results/fcc-k6-seed12345
```

The helper reports the clean solver-evolution timing from `Benchmark.csv` and checks same-seed non-timing equivalence of the Active-Filtered Generic and BinaryNN backends for the bundled symmetric binary Hamiltonian.

Each invocation requires a new result directory. The default name includes the seed, composition, temperature, lattice size and target MCS. Use `--output-dir PATH` to choose a fresh location for repeated inputs. A failed comparison retains the raw files it already produced. Every solver must report the complete sequence of requested `CalcDataStep` values.

Schema 2 of `metadata.json` records the resolved executable path and its SHA-256 digest. Compiler options default to unknown. Supply `--build-receipt PATH` to include the per-translation-unit options from a trusted NanoKMC build identity JSON with matching `sha256` and `options_per_native_unit` fields. Archive that receipt with your results. Earlier metadata's unconditional `paper_build` label did not verify the options used.

This is intentionally **not** the full manuscript cross-software benchmark harness for SPPARKS, kmcos, or KMC_Lattice. Final publication timing should follow the manuscript's controlled timing protocol.
