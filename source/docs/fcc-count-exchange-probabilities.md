# Count-indexed FCC exchange probabilities

For a native, unrestricted, one-shell FCC calculation with three to five species, Generic accepts `CountExchangeProbabilitiesFile="counts.dat";` in the run's `nanokmc.in`. The table gives dimensionless probabilities conditional on proposing an eligible exchange. Supply the desired probabilities for the run temperature. An explicit symmetric pair matrix provides an alternative physical input. Both are evaluated by the same count-indexed threshold lookup.

In each row, write the two exchanging species IDs `a b` in ascending order, then `S-1` signed integer count differences in species-ID order, then one finite number between zero and one. Use whitespace to separate fields. IDs start at zero. Rows may appear in any order. Text following `#` and blank lines are ignored.

For species `s`, count the seven exclusive neighbours of the endpoint occupied by `a`, then subtract the count of the same species among the seven exclusive neighbours of `b`. Both groups have seven sites, so the final species difference equals minus the sum of the supplied differences. Include one row for every reachable difference vector of each unlike species pair. All differences sum to zero, and their positive parts sum to at most seven. These conditions exactly characterize the reachable vectors. The number of rows is 507 for three species, 8,490 for four, and 93,810 for five.

The initial endpoint used to select a bond in the code can be either species. Internally the lookup orders by species before reading the row. Exchanging the labels and then proposing the reverse physical move gives the opposite signed differences, so its probability can differ.

## Ternary illustration

The [example generator](../scripts/make_ternary_count_example.py) defines a directed exchange law. For species 0 and 1 it accepts with probability 0.75 when species 0 has more species-2 neighbours, 0.25 when species 1 has more, and 0.5 when their counts agree. All other pairs use probability 0.5. These illustrative probabilities are prescribed independently of a Hamiltonian.

```powershell
python scripts/make_ternary_count_example.py counts.dat
```

Two example rows show opposite directions of the same 0/1 swap. The inferred species-2 difference equals +1 in the first row and -1 in the second.

```text
0 1 -1 0 0.75
0 1  1 0 0.25
```
