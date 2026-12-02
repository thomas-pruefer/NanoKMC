# Ordered binary FCC exchange probabilities

For homogeneous or motif-sensitive *conditional* exchange probabilities on native binary FCC, set `PositionalExchangeProbabilitiesFile="positions.txt";` in `nanokmc.in`. Either public active-filtered solver name uses the same positional evaluator for this input. A single table applies to all sites and all six canonical bond directions using the map below. The input specifies the full conditional probability of the selected unlike exchange at the model's run conditions.

The first non-comment line gives the width, either `14` or `18`. The remaining whitespace-separated values are finite decimal probabilities between zero and one, listed in increasing integer key order starting at zero. Blank lines and comments beginning with `#` are allowed. Fourteen positions require 16,384 values. Eighteen require 262,144. The solver encodes each value as a 64-bit threshold when loading the file. The table can express independent probabilities for each encoded motif. It shares its values for equivalent keys across bond directions. Physical symmetry, detailed balance where required, and kinetics follow the supplied values.

The declared width determines the calculation during evolution. Every eligible proposal assembles that many ordered spectator bits and reads one threshold from the supplied table, even when many entries have identical values or match a simpler bond-count model. This applies to complete probabilities and to signed exchange energies supplied with `ExchangeEnergyChangesFile` and `ExchangeTableLayout="positions"`. For signed energies the solver prepares the thresholds at the run temperature during initialization. The separate `binary-counts` input can discard a redundant union count after comparing its acceptance thresholds.

## Coordinate and bit convention

Coordinates below are in half-conventional-cell units. The canonical first endpoint is the origin and the second lies one of the six vectors numbered 0–5 away. All directions, including the twelve possible spectator offsets around an endpoint, use this numbering.

| Slot | Vector | Slot | Vector |
|---:|---|---:|---|
| 0 | (1,0,1) | 6 | (0,1,-1) |
| 1 | (0,-1,1) | 7 | (1,0,-1) |
| 2 | (-1,0,1) | 8 | (-1,0,-1) |
| 3 | (0,1,1) | 9 | (0,-1,-1) |
| 4 | (1,1,0) | 10 | (1,-1,0) |
| 5 | (-1,1,0) | 11 | (-1,-1,0) |

| Bond direction | First endpoint's exclusive slots | Second endpoint's exclusive slots | Shared slots, relative to first endpoint |
|---:|---|---|---|
| 0 | 2 5 6 7 8 9 11 | 0 1 2 3 4 7 10 | 1 3 4 10 |
| 1 | 3 4 5 6 7 8 9 | 0 1 2 3 9 10 11 | 0 2 10 11 |
| 2 | 0 4 6 7 8 9 10 | 0 1 2 3 5 8 11 | 1 3 5 11 |
| 3 | 1 6 7 8 9 10 11 | 0 1 2 3 4 5 6 | 0 2 4 5 |
| 4 | 1 2 5 8 9 10 11 | 0 3 4 5 6 7 10 | 0 3 6 7 |
| 5 | 0 1 4 7 9 10 11 | 2 3 4 5 6 8 11 | 2 3 6 8 |

In each list, read the occupations left to right as a binary number. The first listed site contributes the most significant bit of that group. Let `e0` be the seven-bit number around the endpoint occupied by species 0 and `e1` the number around the endpoint occupied by species 1. If the first endpoint contains species 1, the seven-bit group from the second endpoint becomes `e0`. The shared slots always refer to the *canonical first endpoint*, regardless of its species. Set `c` to their four-bit number for width 18, or zero for width 14. The key is `e0 + 128*e1 + 16384*c`.

For example, start with a direction-0 bond whose first endpoint contains species 0. Put a single species 1 at exclusive slot 2 of the first endpoint and set all remaining spectators to zero. The key is 64. Moving that species 1 to exclusive slot 5 gives key 32 and leaves every elemental count unchanged. Assigning those two entries different probabilities produces a genuinely position-sensitive model.

The following Python example writes a synthetic position-sensitive input. It assigns probabilities 0.75 and 0.25 according to the first bit of the species-0 endpoint's seven-site group and works for either width. Opening the file in exclusive-create mode preserves existing input.

```python
width = 14
with open("positions.txt", "x", encoding="ascii") as output:
    print(width, file=output)
    for key in range(1 << width):
        print("0.75" if key & 64 else "0.25", file=output)
```
