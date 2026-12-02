"""Write an example one-shell FCC ternary exchange probability table."""
import argparse
from itertools import combinations, product
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new CountExchangeProbabilitiesFile")
    output = parser.parse_args().output
    with output.open("x", encoding="ascii", newline="\n") as handle:
        handle.write("# a b d0 d1 probability; the counts use the a endpoint minus the b endpoint\n")
        for a, b in combinations(range(3), 2):
            for d0, d1 in product(range(-7, 8), repeat=2):
                d2 = -d0 - d1
                if sum(max(0, d) for d in (d0, d1, d2)) > 7:
                    continue
                probability = 0.5
                if (a, b) == (0, 1):
                    if d2 > 0:
                        probability = 0.75
                    elif d2 < 0:
                        probability = 0.25
                handle.write(f"{a} {b} {d0} {d1} {probability}\n")


if __name__ == "__main__":
    main()
