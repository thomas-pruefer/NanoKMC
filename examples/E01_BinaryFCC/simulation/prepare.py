"""Generate the shared fixed-composition FCC input and paired BinaryNN TOML decks."""
import argparse
import hashlib
import json
from pathlib import Path
import random

FULL = (0, 1, 3, 10, 30, 100, 300, 1000, 3000, 5000, 10000, 15000, 20000, 25000, 30000)
PILOT = (0, 1, 3, 10, 30, 100)
CASES = {"A20_T050": 0.5, "A20_T100": 1.0}
INITIAL_SEED = 71020
METADATA = "initial.json"


def write_inputs(output, k):
    output.mkdir(parents=True, exist_ok=False)
    grid = 2 ** k
    side = grid // 2
    count = 4 * side**3
    minority = (count + 2)//5   # nearest integer to 20% without floating-point ties
    a = bytearray([1])*count
    for site in random.Random(INITIAL_SEED).sample(range(count), minority):
        a[site] = 0
    csvfile = output/"sites.csv"
    with csvfile.open("x", encoding="ascii", newline="") as stream:
        stream.write("site_id,x,y,z,species,label\n")
        i = 0
        for x in range(grid):
            for y in range(grid):
                for z in range((x+y)%2, grid, 2):
                    code = a[i]
                    stream.write(f"{i},{x},{y},{z},{code},{'AB'[code]}\n")
                    i += 1
    for variant, targets in (("pilot",PILOT),("full",FULL)):
        for name, thermal in CASES.items():
            text = (
                'schema = 1\nspecies = ["A", "B"]\nunits = { energy = "model_energy" }\n'
                f'lattice = {{ preset = "fcc", conventional_cells = [{side}, {side}, {side}], boundary = "periodic" }}\n'
                'initial = { occupations = "sites.csv" }\n'
                'exchange = { neighbours = "first", allowed = "all_unlike" }\n'
                'law = { kind = "physical", pair_matrix = [[-0.5, 0.0], [0.0, -0.5]] }\n'
                f'run = {{ method = "newman_barkema", variation = "binary_nn", clock = "mean_mcs", until = {targets[-1]}, kBT = {thermal}, seed = 1 }}\n'
                f'observe = {{ at = {list(targets)}, fields = ["occupations"] }}\n')
            (output/f"{name}_{variant}.toml").write_bytes(text.encode("ascii"))
    meta = dict(k=k, half_grid_side=grid, conventional_cells_per_axis=side,
                sites=count, A=minority, B=count-minority, A_init_seed=INITIAL_SEED,
                evolution_seed=1, initial_u8_sha256=hashlib.sha256(a).hexdigest(),
                sites_csv_sha256=hashlib.sha256(csvfile.read_bytes()).hexdigest())
    (output/METADATA).write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(meta), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", choices=(5,6,7), type=int, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    write_inputs(args.output, args.k)
