"""Independent 256-site full-Hamiltonian Kawasaki trajectory for the frozen seed-1 fixtures."""
if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import math
from collections import Counter

from itertools import product

OFFSETS = [r for r in product((-1, 0, 1), repeat=3) if sum(v*v for v in r) == 2]


def site_rows(path):
    return [tuple(map(int, row.split(";")[:4])) for row in path.read_text().splitlines()]


def mt19937_64(seed):
    """Standard MT19937-64 engine with one integer seed, used by NanoKMC."""
    mask = (1 << 64) - 1
    lower = (1 << 31) - 1
    state = [seed]
    for i in range(1, 312):
        state.append((6364136223846793005 * (state[-1] ^ (state[-1] >> 62)) + i) & mask)
    while True:
        for i in range(312):
            value = (state[i] & ~lower) | (state[(i+1) % 312] & lower)
            state[i] = state[(i+156) % 312] ^ (value >> 1) ^ (0xB5026F5AA96619E9 if value & 1 else 0)
        for value in state:
            value ^= (value >> 29) & 0x5555555555555555
            value ^= (value << 17) & 0x71D67FFFEDA60000
            value ^= (value << 37) & 0xFFF7EEE000000000
            yield value ^ (value >> 43)


# The same order of structural candidate proposals is required for a seeded replay.
# Its energy oracle below has a separate bond enumeration with unordered endpoints.
DIRECTIONS = ((1,0,1),(0,-1,1),(-1,0,1),(0,1,1),(1,1,0),(-1,1,0),
              (0,1,-1),(1,0,-1),(-1,0,-1),(0,-1,-1),(1,-1,0),(-1,-1,0))
OPPOSITE = tuple(DIRECTIONS.index(tuple(-v for v in d)) for d in DIRECTIONS)


def simulate(initial_csv, matrix, targets, kT=.75, initialization_draws=0, local_probability=None):
    data = site_rows(initial_csv)
    coords = [row[:3] for row in data]
    labels = [row[3] for row in data]
    assert len(set(coords)) == len(coords) == 256 and coords == sorted(coords)
    sites = {p:i for i,p in enumerate(coords)}
    def neighbors(i, directions):
        x,y,z = coords[i]
        return [sites[((x+dx)%8,(y+dy)%8,(z+dz)%8)] for dx,dy,dz in directions]
    grid = [neighbors(i,DIRECTIONS) for i in range(len(coords))]
    bonds = [(i,j) for i in range(len(coords)) for j in neighbors(i,OFFSETS) if i < j]
    assert len(bonds) == 1536

    def energy():
        return sum(matrix[labels[i]][labels[j]] for i,j in bonds)

    active = [6*i+d for i,nn in enumerate(grid) for d,j in enumerate(nn[:6]) if labels[i]!=labels[j]]
    index = {key:i for i,key in enumerate(active)}
    rng = mt19937_64(1)
    for _ in range(initialization_draws):
        next(rng)
    full = 1 << 64
    h = energy() if local_probability is None else None
    fractional = 0.
    time_mcs = 0
    for target in targets:
        attempts = accepted = 0
        signs = Counter()
        pair_types = set()
        while time_mcs < target:
            n = len(active)
            dt = 6.0/n
            r = next(rng)
            while r < full % n:
                r = next(rng)
            key = active[r % n]
            first, d = divmod(key,6)
            second = grid[first][d]
            a,b = labels[first], labels[second]
            assert a != b
            pair_types.add(tuple(sorted((a,b))))
            if local_probability is None:
                labels[first], labels[second] = b,a
                new_h = energy()
                labels[first], labels[second] = a,b
                delta = new_h - h
                signs[(delta > 0) - (delta < 0)] += 1
                probability = 1. if delta <= 0 else math.exp(-delta/kT)
            else:
                new_h = None
                probability = local_probability(grid, labels, first, second, d)
            take = probability == 1 or (probability > 0 and next(rng) < int(full*probability))
            if take:
                labels[first], labels[second] = b,a
                h = new_h
                accepted += 1
                for i, other, previous in ((first,second,a),(second,first,b)):
                    for direction,j in enumerate(grid[i]):
                        if j == other:
                            continue
                        old_member = previous != labels[j]
                        new_member = labels[i] != labels[j]
                        if old_member == new_member:
                            continue
                        bond = 6*i+direction if direction<6 else 6*j+OPPOSITE[direction]
                        if new_member:
                            assert bond not in index
                            index[bond] = len(active)
                            active.append(bond)
                        else:
                            slot = index[bond]
                            last = active[-1]
                            active[slot] = last
                            index[last] = slot
                            active.pop()
                            del index[bond]
            attempts += 1
            fractional += dt
            if fractional >= 1:
                time_mcs += 1
                fractional -= 1
        assert len(active)==sum(labels[i]!=labels[j] for i,j in bonds)
        yield dict(target=target, attempts=attempts, accepted=accepted, active=len(active),
                   common_mcs=time_mcs+fractional, occupation=list(labels), energy=h,
                   uphill=signs[1], neutral=signs[0], downhill=signs[-1], pair_types=sorted(pair_types))
