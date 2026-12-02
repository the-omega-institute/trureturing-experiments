"""Enclose the best worst-frame separation among 8^4 phase-matched four-clock modes.

Run with python-flint 0.9.0. Each of the six phase coordinates drives four
successive cosine signs, and the same bilateral word is applied twice.
The starting frames are the twelve projective Hurwitz units. The offset
density is 1 + cos(a*t2+b*t3-c*t7-e*t11) in total phases t, with the
known common carrier compensated in the offsets. For amplitude epsilon,
multiply every reported probability spacing by epsilon.
"""

from collections import Counter
from functools import cache
from importlib import import_module
from itertools import combinations, product
from math import gcd

from flint import arb, ctx, fmpq

gate_replay = import_module("even-depth-frame-harmonics")
DEPTH = 4
CELLS = 2**DEPTH
ORDERS = tuple(product(range(1, 9), repeat=2))
FRAMES = [tuple(int(i == j) for i in range(4)) for j in range(4)]
FRAMES.extend((1, *signs) for signs in product((1, -1), repeat=3))


def ray(q):
    divisor = gcd(*q)
    if next(x for x in q if x) < 0:
        divisor = -divisor
    return tuple(x // divisor for x in q)


@cache
def signs(cell):
    # Midpoint (2*cell+1)*pi/(2*CELLS). Endpoints have Haar measure zero.
    angles = [((2*cell + 1) << level) % (4*CELLS) for level in range(DEPTH)]
    return [1 if t < CELLS or t > 3*CELLS else -1 for t in angles]


def side_word(i, j, k):
    word = (1, 0, 0, 0)
    for axis_signs in zip(signs(i), signs(j), signs(k), strict=True):
        word = gate_replay.multiply((1, *axis_signs), word)
    return ray(word)


def accepts(frame, left, right):
    w, i, j, k = right
    conjugate = (w, -i, -j, -k)

    def step(x):
        return gate_replay.multiply(gate_replay.multiply(left, x), conjugate)

    middle = step(frame)
    end = step(middle)
    return all(gate_replay.dot(x, y) == 0 for x, y in combinations((frame, middle, end), 2))


@cache
def cell_cosines(order):
    edges = [arb(fmpq(order*j, CELLS)).sin_pi() for j in range(CELLS + 1)]
    return [(b-a)/(order*arb.pi()) for a, b in zip(edges, edges[1:])]


def side_measure(orders, counts, endpoints):
    x, y = map(cell_cosines, orders)
    mass = {endpoint: arb(0) for endpoint in endpoints}
    for (i, j), histogram in counts.items():
        weight = x[i]*y[j]/CELLS
        for endpoint, number in histogram.items():
            mass[endpoint] += number*weight
    return [mass[endpoint] for endpoint in endpoints]


def mode_gap(left, right, accepted):
    coefficients = [sum(left[i]*right[j] for i, j in table) for table in accepted]
    # Arb min encloses the minimum even when adjacent enclosures overlap.
    distances = (abs(x-y) for x, y in combinations(coefficients, 2))
    minimum = next(distances)
    for distance in distances:
        minimum = minimum.min(distance)
    return minimum


def symmetry_orbit(left, right):
    # Exchanging sides conjugates the starting ray. Swapping i,j and negating
    # k is a proper rotation. It permutes the frames and preserves the Haar
    # law of the unused axis (every four-sign word has equal probability).
    return {(left, right), (right, left),
            (left[::-1], right[::-1]), (right[::-1], left[::-1])}


def main():
    ctx.prec = 160
    cells = range(CELLS)
    counts = {(i, j): Counter(side_word(i, j, k) for k in cells)
              for i, j in product(cells, repeat=2)}
    endpoints = sorted(set().union(*counts.values()))
    if len(endpoints) != 12:
        raise ArithmeticError("Expected the twelve projective Hurwitz endpoints")
    accepted = [[(i, j) for i, left in enumerate(endpoints)
                 for j, right in enumerate(endpoints) if accepts(frame, left, right)]
                for frame in FRAMES]
    # The unmodulated event has the same Haar probability at each frame.
    haar = sum(counts.values(), Counter())
    baselines = {sum(haar[endpoints[i]]*haar[endpoints[j]] for i, j in table)
                 for table in accepted}
    if baselines != {CELLS**6 * 75 // 512}:
        raise ArithmeticError("Unexpected depth-four event probability")
    measures = {order: side_measure(order, counts, endpoints) for order in ORDERS}
    gaps = {(a, b): mode_gap(measures[a], measures[b], accepted)
            for a, b in product(ORDERS, repeat=2)}
    # A midpoint selects a candidate. Strict interval comparisons certify it.
    best = max(gaps, key=lambda setting: float(gaps[setting].mid()))
    winners = symmetry_orbit(*best)
    others = iter(gap for setting, gap in gaps.items() if setting not in winners)
    runner_up = next(others)
    for gap in others:
        runner_up = runner_up.max(gap)
    if not all(gaps[setting] > runner_up and gaps[setting].overlaps(gaps[best])
               for setting in winners):
        raise ArithmeticError("The precision does not distinguish the winning orbit")
    print("Optimal ordered harmonic pairs:", sorted(winners))
    print("Minimum probability spacing at the optimum:", gaps[best])
    print("Largest minimum spacing away from the optimal orbit:", runner_up)


if __name__ == "__main__":
    main()
