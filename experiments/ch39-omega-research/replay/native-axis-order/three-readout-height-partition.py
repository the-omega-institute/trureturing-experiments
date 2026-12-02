"""Recover a fixed height-reuse partition of the six gate clocks and the starting ray.

Each block independently chooses one of the first two positive zeta ordinates
with equal probability on each trial. For each of three known four-axis offset
densities 1 + epsilon*cos(n·v) on the offsets v (before adding the
height phases g_p log p), we observe the exact unconditional orthogonal-triple event rate. A
known modulation amplitude multiplies every spacing reported below.
"""
from collections import Counter
from importlib import import_module
from itertools import product
from math import prod
from flint import acb, arb, ctx

gate = import_module("depth-four-frame-gap")
PRIMES = (2, 3, 5, 7, 11, 13)
# Cyclically move the unmodulated axis on both sides. Negative frequencies
# affect the zero-height factor. The folded cell cosines are even in order.
MODES = ((5, 3, 0, -1, -2, 0),
         (0, 5, 3, 0, -1, -2),
         (3, 0, 5, -2, 0, -1))


def partitions(size):
    labels = ((),)
    for _ in range(size):
        labels = tuple(part + (block,) for part in labels
                       for block in range(max(part, default=-1) + 2))
    return labels


def restrict(partition, axes):
    lookup = {}
    return tuple(lookup.setdefault(partition[i], len(lookup)) for i in axes)


def side_measure(orders, words):
    factors = [[arb(1) / gate.CELLS] * gate.CELLS if n == 0
               else gate.cell_cosines(abs(n)) for n in orders]
    mass = [arb(0) for _ in range(len(gate.FRAMES))]
    for cell, word in words:
        mass[word] += prod(factors[k][cell[k]] for k in range(3))
    return mass


def report(values):
    # Midpoints select an ordering only. Positivity of the adjacent Arb
    # differences certifies the order and separation of all hypotheses.
    ordered = sorted(values, key=lambda x:float(values[x].mid()))
    distances = [(values[b] - values[a], a, b) for a, b in zip(ordered, ordered[1:])]
    assert all(d > 0 for d, _, _ in distances)
    gap, a, b = min(distances, key=lambda t:float(t[0].mid()))
    minimum = distances[0][0]
    for d, _, _ in distances[1:]:
        minimum = minimum.min(d)
    return minimum, (a, b)


def main():
    ctx.prec = 192
    zeros = acb.zeta_zeros(1, 2)
    g, h = (z.imag for z in zeros)
    assert 14 < g < 15 and 21 < h < 22
    logs = tuple(arb(p).log() for p in PRIMES)
    endpoint_words = [(cell,gate.side_word(*cell)) for cell in product(range(gate.CELLS),repeat=3)]
    endpoints = sorted({word for cell, word in endpoint_words})
    assert len(endpoints) == 12
    words = [(cell, endpoints.index(word)) for cell, word in endpoint_words]
    accepted = [[(i,j) for i,left in enumerate(endpoints) for j,right in enumerate(endpoints)
                 if gate.accepts(frame,left,right)] for frame in gate.FRAMES]
    haar = Counter(word for cell,word in words)
    assert {sum(haar[i]*haar[j] for i,j in table) for table in accepted} == {gate.CELLS**6*75//512}

    all_partitions = partitions(6)
    local = partitions(4)
    assert len(local) == 15 and len(all_partitions) == 203
    axes_used = []
    mode_values = []
    for n in MODES:
        axes = tuple(i for i,x in enumerate(n) if x)
        axes_used.append(axes)
        left = side_measure(n[:3], words)
        right = side_measure(n[3:], words)
        coefficients = [sum(left[i]*right[j] for i,j in table) for table in accepted]
        frequency = [n[i] * logs[i] for i in axes]
        common = ((g+h)*sum(frequency)/2).cos()
        def attenuation(part):
            block_frequencies = [sum(x for x,k in zip(frequency,part) if k==block)
                                 for block in range(1+max(part))]
            return common*prod(((h-g)*x/2).cos() for x in block_frequencies)
        values = {(j,part):c*attenuation(part) for j,c in enumerate(coefficients) for part in local}
        mode_values.append(values)
        gap, pair = report(values)
        print("mode",n,"distinct local reports",len(values),"minimum spacing",gap,"witness",pair,flush=True)
    signatures = {tuple(restrict(part,axes) for axes in axes_used) for part in all_partitions}
    assert len(signatures)==len(all_partitions)
    observations = {(j, part): tuple(table[j, restrict(part, axes)]
                                    for axes, table in zip(axes_used, mode_values, strict=True))
                    for j in range(len(gate.FRAMES)) for part in all_partitions}
    # Order by the first coordinate. The ordering of its distinct values was
    # certified above. Equal keys here reuse the identical local computation.
    ordered = sorted(observations, key=lambda z:float(observations[z][0].mid()))
    minimum = arb(2)
    witness = None
    for pos, key in enumerate(ordered):
        first = observations[key]
        for ix in range(pos+1, len(ordered)):
            other = ordered[ix]
            second = observations[other]
            if second[0] - first[0] > minimum:
                break
            distance = abs(first[0] - second[0]).max(abs(first[1] - second[1])).max(abs(first[2] - second[2]))
            if distance < minimum:
                witness = key, other
            minimum = minimum.min(distance)
    assert minimum > 0
    print("Recovered",len(observations),"frame / six-clock partition hypotheses")
    print("Minimum maximum-coordinate distance", minimum, "candidate witness", witness)


if __name__=="__main__":
    main()
