"""Certify identification radii with bounded carrier-height error at depth four.

Only the exact event probability is retained. The positive amplitude and the
height-error bound are known. The error law may be chosen separately under
each candidate frame. Requires python-flint and the sibling four-phase replay.
"""
from collections import Counter
from functools import cache
from importlib import import_module
from itertools import combinations, product

from flint import arb, ctx, fmpq, fmpz_poly

model = import_module("depth-four-frame-gap")
PAIR_INDICES = tuple(combinations(range(len(model.FRAMES)), 2))
FIRST = ((5, 3), (1, 2))
SECOND = ((1, 5), (2, 1))


def frequency(setting):
    (a, b), (c, e) = setting
    return abs(arb(fmpq(2**a * 3**b, 7**c * 11**e)).log())


def normalized_coefficients(setting, measures, tables):
    left, right = (measures[orders] for orders in setting)
    return [sum(left[i] * right[j] for i, j in table) for table in tables]


def radii_at_distinct_frames(values, rate):
    if any(abs(x).contains(0) for x in values):
        raise ArithmeticError("A candidate frame coefficient has unresolved sign")
    if any((values[i] - values[j]).contains(0) for i, j in PAIR_INDICES):
        raise ArithmeticError("Two candidate coefficients are unresolved")
    positive_pairs = {}
    for i, j in PAIR_INDICES:
        if values[i] * values[j] > 0:
            x, y = abs(values[i]), abs(values[j])
            positive_pairs[i, j] = (x.min(y) / x.max(y)).acos() / rate
    radii = iter(positive_pairs.values())
    radius = next(radii)
    for contact in radii:
        radius = radius.min(contact)
    assert radius * rate < arb.pi() / 2
    possible = [pair for pair, contact in positive_pairs.items() if contact.overlaps(radius)]
    return radius, possible


def certifies_overlap(values, attenuation):
    # Strictly overlapping same-sign reachable intervals give an explicit
    # collision for compatible constant errors even with interval arithmetic.
    for i, j in PAIR_INDICES:
        x, y = values[i], values[j]
        if x * y > 0:
            small = abs(x).min(abs(y))
            large = abs(x).max(abs(y))
            if small > attenuation * large:
                return True
    return False


def exact_tie_checker(counts, endpoints, tables):
    # z = exp(i pi/16) has minimal polynomial z^16 + 1. Multiplying a
    # cell sine difference by 2i replaces it with an integer polynomial.
    # The remaining scalar denominators are the same for all frames.
    z = fmpz_poly([0, 1])
    modulus = z**16 + 1
    powers = [(z**k) % modulus for k in range(32)]

    def sine(k):
        return powers[k % 32] - powers[-k % 32]

    @cache
    def side(orders):
        a, b = orders
        dx = [sine(a*(i+1)) - sine(a*i) for i in range(model.CELLS)]
        dy = [sine(b*(j+1)) - sine(b*j) for j in range(model.CELLS)]
        masses = {word: fmpz_poly() for word in endpoints}
        for (i, j), histogram in counts.items():
            weight = (dx[i] * dy[j]) % modulus
            for word, number in histogram.items():
                masses[word] += number * weight
        return [masses[word] for word in endpoints]

    def has_tie(setting):
        left, right = map(side, setting)
        coefficients = [sum(left[i] * right[j] for i, j in table) % modulus
                        for table in tables]
        return any(coefficients[i] == coefficients[j] for i, j in PAIR_INDICES)

    return has_tie


def main():
    ctx.prec = 192
    cells = range(model.CELLS)
    counts = {(i, j): Counter(model.side_word(i, j, k) for k in cells)
              for i, j in product(cells, repeat=2)}
    endpoints = sorted(set().union(*counts.values()))
    tables = [[(i, j) for i, left in enumerate(endpoints)
               for j, right in enumerate(endpoints) if model.accepts(frame, left, right)]
              for frame in model.FRAMES]
    measures = {o: model.side_measure(o, counts, endpoints) for o in model.ORDERS}

    cutoff = arb(fmpq(569, 100))
    has_tie = exact_tie_checker(counts, endpoints, tables)
    classified = Counter()
    unresolved = []
    for setting in product(model.ORDERS, repeat=2):
        rate = frequency(setting)
        if setting in (FIRST, SECOND):
            values = normalized_coefficients(setting, measures, tables)
            radius, possible = radii_at_distinct_frames(values, rate)
            assert radius > cutoff
            print(setting, "first contact", radius, "possible pairs", flush=True)
            for i, j in possible:
                print(model.FRAMES[i], model.FRAMES[j], values[i], values[j], flush=True)
            if setting == FIRST:
                winner_radius = radius
            else:
                runner_radius = radius
        elif rate * cutoff > arb.pi() / 2:
            # One admissible constant bias gives attenuation zero for all frames.
            classified["zero attenuation"] += 1
        elif certifies_overlap(normalized_coefficients(setting, measures, tables),
                               (rate * cutoff).cos()):
            classified["overlap"] += 1
        elif has_tie(setting):
            classified["equal at zero bias"] += 1
        else:
            unresolved.append(setting)
    print("Excluded by radius", cutoff, dict(classified), "unresolved", unresolved)
    assert winner_radius > runner_radius
    assert not unresolved
    assert sum(classified.values()) + 2 == len(model.ORDERS)**2


if __name__ == "__main__":
    main()
