"""Exact checks for the S7 orbit transport and ordinary-trace dimension."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, gcd
from pathlib import Path
from runpy import run_path


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rotate(point):
    return point[1:] + point[:1]


def point_pair_rotate(pair):
    return tuple(sorted(map(rotate, pair)))


def orbit_sizes(items, action):
    remaining = set(items)
    sizes = Counter()
    while remaining:
        first = min(remaining)
        orbit = {first, action(first), action(action(first))}
        require(orbit <= remaining and action(action(action(first))) == first,
                "C3 orbit partition")
        remaining -= orbit
        sizes[len(orbit)] += 1
    return sizes


def check_shell():
    shell = run_path(str(Path(__file__).with_name("ch39-nineteen-lattice-shells.py")))["shell"]
    points = shell(867)
    require(len(points) == 19, "nineteen points")
    require(orbit_sizes(points, rotate) == {1: 1, 3: 6}, "single shell C3 orbits")
    multisets = orbit_sizes(combinations_with_replacement(points, 2), point_pair_rotate)
    distinct = orbit_sizes(combinations(points, 2), point_pair_rotate)
    require(multisets == {1: 1, 3: 63} and distinct == {3: 57}, "diagonal C3 pair orbits")
    require((1 + sum(multisets.values()), sum(distinct.values())) == (65, 57),
            "invariants with vacuum")
    dimensions = (1 + sum(multisets.values()), multisets[3], multisets[3])
    source_dimensions = (sum(distinct.values()), distinct[3], distinct[3])
    require(dimensions == (65, 63, 63) and source_dimensions == (57, 57, 57),
            "trivial and conjugate character multiplicities")
    ratios = [Fraction(dimensions[0] + keep_r * sum(dimensions[1:]),
                       source_dimensions[0] + keep_s * sum(source_dimensions[1:]))
              for keep_r, keep_s in product((0, 1), repeat=2)]
    require(Fraction(29, 21) not in ratios, "diagonal C3 count mismatch")
    print("diagonal C3 characters, sink/source", dimensions, source_dimensions)
    print("diagonal ratios without or with conjugate sectors", *(str(r) for r in ratios))


def map_word(word, permutation):
    return tuple(sorted(permutation[i] for i in word))


def row_weight(source, sink):
    if not sink:
        return Fraction(1, 29)
    if sink[0] == sink[1] and sink[0] in source:
        return Fraction(7, 58)
    if sink == source:
        return Fraction(21, 29)
    return Fraction(0)


def check_transport():
    labels = tuple(range(7))
    sources = list(combinations(labels, 2))
    sinks = [()] + list(combinations_with_replacement(labels, 2))
    require((len(sources), len(sinks)) == (21, 29), "source and sink counts")
    rows = {source: {sink: row_weight(source, sink) for sink in sinks} for source in sources}
    for row in rows.values():
        require(sum(row.values()) == 1 and all(w >= 0 for w in row.values())
                and sum(w > 0 for w in row.values()) == 4, "nonnegative stochastic four-support")
    for sink in sinks:
        require(sum(row[sink] for row in rows.values()) == Fraction(21, 29), "balanced columns")
    representative = sources[0]
    stabilizer = [p for p in permutations(labels) if map_word(representative, p) == representative]
    remaining = set(sinks)
    orbit_groups = {0: [], 1: [], 2: []}
    while remaining:
        sink = min(remaining)
        orbit = {map_word(sink, p) for p in stabilizer}
        remaining -= orbit
        kind = 0 if not sink else (1 if sink[0] == sink[1] else 2)
        orbit_groups[kind].append(orbit)
    sizes = tuple(sorted(map(len, orbit_groups[kind])) for kind in range(3))
    require(sizes == ([1], [2, 5], [1, 10, 10]), "source-stabilizer sink orbits")
    # Every sink type must receive positive mass. Each type contributes a
    # nonempty union of its stabilizer orbits.
    choices = [
        [set().union(*picked) for count in range(1, len(group)+1)
         for picked in combinations(group, count)]
        for group in orbit_groups.values()
    ]
    supports = [set().union(*selection) for selection in product(*choices)]
    minimum = min(map(len, supports))
    winners = [support for support in supports if len(support) == minimum]
    require(minimum == 4 and winners == [{sink for sink, w in rows[representative].items() if w}],
            "unique minimum support")
    # Equivariance follows from equality and incidence; independently check
    # all adjacent transpositions, which generate S7.
    for i in range(6):
        permutation = list(labels)
        permutation[i], permutation[i+1] = permutation[i+1], permutation[i]
        for source in sources:
            for sink in sinks:
                require(rows[map_word(source, permutation)][map_word(sink, permutation)]
                        == rows[source][sink], "S7 equivariance")
    print("S7 orbit sizes", sizes, "minimum support", minimum, "support candidates", len(supports))
    first, second = representative
    weights = [rows[representative][sink] for sink in ((), (first, first), (second, second), representative)]
    require(weights == list(map(Fraction, ("1/29", "7/58", "7/58", "21/29"))), "unique weights")
    require(sum(Fraction(29, 21)*row[representative] for row in rows.values()) == 1,
            "one unit of source coupling per sink")
    print("edges", 21*minimum, "row weights", [str(w) for w in weights], "column sum", Fraction(21, 29))


def check_trace():
    copies = 29
    dimension = 19**copies
    highest_weight = 7**copies
    require(dimension == 12129821994589221844500501021364910179, "exact dimension")
    require(gcd(dimension, highest_weight) == 1, "reduced top multiplicity")
    occupancies = {}
    real_axis = Counter()
    for n_plus in range(copies+1):
        for n_omega in range(copies+1-n_plus):
            n_bar = copies-n_plus-n_omega
            multiplicity = comb(copies, n_plus)*comb(copies-n_plus, n_omega)
            multiplicity *= 7**n_plus*6**(n_omega+n_bar)
            occupancies[n_plus, n_omega, n_bar] = multiplicity
            real_axis[Fraction(3*n_plus-copies, 2)] += multiplicity
    require(len(occupancies) == 465 and len(real_axis) == 30, "occupation compression")
    require(sum(occupancies.values()) == sum(real_axis.values()) == dimension, "total multiplicity")
    require(max(real_axis) == 29 and real_axis[29] == highest_weight, "top eigenvalue and weight")
    for k in range(copies+1):
        require(real_axis[Fraction(3*k-copies, 2)] == comb(copies, k)*7**k*12**(copies-k),
                "binomial axis coefficients")
    print("ordinary trace minimum D", dimension, "top multiplicity", highest_weight)
    print("occupations", len(occupancies), "real axis terms", len(real_axis),
          "top probability reduced", Fraction(highest_weight, dimension))


if __name__ == "__main__":
    check_shell()
    check_transport()
    check_trace()
