"""First-derivative restrictions on the singular mass plane of the center-circle test."""

from collections import Counter
from itertools import combinations, product

import sympy as sp


def verify_derivatives():
    x, y, c, s, difference = sp.symbols("x y c s D", nonzero=True)
    masses = {sign: 4*c**3 + sign*difference/2 for sign in (-1, 1)}
    nodes = {0: (1, 0), 1: (c, s), -1: (c, -s)}
    g = y*(y**2-s**2)
    scale = difference*(4*c**2-1)/(4*s*c)
    # x=cos(t/2), y=sin(t/2). At +/-h use c^2+s^2=1.
    def vanishes(expr):
        numerator = sp.cancel(expr).as_numer_denom()[0]
        return sp.rem(numerator, s**2+c**2-1, s).expand() == 0

    u = (1+2*c**2)/(2*s**2)
    v = -difference/(8*s*c**2)
    simple = g*(1-2*u*y**2+2*v*x*y)/(-s**2/2)
    double = g**2*(x-v*y)
    for order, function in [(1, simple), (2, double)]:
        jets = {}
        for degree in range(order+2):
            for site, (cosine, sine) in nodes.items():
                jets[site, degree] = function.subs({x: cosine, y: sine})
            function = (x*sp.diff(function, y)-y*sp.diff(function, x))/2
        assert all(vanishes(jets[site, degree]) for site in nodes for degree in range(order))
        assert all(vanishes(jets[z, order]-masses[z]*jets[0, order]) for z in masses)
        residual = sum(jets[z, order+1]-masses[z]*jets[0, order+1] for z in masses)
        assert vanishes(residual-(order+1)*jets[0, order]*(4-order)*scale)
    print("simple and double vanishing give gradient sums 3C and 2C")


def verify_directions():
    directions = sp.Matrix([[2-5*int(i in pair) for i in range(4)]
                            for pair in combinations(range(5), 2)])
    assert all(directions[list(rows), :].rank() == 4 for rows in combinations(range(10), 5))
    readings = set()
    unit_readings = set()
    for rows in combinations(range(10), 4):
        basis = directions[list(rows), :]
        if basis.det() != 0:
            extend = directions * basis.inv()
            unit_readings.add(tuple(extend * sp.ones(4, 1)))
            for values in product((2, 3), repeat=4):
                readings.add(tuple(extend * sp.Matrix(values)))
    counts = Counter(sum(x in (2, 3) for x in reading) for reading in readings)
    assert {k: n for k, n in counts.items() if k >= 5} == {5: 180, 6: 150}
    print("distinct covectors attaining 2 or 3 on five or six lines: 180 and 150")
    selected = {reading for reading in unit_readings if reading.count(1) >= 5}
    expected = set()
    pairs = list(combinations(range(5), 2))
    # Centering a coordinate indicator does not affect evaluation on w.
    for size in (1, 2):
        for sites in combinations(range(5), size):
            values = [2*size-5*len(set(pair).intersection(sites)) for pair in pairs]
            level = next(n for n in set(values) if values.count(n) == 6)
            expected.add(tuple(sp.Rational(n, level) for n in values))
    assert len(selected) == 15 and selected == expected
    assert all(reading.count(1) == 6 for reading in selected)
    print("fifteen unit covectors with six readings: five singletons and ten pairs")


if __name__ == "__main__":
    verify_derivatives()
    verify_directions()
