#!/usr/bin/env python3
"""Certify the quartic with gauge-generated portals and bounded heat weights."""

import argparse
from fractions import Fraction as F

from flint import arb, ctx


SM_B = (F(41, 10), F(-19, 6), F(-7))
SM_B2 = (
    (F(199, 50), F(27, 10), F(44, 5)),
    (F(9, 10), F(35, 6), F(12)),
    (F(11, 10), F(9, 2), F(-26)),
)
ADJOINT = (0, 2, 3)
TOP_GAUGE = (F(17, 10), F(3, 2), 2)
GAUGE_TOP = (F(17, 20), F(9, 4), 8)

# (6Y, weak dimension, color dimension, copies, body mass in GeV)
FIELDS = (
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9), (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
ANGLE = ("9.334e-8", "9.349e-8")
TOP = (".8573", ".8659")
LAMBDA = (".125", ".128")
STOP = "26.90320645"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def hull(lower, upper):
    return lower.lower().union(upper.upper())


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def group_terms(q, weak, color, copies, dirac=False):
    casimir = (F(q*q, 60), F(3, 4) if weak == 2 else 0,
               F(4, 3) if color == 3 else 0)
    index = (casimir[0] * weak * color, F(color, 2) if weak == 2 else 0,
             F(weak, 2) if color == 3 else 0)
    one, adjoint = (F(4, 3), F(20, 3)) if dirac else (F(1, 3), F(2, 3))
    return (
        tuple(copies * one * i for i in index),
        tuple(tuple(copies * i * (4 * c + (adjoint * ADJOINT[j] if j == k else 0))
                    for k, c in enumerate(casimir)) for j, i in enumerate(index)),
    )


def portal_terms(q, weak):
    """Coefficients of (a², ab, b²) in 3 Tr(M_H² M_S²)/(x y)."""
    hypercharge = F(q, 6)
    if weak == 1:
        return ((3 * F(1, 2) * 2 * hypercharge**2, 0, 0),)
    terms = []
    for isospin in (F(1, 2), F(-1, 2)):
        # The Higgs has T_3=-1/2. The off-diagonal trace counts both entries.
        terms.append((3 * F(1, 2) * 2 * hypercharge**2,
                      3 * 2 * F(-1, 2) * 2 * hypercharge * isospin,
                      3 * 3 * F(1, 2)**2))
    require(terms == [(3 * hypercharge**2, sign * 3 * hypercharge, F(9, 4))
                      for sign in (-1, 1)], "doublet gauge source")
    return tuple(terms)


def flat_tail(time):
    # Q[n] >= |n|_1; sum the four independent geometric series without n=0.
    x = (-time).exp()
    return 8 * x * (1 + x*x) / (1 - x)**4


def gauge_coefficients(one, two, pi):
    return (tuple(ball(x) / (2*pi) for x in one),
            tuple(tuple(ball(x) / (8*pi*pi) for x in row) for row in two))


def gauge_row_bound(sectors, weights, floor, row):
    return sum(w * (abs(one[row]) + sum(map(abs, two[row])) / floor)
               for (one, two), w in zip(sectors, weights, strict=True))


def quartic_bounds(cells, loop):
    pad = ball(".0003")
    coupling_caps = [[arb(0)] * weak for _, weak, _, _, _ in FIELDS]
    integrated = arb(0)
    max_source = arb(0)
    state = tuple(map(ball, LAMBDA))

    def advance(endpoint, step, linear, free):
        tube = endpoint + arb(0, pad)
        speed = (24/loop * tube + linear) * tube + free
        require(step * abs(speed) < pad, "quartic first-exit tube")
        return endpoint + step * speed

    for step, linear, free, portals in cells:
        source = arb(0)
        for (weight, copies_color, terms), caps in zip(
                portals, coupling_caps[:len(portals)], strict=True):
            for i, beta in enumerate(terms):
                caps[i] = (caps[i] + step * weight * beta).upper()
                source += copies_color * weight * caps[i]**2 / loop
        source = source.upper()
        max_source = max(max_source, source)
        integrated += step * source
        # Scalar comparison on the same gauge/top trajectory against 0 and source.
        lo = advance(state[0], step, linear, free).lower()
        hi = advance(state[1], step, linear, free + source).upper()
        state = lo, hi

    require(integrated < ball(".001373"), "integrated portal-source cap")
    require(state[0] > ball("-.0302") and state[1] < ball("-.010465"),
            "endpoint quartic bounds")
    print("integrated portal source <", integrated.upper().str(13))
    print("maximum portal beta source <", max_source.str(13))
    print("endpoint lambda between", state[0].str(13), "and", state[1].str(13))


def replay(high_steps):
    pi = arb.pi()
    loop = 16 * pi*pi
    require(sum(w * c * n for _, w, c, n, _ in FIELDS) == 168, "complex multiplicity")
    angles = tuple(map(ball, ANGLE))
    # Strict enclosures from the two published zeta ordinal certificates.
    for lo, hi in (("9.33795355397e-8", "9.33795355399e-8"),
                   ("9.34152325953e-8", "9.34152325955e-8")):
        require(angles[0] < ball(lo) < ball(hi) < angles[1], "actual angle in band")
    shift = 6 * arb(2).sqrt() * angles[1]
    require((1-shift)**2 > ball(".99") and shift < 1, "scalar lattice shift bound")
    require((ball(".12").sqrt()-shift)**2 > ball(".11999"), "shifted Dirac gap")
    # The public Gram/heat certificate supplies the unshifted gap and K(5) < 4.1.
    end = ball(STOP)
    require(482963273787050 < 1000*end.exp() < 482963273787051, "fixed scale")
    ratio2 = arb(2*10**13)**2
    heat_end = ratio2 * (-2*end).exp()
    scalar_tail = flat_tail(ball(".99") * heat_end)
    dirac_tail = ball("4.1") * (-ball(".11999") * (heat_end-5)).exp()
    require(heat_end > 1714 and scalar_tail < ball("4e-737")
            and dirac_tail < ball("3.3e-89"), "nonzero KK remainder")

    sm = gauge_coefficients(SM_B, SM_B2, pi)
    scalar = [gauge_coefficients(*group_terms(q, w, c, n), pi)
              for q, w, c, n, _ in FIELDS]
    dirac = [gauge_coefficients(*group_terms(q, w, c, 1, dirac=True), pi)
             for q, w, c, _, _ in FIELDS[:5]]
    sectors = [sm, *scalar]
    high_error = ball("1e-80")
    low_error = ball("1e-60")
    below_scalar = (-ratio2 * 2 * angles[0]**2).exp() + scalar_tail
    for i in range(3):
        require(gauge_row_bound([*scalar, *dirac], [scalar_tail]*7 + [dirac_tail]*5, 10, i)
                < high_error, "high gauge remainder")
        require(gauge_row_bound([*scalar, *dirac], [below_scalar]*7 + [dirac_tail]*5, 8, i)
                < low_error, "low gauge remainder")

    masses = [(arb(m)/1000)**2 + 2*ratio2*q*q*hull(*angles)**2
              for q, _, _, _, m in FIELDS]
    portal_coefficients = [
        tuple(tuple(ball(x) / loop for x in row) for row in portal_terms(q, w))
        for q, w, _, _, _ in FIELDS
    ]
    y_gauge = tuple(ball(c) / (32*pi**3) for c in TOP_GAUGE)
    g_yukawa = tuple(4*pi*ball(c) for c in GAUGE_TOP)
    initial = tuple(4*pi / ball(g)**2 for g in (".467453", ".63811", "1.0583"))
    initial = (*initial, 2*hull(*map(ball, TOP)).log())

    def integrate(start, stop, steps, above):
        h = stop / steps
        pads = (*([ball(".025")] * 3), ball(".001"))
        error = high_error if above else low_error
        floor = 10 if above else 8
        cells = []
        state = start
        for j in range(steps):
            tube = tuple(x + arb(0, p) for x, p in zip(state, pads, strict=True))
            require(min(x.lower() for x in tube[:3]) > floor and tube[3] < 0, "gauge/top tube")
            inv = tuple(1/x for x in tube[:3])
            y2 = tube[3].exp()
            if above:
                scale = (-2 * hull(j*h, (j+1)*h)).exp()
                ground = [(-scale * m).exp() for m in masses]
                weights = [arb(1), *ground]
                rates = [
                    -sum(w * (one[i] + dot(two[i], inv)) for w, (one, two)
                         in zip(weights, sectors, strict=True))
                    for i in range(3)
                ]
            else:
                rates = [-sm[0][i] - dot(sm[1][i], inv) for i in range(3)]
            speed = [v + c*y2 + arb(0, error) for v, c in zip(rates, y_gauge, strict=True)]
            speed.append((ball(F(9, 2))*y2 - dot(g_yukawa, inv)) / (8*pi*pi))
            require(all(abs(h*v) < p for v, p in zip(speed, pads, strict=True)),
                    f"gauge/top first-exit tube at grid index {j}")
            a, b = ball(F(3, 5))*4*pi*inv[0], 4*pi*inv[1]
            linear = (12*y2 - 9*b - 3*a) / loop
            free = (ball(F(3, 8))*(2*b*b + (a+b)**2) - 6*y2**2) / loop
            portals = []
            if above:
                powers = (a*a, a*b, b*b)
                for (_, _, color, n, _), w, coefficients in zip(
                        FIELDS, ground, portal_coefficients, strict=True):
                    cap = (w + scalar_tail).upper()
                    betas = tuple(dot(row, powers).upper() for row in coefficients)
                    require(cap > 0 and all(beta > 0 for beta in betas), "positive portal caps")
                    portals.append((cap, color*n, betas))
            cells.append((abs(h), linear, free, portals))
            state = tuple(x + h*v for x, v in zip(state, speed, strict=True))
        return cells

    low = integrate(initial, -(arb(1000)/ball("173.34")).log(), high_steps//16, False)
    high = integrate(initial, end, high_steps, True)
    print("grids", high_steps//16, high_steps, "heat parameter", heat_end.str(12))
    print("nonzero scalar and Dirac heat caps", scalar_tail.str(8), dirac_tail.str(8))
    quartic_bounds([*reversed(low), *high], loop)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, choices=(16384, 32768), default=16384,
                        help="number of equal high-scale time steps")
    args = parser.parse_args()
    ctx.prec = 128
    replay(args.steps)


if __name__ == "__main__":
    main()
