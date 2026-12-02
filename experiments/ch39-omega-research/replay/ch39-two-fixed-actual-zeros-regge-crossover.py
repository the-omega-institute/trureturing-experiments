#!/usr/bin/env python3
"""Certify the two-angle Regge crossover for the fixed scalar zero modes."""

from collections import Counter
from fractions import Fraction
from itertools import combinations

from flint import acb, arb, ctx, fmpz_mat

M_KK_GEV = 2 * 10**16
M_STAR_GEV = 10**9

# Ordinal, nearest integer k, outer dyadic cuts, approximate height,
# published difference-clock enclosure, and first-clock stability margin.
# The approximation only locates a proposed narrow dyadic interval.
ZEROS = (
    (1665780304, 5336817, "602267490.9375", "602267490.953125",
     "602267490.94450792419074513", ("-9.33795355399e-8", "-9.33795355397e-8"), "0.0278"),
    (2852211511, 8877903, "1001884150.15625", "1001884150.1875",
     "1001884150.17014259946751592", ("9.34152325953e-8", "9.34152325955e-8"), "0.1608"),
)

# 6Y, weak dimension, color dimension, copies, body mass in GeV.
FIELDS = (
    (1, 2, 3, 10, M_STAR_GEV),
    (-4, 1, 3, 9, M_STAR_GEV),
    (2, 1, 3, 9, M_STAR_GEV),
    (-3, 2, 1, 15, M_STAR_GEV),
    (6, 1, 1, 9, M_STAR_GEV),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
LAYERS = tuple(
    (q**2, weak * color * copies, mass**2 // M_STAR_GEV**2)
    for q, weak, color, copies, mass in FIELDS
)
PROBES = {
    24: (
        ((0, 1, 2, 4, 6), (0, 1, 2, 5, 7)),
        ((0, 1, 2, 4, 7), (0, 1, 2, 5, 7)),
    ),
    28: (
        ((0, 1, 2, 4, 6), (0, 1, 2, 4, 7), (0, 1, 2, 7, 9)),
        ((0, 1, 2, 4, 7), (0, 1, 2, 4, 8), (0, 1, 2, 7, 8)),
    ),
}
HINGE_SIGNATURES = {24: {3: 33, 4: 21, 5: 3, 6: 7}, 28: {3: 37, 4: 24, 5: 9, 7: 4}}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(rational):
    return arb(rational.numerator) / rational.denominator


def hardy_sign(t):
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
    value = (acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real
    require(value > 0 or value < 0, f"Hardy sign at {t}")
    return 1 if value > 0 else -1


def angle_inputs():
    theta = [(1 - arb(j) / 1734).acos() for j in (244, 724, 804)]
    first = (theta[1] - theta[0]) / (2 * arb.pi())
    difference = (theta[2] - theta[1]) / (2 * arb.pi())
    inputs = []
    for ordinal, k, outer_lo, outer_hi, guess, d_bounds, stability in ZEROS:
        outer_lo, outer_hi = arb(outer_lo), arb(outer_hi)
        denominator = 2**60
        numerator = int(Fraction(guess) * denominator)
        lo = arb(numerator - 32) / denominator
        hi = arb(numerator + 33) / denominator
        require(all(t.is_exact() for t in (outer_lo, outer_hi, lo, hi)),
                f"exact dyadic cuts for {ordinal}")
        require(outer_lo < lo < hi < outer_hi, f"nested cuts for {ordinal}")
        for cut, expected in ((outer_lo, ordinal - 1), (outer_hi, ordinal)):
            count = cut.zeta_nzeros()
            require(count.is_exact() and count == expected, f"zero count at {cut}")
        signs = (hardy_sign(lo), hardy_sign(hi))
        require(signs[0] == -signs[1], f"Hardy sign change for {ordinal}")
        for _ in range(40):
            midpoint = (lo + hi) / 2
            require(midpoint.is_exact(), f"exact midpoint for {ordinal}")
            if hardy_sign(midpoint) == signs[0]:
                lo = midpoint
            else:
                hi = midpoint
        require(hi - lo < arb(2)**-93, f"refined height width for {ordinal}")
        height = lo.union(hi)
        phase = first * height
        lift = phase.floor().unique_fmpz()
        require(lift is not None, f"first-clock lift for {ordinal}")
        u = phase - int(lift)
        d = k - difference * height
        require(abs(d) < arb("9.35e-8"), f"nearest-integer second-clock lift for {ordinal}")
        require(arb(d_bounds[0]) < d < arb(d_bounds[1]), f"published angle box for {ordinal}")
        require(all(abs(u - wall) > arb(stability) for wall in (0, arb(1) / 2, 1)),
                f"stable first clock for {ordinal}")
        print(f"n={ordinal}: N=({ordinal - 1}, {ordinal}), Z signs={signs}, k={k}")
        print(f"  inner height cuts: ({numerator - 32}, {numerator + 33})/{denominator}")
        print(f"  u={u.str(25)}, d={d.str(25)} cycles")
        inputs.append(2 * (M_KK_GEV * d / M_STAR_GEV)**2)
    require(0 < inputs[0] < inputs[1], "strict order of squared angle inputs")
    return tuple(inputs)


def subdivide(cells, face, vertex):
    require(face in cells, f"1-to-5 move at {sorted(face)}")
    return (cells - {face}) | {(face - {corner}) | {vertex} for corner in face}


def mother_sphere():
    cells = set(map(frozenset, combinations(range(6), 5)))
    cells = subdivide(cells, frozenset(range(5)), 6)
    hinge = frozenset(range(4))
    incident = {cell for cell in cells if hinge <= cell}
    support = frozenset.union(*incident)
    require(len(incident) == 2 and len(support) == 6, "2-to-4 move support")
    require(not any(support - hinge <= cell for cell in cells), "2-to-4 move adds an edge")
    cells = (cells - incident) | {support - {corner} for corner in hinge}
    return subdivide(cells, min(cells, key=lambda cell: sorted(cell)), 7)


def characteristic(size, path):
    cells = mother_sphere()
    for vertex, face in enumerate(path, 8):
        cells = subdivide(cells, frozenset(face), vertex)
    require(len(cells) == size, f"{size}-cell sphere size")
    orders = Counter(hinge for cell in cells for hinge in combinations(sorted(cell), 3))
    require(Counter(orders.values()) == HINGE_SIGNATURES[size], f"{size}-cell hinge orders")
    cells = sorted(cells, key=lambda cell: sorted(cell))
    adjacency = [[int(len(a & b) == 4) for b in cells] for a in cells]
    require(all(sum(row) == 5 for row in adjacency), f"{size}-cell dual degree")
    return fmpz_mat([
        [weight - 5 * (i == j) for j, weight in enumerate(row)]
        for i, row in enumerate(adjacency)
    ]).charpoly()


def reduced_polynomials(size):
    left, right = (characteristic(size, path) for path in PROBES[size])
    common = left.gcd(right)
    p, r = left // common, right // common
    w = p * r.derivative() - p.derivative() * r
    expected = {24: (2, 22, 16, 37), 28: (5, 23, 17, 39)}[size]
    require((common.degree(), p.degree(), (p - r).degree(), w.degree()) == expected
            and p.degree() == r.degree(), f"{size}-cell polynomial degrees")
    require(all(c > 0 for poly in (p, r, p - r) for c in poly.coeffs()),
            f"{size}-cell positivity of p, r and p-r")
    require(all(c > 0 for c in w.coeffs()[1:]) and (w[0] > 0 if size == 28 else w[0] < 0),
            f"{size}-cell derivative polynomial signs")
    print(f"{size} cells: degrees gcd, p, p-r, W={expected}; negative W coefficients={int(w[0] < 0)}")
    return p, r, w


def evaluate(poly, x):
    value = arb(0)
    for coefficient in reversed(poly.coeffs()):
        value = value * x + int(coefficient)
    return value


def response(s, b, numerator, denominator, differentiate=False):
    """Compute the B-integrand of C/(s*(B2-B1)) or its s derivative."""
    result = arb(0)
    for q_squared, multiplicity, body_mass_squared in LAYERS:
        energy = body_mass_squared + q_squared * b
        x = s * energy
        value = evaluate(numerator, x) / evaluate(denominator, x)
        chain = energy if differentiate else 1
        result += multiplicity * q_squared * chain * value
    return result


def certify_cover(left, right, sign, integrand):
    pending = [(left, right)]
    certified = 0
    while pending:
        lo, hi = pending.pop()
        if sign * integrand(ball(lo).union(ball(hi))) > 0:
            certified += 1
            continue
        require(hi - lo > Fraction(1, 10**7), f"undecided interval [{lo}, {hi}]")
        mid = (lo + hi) / 2
        pending.extend(((lo, mid), (mid, hi)))
    return certified


def log_weight_difference(s, b1, b2, p, r):
    delta = p - r

    def log_weight(b):
        result = arb(0)
        for q_squared, multiplicity, body_mass_squared in LAYERS:
            x = s * (body_mass_squared + q_squared * b)
            result += multiplicity * (evaluate(delta, x) / evaluate(r, x)).log1p()
        return result

    return log_weight(b2) - log_weight(b1)


def main():
    ctx.prec, ctx.threads = 192, 1
    require(all(field[-1] in (0, M_STAR_GEV) for field in FIELDS), "two body-mass tiers")
    require(tuple(m for _, m, _ in LAYERS) == (60, 27, 27, 30, 9, 12, 3),
            "complex zero-mode multiplicities")
    print("zero momentum: 168 complex modes = 336 real modes")
    b1, b2 = angle_inputs()
    b_range = b1.union(b2)
    p, r, w = reduced_polynomials(24)
    p28, r28, _ = reduced_polynomials(28)
    denominator = p * r
    second = w * denominator.derivative() - w.derivative() * denominator

    def slope(s):
        return response(s, b_range, -w, denominator)

    def scale_derivative(s):
        return response(s, b_range, second, denominator**2, differentiate=True)

    low, high, tail = Fraction("0.001"), Fraction("0.0014"), Fraction("0.05")
    counts = (
        certify_cover(Fraction(0), low, 1, slope),
        certify_cover(low, high, -1, scale_derivative),
        certify_cover(high, tail, -1, slope),
    )
    require(evaluate(w, ball(tail) * b_range.lower()) > 0, "strict derivative sign on tail")
    print(f"24-cell positive, decreasing, negative interval cover sizes: {counts}")

    root_lo, root_hi = "0.00113870956536574045", "0.00113870956536574046"
    lo = ball(Fraction(root_lo))
    hi = ball(Fraction(root_hi))
    left_sign = log_weight_difference(lo, b1, b2, p, r)
    right_sign = log_weight_difference(hi, b1, b2, p, r)
    require(ball(low) < lo < hi < ball(high), "root bracket within the certified monotone window")
    require(left_sign > 0 > right_sign, "strict root bracket")
    root = lo.union(hi)
    inverse_spacing = M_STAR_GEV / root.sqrt()
    require(arb("29634221016.51512") < inverse_spacing < arb("29634221016.51514"),
            "certified inverse spacing")
    contrast = log_weight_difference(root, b1, b2, p28, r28)
    require(arb("-2.694609e-5") < contrast < arb("-2.694608e-5"),
            "28-cell distinction throughout the crossing bracket")
    print(f"24-cell root s lies in ({root_lo}, {root_hi})")
    print(f"  C24 at cuts: {left_sign.str(14)}, {right_sign.str(14)}")
    print(f"  a^-1/GeV={inverse_spacing.str(22)}; C28 at crossing={contrast.str(19)}")
    print("C24: one simple positive root (+,-); C28: strictly negative for every s>0")


if __name__ == "__main__":
    main()
