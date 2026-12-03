#!/usr/bin/env python3
"""Directed replay of the 49-point cubic selector and its actual-zero spectra."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json

from flint import acb, acb_mat, arb, ctx


RADIUS_SQUARED = 867
POLE = (17, 17, 17)
CLOCKS = (724, 804)
MULTIPLETS = ((1, 6), (-4, 3), (6, 1))
GRID_ORDER = 7
PRECISION = 224
COEFFICIENT_PLACES = 25
SPECTRAL_PLACES = 9
HEIGHT_CELLS = (
    (1, 50, 15914285720325187, 15914285720325188),
    (2852211511, 52, 4512085085374660267600152, 4512085085374660267600153),
    (766838725799, 52, 934484258580389246494100978, 934484258580389246494100979),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    return arb(value.numerator) / value.denominator


def enclosed(value, places):
    scaled = value * 10**places
    return [str(scaled.lower().floor().unique_fmpz()),
            str(scaled.upper().ceil().unique_fmpz())]


def real_sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    raise ArithmeticError("Interval does not certify a sign")


def rotate(x):
    return x[1], x[2], x[0]


def reflect(x):
    return x[1], x[0], x[2]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def site_order(x):
    first_classes = {(1, 5, 29): 0, (13, 13, 23): 1}
    return first_classes.get(tuple(sorted(x)), 2), x


def shell():
    sites = sorted((x for x in product(range(30), repeat=3)
                    if dot(x, x) == RADIUS_SQUARED), key=site_order)
    live = [x for x in sites if x != POLE]
    by_representative = [
        (x, rotate(x), rotate(rotate(x))) for x in live
        if x == min(x, rotate(x), rotate(rotate(x)))
    ]
    degrees = dict.fromkeys(sites, 0)
    transport = {}
    for start, end in combinations(sites, 2):
        chord = sum((x-y)**2 for x, y in zip(start, end))
        if chord > 804:
            continue
        degrees[start] += 1
        degrees[end] += 1
        triple = sum(start[i]*end[(i+1) % 3] - start[(i+1) % 3]*end[i]
                     for i in range(3))
        real = RADIUS_SQUARED*(RADIUS_SQUARED + dot(POLE, start)
                              + dot(start, end) + dot(end, POLE))
        imag = -17**2 * triple
        if chord == 200:
            real, imag = -real, -imag
        clocks = tuple(int(chord == d) for d in CLOCKS)
        # Matrix rows are destinations, columns are sources.
        transport[end, start] = real, imag, *clocks
        transport[start, end] = real, -imag, *(-k for k in clocks)
    require((len(sites), len(live), len(by_representative), len(transport))
            == (19, 18, 6, 270), "Shell, grounding, orbit and edge counts")
    require(degrees[POLE] == 18, "Grounded pole must have eighteen spokes")
    orbit_number = {x: i for i, orbit in enumerate(by_representative) for x in orbit}
    clock_counts = Counter()
    for (x, y), (a, b, k, l) in transport.items():
        require(transport[rotate(x), rotate(y)] == (a, b, k, l),
                "Rotation covariance")
        require(transport[reflect(x), reflect(y)] == (a, -b, k, l),
                "Mirror covariance")
        if k > 0 or l > 0:
            clock_counts[orbit_number[y], orbit_number[x], k, l] += 1
    expected = {(outer, 2, k, l): 3 for outer, (k, l)
                in product((0, 1), ((1, 0), (0, 1)))}
    require(clock_counts == expected, "Both clocks are supported on the two arms of the orbit star")
    return by_representative, degrees, transport


def orbit_terms(geometry, charge):
    orbits, degrees, transport = geometry
    root3 = arb(3).sqrt()
    omega = acb(-arb(1)/2, root3/2)
    character = (acb(1), omega.conjugate(), omega)
    terms = {}
    for i, j in product(range(6), repeat=2):
        x = orbits[i][0]
        if i == j:
            terms[i, j, 0, 0] = acb(degrees[x])
        for k, y in enumerate(orbits[j]):
            if (x, y) not in transport:
                continue
            a, b, m, n = transport[x, y]
            berry = acb(a, root3*b)/arb(a*a + 3*b*b).sqrt()
            if charge < 0:
                berry = berry.conjugate()
            key = (i, j, m, n)
            terms[key] = terms.get(key, acb(0)) - character[k]*berry**abs(charge)
    return terms


def matrices(terms, z, w):
    # z and w already include the charge. T conjugates just these clocks.
    a, b = acb_mat(6, 6), acb_mat(6, 6)
    z_power = {-1: z.conjugate(), 0: acb(1), 1: z}
    w_power = {-1: w.conjugate(), 0: acb(1), 1: w}
    for (i, j, m, n), coefficient in terms.items():
        clock = z_power[m]*w_power[n]
        a[i, j] += coefficient*clock
        b[i, j] += coefficient*clock.conjugate()
    return a, b


def root_of_unity():
    # cos(2*pi/7) is the unique positive root of this cubic.
    def polynomial(x):
        return ((8*x+4)*x-4)*x-1

    lower, upper = Fraction(62, 100), Fraction(63, 100)
    require(polynomial(lower) < 0 < polynomial(upper), "Cyclotomic bracket")
    for _ in range(PRECISION + 8):
        middle = (lower+upper)/2
        if polynomial(middle) < 0:
            lower = middle
        else:
            upper = middle
    cosine = rational(lower).union(rational(upper))
    return acb(cosine, (1-cosine**2).sqrt())


def differences(terms, z, w):
    a, b = matrices(terms, z, w)
    return (a*a*a - b*b*b, a*a - b*b, a-b)


def inner(a, b):
    return sum((x.conjugate()*y).real for x, y in zip(a.entries(), b.entries()))


def selector(operators):
    root = root_of_unity()
    roots = [root**k for k in range(GRID_ORDER)]
    products = {(i, j): arb(0) for i in range(3) for j in range(i, 3)}
    for charge, dimension in MULTIPLETS:
        for z, w in product(roots, repeat=2):
            ds = differences(operators[charge], z, w)
            for i, j in products:
                products[i, j] += dimension*inner(ds[i], ds[j])
    moments = {key: value / GRID_ORDER**2 for key, value in products.items()}
    c, p, r = (moments[0, j] for j in range(3))
    a, b, d = moments[1, 1], moments[1, 2], moments[2, 2]
    determinant = a*d-b*b
    require(a > 1 and (a-1)*(d-1)-b*b > 0, "Gram matrix strictly above identity")
    u = (b*r-d*p)/determinant
    v = (b*p-a*r)/determinant
    gram_min = (a + d - ((a-d)**2+4*b*b).sqrt())/2
    residual = c + p*u + r*v
    require(0 < residual and residual < c, "Strict positive residual below the monomial")
    out = {
        "moment_order": ["D3", "D2", "D1"],
        "upper_triangle_row_order": ["33", "32", "31", "22", "21", "11"],
        "upper_triangle_ticks": [enclosed(x, COEFFICIENT_PLACES)
                                 for x in (c, p, r, a, b, d)],
        "gram_determinant_ticks": enclosed(determinant, COEFFICIENT_PLACES),
        "gram_least_eigenvalue_ticks": enclosed(gram_min, COEFFICIENT_PLACES),
        "u_ticks": enclosed(u, COEFFICIENT_PLACES),
        "v_ticks": enclosed(v, COEFFICIENT_PLACES),
        "minimum_ticks": enclosed(residual, COEFFICIENT_PLACES),
        "minimum_over_monomial_ticks": enclosed(residual/c, COEFFICIENT_PLACES),
    }
    return out, u, v


def hardy_sign(t):
    theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    value = acb(0, theta).exp()*acb(arb(1)/2, t).zeta()
    return real_sign(value.real)


def actual_zero(ordinal, bits, left, right):
    lo, hi = arb(left)/2**bits, arb(right)/2**bits
    require(lo.is_exact() and hi.is_exact() and lo < hi, "Exact dyadic endpoints")
    signs = [hardy_sign(lo), hardy_sign(hi)]
    counts = [t.zeta_nzeros() for t in (lo, hi)]
    require(signs[0] != signs[1] and counts == [ordinal-1, ordinal],
            f"Hardy signs and full-strip counts for ordinal {ordinal}")
    return lo.union(hi), {
        "ordinal": ordinal,
        "height_denominator_power_of_two": bits,
        "height_ticks": [str(left), str(right)],
        "hardy_signs": signs,
        "full_strip_counts": [int(x.unique_fmpz()) for x in counts],
    }


def positive_spectrum(matrix):
    # Approximate eigenvalues choose the centers. Only determinant signs certify them.
    seeds = sorted(matrix.eig(algorithm="approx"), key=lambda seed: seed.real.mid())
    eye = acb_mat([[int(i == j) for j in range(6)] for i in range(6)])
    unit = 10**SPECTRAL_PLACES
    last = 0
    rows = []
    intervals = []
    for i, seed in enumerate(seeds[3:]):
        center = int((seed.real.mid()*unit+arb(1)/2).floor().unique_fmpz())
        left, right = center-4, center+4
        require(last < left, "Three disjoint positive eigenvalue brackets")
        last = right
        lo, hi = arb(left)/unit, arb(right)/unit
        determinants = [(eye*t-matrix).det() for t in (lo, hi)]
        require(all(x.imag.contains(0) for x in determinants), "Hermitian determinant")
        signs = [real_sign(x.real) for x in determinants]
        expected = 1 if i % 2 == 0 else -1
        require(signs == [-expected, expected], "Alternating characteristic signs")
        intervals.append(lo.union(hi))
        rows.append({"ticks": [str(left), str(right)], "signs": signs})
    small, middle, large = intervals
    summary = {
        "positive_eigenvalue_brackets": rows,
        "ratios_to_largest_ticks": [enclosed(x/large, SPECTRAL_PLACES)
                                   for x in (small, middle)],
    }
    return summary, (small*middle*large)**(arb(1)/3)


def actual_outputs(operators, u, v):
    angles = [(1 - arb(d)/(2*RADIUS_SQUARED)).acos() for d in (244, *CLOCKS)]
    frequencies = [angle-angles[0] for angle in angles[1:]]
    records = []
    for ordinal, bits, left, right in HEIGHT_CELLS:
        height, record = actual_zero(ordinal, bits, left, right)
        record["charged_spectra"] = []
        geometric_means = {"monomial": {}, "selected": {}}
        for charge, dimension in MULTIPLETS:
            z, w = (acb(0, charge*height*f).exp() for f in frequencies)
            cubic, square, linear = differences(operators[charge], z, w)
            selected = cubic + u*square + v*linear
            row = {"charge": charge, "Dirac_dimension": dimension}
            for name, matrix in (("monomial", cubic), ("selected", selected)):
                row[name], geometric_means[name][charge] = positive_spectrum(matrix)
            record["charged_spectra"].append(row)
        # The branch projection uses the geometric mean per gauge component.
        ratios = {}
        for name, masses in geometric_means.items():
            ratios[name] = (masses[-4]/masses[1])*(masses[6]/masses[1])**(arb(23)/67)
        require(ratios["monomial"].overlaps(ratios["selected"]),
                "Common determinant prediction for the two cubic prescriptions")
        effective_ratio = ratios["monomial"].intersection(ratios["selected"])
        require(effective_ratio > 0 and effective_ratio < 21691,
                "Strict range well below the branch's one-loop target")
        record["common_effective_heavy_ratio_ticks"] = enclosed(effective_ratio, SPECTRAL_PLACES)
        records.append(record)
    return records


def main():
    ctx.prec = PRECISION
    geometry = shell()
    operators = {q: orbit_terms(geometry, q) for q, _ in MULTIPLETS}
    certificate, u, v = selector(operators)
    print(json.dumps({
        "precision_bits": PRECISION,
        "grid_order_per_charge_scaled_angle": GRID_ORDER,
        "points_per_multiplet": GRID_ORDER**2,
        "coefficient_decimal_places": COEFFICIENT_PLACES,
        "spectral_decimal_places": SPECTRAL_PLACES,
        "orbit_representatives": [orbit[0] for orbit in geometry[0]],
        "selector": certificate,
        "actual_zeros": actual_outputs(operators, u, v),
    }, indent=2))


if __name__ == "__main__":
    main()
