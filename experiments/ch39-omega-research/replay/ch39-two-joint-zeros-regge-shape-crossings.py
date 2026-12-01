"""Rebuild the 28-simplex Regge probe and certify its five light-spectrum comparisons."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import json
from math import lcm

from flint import acb, acb_mat, arb, arb_poly, ctx, fmpq, fmpz_mat, fmpz_poly


SOURCE_COMMIT = "05efcc1ac314b775c3d8934820d139cfbca8266a"
TARGETS = (99596, 4194321)
CUTS = {
    99596: (24, (1252427438599, 1252427438600), (1, -1)),
    4194321: (41, (4918464076523573853, 4918464076523573855), (-1, 1)),
}
CHARGES = (1, -4, 6, 2, -3)
MIRRORS = {724: (30, 1), 804: (69, 2)}
RADIUS_SQUARED = 867
LEVEL_DENOMINATOR = 2**72
HEAVY_TEST = 20000
PRECISION = 256
ENDPOINT_DENOMINATOR = 10**32
DERIVATIVE_DENOMINATOR = 10**24
# Candidate windows. Each reported sign and crossing is proved below.
ROOT_WINDOWS = {
    1: ((".0000055413153", ".0000055413155"), (".08782039369", ".08782039370")),
    -4: ((".24427702108", ".24427702110"),),
    6: ((".20234884569", ".20234884570"),),
    2: ((".28349641685", ".28349641686"),),
    -3: ((".0000055262805", ".0000055262807"), (".08864339481", ".08864339482")),
}
MOVES = (
    ((0, 1, 2, 4, 6), (0, 1, 2, 4, 7), (0, 1, 2, 7, 9)),
    ((0, 1, 2, 4, 7), (0, 1, 2, 4, 8), (0, 1, 2, 7, 8)),
)


def one_to_five(cells, facet, vertex):
    assert facet in cells and all(vertex not in c for c in cells)
    return (cells - {facet}) | {(facet - {v}) | {vertex} for v in facet}


def regge_polynomials():
    # Boundary of a 5-simplex, then the published 1→5, 2→4, 1→5 moves.
    cells = set(map(frozenset, combinations(range(6), 5)))
    cells = one_to_five(cells, frozenset(range(5)), 6)
    face = frozenset(range(4))
    incident = {c for c in cells if face <= c}
    vertices = frozenset.union(*incident)
    opposite = vertices - face
    assert len(incident) == len(opposite) == 2
    assert not any(opposite <= c for c in cells)
    cells = (cells - incident) | {vertices - {v} for v in face}
    mother = one_to_five(cells, min(cells, key=lambda c: sorted(c)), 7)
    assert len(mother) == 16

    polynomials = []
    for path in MOVES:
        cells = mother
        for vertex, facet in enumerate(path, 8):
            cells = one_to_five(cells, frozenset(facet), vertex)
        assert len(cells) == 28
        for dimension in (3, 4):
            incidences = Counter(face for c in cells
                                 for face in combinations(sorted(c), dimension))
            expected = {3: 37, 4: 24, 5: 9, 7: 4} if dimension == 3 else {2: 70}
            assert Counter(incidences.values()) == expected
        facets = sorted(cells, key=lambda c: sorted(c))
        minus_laplacian = [[-5 if i == j else int(len(a & b) == 4)
                            for j, b in enumerate(facets)] for i, a in enumerate(facets)]
        assert all(sum(row) == 0 for row in minus_laplacian)
        polynomials.append(fmpz_mat(minus_laplacian).charpoly())

    det_a, det_b = polynomials
    common = det_a.gcd(det_b)
    p, r = det_a // common, det_b // common
    assert p * common == det_a and r * common == det_b
    w = p * r.derivative() - p.derivative() * r
    assert [poly.degree() for poly in (common, p, r, p - r, w)] == [5, 23, 23, 17, 39]
    assert (p - r).leading_coefficient() == 36
    assert w[0] == 156752873476398465083661312 and w.leading_coefficient() == 216
    assert all(c > 0 for poly in (p, r, p - r, w) for c in poly.coeffs())
    return p, r, w, common


def outward_ticks(value, denominator):
    scaled = value * denominator
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def certified_height(n):
    power, ticks, signs = CUTS[n]
    ends = [arb(k) / 2**power for k in ticks]
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in ends]
    assert counts == [n - 1, n]
    for height, sign in zip(ends, signs, strict=True):
        theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
        hardy = acb(arb(1) / 2, height).zeta() * acb(0, theta).exp()
        assert hardy.imag.contains(0) and sign * hardy.real > 0
    zero = acb.zeta_zero(n)
    assert zero.real == arb(1) / 2 and ends[0] < zero.imag < ends[1]
    return zero.imag, {"cut_denominator": 2**power, "cut_ticks": ticks,
                       "strip_counts": counts, "hardy_Z_signs": signs,
                       "height_ticks_2^-100": outward_ticks(zero.imag, 2**100)}


@cache
def chord_angle(d):
    return (1 - arb(d) / (2 * RADIUS_SQUARED)).acos()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def native_arcs():
    # Integer shell and geometric transport from ch39-arc-relative-determinant.
    radius = RADIUS_SQUARED
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    sites = outer + inner
    sites += [z for z in product(range(30), repeat=3)
              if dot(z, z) == radius and z not in sites]
    assert len(sites) == 19
    pole = (17, 17, 17)
    rho = 104 * arb.pi()**2 / (100 * 460**2 * chord_angle(804))
    edges, weights = [], {}
    for i, j in combinations(range(len(sites)), 2):
        x, y = sites[i], sites[j]
        d = 2 * (radius - dot(x, y))
        if d > 804:
            continue
        det = sum(pole[k] * (x[(k+1) % 3] * y[(k+2) % 3]
                            - x[(k+2) % 3] * y[(k+1) % 3]) for k in range(3))
        z = acb(radius * (radius + dot(pole, x) + dot(x, y) + dot(y, pole)),
                -arb(radius).sqrt() * det)
        edges.append((i, j, d, z / abs(z) * (-1 if d == 200 else 1)))
        weights[d] = rho * chord_angle(d)
    assert len(edges) == 135
    potential = [20000 * (sum(z) - 35) * (sum(z) - 49)**2
                 - 6 - arb(2) * (sum(z) - 35) / 7 for z in sites]
    first_pole = arb.pi()**2 / weights[804]
    assert first_pole > HEAVY_TEST
    assert all(arb.pi()**2 / weight > first_pole for d, weight in weights.items() if d != 804)
    return edges, weights, potential, first_pole


def negative_inertia(matrix):
    # Unpivoted Hermitian LDL*: certified nonzero real pivots give a congruence.
    negatives = 0
    for k in range(matrix.nrows()):
        entry = matrix[k, k]
        assert entry.imag.contains(0)
        pivot = entry.real
        assert pivot > 0 or pivot < 0, f"unresolved pivot {k}"
        negatives += int(pivot < 0)
        col = [matrix[i, k] for i in range(k + 1, matrix.nrows())]
        for i, entry in enumerate(col, k + 1):
            multiplier = entry / pivot
            for j in range(k + 1, i + 1):
                matrix[i, j] -= multiplier * col[j - k - 1].conjugate()
    return negatives


def light_levels(arcs, height, charge):
    edges, weights, potential, _ = arcs
    clock = {d: acb(0, (chord_angle(d) - chord_angle(244)) * height).exp()**2
             for d in MIRRORS}
    mirror = {d: (acb(a, arb(3).sqrt() * b) / arb(a*a + 3*b*b).sqrt())**charge
              for d, (a, b) in MIRRORS.items()}
    assert all(0 < value.real < 1 for value in mirror.values())
    links = [(phase * clock.get(d, 1))**charge * (mirror[d].real if d in mirror else 1)
             for _, _, d, phase in edges]

    def count(tick, denominator=LEVEL_DENOMINATOR):
        energy = arb(tick) / denominator
        factors = {}
        for d, weight in weights.items():
            if energy == 0:
                factors[d] = arb(1), arb(1)
            else:
                angle = (energy * weight).sqrt()
                assert 0 < angle < arb.pi()
                off = angle / angle.sin()
                factors[d] = off * angle.cos(), off
        pencil = acb_mat(len(potential), len(potential))
        for i, v in enumerate(potential):
            pencil[i, i] = v - energy
        for (i, j, d, _), link in zip(edges, links, strict=True):
            on, off = factors[d]
            pencil[i, i] += on
            pencil[j, j] += on
            pencil[j, i] = (-off * link).conjugate()
        return negative_inertia(pencil)

    assert count(0) == 0 and count(16, 1) == count(HEAVY_TEST, 1) == 9
    levels = []
    for rank in range(9):
        lo, hi = 0, 16 * LEVEL_DENOMINATOR
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if count(mid) <= rank:
                lo = mid
            else:
                hi = mid
        assert count(lo) == rank and count(hi) == rank + 1
        assert lo > (levels[-1][1] if levels else 0)
        levels.append((lo, hi))
    return levels


def polynomial_coefficients(poly):
    return list(map(int, poly.coeffs()))


def spectral_inputs():
    arcs = native_arcs()
    records = {}
    for n in TARGETS:
        height, record = certified_height(n)
        record["levels"] = {q: light_levels(arcs, height, q) for q in CHARGES}
        records[n] = record
    return records, outward_ticks(arcs[-1], 10**9)


def difference_polynomial(p, r, first, second):
    # Variable y = s / LEVEL_DENOMINATOR. The supplied levels are integer ticks.
    left, right = fmpz_poly([1]), fmpz_poly([1])
    for a, b in zip(first, second, strict=True):
        x_a, x_b = fmpz_poly([0, a]), fmpz_poly([0, b])
        left *= p(x_a) * r(x_b)
        right *= r(x_a) * p(x_b)
    difference = left - right
    assert difference[0] == 0
    assert difference.degree() == 2 * len(first) * p.degree() - 6
    return difference.right_shift(1)


def sign_polynomials(p, r, first, second):
    lower = difference_polynomial(p, r, [hi for _, hi in first], [lo for lo, _ in second])
    upper = difference_polynomial(p, r, [lo for lo, _ in first], [hi for _, hi in second])
    return lower, upper


def integer_polynomial_on_interval(poly, lower, upper):
    """Homogenize after mapping t > 0 to the open scale interval."""
    left = lower / LEVEL_DENOMINATOR
    right = upper / LEVEL_DENOMINATOR if upper is not None else None
    denominator = left.denominator if right is None else lcm(left.denominator, right.denominator)
    a = left.numerator * (denominator // left.denominator)
    degree = poly.degree()
    scaled = fmpz_poly([c * denominator**(degree - i) for i, c in enumerate(poly.coeffs())])
    shifted = scaled(fmpz_poly([a, 1]))
    # For an unbounded interval the map is y = (a+t)/denominator.
    if right is None:
        return shifted

    b = right.numerator * (denominator // right.denominator)
    assert a < b
    # For a finite interval y = (a+b*t)/(denominator*(1+t)).
    reversed_scaled = fmpz_poly([shifted[i] * (b-a)**i for i in range(degree, -1, -1)])
    shifted_reverse = reversed_scaled(fmpz_poly([1, 1]))
    return fmpz_poly([shifted_reverse[i] for i in range(degree, -1, -1)])


def rational_ball(value):
    return arb(fmpq(value.numerator, value.denominator))


def level_ball(pair):
    lo, hi = (arb(v) / LEVEL_DENOMINATOR for v in pair)
    return lo.union(hi)


def derivative_interval(polys, lo, hi, first, second):
    denominator, w, curvature_numerator = polys
    midpoint = rational_ball((lo + hi) / 2)
    window = rational_ball(lo).union(rational_ball(hi))

    def per_mode(energy):
        x, center = window * energy, midpoint * energy
        slope = -energy * w(center) / denominator(center)
        curvature = energy**2 * curvature_numerator(x) / denominator(x)**2
        return slope, curvature

    slope, curvature = arb(0), arb(0)
    for a, b in zip(first, second, strict=True):
        slope_a, curvature_a = per_mode(a)
        slope_b, curvature_b = per_mode(b)
        slope += slope_a - slope_b
        curvature += curvature_a - curvature_b
    # Keep the shared scale displacement outside the sum of curvatures.
    half_width = rational_ball((hi - lo) / 2)
    return slope + (-half_width).union(half_width) * curvature


def log_ratio_difference(polys, scale, first, second):
    r, difference = polys

    def per_mode(energy):
        x = scale * energy
        return (difference(x) / r(x)).log1p() / 2

    return sum(per_mode(a) - per_mode(b) for a, b in zip(first, second, strict=True))


def classify_charge(p, r, w, first, second, windows):
    bounds = sign_polynomials(p, r, first, second)
    signs = (1, -1, 1) if len(windows) == 2 else (-1, 1)
    assert len(signs) == len(windows) + 1
    endpoints = ("0", *(value for pair in windows for value in pair), None)
    rational_endpoints = [Fraction(s) for s in endpoints[:-1]]
    assert all(a < b for a, b in zip(rational_endpoints, rational_endpoints[1:]))
    rational_endpoints.append(None)
    exclusions = []
    for i, sign in enumerate(signs):
        left, right = rational_endpoints[2*i:2*i+2]
        coefficient_counts = []
        for poly in bounds:
            transformed = integer_polynomial_on_interval(poly, left, right)
            assert transformed.degree() == poly.degree()
            assert all(sign * c > 0 for c in transformed.coeffs())
            coefficient_counts.append(transformed.length())
        exclusions.append({
            "s_limits": endpoints[2*i:2*i+2],
            "sign": sign,
            "strict_coefficients_each_of_lower_and_upper": coefficient_counts,
            "descartes_variations": [0, 0],
        })

    a, b = [[level_ball(pair) for pair in row] for row in (first, second)]
    p_ball, r_ball, w_ball = map(arb_poly, (p, r, w))
    denominator = 2 * p_ball * r_ball
    curvature = w_ball * denominator.derivative() - w_ball.derivative() * denominator
    roots = []
    for i, ends in enumerate(windows):
        lo, hi = map(Fraction, ends)
        slope = derivative_interval((denominator, w_ball, curvature), lo, hi, a, b)
        derivative_ticks = outward_ticks(slope, DERIVATIVE_DENOMINATOR)
        assert all(signs[i+1] * tick > 0 for tick in derivative_ticks)
        endpoint_ticks = []
        for s, sign in zip((lo, hi), signs[i:i+2], strict=True):
            value = log_ratio_difference((r_ball, p_ball - r_ball), rational_ball(s), a, b)
            ticks = outward_ticks(value, ENDPOINT_DENOMINATOR)
            assert all(sign * tick > 0 for tick in ticks)
            endpoint_ticks.append(ticks)
        roots.append({"s_open_interval": ends, "endpoint_difference_ticks": endpoint_ticks,
                      "derivative_ticks_on_closed_window": derivative_ticks})
    return {"positive_root_count": len(roots), "roots": roots, "exclusions": exclusions}


def replay():
    ctx.prec, ctx.threads = PRECISION, 1
    p, r, w, common = regge_polynomials()
    spectra, first_pole = spectral_inputs()
    by_charge = {}
    for q in CHARGES:
        first, second = [spectra[n]["levels"][q] for n in TARGETS]
        by_charge[q] = classify_charge(p, r, w, first, second, ROOT_WINDOWS[q])

    minus_four, six = (tuple(map(Fraction, ROOT_WINDOWS[q][0])) for q in (-4, 6))
    assert six[1] < minus_four[0]
    all_windows = sorted(tuple(map(Fraction, root["s_open_interval"]))
                         for report in by_charge.values() for root in report["roots"])
    assert all(left[1] < right[0] for left, right in zip(all_windows, all_windows[1:]))
    return {
        "format": "ch39-two-joint-zeros-regge-shape-crossings/v1",
        "published_inputs": SOURCE_COMMIT,
        "arb_precision_bits": PRECISION,
        "target_order_for_difference": TARGETS,
        "reference_index_canceled": 35,
        "identical_target_copies": 12,
        "charge_order": CHARGES,
        "probe_modes_per_charge_per_target_copy": 9,
        "mass_log_offset_divisor": 32,
        "level_tick_denominator": LEVEL_DENOMINATOR,
        "endpoint_difference_tick_denominator": ENDPOINT_DENOMINATOR,
        "derivative_tick_denominator": DERIVATIVE_DENOMINATOR,
        "rank_count_at_0_16_20000_for_every_row": [0, 9, 9],
        "first_dirichlet_pole_ticks_1e9": first_pole,
        "zeros_and_spectra": spectra,
        "hinge_order_histogram_per_sphere": {3: 37, 4: 24, 5: 9, 7: 4},
        "geometry_polynomials_ascending": {
            name: polynomial_coefficients(poly)
            for name, poly in (("p", p), ("r", r), ("W", w), ("common_factor", common))
        },
        "charges": by_charge,
        "all_root_windows_pairwise_disjoint": True,
        "common_positive_s_witness_charges": [-4, 6],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    print(json.dumps(replay(), sort_keys=True, separators=(",", ":"), allow_nan=False))
