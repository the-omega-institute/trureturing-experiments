#!/usr/bin/env python3
"""Directed enclosure of the split locking tower at the first actual zeta zero."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import prod

from flint import acb, acb_mat, arb, arb_mat, ctx


FAMILY_PIN = "c40e36226e4f2e0722976b8e8a91f5f5522f6d93"
DENSITY_PIN = "a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f"
RADIUS2 = 867
POLE = (17, 17, 17)
CLOCKS = (724, 804)
REGULATOR_GEV = 12208900000000000000
HEIGHT_TICKS = (15914285720325187, 15914285720325188)
HEIGHT_DENOMINATOR = 2**50
CHARGES = (-4, 1, 6)
COEFFICIENTS = ((0, 0), (0, 1))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(value):
    fraction = Fraction(value)
    return arb(fraction.numerator) / fraction.denominator


def enclosure(value, places=18):
    scale = 10**places
    scaled = value * scale
    lower = int(scaled.lower().floor().unique_fmpz())
    upper = int(scaled.upper().ceil().unique_fmpz())
    return [str(lower), str(upper), places]


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def first_zero():
    lo, hi = (arb(t) / HEIGHT_DENOMINATOR for t in HEIGHT_TICKS)

    def hardy_sign(t):
        theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
        hardy = (acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real
        require(hardy > 0 or hardy < 0, "Hardy endpoint sign")
        return 1 if hardy > 0 else -1

    signs = (hardy_sign(lo), hardy_sign(hi))
    counts = (lo.zeta_nzeros(), hi.zeta_nzeros())
    require(signs[0] == -signs[1] and counts == (0, 1), "first actual zero isolation")
    zero = acb.zeta_zero(1)
    require(zero.real == arb(1) / 2 and lo < zero.imag < hi, "refined FLINT enclosure")
    return zero.imag, {
        "ordinal": 1,
        "height_ticks": HEIGHT_TICKS,
        "height_denominator": HEIGHT_DENOMINATOR,
        "hardy_signs": signs,
        "full_strip_counts": [int(count.unique_fmpz()) for count in counts],
        "refined_height": enclosure(zero.imag, 45),
    }


def rotate(p):
    x, y, z = p
    return y, z, x


def reflect(p):
    x, y, z = p
    return y, x, z


def shell():
    classes = {(1, 5, 29): 0, (13, 13, 23): 1}
    points = sorted(
        (p for p in product(range(30), repeat=3) if dot(p, p) == RADIUS2),
        key=lambda p: (classes.get(tuple(sorted(p)), 2), p),
    )
    orbit_addresses = {}
    representatives = []
    for p in points:
        if p == POLE or p in orbit_addresses:
            continue
        orbit = (p, rotate(p), rotate(rotate(p)))
        require(len(set(orbit)) == 3 and rotate(orbit[-1]) == p, "cyclic orbit")
        orbit_addresses.update({x: len(representatives) for x in orbit})
        representatives.append(p)

    degrees = Counter()
    edges = {}
    clock_counts = Counter()
    common = orbit_addresses[(13, 13, 23)]
    for p, q in combinations(points, 2):
        chord = 2 * (RADIUS2 - dot(p, q))
        if chord > 804:
            continue
        sign = -1 if chord == 200 else 1
        real = sign * RADIUS2 * (RADIUS2 + dot(POLE, p) + dot(p, q) + dot(q, POLE))
        cross = [p[(i + 1) % 3] * q[(i + 2) % 3] - p[(i + 2) % 3] * q[(i + 1) % 3]
                 for i in range(3)]
        imag = -17 * sign * dot(POLE, cross)
        clock = int(chord in CLOCKS)
        edges[p, q] = real, imag, chord, clock
        edges[q, p] = real, -imag, chord, -clock
        degrees.update((p, q))
        if clock:
            a, b = orbit_addresses[p], orbit_addresses[q]
            require(a != b and common in (a, b), "every clock edge meets the common orbit")
            clock_counts[chord] += 1

    require(len(points) == 19 and len(edges) == 270 and degrees[POLE] == 18, "shell census")
    require(len(representatives) == 6 and clock_counts == {724: 6, 804: 6}, "clock edge census")
    for (p, q), (real, imag, chord, clock) in edges.items():
        require(edges[rotate(p), rotate(q)] == (real, imag, chord, clock), "rotation covariance")
        require(edges[reflect(p), reflect(q)] == (real, -imag, chord, clock), "reflection covariance")
    return [p for p in points if p != POLE], edges, degrees, representatives, common


def adjoint(matrix):
    return matrix.conjugate().transpose()


def charge_matrices(geometry, gamma, charge, transpose=False):
    sites, edges, degrees, representatives, _ = geometry
    at = {p: i for i, p in enumerate(sites)}
    angles = {d: (1 - arb(d) / (2 * RADIUS2)).acos() for d in (244, *CLOCKS)}
    clocks = {d: acb(0, gamma * (angles[d] - angles[244])).exp() for d in CLOCKS}
    h = acb_mat(18, 18)
    sqrt3 = arb(3).sqrt()
    for p in sites:
        h[at[p], at[p]] = degrees[p]
    for p, q in combinations(sites, 2):
        if (p, q) not in edges:
            continue
        real, imag, chord, clock = edges[p, q]
        berry = acb(real, sqrt3 * imag) / arb(real**2 + 3 * imag**2).sqrt()
        link = -((berry * clocks.get(chord, acb(1))**clock)**charge)
        h[at[p], at[q]] = link
        h[at[q], at[p]] = link.conjugate()
    if transpose:
        h = h.transpose()
    mirror = acb_mat([[h[at[reflect(p)], at[reflect(q)]].conjugate() for q in sites] for p in sites])
    omega = acb(-1, sqrt3) / 2
    basis = acb_mat(18, 6)
    for j, p in enumerate(representatives):
        for k in range(3):
            basis[at[p], j] = omega**(-k) / sqrt3
            p = rotate(p)
    return adjoint(basis) * h * basis, adjoint(basis) * mirror * basis


def powers(a, b):
    a2, b2 = a * a, b * b
    return a - b, a2 - b2, a2 * a - b2 * b


def real(value):
    require(value.imag.contains(0), "algebraically real readout")
    return value.real


def charge_certificate(geometry, gamma, charge):
    a, b = charge_matrices(geometry, gamma, charge)
    d1, d2, d3 = powers(a, b)
    common = geometry[-1]
    basis_pair = acb_mat([[int(i == common), d1[i, common]] for i in range(6)])
    exchange = acb_mat([[0, 1], [1, 0]])
    require((d1 - basis_pair * exchange * adjoint(basis_pair)).contains(acb_mat(6, 6)),
            "one-orbit rank-two factorization")
    ab = a * basis_pair
    aab = a * ab
    krylov = acb_mat([[block[i, j] for block in (basis_pair, ab, aab) for j in range(2)]
                      for i in range(6)])
    determinant = -(abs(krylov.det())**2)
    require(determinant < 0 and determinant.overlaps(real(d3.det())), "negative constant determinant")
    linear = real((d3 * d1).trace())
    quadratic = real((d1 * d1).trace()) / 2
    require(linear > 0 and quadratic > 0, "strict second moment coefficients")
    spectra = {}
    record = {
        "constant_det_D": enclosure(determinant, 24),
        "positive_mass_product_over_M_cubed": enclosure((-determinant).sqrt(), 24),
        "positive_second_moment_linear_over_M_squared": enclosure(linear),
        "positive_second_moment_quadratic_over_M_squared": enclosure(quadratic),
        "spectra": {},
    }
    for u, v in COEFFICIENTS:
        block = d3 + u * d2 + v * d1
        evals = sorted((real(z) for z in block.eig(algorithm="rump")), key=lambda x: float(x.mid()))
        require(len(evals) == 6 and all(l < r for l, r in zip(evals, evals[1:])), "isolated spectrum")
        require(evals[2] < 0 < evals[3], "inertia")
        require(all((lo + hi).contains(0) for lo, hi in zip(evals[:3], reversed(evals[3:]))),
                "antiunitary pairs")
        positive = evals[3:]
        require(prod(positive).overlaps((-determinant).sqrt())
                and determinant.overlaps(real(block.det())), "independent product checks")
        trace = real((block * block).trace()) / 2
        require(sum(x**2 for x in positive).overlaps(trace), "second moment spectral check")
        spectra[u, v] = positive
        record["spectra"][f"u={u},v={v}"] = {
            "positive_masses_over_M": [enclosure(x, 24) for x in positive],
            "positive_mass_squared_sum_over_M_squared": enclosure(trace),
        }
    return spectra, determinant, linear + quadratic, record


def locking_benchmark(gamma):
    # Pinned cubic chord return and the original equal-high-coupling one-loop formula.
    phase = 1 - 1 / (2 * (gamma**2 + arb(1) / 4))
    a, b, c = [(arb(12) / d)**3 for d in (32, 52, 56)]
    p2 = 1 + 2*b*b + 2*c*c
    block = arb_mat([[0, 0, 0, -4*b*b*c*c*(1-phase**2)],
                     [1, 0, 0, 4*b*c*phase], [0, 1, 0, p2], [0, 0, 1, 0]]) / 19
    identity = arb_mat([[int(i == j) for j in range(4)] for i in range(4)])
    ret = block * (identity - block*block*block).inv()
    epsilon = 3*sum(ret[i, i] for i in range(4)) + 6*(a/19)**4 / (1-(a/19)**6)
    # The quadratic scalar polynomial has constant term 12 (product of both roots).
    scalar_indices = [(2, (35, 9, 20)), (4, (5, 21, 14)), (6, (10, 42, 28)),
                      (10, (5, 3, 2)), (12, (10, 0, 4)), (12, (10, 6, 10))]
    scalar = [-sum(indices[i] * arb(mass).log() for mass, indices in scalar_indices) / 12
              for i in range(3)]
    pi = arb.pi()
    measurements = [4*pi/rational(g)**2 for g in (".467453", ".63811", "1.0583")]
    d = [2*pi*ai-si+arb(35-hi)/6 for ai, si, hi in zip(measurements, scalar, (0, 2, 3))]
    t0 = dot((5, 3, -8), d) / 67
    r0 = rational("15/16") * (d[0] - d[1] - rational("109/15") * t0)
    z = rational("134/7") * (r0/3 - epsilon.log())
    m = 1000 * (t0 - rational("63/67") * z).exp()
    g = 2*z.exp()/arb(2).sqrt()
    require(arb("7.59e14") < m < arb("7.63e14") and arb("1.236") < g < arb("1.242"),
            "published Q1 mass scale and couplings")
    return m, g, epsilon


def representation_weights():
    generators = ((-2, -2, -2, 3, 3), (0, 0, 0, 1, -1), (1, -1, 0, 0, 0))
    pairs = list(combinations(range(5), 2))
    by_charge = {q: [(a, b) for a, b in pairs if generators[0][a] + generators[0][b] == q]
                 for q in CHARGES}
    result = {}
    for q, rows in by_charge.items():
        indices = tuple(Fraction(sum((g[a] + g[b])**2 for a, b in rows), 2*dot(g, g))
                        for g in generators)
        result[q] = len(rows), indices
    require(result == {-4: (3, (Fraction(4, 5), 0, Fraction(1, 2))),
                       1: (6, (Fraction(1, 10), Fraction(3, 2), 1)),
                       6: (1, (Fraction(3, 5), 0, 0))}, "locking indices and dimensions")
    return result


def fixed_tower(g):
    # Entries are (count, signed a0, signed 6*a2/R, mass squared / M squared).
    rows = [(12, 2, -4, arb(0)), (45, -2, 1, arb(0)), (5, 1, 1, arb(0)), (6, 1, 1, arb(1))]
    rows += [(n, 1, 1, arb(mass)) for mass, n in
             ((2, 66), (4, 49), (5-arb(13).sqrt(), 24), (5+arb(13).sqrt(), 24),
              (6, 96), (10, 14), (12, 14), (48, 1))]
    rows += [(n, 3, -3, g*g*mass) for mass, n in
             ((4, 12), (2-arb(2).sqrt(), 12), (2+arb(2).sqrt(), 12), (1, 75))]
    return rows


def gravity(rows, m):
    q = arb(REGULATOR_GEV)
    weights0 = sum(n*g for n, g, _, _ in rows)
    weights_r = sum(n*a for n, _, a, _ in rows)
    require((weights0, weights_r) == (446, 23), "signed ultraviolet spectrum census")
    second = arb(0)
    s0 = arb(0)
    sr = arb(0)
    for n, g, a, squared in rows:
        second += n*g*squared
        x = squared*(m/q)**2
        e2, e3 = (arb(1), arb(1)/2) if x.is_zero() else (x.expint(2), x.expint(3))
        s0 += n*g*e3
        sr += arb(n*a)*e2/6
    rho = -s0/(32*arb.pi()**2)
    induced = sr/(2*arb.pi())
    return second, s0, sr, rho, induced


def main():
    ctx.prec = 256
    gamma, zero = first_zero()
    geometry = shell()
    m, g, epsilon = locking_benchmark(gamma)
    weights = representation_weights()
    spectra = {}
    determinant = {}
    expected_delta = arb(0)
    charges = {}
    for q in CHARGES:
        spectra[q], determinant[q], increment, charges[q] = charge_certificate(geometry, gamma, q)
        dim, indices = weights[q]
        expected_delta -= 4*dim*increment
        charges[q].update({"representation_dimension": dim, "dynkin_indices": [str(x) for x in indices]})
    require(arb("-0.000004074230") < determinant[1] < arb("-0.000004074226"),
            "c40 q=1 reference determinant")
    transposed_d3 = powers(*charge_matrices(geometry, gamma, 1, transpose=True))[2]
    other_det = real(transposed_d3.det())
    require(arb("-0.000001094595") < other_det < arb("-0.000001094594"),
            "a465 q=1 reference determinant with transposed transport")

    common_threshold = [-sum(arb(2)*rational(weights[q][1][i])*(-determinant[q]).log()/3
                             for q in CHARGES) for i in range(3)]
    means = {q: (-determinant[q]).root(6) for q in CHARGES}
    effective_ratio = means[-4] * (rational("23/67")*means[6].log()
                                     - rational("90/67")*means[1].log()).exp()
    require(effective_ratio < 1/epsilon, "spectral trial and original Q1 target are different")

    labels = ("signed_m2_over_M_squared", "S0", "SR", "rho_loop_over_Q_to_fourth",
              "induced_inverse_G_over_Q_squared")
    readings = {}
    smallest = {}
    for u, v in COEFFICIENTS:
        rows = fixed_tower(g)
        positive = {q: spectra[q][u, v] for q in CHARGES}
        rows += [(weights[q][0], -4, 2, lam**2) for q in CHARGES for lam in positive[q]]
        for i in range(3):
            direct = -sum(arb(4)*rational(weights[q][1][i])*lam.log()/3
                          for q in CHARGES for lam in positive[q])
            require(direct.overlaps(common_threshold[i]), "full three-component fermionic log threshold")
        lightest = min((m*lam for values in positive.values() for lam in values), key=lambda x: float(x.mid()))
        require(all(m*lam > 1000 for values in positive.values() for lam in values),
                "all bridge masses above the fixed low reference")
        readings[f"u={u},v={v}"] = gravity(rows, m)
        smallest[f"u={u},v={v}"] = enclosure(lightest, 8)

    before, after = readings.values()
    delta = [b-a for a, b in zip(before, after)]
    require(delta[0].overlaps(expected_delta) and delta[0] < 0, "signed m^2 shift")
    require(delta[1] > 0, "signed volume heat integral shift")
    require(delta[2] < 0, "induced Einstein coefficient shift")
    require(all(row[3] < 0 for row in readings.values()) and delta[3] < 0,
            "vacuum density and magnitude change at the specified regulator")
    report = {
        "precision_bits": ctx.prec,
        "family_pins": [FAMILY_PIN, DENSITY_PIN],
        "interval_encoding": "[lower_integer, upper_integer, decimal_places] (closed)",
        "zero": zero,
        "mass_unit_M_GeV": enclosure(m, 8),
        "equal_high_couplings": enclosure(g),
        "cutoff_Q_GeV": REGULATOR_GEV,
        "charges": charges,
        "q1_transposed_det_D3": enclosure(other_det, 24),
        "threshold_in_2pi_alpha_inverse_at_mu_M": [enclosure(x) for x in common_threshold],
        "effective_split_mass_ratio": enclosure(effective_ratio),
        "original_Q1_target_mass_ratio": enclosure(1/epsilon),
        "lightest_bridge_mass_GeV": smallest,
        "gravity": {key: dict(zip(labels, map(enclosure, row))) for key, row in readings.items()},
        "delta_v1_minus_v0": dict(zip(labels, map(enclosure, delta))),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
