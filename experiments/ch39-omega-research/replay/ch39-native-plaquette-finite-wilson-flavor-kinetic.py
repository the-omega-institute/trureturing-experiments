"""用整数和有理数重放原生方格 Wilson 味动能证书。"""

import hashlib
import json
import runpy
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path


BASE = "230bdac434e472ee53883b3248662a42b920140e"
CERTIFICATES = {
    "ch39-native-three-flavor-flux-orbits-kinetic-gap.py":
        "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f",
    "ch39-native-five-link-coupled-seven-weight-obstruction.py":
        "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
}
L = 13
N = L * L
PAIRS4 = tuple(combinations(range(4), 2))
FACES = tuple(combinations(range(5), 2))
STEPS = tuple(tuple(int(i == j) for j in range(4)) for i in range(4)) + ((-1,) * 4,)
REPRESENTATIVE_EXPONENTS = (
    (1, 0, -1), (0, 1, -1), (0, -1, 1), (-1, 0, 1),
    (0, 1, -1), (0, -1, 1), (1, 0, -1), (0, 3, -3),
    (0, -1, 1), (0, 1, -1),
)


def load_certificates():
    for filename, expected in CERTIFICATES.items():
        path = Path(__file__).with_name(filename)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"{filename} does not match {BASE}.")
    return runpy.run_path(str(Path(__file__).with_name("ch39-native-three-flavor-flux-orbits-kinetic-gap.py")))


def evaluate_face(form, left, right):
    return sum(coefficient * (left[i] * right[j] - left[j] * right[i])
               for (i, j), coefficient in zip(PAIRS4, form))


def cyclic_polynomial(terms):
    coefficients = [0] * N
    for power, coefficient in terms:
        coefficients[power % N] += coefficient
    return tuple(coefficients)


def reduced_at_root(coefficients):
    # Φ_169(t) = 1 + t^13 + ... + t^156.
    return tuple(coefficients[k] - coefficients[N - L + k % L] for k in range(N - L))


FILTER_NUMERATOR = tuple((power, N - abs(power)) for power in range(1 - N, N))


@lru_cache(maxsize=None)
def filter_value(exponent):
    amplitude = cyclic_polynomial((k * exponent, 1) for k in range(N))
    assert reduced_at_root(amplitude) == (N * int(exponent == 0),) + (0,) * (N - L - 1)
    numerator = cyclic_polynomial((k * exponent, coefficient)
                                  for k, coefficient in FILTER_NUMERATOR)
    assert reduced_at_root(numerator) == (N * N * int(exponent == 0),) + (0,) * (N - L - 1)
    return int(exponent == 0)


@lru_cache(maxsize=None)
def filter_tangent(left, right):
    # N² times the coefficient of Y_ij in δ(D*D)_ij for δW=YW.
    terms = []
    for power, coefficient in FILTER_NUMERATOR:
        if power > 0:
            terms.extend((r * left + (power - r) * right, coefficient) for r in range(power))
        elif power < 0:
            terms.extend((-r * left + (power + r) * right, -coefficient)
                         for r in range(1, 1 - power))
    tangent = cyclic_polynomial(terms)
    reduced = reduced_at_root(tangent)
    if left == right:
        assert not any(reduced)
    else:
        # Divided differences, including a genuinely nonzero off-diagonal response.
        expected = N * N * (filter_value(left) - filter_value(right))
        difference = cyclic_polynomial(
            [(power + left, coefficient) for power, coefficient in enumerate(tangent)]
            + [(power + right, -coefficient) for power, coefficient in enumerate(tangent)]
            + [(right, -expected)]
        )
        assert not any(reduced_at_root(difference))
        assert any(reduced) == bool(expected)
    return any(reduced)


def check_native_links(forms, phases):
    # Link phases in units of 1/(4 L²) turns, with torus transition multipliers.
    quarter_phases = tuple(tuple(int(4 * entry) for entry in phase) for phase in phases)
    assert all(tuple(Fraction(value, 4) for value in integers) == phase
               for integers, phase in zip(quarter_phases, phases))
    edge_data = []
    for step in STEPS:
        shifts = []
        for form, phase in zip(forms, quarter_phases):
            position = [0] * 4
            for (i, j), value in zip(PAIRS4, form):
                position[i] += 4 * value * step[j]
            offset = sum(a * b for a, b in zip(position, step)) // 2
            offset += L * sum(a * b for a, b in zip(phase, step))
            shifts.append((position, offset))
        edge_data.append(shifts)

    sites = tuple(product(range(L), repeat=4))
    links = {}
    for site in sites:
        edges = []
        for step, shifts in zip(STEPS, edge_data):
            wrap, end = zip(*(divmod(x + d, L) for x, d in zip(site, step)))
            transition = tuple(4 * L * wrap[i] * end[j] for i, j in PAIRS4)
            phase = tuple(sum(a * b for a, b in zip(position, site)) + offset
                          - sum(a * b for a, b in zip(form, transition))
                          for form, (position, offset) in zip(forms, shifts))
            assert sum(phase) == 0
            edges.append((end, phase))
        links[site] = edges

    for edges in links.values():
        for (i, j), expected in zip(FACES, REPRESENTATIVE_EXPONENTS):
            end_i, phase_i = edges[i]
            end_j, phase_j = edges[j]
            end_ij, phase_ij = links[end_i][j]
            end_ji, phase_ji = links[end_j][i]
            assert end_ij == end_ji
            loop = tuple((a + b - c - d) % (4 * N)
                         for a, b, c, d in zip(phase_i, phase_ij, phase_j, phase_ji))
            assert loop == tuple(4 * value % (4 * N) for value in expected)
    return len(sites) * len(FACES)


def check_fluxes(certificate):
    algebra, coupled = certificate["load_certificates"]()
    assert tuple(algebra["PAIRS"]) == PAIRS4
    metric, inverse_metric, star = coupled["check_native_metric"](algebra)
    star = tuple(tuple(map(int, row)) for row in star)
    shorts = certificate["short_forms"](algebra, inverse_metric, star)
    certificate["check_flux_and_stress"](algebra, metric, inverse_metric, star, shorts)
    orientation, holonomy_checks = certificate["check_isometries_and_phases"](
        algebra, metric, inverse_metric, star, shorts)
    coupled["check_seven_weights"]()
    supported_exponents = set()
    labeled = set()
    reference = certificate["SHORT"]
    reference_forms = certificate["signed_triplet"](reference, algebra["apply"](star, reference))
    native_checks = check_native_links(reference_forms, certificate["PHASES"])
    for short in sorted(shorts):
        forms = certificate["signed_triplet"](short, algebra["apply"](star, short))
        exponents = tuple(tuple(evaluate_face(z, STEPS[i], STEPS[j]) for z in forms)
                          for i, j in FACES)
        supported_exponents.update(value for face in exponents for value in face)
        if short == reference:
            expected_histograms = (
                {0: 7, 1: 2, -1: 1}, {0: 3, 1: 3, -1: 3, 3: 1},
                {1: 4, -1: 5, -3: 1},
            )
            assert exponents == REPRESENTATIVE_EXPONENTS
            assert tuple(Counter(column) for column in zip(*exponents)) == expected_histograms

        for order in permutations(range(3)):
            labeled.add(tuple(forms[i] for i in order))
            ordered_exponents = tuple(tuple(face[i] for i in order) for face in exponents)
            assert all(sum(face) == 0 for face in ordered_exponents)
            counts = tuple(sum(map(filter_value, column)) for column in zip(*ordered_exponents))
            assert counts == tuple((7, 3, 0)[i] for i in order)
            weights = tuple(1 + 2 * count**2 for count in counts)
            for row in ordered_exponents:
                assert tuple(map(filter_value, row)) == tuple(filter_value(-value) for value in row)
                for i, j in product(range(3), repeat=2):
                    nonzero = filter_tangent(row[i], row[j])
                    # δB_ij has the extra factor 2(C_ii+C_jj). A diagonal F*F
                    # contracts only the i=j entries, which vanish independently.
                    if i == j:
                        assert not nonzero
                    if nonzero:
                        assert counts[i] + counts[j] > 0
            stresses = [algebra["stress"](metric, inverse_metric, forms[i]) for i in order]
            assert all(sum(weight * stress[i][j] for weight, stress in zip(weights, stresses)) == 0
                       for i, j in product(range(4), repeat=2))

    assert len(labeled) == 120
    assert supported_exponents == {0, 1, -1, 3, -3}
    for exponent in range(-3, 4):
        assert filter_value(exponent) == int(exponent == 0)
        assert not filter_tangent(exponent, exponent)
    return len(shorts), len(labeled), orientation, holonomy_checks, native_checks


def check_scalar_transfer():
    h1, h2 = (1, 0, -1), (0, 1, -1)
    weights = (99, 19, 1)
    matrix = tuple(tuple(sum(w * a * b for w, a, b in zip(weights, left, right))
                         for right in (h1, h2)) for left in (h1, h2))
    assert matrix == ((100, 1), (1, 20))
    assert matrix[0][0] == 5 * matrix[1][1]
    stress_coefficients = tuple(7**degree - 5 * 3**degree - 4 * int(degree == 0)
                                for degree in range(3))
    assert stress_coefficients == (-8, -8, 4)
    affine_slope = Fraction(-stress_coefficients[0], stress_coefficients[1])
    quadratic_coefficient = Fraction(-stress_coefficients[0], stress_coefficients[2])
    assert 1 + affine_slope * 7 < 0
    assert quadratic_coefficient == 2 and gcd(1, quadratic_coefficient.numerator) == 1
    assert sum(coefficient**2 for _, coefficient in FILTER_NUMERATOR) * 3 == N * (2 * N * N + 1)
    for exponent in range(-3, 4):
        sparse_amplitude = cyclic_polynomial((k * L * exponent, 1) for k in range(L))
        assert reduced_at_root(sparse_amplitude) == (L * int(exponent == 0),) + (0,) * (N - L - 1)
    return weights, matrix


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    weights, cartan = check_scalar_transfer()
    orbits, labeled, orientation, holonomies, plaquettes = check_fluxes(load_certificates())
    print(json.dumps({
        "base": BASE,
        "resolution": L,
        "cyclotomic_order": N,
        "representative_exponents": REPRESENTATIVE_EXPONENTS,
        "zero_counts": (7, 3, 0),
        "primitive_quadratic_coefficients": (1, 2),
        "flavor_weights": weights,
        "cartan_kinetic": cartan,
        "unlabeled_positive_fluxes": orbits,
        "labeled_positive_fluxes": labeled,
        "direction_permutations_by_orientation": orientation,
        "phase_transport_checks": holonomies,
        "native_plaquettes_checked": plaquettes,
        "exact_filter_tangent_pairs": filter_tangent.cache_info().currsize,
        "uniform_root_filter_degree": N - 1,
        "native_rational_short_filter_degree": N - L,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
