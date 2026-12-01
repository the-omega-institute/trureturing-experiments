"""Exact arithmetic replay for split SU(3)_F flux on the equal-five-link torus."""

import hashlib
import json
import runpy
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path


BASE = "74e4e30da23bff786ff160f495e13a66706b6b98"
CERTIFICATES = {
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-native-five-link-coupled-seven-weight-obstruction.py":
        "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
}
QUARTER = Fraction(1, 4)
SHORT = (1, 0, 0, 0, 0, 0)
PHASES = ((0, 0, QUARTER, 0), (QUARTER, 0, 0, 0), (-QUARTER, 0, -QUARTER, 0))
NULL_BASES = (((0, 0, 1, 0), (0, 0, 0, 1)), ((1, -1, 0, 0), (3, 0, 1, 1)))
SPINS = tuple(product((0, Fraction(1, 2)), repeat=4))


def load_certificates():
    sources = []
    for name, expected in CERTIFICATES.items():
        path = Path(__file__).with_name(name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Use {name} from {BASE}.")
        sources.append(runpy.run_path(str(path)))
    return sources


def scale(factor, vector):
    return tuple(factor * entry for entry in vector)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def signed_triplet(short, long):
    return short, long, scale(-1, add(short, long))


def root(i, j):
    # In the basis (epsilon_1-epsilon_5, ..., epsilon_4-epsilon_5).
    return tuple(int(k == i) - int(k == j) for k in range(4))


def area(left, right, pairs):
    return tuple(left[i] * right[j] - left[j] * right[i] for i, j in pairs)


def check_partitions(algebra):
    parts = {tuple(sorted(ns)) for ns in product(range(4), repeat=3) if sum(ns) == 3}
    assert parts == {(1, 1, 1), (0, 1, 2), (0, 0, 3)}
    matrices = {part: algebra["partition_data"](part)[0] for part in parts}
    assert matrices[(1, 1, 1)] == ((2, -1), (-1, 2))
    assert matrices[(0, 1, 2)] == ((0, 1), (1, 2))
    assert matrices[(0, 0, 3)] == ((0, 3), (3, 0))
    assert algebra["is_rational_square"](5) is False
    assert {(-b * b) % 4 for b in range(4)} == {0, 3}
    assert all(divisor % 4 not in {0, 3} for divisor in (1, 5))
    return matrices


def short_forms(algebra, cotangent, star):
    pairs, apply, index = (algebra[key] for key in ("PAIRS", "apply", "index"))
    hodge_norm = algebra["multiply"](algebra["WEDGE"], star)
    assert hodge_norm == algebra["exterior_square"](cotangent)
    candidates = set()
    for form in product((-1, 0, 1), repeat=6):
        euclidean_norm = dot(form, form)
        contraction = apply(algebra["skew"](form), (1, 1, 1, 1))
        norm = dot(form, apply(hodge_norm, form))
        assert norm == euclidean_norm + dot(contraction, contraction)
        if euclidean_norm <= 3 and norm == 3 and index(form) == 0:
            candidates.add(form)

    triangle_areas = {
        area(root(i, k), root(j, k), pairs)
        for i, j, k in permutations(range(5), 3)
    }
    assert candidates == triangle_areas
    assert len(candidates) == 20
    assert sum(dot(form, form) == 1 for form in candidates) == 12
    assert sum(dot(form, form) == 3 for form in candidates) == 8
    return candidates


def pullback_phase(algebra, form, image, phase, cotangent_map):
    pairs, multiply, transpose = (algebra[key] for key in ("PAIRS", "multiply", "transpose"))
    upper = dict(zip(pairs, form))
    matrix = tuple(tuple(upper.get((i, j), 0) for j in range(4)) for i in range(4))
    pulled = multiply(multiply(cotangent_map, matrix), transpose(cotangent_map))
    assert tuple(pulled[i][j] - pulled[j][i] for i, j in pairs) == image
    correction = tuple(Fraction(pulled[i][i], 2) for i in range(4))
    return add(algebra["apply"](cotangent_map, phase), correction)


def check_flux_and_stress(algebra, metric, cotangent, star, candidates):
    apply, index, stress = (algebra[key] for key in ("apply", "index", "stress"))
    for short in candidates:
        long = apply(star, short)
        assert gcd(*short) == gcd(*long) == 1
        assert apply(star, long) == scale(5, short)
        assert dot(long, apply(algebra["WEDGE"], short)) == 3
        assert dot(long, apply(algebra["WEDGE"], apply(star, long))) == 15
        forms = signed_triplet(short, long)
        assert tuple(map(index, forms)) == (0, 0, 3)
        assert algebra["determinant"](algebra["skew"](forms[2])) == 9
        t_short, t_long, t_third = (sum(stress(metric, cotangent, f), ()) for f in forms)
        assert any(t_short) and not any(add(scale(5, t_short), t_long))
        assert t_third == scale(-4, t_short)  # Stress polarized across short, long is zero.
        assert any(add(add(t_short, t_long), t_third))  # The full trace form fails.


def check_isometries_and_phases(algebra, metric, cotangent, star, candidates):
    apply, multiply, transpose = (algebra[key] for key in ("apply", "multiply", "transpose"))
    long = apply(star, SHORT)
    assert long == (0, 1, -1, 1, -1, 3)
    forms = signed_triplet(SHORT, long)
    bare_characters = []
    for form, basis in zip(forms, NULL_BASES):
        assert all(apply(algebra["skew"](form), cycle) == (0,) * 4 for cycle in basis)
        assert gcd(*area(*basis, algebra["PAIRS"])) == 1
        bare_characters.append(tuple(algebra["null_cycle_phase"](form, (0,) * 4, cycle)[1]
                                     for cycle in basis))
    assert bare_characters == [(0, 0), (0, Fraction(1, 2))]
    assert algebra["null_cycle_phase"](long, (0,) * 4, NULL_BASES[1][1])[:2] == (
        Fraction(3, 2), Fraction(1, 2)
    )

    even, odd = set(), set()
    counts = {1: 0, -1: 0}
    transfers = 0
    for order in permutations(range(5)):
        sign = algebra["parity"](order)
        counts[sign] += 1
        cotangent_map = transpose(tuple(root(order[i], order[4]) for i in range(4)))
        assert algebra["determinant"](cotangent_map) == sign
        assert multiply(multiply(transpose(cotangent_map), cotangent), cotangent_map) == cotangent
        exterior = algebra["exterior_square"](cotangent_map)
        assert multiply(star, exterior) == tuple(scale(sign, row) for row in multiply(exterior, star))
        images = tuple(apply(exterior, form) for form in forms)
        (even if sign == 1 else odd).add(images[0])
        assert tuple(map(algebra["index"], images)) == (0, 0, 3 * sign)
        assert images[1] == scale(sign, apply(star, images[0]))

        inverse_tangent = algebra["inverse"](transpose(cotangent_map))
        image_phases = tuple(pullback_phase(algebra, form, image, phase, cotangent_map)
                             for form, image, phase in zip(forms, images, PHASES))
        assert tuple(map(sum, zip(*image_phases))) == (0,) * 4
        for form, image, phase, image_phase, basis in zip(forms, images, PHASES, image_phases, NULL_BASES):
            for n, cycle in enumerate(basis):
                moved = apply(inverse_tangent, cycle)
                assert all(entry.denominator == 1 for entry in moved)
                moved = tuple(map(int, moved))
                assert dot(moved, apply(metric, moved)) == dot(cycle, apply(metric, cycle))
                _, original_phase, _ = algebra["null_cycle_phase"](form, phase, cycle)
                _, carried_phase, _ = algebra["null_cycle_phase"](image, image_phase, moved)
                for spin, flavor in product(SPINS, (-1, 1)):
                    original = (flavor * original_phase + dot(spin, cycle)) % 1
                    carried = (flavor * carried_phase + dot(apply(cotangent_map, spin), moved)) % 1
                    assert carried == original
                    if n == 0:
                        assert min(carried, 1 - carried) == QUARTER
                    transfers += 1
    assert counts == {1: 60, -1: 60}
    assert even == odd == candidates
    return counts, transfers


def check_kinetic_gap(algebra):
    k0 = algebra["COLOR"]
    assert k0 == ((2, 1), (1, 2))
    optimum = Fraction(5, 6)
    # Degree-two identity, including both affine and quadratic coefficients.
    for ratio in (-1, 0, 1):
        assert 5 * (6 - ratio)**2 - 31 * (5 - ratio**2) == 36 * (ratio - optimum)**2
    matrix = ((5, optimum), (optimum, 1))
    relative = algebra["multiply"](algebra["inverse"](k0), matrix)
    trace = relative[0][0] + relative[1][1]
    determinant = algebra["determinant"](relative)
    assert trace == Fraction(31, 9) and determinant == Fraction(155, 108)
    assert trace * trace - 4 * determinant == Fraction(16 * 31, 81)
    return {"b_over_c": str(optimum), "kappa": "(31+4*sqrt(31))/(31-4*sqrt(31))"}


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    algebra, coupled = load_certificates()
    partitions = check_partitions(algebra)
    metric, cotangent, star = coupled["check_native_metric"](algebra)
    star = tuple(tuple(map(int, row)) for row in star)
    witness = coupled["check_counterexample"](algebra, metric, cotangent, star)
    widths, pairings = coupled["check_seven_weights"]()
    candidates = short_forms(algebra, cotangent, star)
    check_flux_and_stress(algebra, metric, cotangent, star, candidates)
    counts, transfers = check_isometries_and_phases(algebra, metric, cotangent, star, candidates)
    optimum = check_kinetic_gap(algebra)
    labeled = {ordered for short in candidates
               for ordered in permutations(signed_triplet(short, algebra["apply"](star, short)))}
    assert len(labeled) == 120
    print(json.dumps({
        "base": BASE,
        "partition_grams": {"".join(map(str, part)): gram for part, gram in partitions.items()},
        "oriented_short_forms": sorted(candidates),
        "witness": witness,
        "unordered_positive_flux_triples": len(candidates),
        "ordered_positive_flux_triples": len(labeled),
        "orientation_preserving_orbit_size": len(candidates),
        "permutations_by_orientation": counts,
        "spin_structures": len(SPINS),
        "exact_holonomy_transfer_checks": transfers,
        "seven_weight_widths": widths,
        "seven_weight_rho_pairings": pairings,
        "relative_kinetic_optimum": optimum,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
