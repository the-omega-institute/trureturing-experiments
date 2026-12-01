"""复算标记五步环面上的十个 Wilson 三角回路及其诱导动能。"""

import hashlib
import json
import runpy
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path


HERE = Path(__file__).resolve().parent
ORBIT_REVISION = "230bdac43"
COUPLED_REVISION = "74e4e30da23bff786ff160f495e13a66706b6b98"
ORBIT_NAME = "ch39-native-three-flavor-flux-orbits-kinetic-gap.py"
COUPLED_NAME = "ch39-native-five-link-coupled-seven-weight-obstruction.py"
METRIC_NAME = "ch39-three-family-cartan-native-metric-discriminant.py"
SOURCES = {
    ORBIT_NAME: (
        ORBIT_REVISION,
        "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f",
    ),
    COUPLED_NAME: (
        COUPLED_REVISION,
        "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
    ),
    METRIC_NAME: (
        COUPLED_REVISION,
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    ),
}
TRIANGLES = tuple(combinations(range(5), 2))
LINE_PAIRS = tuple(combinations(range(3), 2))
F_COEFFICIENTS = (1, 12, 38)


def read_sources():
    for name, (revision, expected) in SOURCES.items():
        actual = hashlib.sha256((HERE / name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"{name} @ {revision}: SHA-256 {actual} != {expected}")
    return tuple(runpy.run_path(str(HERE / name)) for name in
                 (ORBIT_NAME, COUPLED_NAME, METRIC_NAME))


def transfer(coefficients, argument):
    alpha, beta, gamma = coefficients
    return (alpha * argument + beta) * argument + gamma


def check_loop_geometry(algebra, directions, metric, short):
    apply = algebra["apply"]
    multiply = algebra["multiply"]
    transpose = algebra["transpose"]
    gram = multiply(multiply(directions, metric), transpose(directions))
    assert gram == tuple(
        tuple(Fraction(int(i == j)) - Fraction(1, 5) for j in range(5)) for i in range(5)
    )
    links = set(directions) | {tuple(-entry for entry in step) for step in directions}
    chords = [tuple(b - a for a, b in zip(directions[i], directions[j]))
              for i, j in TRIANGLES]
    assert all(chord not in links for chord in chords)
    links_mod_13 = {tuple(entry % 13 for entry in step) for step in links}
    assert all(tuple(entry % 13 for entry in chord) not in links_mod_13 for chord in chords)

    images = set()
    even_count = 0
    for order in permutations(range(5)):
        if algebra["parity"](order) != 1:
            continue
        even_count += 1
        tangent = transpose(tuple(directions[i] for i in order[:4]))
        assert algebra["determinant"](tangent) == 1
        for i, step in enumerate(directions):
            assert apply(tangent, step) == directions[order[i]]
        assert multiply(multiply(transpose(tangent), metric), tangent) == metric
        moved_triangles = {tuple(sorted((order[i], order[j]))) for i, j in TRIANGLES}
        assert moved_triangles == set(TRIANGLES)
        pullback = algebra["exterior_square"](transpose(tangent))
        images.add(apply(pullback, short))
    assert even_count == 60
    return images, even_count


def loop_signs(orbit, algebra, directions, forms):
    evaluations = []
    for i, j in TRIANGLES:
        area = orbit["area"](directions[i], directions[j], algebra["PAIRS"])
        reverse = orbit["area"](directions[j], directions[i], algebra["PAIRS"])
        assert reverse == tuple(-entry for entry in area)
        evaluations.append(tuple(orbit["dot"](form, area) for form in forms))
    signs = tuple(tuple(1 - 2 * (value % 2) for value in row) for row in evaluations)
    return tuple(evaluations), signs


def check_first_variation(signs, spectrum, norms, coefficients):
    # 分别用有理数复算每个切向基元的实部或虚部。
    alpha, beta, _ = coefficients
    basis = [(True, {(i, i): 1, (2, 2): -1}) for i in range(2)]
    for i, j in LINE_PAIRS:
        basis.append((False, {(i, j): 1, (j, i): -1}))
        basis.append((True, {(i, j): 1, (j, i): 1}))
    for wilson in signs:
        assert all(sign in (-1, 1) for sign in wilson)
        for imaginary, x in basis:
            delta = tuple(tuple(
                Fraction(wilson[b] - wilson[a], 2) * x.get((a, b), 0)
                for b in range(3)
            ) for a in range(3))
            derivative = tuple(tuple(
                (alpha * (spectrum[a] + spectrum[b]) + beta) * delta[a][b]
                for b in range(3)
            ) for a in range(3))
            for i, j in LINE_PAIRS:
                assert delta[j][i] == (-1 if imaginary else 1) * delta[i][j]
            assert all(derivative[k][k] == 0 for k in range(3))
            assert sum(norms[k] * derivative[k][k] for k in range(3)) == 0
    return len(basis) * len(signs)


def check_direct_stress(orbit, algebra, metric, cotangent, star, directions, candidates):
    norm_gram = algebra["exterior_square"](cotangent)
    expected_parities = Counter({(0, 1): 7, (1, 0): 3})
    representative = None
    for short in sorted(candidates):
        long = algebra["apply"](star, short)
        forms = orbit["signed_triplet"](short, long)
        assert tuple(map(algebra["index"], forms)) == (0, 0, 3)
        assert algebra["determinant"](algebra["skew"](forms[2])) == 9
        evaluations, signs = loop_signs(orbit, algebra, directions, forms)
        assert Counter((u % 2, v % 2) for u, v, _ in evaluations) == expected_parities
        assert all(a * b * c == 1 for a, b, c in signs)
        spectrum = tuple(map(sum, zip(*signs)))
        assert spectrum == (4, -4, -10)
        weights = tuple(transfer(F_COEFFICIENTS, eigenvalue) for eigenvalue in spectrum)
        assert weights == (102, 6, 18)
        first, second, third = weights
        kinetic = ((first + third, third), (third, second + third))
        assert kinetic == ((120, 18), (18, 24))
        assert algebra["determinant"](kinetic) == 2556

        stresses = tuple(sum(algebra["stress"](metric, cotangent, form), ()) for form in forms)
        assert any(stresses[0])
        assert stresses[1] == orbit["scale"](-5, stresses[0])
        assert stresses[2] == orbit["scale"](-4, stresses[0])
        weighted = tuple(orbit["dot"](weights, column) for column in zip(*stresses))
        assert weighted == (0,) * 16
        norms = tuple(orbit["dot"](form, algebra["apply"](norm_gram, form)) for form in forms)
        assert norms == (3, 15, 18)
        cases = check_first_variation(signs, spectrum, norms, F_COEFFICIENTS)
        if short == orbit["SHORT"]:
            representative = {
                "fluxes": forms,
                "line_indices": (0, 0, 3),
                "triangle_order": tuple((i + 1, j + 1) for i, j in TRIANGLES),
                "triangle_flux_doubled": evaluations,
                "wilson_eigenvalues": signs,
                "parity_pair_counts": {"01": 7, "10": 3},
                "C": spectrum,
                "weights": weights,
                "K": kinetic,
                "stress_components": tuple(map(int, weighted)),
                "normalized_curvature_energy": orbit["dot"](weights, tuple(map(int, norms))),
                "wilson_tangent_basis_cases_per_flux": cases,
            }
    assert representative is not None
    return representative


def check_transfer_classification(spectrum):
    stress_weights = (1, -5, -4)
    coefficients = tuple(sum(
        stress_weight * eigenvalue**power
        for stress_weight, eigenvalue in zip(stress_weights, spectrum)
    ) for power in (2, 1, 0))
    assert coefficients == (-464, 64, -8)
    assert [transfer((1, 0, -58), t) for t in (-10, -8, 10)] == [42, 6, 42]
    assert [transfer((0, 1, 8), t) for t in (-10, -8, 10)] == [-2, 0, 18]
    for ratio, minimum in ((11, Fraction(-1, 4)), (12, 2), (20, 2), (Fraction(41, 2), 1), (21, 0)):
        point = max(-10, -Fraction(ratio, 2))
        value = transfer((1, ratio, 8 * ratio - 58), point)
        assert value == minimum
        if point > -10:
            assert value == 6 - Fraction((ratio - 16)**2, 4)
        else:
            assert value == 42 - 2 * ratio
    return {
        "stress_coefficients": coefficients,
        "gamma_rule": "8*beta - 58*alpha",
        "strict_positive_alpha": ">0",
        "strict_positive_beta_over_alpha_interval": ["16 - 2*sqrt(6)", "21"],
    }


def main():
    if not __debug__:
        raise SystemExit("请勿使用 -O，复算需要执行断言。")
    orbit, coupled, algebra = read_sources()
    metric, cotangent, star = coupled["check_native_metric"](algebra)
    star = tuple(tuple(map(int, row)) for row in star)
    directions = algebra["IDENTITY"] + ((-1, -1, -1, -1),)
    candidates = orbit["short_forms"](algebra, cotangent, star)
    images, even_count = check_loop_geometry(algebra, directions, metric, orbit["SHORT"])
    assert images == candidates
    assert len(candidates) == 20
    representative = check_direct_stress(orbit, algebra, metric, cotangent, star,
                                         directions, candidates)
    witness = coupled["check_counterexample"](algebra, metric, cotangent, star)
    assert witness["fluxes"] == representative["fluxes"]
    _, holonomy_checks = orbit["check_isometries_and_phases"](
        algebra, metric, cotangent, star, candidates
    )
    coupled["check_seven_weights"]()
    classification = check_transfer_classification(representative["C"])
    print(json.dumps({
        "source_pins": SOURCES,
        "representative": representative,
        "orientation_preserving_five_step_permutations": even_count,
        "fluxes_checked": len(candidates),
        "spin_structures": len(orbit["SPINS"]),
        "holonomy_transfer_checks": holonomy_checks,
        "seven_weight_kernel_dimensions": [[3, 0]] * 7,
        "null_line_D_squared_lower_over_pi_squared": witness[
            "null_line_D_squared_lower_over_pi_squared"
        ],
        "classification": classification,
        "lattice_direct_closing_edges": 0,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
