"""Exact replay of the quartic flavor term on the native five-step torus."""

import hashlib
import json
import runpy
from fractions import Fraction
from pathlib import Path


BASE = "74e4e30da23bff786ff160f495e13a66706b6b98"
SOURCES = {
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-native-five-link-coupled-seven-weight-obstruction.py":
        "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
}


def load_sources():
    sources = []
    for name, expected in SOURCES.items():
        path = Path(__file__).with_name(name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Use {name} from {BASE}.")
        sources.append(runpy.run_path(str(path)))
    return sources


# A pair (a, b) represents a + b*omega, where omega**2 = omega - 1.
def cyclotomic_product(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c + b * d


def squared_chord(phase):
    a, b = phase
    value = 1 - a, -b
    conjugate = 1 - a - b, b
    real, imag = cyclotomic_product(value, conjugate)
    assert imag == 0
    return real


def matrix_from_weights(weights):
    w1, w2, w3 = weights
    return (w1 + w3, w3), (w3, w2 + w3)


def stress_scalar(weights):
    matrix = matrix_from_weights(weights)
    return matrix[0][0] - 5 * matrix[1][1]


def check_torsion_witness(algebra, native):
    powers = [(1, 0)]
    for _ in range(6):
        powers.append(cyclotomic_product(powers[-1], (0, 1)))
    assert powers[6] == powers[0] and len(set(powers[:6])) == 6

    exponents = (4, 1, 1)
    phases = tuple(powers[index] for index in exponents)
    assert cyclotomic_product(phases[0], cyclotomic_product(*phases[1:])) == (1, 0)
    chords = tuple(map(squared_chord, phases))
    weights = tuple(chord**2 for chord in chords)
    assert chords == (3, 1, 1) and weights == (9, 1, 1)
    matrix = matrix_from_weights(weights)
    assert matrix == ((10, 1), (1, 2))
    assert matrix[0][0] > 0 and algebra["determinant"](matrix) == 19
    assert stress_scalar(weights) == 0
    assert stress_scalar(chords) == -6 and stress_scalar((1, 1, 1)) == -8
    assert Fraction(1, 5) + Fraction(1, 4) == Fraction(9, 20) < 1
    for winding in range(1, 6):
        harmonic = tuple(squared_chord(powers[(index * winding) % 6]) for index in exponents)
        assert stress_scalar(harmonic) < 0

    metric, inverse, star = native["check_native_metric"](algebra)
    witness = native["check_counterexample"](algebra, metric, inverse, star)
    forms = witness["fluxes"]
    stresses = [sum(algebra["stress"](metric, inverse, form), ()) for form in forms]
    for coefficient, entries in zip(stresses[0], zip(*stresses)):
        assert sum(weight * entry for weight, entry in zip(weights, entries)) == 0
        assert sum(entry for entry in entries) == -8 * coefficient
    assert any(stresses[0])

    # The cotangent Gram defines pointwise two-form norms.
    two_form_metric = algebra["exterior_square"](inverse)
    norms = tuple(
        sum(a * b for a, b in zip(form, algebra["apply"](two_form_metric, form)))
        for form in forms
    )
    assert norms == (3, 15, 18)

    # Normalized flux through the marked, contractible parallelogram.
    side_a = (Fraction(1, 2), 0, 0, 0)
    side_b = (0, Fraction(-2, 3), Fraction(1, 3), 0)
    turns = tuple(
        sum(a * b for a, b in zip(side_a, algebra["apply"](algebra["skew"](form), side_b)))
        for form in forms
    )
    assert turns == (Fraction(-1, 3), Fraction(1, 6), Fraction(1, 6))
    assert tuple((6 * turn) % 6 for turn in turns) == exponents

    return {
        "chords": chords,
        "weights": weights,
        "kinetic_matrix": matrix,
        "kinetic_determinant": 19,
        "native_line_indices": witness["line_indices"],
        "native_null_line_D_squared_lower_over_pi_squared":
            witness["null_line_D_squared_lower_over_pi_squared"],
        "parallelogram_turns": tuple(map(str, turns)),
    }, weights, norms, phases


def check_regular_witness():
    # Polynomials in x = 2 + 2*cos(t), for phases (-3t, t, 2t).
    left, right = Fraction(15, 4), Fraction(4)
    residual_left = (left - 1)**4 - 4 * left**2 - 5
    residual_right = (right - 1)**4 - 4 * right**2 - 5
    assert residual_left == Fraction(-1039, 256) < 0 < residual_right == 12
    assert 4 * (left - 1)**3 - 8 * right > 0  # Lower bound on P' over the bracket.
    assert Fraction(1, 2) < (left - 2) / 2 < (right - 2) / 2 == 1
    for fraction, value in ((Fraction(1, 2), Fraction(9, 16)),
                            (Fraction(1, 3), Fraction(23, 27))):
        assert 5 * fraction**4 + 4 * (1 - fraction)**4 == value < 1
    assert Fraction(20, 9) > 1
    return {
        "polynomial_high_to_low": (1, -4, 2, -4, -4),
        "root_bracket": (str(left), str(right)),
        "opposite_signs_at_endpoints": (str(residual_left), str(residual_right)),
    }


def angle_jet(phases):
    # In Q(omega), sin(theta)/sqrt(3) = b/2 and cos(theta) = a + b/2.
    chords = tuple(map(squared_chord, phases))
    sine = tuple(Fraction(b, 2) for _, b in phases)
    cosine = tuple(a + Fraction(b, 2) for a, b in phases)
    first = tuple(4 * chord * s for chord, s in zip(chords, sine))
    second = tuple(24 * s**2 + 4 * chord * c for s, chord, c in zip(sine, chords, cosine))
    return first, second


def check_derivatives(weights, norms, phases):
    first, second = angle_jet(phases)
    assert first == (-6, 2, 2)  # In units of sqrt(3).
    assert second == (0, 8, 8)

    energy = sum(norm * weight for norm, weight in zip(norms, weights))
    assert energy == 60
    angle_derivatives = tuple(norm * derivative for norm, derivative in zip(norms, first))
    torus_gradient = tuple(entry - angle_derivatives[0] for entry in angle_derivatives[1:])
    assert torus_gradient == (48, 54)
    assert torus_gradient[0] - torus_gradient[1] == -6

    stress_gradient = (-5 * first[1] - first[0], -4 * first[2] - first[0])
    assert stress_gradient == (-4, -2)
    mean, split = sum(stress_gradient), stress_gradient[0] - stress_gradient[1]
    assert (mean, split) == (-6, -2)
    assert -split / mean == Fraction(-1, 3)

    fifth_powers = []
    for phase in phases:
        square = cyclotomic_product(phase, phase)
        fourth = cyclotomic_product(square, square)
        fifth_powers.append(cyclotomic_product(fourth, phase))
    assert tuple(squared_chord(phase)**2 for phase in fifth_powers) == weights
    fifth_first, fifth_second = angle_jet(fifth_powers)
    combined_first = tuple((5 * a + 5 * b) / 6 for a, b in zip(first, fifth_first))
    combined_second = tuple((5 * a + 25 * b) / 6 for a, b in zip(second, fifth_second))
    assert combined_first == (0, 0, 0)
    assert combined_second == (0, 40, 40)
    assert norms[0] * combined_second[0] == 0
    diagonal_hessian = tuple(int(norm * curvature)
                             for norm, curvature in zip(norms[1:], combined_second[1:]))
    assert diagonal_hessian == (600, 720)
    return {
        "energy": int(energy),
        "energy_gradient_over_sqrt3": tuple(map(int, torus_gradient)),
        "split_energy_derivative_over_sqrt3": -6,
        "stress_gradient_over_sqrt3": tuple(map(int, stress_gradient)),
        "two_term_hessian_diagonal": diagonal_hessian,
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    algebra, native = load_sources()
    result, weights, norms, phases = check_torsion_witness(algebra, native)
    result["base"] = BASE
    result["regular"] = check_regular_witness()
    result["derivatives"] = check_derivatives(weights, norms, phases)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
