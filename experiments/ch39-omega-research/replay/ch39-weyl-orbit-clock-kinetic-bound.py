"""Exact rational replay of the Cartan kinetic bounds and native flux data."""

import hashlib
import json
import runpy
from fractions import Fraction
from pathlib import Path


PUBLISHED = Path(__file__).with_name("ch39-native-five-link-coupled-seven-weight-obstruction.py")
PUBLISHED_HASH = "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55"
TRACE_GRAM = ((2, 1), (1, 2))
FUNDAMENTAL = ((1, 0), (0, 1), (-1, -1))
ROOTS = ((1, -1), (1, 2), (-2, -1))
ONE = (Fraction(1), Fraction(0))


def multiply_phases(left, right):
    a, b = left
    c, d = right
    return (a * c - b * d, a * d + b * c)


def conjugate(phase):
    real, imaginary = phase
    return (real, -imaginary)


def cayley(t):
    return ((1 - t**2) / (1 + t**2), 2 * t / (1 + t**2))


def square_chords(phases):
    phase_product = ONE
    for phase in phases:
        assert multiply_phases(phase, conjugate(phase)) == ONE
        phase_product = multiply_phases(phase_product, phase)
    assert phase_product == ONE
    return tuple(2 * (1 - real) for real, _ in phases)


def orbit_matrix(weights, chords, source):
    matrix = tuple(
        tuple(sum(c * w[i] * w[j] for c, w in zip(chords, weights)) for j in range(2))
        for i in range(2)
    )
    inverse_trace_gram = source["inverse"](TRACE_GRAM)
    weight_gram = source["multiply"](source["multiply"](weights, inverse_trace_gram),
                                     source["transpose"](weights))
    norm_squared = weight_gram[0][0]
    assert all(weight_gram[i][j] == (norm_squared if i == j else -norm_squared / 2)
               for i in range(3) for j in range(3))
    trace, det = invariants(matrix, source)
    c1, c2, c3 = chords
    chord_sum = c1 + c2 + c3
    pair_sum = c1 * c2 + c2 * c3 + c3 * c1
    # All three chord endpoints lie on the unit circle.
    assert 4 * pair_sum - chord_sum**2 == c1 * c2 * c3
    assert trace == norm_squared * chord_sum
    assert det == Fraction(3, 4) * norm_squared**2 * pair_sum
    assert 16 * det >= 3 * trace**2
    return matrix


def invariants(matrix, source):
    operator = source["multiply"](source["inverse"](TRACE_GRAM), matrix)
    return operator[0][0] + operator[1][1], source["determinant"](operator)


def exact_clock_examples(source):
    first = (Fraction(3, 5), Fraction(4, 5))
    sharp_chords = square_chords((first, conjugate(first), ONE))
    assert sharp_chords == (Fraction(4, 5), Fraction(4, 5), 0)
    sharp = orbit_matrix(FUNDAMENTAL, sharp_chords, source)
    trace, det = invariants(sharp, source)
    eigenvalues = (Fraction(4, 15), Fraction(4, 5))
    assert (trace, det) == (sum(eigenvalues), eigenvalues[0] * eigenvalues[1])
    assert eigenvalues[1] / eigenvalues[0] == 3
    assert orbit_matrix(FUNDAMENTAL, square_chords((ONE, ONE, ONE)), source) == ((0, 0), (0, 0))

    perturbation = cayley(Fraction(1, 10))
    phases = (first, multiply_phases(conjugate(first), perturbation), conjugate(perturbation))
    chords = square_chords(phases)
    assert all(value > 0 for value in chords)
    perturbed = orbit_matrix(FUNDAMENTAL, chords, source)
    trace, det = invariants(perturbed, source)
    assert 16 * det > 3 * trace**2

    # One three-cycle of the adjoint roots, e1-e2, e2-e3, e3-e1.
    root_phases = tuple(multiply_phases(phases[i], conjugate(phases[(i + 1) % 3]))
                        for i in range(3))
    root_matrix = orbit_matrix(ROOTS, square_chords(root_phases), source)
    combined = tuple(
        tuple(2 * sharp[i][j] + 3 * root_matrix[i][j] + TRACE_GRAM[i][j] for j in range(2))
        for i in range(2)
    )
    trace, det = invariants(combined, source)
    assert 16 * det > 3 * trace**2
    return {
        "sharp_trace_eigenvalues": list(map(str, eigenvalues)),
        "perturbed_square_chords": list(map(str, chords)),
    }


def check_direction_ratios(source):
    ratios = []
    for t, epsilon in ((Fraction(-38, 100), Fraction(1, 10)),
                       (Fraction(-382, 1000), Fraction(1, 100)),
                       (Fraction(-381966, 1000000), Fraction(1, 1000))):
        first, second = cayley(epsilon), cayley(t * epsilon)
        third = conjugate(multiply_phases(first, second))
        matrix = orbit_matrix(FUNDAMENTAL, square_chords((first, second, third)), source)
        ratio = matrix[0][0] / matrix[1][1]
        assert ratio > 1 and ratio**2 - 3 * ratio + 1 < 0
        ratios.append(ratio)
    assert ratios[0] < ratios[1] < ratios[2]
    assert Fraction(261803, 100000) < ratios[-1] < Fraction(261804, 100000)
    return list(map(str, ratios))


def check_flux_data(published, source):
    metric, inverse_metric, star = published["check_native_metric"](source)
    witness = published["check_counterexample"](source, metric, inverse_metric, star)
    assert witness["line_indices"] == (0, 0, 3)
    u, v, _ = witness["fluxes"]
    assert source["apply"](star, u) == v
    assert source["apply"](star, v) == tuple(5 * value for value in u)
    sum_form = tuple(a + b for a, b in zip(u, v))
    stress_u, stress_v, stress_sum = (
        sum(source["stress"](metric, inverse_metric, form), ()) for form in (u, v, sum_form)
    )
    assert any(stress_u)
    assert all(5 * a + b == 0 and a + b == c
               for a, b, c in zip(stress_u, stress_v, stress_sum))

    partitions = tuple((a, b, 3 - a - b) for a in range(4) for b in range(a, 4)
                       if b <= 3 - a - b)
    assert partitions == ((0, 0, 3), (0, 1, 2), (1, 1, 1))
    for a, b, c in partitions:
        pairing = c - a - b
        wedge_det = 4 * a * b - pairing**2
        assert wedge_det == {(0, 0, 3): -9, (0, 1, 2): -1, (1, 1, 1): 3}[a, b, c]
        if (a, b) == (0, 1):
            assert pairing == 1 and a + b - pairing == 0
    factors = tuple(a for a in range(1, 6) if 5 % a == 0)
    ratios = tuple(Fraction(5, a**2) for a in factors)
    assert ratios == (5, Fraction(1, 5))
    assert all(max(ratio, 1 / ratio) > 3 for ratio in ratios)
    x = Fraction(5, 6)
    trace, det = invariants(((5, x), (x, 1)), source)
    assert det > 0 and trace**2 / det == Fraction(124, 15)

    t = Fraction(1, 3)
    first = tuple(a + t * b for a, b in zip(u, v))
    second = tuple((1 - 2 * t) * b for b in v)
    third = tuple(-a - b for a, b in zip(first, second))
    perturbed_indices = tuple(map(source["index"], (first, second, third)))
    assert perturbed_indices == (1, 0, 2)
    assert first[1] == Fraction(1, 3)  # e^13 period on the marked torus
    return {
        "native_partitions": partitions,
        "required_cartan_diagonal_ratios": list(map(str, ratios)),
        "optimal_cartan_cross_entry_for_diagonal_5_1": str(x),
        "fractional_flux_example": {"indices": list(map(int, perturbed_indices)), "e13_period": str(first[1])},
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    if hashlib.sha256(PUBLISHED.read_bytes()).hexdigest() != PUBLISHED_HASH:
        raise ValueError(f"Use {PUBLISHED.name} from 74e4e30da23bff786ff160f495e13a66706b6b98.")
    published = runpy.run_path(str(PUBLISHED))
    source_path = published["SOURCE"]
    if hashlib.sha256(source_path.read_bytes()).hexdigest() != published["SOURCE_HASH"]:
        raise ValueError(f"Use the pinned {source_path.name} referenced by {PUBLISHED.name}.")
    source = runpy.run_path(str(source_path))
    source["check_stress_cross_basis"]()
    published["check_seven_weights"]()
    result = exact_clock_examples(source)
    result["direction_ratio_approximations"] = check_direction_ratios(source)
    result.update(check_flux_data(published, source))
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
