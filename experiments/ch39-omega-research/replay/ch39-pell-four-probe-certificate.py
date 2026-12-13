"""Exact replay of the four-probe certificate for the signed axes of #3756."""

from fractions import Fraction
from itertools import product
import json


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*right))
        for row in left
    )


def scale(scalar, matrix):
    return tuple(tuple(scalar * entry for entry in row) for row in matrix)


def add(*matrices):
    return tuple(tuple(map(sum, zip(*rows))) for rows in zip(*matrices))


def tensor(left, right):
    return tuple(
        tuple(a * b for a in left_row for b in right_row)
        for left_row in left for right_row in right
    )


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def positive_pivots(matrix):
    """Return the positive Schur pivots of a real symmetric matrix."""
    assert matrix == transpose(matrix)
    block = tuple(tuple(map(Fraction, row)) for row in matrix)
    pivots = []
    while block:
        pivot = block[0][0]
        assert pivot > 0
        pivots.append(str(pivot))
        block = tuple(
            tuple(row[j] - row[0] * block[0][j] / pivot for j in range(1, len(block)))
            for row in block[1:]
        )
    return pivots


def quaternion_operator(unit, right=False):
    # Signed, one-based indices for products in basis order 1,i,j,k.
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    columns = [table[i][unit] if right else table[unit][i] for i in range(4)]
    return tuple(
        tuple(int(value == row) - int(value == -row) for value in columns)
        for row in range(1, 5)
    )


def quaternion_numerators(axes, numerators, ident):
    # Real and imaginary parts of sqrt(2) times the #3756 coordinate change U.
    real = ((0, 0, 1, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, -1, 0, 0))
    imag = ((0, 1, 0, 0), (0, 0, 0, -1), (1, 0, 0, 0), (0, 0, -1, 0))
    rt, it = transpose(real), transpose(imag)
    assert add(multiply(rt, real), multiply(it, imag)) == scale(2, ident)
    assert multiply(rt, imag) == multiply(it, real)

    # The quaternion axes are i times these signed multiplication matrices.
    signed = (
        scale(-1, quaternion_operator(3)),
        quaternion_operator(2),
        scale(-1, quaternion_operator(3, right=True)),
        quaternion_operator(1, right=True),
    )
    for axis, operator in zip(axes, signed):
        assert transpose(operator) == scale(-1, operator)
        assert multiply(axis, real) == scale(-1, multiply(imag, operator))
        assert multiply(axis, imag) == multiply(real, operator)

    left, right = add(*signed[:2]), add(*signed[2:])
    expected_real = add(scale(16, ident), scale(4, multiply(left, right)))
    result = []
    for operator, numerator in zip(signed, numerators):
        nr, ni = multiply(numerator, real), multiply(numerator, imag)
        rotated_real = add(multiply(rt, nr), multiply(it, ni))
        rotated_imag = add(multiply(rt, ni), scale(-1, multiply(it, nr)))
        expected_imag = add(scale(4, operator), scale(-1, add(left, right)))
        assert rotated_real == scale(2, expected_real)
        assert rotated_imag == scale(2, expected_imag)
        assert expected_real == transpose(expected_real)
        assert expected_imag == scale(-1, transpose(expected_imag))
        result.append({"real": expected_real, "imag": expected_imag})
    return result


def check_word_basis(axes, ident):
    words = []
    for mask in product((False, True), repeat=len(axes)):
        word = ident
        for include, axis in zip(mask, axes):
            if include:
                word = multiply(word, axis)
        words.append(word)
    for i, a in enumerate(words):
        for j, b in enumerate(words):
            assert trace(multiply(transpose(a), b)) == 4 * (i == j)


def check_rational_filter(axes, probes, signed_targets, ident):
    # In real matrices T = Y ⊗ Y = −J ⊗ J.
    j = ((0, -1), (1, 0))
    t_axis = scale(-1, tensor(j, j))
    assert t_axis == transpose(t_axis) and trace(t_axis) == 0
    assert multiply(t_axis, t_axis) == ident
    for axis in axes:
        assert multiply(t_axis, axis) == scale(-1, multiply(axis, t_axis))
    for probe in probes:
        assert trace(multiply(t_axis, probe)) == 0

    checked = []
    for t in (Fraction(1, 2), Fraction(1, 5), Fraction(1, 20), Fraction(1, 1000)):
        branch = scale(Fraction(1, 2), add(ident, scale(t, t_axis)))
        success = multiply(branch, branch)
        mean, radius = (1 + t * t) / 4, t / 2
        assert success == add(scale(mean, ident), scale(radius, t_axis))
        assert 0 < mean - radius < mean + radius < 1
        yields = [trace(multiply(success, probe)) for probe in probes]
        assert yields == [mean] * len(probes)
        errors = []
        for axis, targets in zip(axes, signed_targets, strict=True):
            signed_effect = multiply(multiply(branch, axis), branch)
            assert signed_effect == scale((1 - t * t) / 4, axis)
            for probe, target in zip(probes, targets, strict=True):
                conditional = trace(multiply(signed_effect, probe)) / mean
                error = (conditional - target) / 2
                assert error == -t * t * target / (1 + t * t)
                errors.append(abs(error))
        worst_error = max(errors)
        assert worst_error == 3 * t * t / (16 * (1 + t * t))
        assert radius ** 2 / worst_error == Fraction(4, 3) * (1 + t * t)
        checked.append({
            "t": str(t), "yield": str(mean), "worst_plus_error": str(worst_error),
            "distance_H_from_scalars": str(radius),
        })
    return checked


def main():
    if not __debug__:
        raise SystemExit("Run this replay with assertions enabled.")

    ident_two, ident = identity(2), identity(4)
    z, x = ((1, 0), (0, -1)), ((0, 1), (1, 0))
    axes = (
        tensor(scale(-1, z), ident_two), tensor(x, ident_two),
        tensor(ident_two, z), tensor(ident_two, scale(-1, x)),
    )
    indices = range(len(axes))
    left, right = add(*axes[:2]), add(*axes[2:])
    cross = multiply(left, right)
    zero = scale(0, ident)
    assert multiply(left, left) == multiply(right, right) == scale(2, ident)
    assert cross == multiply(right, left) and multiply(cross, cross) == scale(4, ident)
    for i, j in product(indices, repeat=2):
        pair = multiply(axes[i], axes[j])
        assert trace(pair) == 4 * (i == j)
        if i != j:
            sign = -1 if i // 2 == j // 2 else 1
            assert pair == scale(sign, multiply(axes[j], axes[i]))
    for axis in axes:
        assert axis == transpose(axis) and multiply(axis, axis) == ident
        assert trace(axis) == trace(multiply(axis, cross)) == 0
    check_word_basis(axes, ident)

    base = add(scale(16, ident), scale(-4, cross), scale(-1, add(left, right)))
    numerators = [add(base, scale(4, axis)) for axis in axes]
    probes = [scale(Fraction(1, 64), numerator) for numerator in numerators]
    assert all(trace(probe) == 1 for probe in probes)
    assert add(*probes) == add(ident, scale(Fraction(-1, 4), cross))
    probe_pivots = [
        positive_pivots(add(numerator, scale(-2, ident))) for numerator in numerators
    ]

    weights = [
        [16 if i == j else -8 if i // 2 != j // 2 else 0 for j in indices]
        for i in indices
    ]
    signed_targets = [[trace(multiply(axis, probe)) for probe in probes] for axis in axes]
    for i, j in product(indices, repeat=2):
        assert signed_targets[i][j] == Fraction(4 * (i == j) - 1, 16)
    plus_targets = [[(1 + value) / 2 for value in row] for row in signed_targets]
    yield_coefficients = [
        sum(weights[i][j] * signed_targets[i][j] for i in indices) for j in indices
    ]
    assert yield_coefficients == [4] * len(probes)

    factors, dual_pivots = [], []
    for i, axis in enumerate(axes):
        opposite = right if i < 2 else left
        dual = add(axis, scale(Fraction(-1, 2), opposite))
        assert dual == add(*(scale(w, rho) for w, rho in zip(weights[i], probes)))
        factor = multiply(axis, dual)
        assert factor == multiply(dual, axis)
        factors.append(factor)
        dual_pivots.append(positive_pivots(add(factor, scale(Fraction(-1, 4), ident))))
        for sign in (-1, 1):
            projector = scale(Fraction(1, 2), add(ident, scale(sign, axis)))
            assert multiply(projector, projector) == projector
            assert trace(projector) == 2
            slack = add(factor, scale(sign, dual))
            assert slack == scale(2, multiply(projector, factor))
            assert multiply(slack, add(ident, scale(-1, projector))) == zero
    assert add(*factors) == add(*(scale(c, rho) for c, rho in zip(yield_coefficients, probes)))

    print(json.dumps({
        "probability_rows": [[str(value) for value in row] for row in plus_targets],
        "yield_coefficients": list(map(int, yield_coefficients)),
        "probe_pivots_for_64rho_minus_2I": probe_pivots,
        "dual_pivots_for_factor_minus_I_over_4": dual_pivots,
        "quaternion_probe_numerators_over_64": quaternion_numerators(axes, numerators, ident),
        "commutant_gram": "4I_16",
        "rational_filter": check_rational_filter(axes, probes, signed_targets, ident),
    }, indent=2))


if __name__ == "__main__":
    main()
