"""Exact eight-period scalar stress and spin-two source obstruction."""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import product


@dataclass(frozen=True)
class Cyclotomic:
    """Four coefficients in Q[z]/(z**4 + 1), with z = exp(i*pi/4)."""

    coefficients: tuple = (0, 0, 0, 0)

    def __add__(self, other):
        return Cyclotomic(tuple(a + b for a, b in zip(self.coefficients, other.coefficients)))

    def __neg__(self):
        return Cyclotomic(tuple(-coefficient for coefficient in self.coefficients))

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        values = [0] * 4
        for i, a in enumerate(self.coefficients):
            for j, b in enumerate(other.coefficients):
                power = i + j
                values[power % 4] += (1 if power < 4 else -1) * a * b
        return Cyclotomic(tuple(values))

    def scale(self, factor):
        return Cyclotomic(tuple(factor * value for value in self.coefficients))


ZERO = Cyclotomic()
SIGNS = (-1, 1, 1, 1)
P = (2, 1, 1, 0)
Q_MODE = (1, 0, -1, 0)


def phase(power):
    index = power % 8
    return Cyclotomic(tuple((1 if index < 4 else -1) * int(i == index % 4) for i in range(4)))


def sine(angle):
    return ((phase(angle) - phase(-angle)) * phase(-2)).scale(Q(1, 2))


def lorentz_pair(left, right):
    return sum((a.scale(sign) * b for a, b, sign in zip(left, right, SIGNS)), ZERO)


def mode_sign(mode, sign):
    return tuple(sign * component for component in mode)


def scalar_stress_kernel(p, q):
    full = tuple(sine(a + b) for a, b in zip(p, q))
    relative = tuple(sine(a - b).scale(Q(1, 2)) for a, b in zip(p, q))
    norm = lorentz_pair(full, full)
    def metric_improvement(i, j):
        return norm.scale(SIGNS[i]) if i == j else ZERO

    tensor = tuple(tuple(
        relative[i] * relative[j] - (full[i] * full[j] - metric_improvement(i, j)).scale(Q(1, 4))
        for j in range(4)
    ) for i in range(4))
    return full, relative, tensor


def diagonal_matrix(values):
    return tuple(tuple(values[i] if i == j else 0 for j in range(3)) for i in range(3))


def jordan_entry(a, b, state):
    return sum(
        (Q(a[state][k] * b[k][state] + b[state][k] * a[k][state], 2) for k in range(3))
    )


def predicted_stress(state, amplitudes):
    coefficients = {}
    modes = tuple(
        (mode_sign(mode, sign), matrix) for mode, matrix in amplitudes for sign in (-1, 1)
    )
    for (p, a), (q, b) in product(modes, repeat=2):
        pv = tuple(sine(component) for component in p)
        qv = tuple(sine(component) for component in q)
        assert lorentz_pair(pv, pv) == lorentz_pair(qv, qv) == ZERO
        total, relative, tensor = scalar_stress_kernel(p, q)
        assert lorentz_pair(total, relative) == ZERO
        momentum = tuple((left + right) % 8 for left, right in zip(p, q))
        weight = jordan_entry(a, b, state) / 4
        for j in range(4):
            column = tuple(tensor[k][j] for k in range(4))
            assert lorentz_pair(total, column) == ZERO
            for i in range(4):
                key = (momentum, i, j)
                coefficients[key] = coefficients.get(key, ZERO) + tensor[i][j].scale(weight)
    return coefficients


def einstein_symbol(momentum, field):
    norm = lorentz_pair(momentum, momentum)
    contracted = tuple(lorentz_pair(momentum, row) for row in field)
    double_contraction = lorentz_pair(momentum, contracted)
    return tuple(tuple(
        norm * field[i][j] - momentum[i] * contracted[j] - momentum[j] * contracted[i]
        + (double_contraction.scale(SIGNS[i]) if i == j else ZERO)
        for j in range(4)
    ) for i in range(4))


def check_periodic_preimage(stress):
    expected = {(4, 2, 2, 0), (4, 6, 6, 0), (2, 0, 6, 0), (6, 0, 2, 0)}
    nonzero_momenta = {momentum for (momentum, _, _), value in stress.items() if value != ZERO}
    assert nonzero_momenta == expected | {(0, 0, 0, 0)}
    for momentum in expected:
        value = tuple(tuple(stress[(momentum, i, j)] for j in range(4)) for i in range(4))
        covector = tuple(sine(component) for component in momentum)
        norm = lorentz_pair(covector, covector)
        if momentum in ((4, 2, 2, 0), (4, 6, 6, 0)):
            # The p self harmonic is non-null with squared covector norm two.
            assert norm == phase(0).scale(2)
            field = tuple(tuple(entry.scale(Q(1, 2)) for entry in row) for row in value)
        else:
            # The q self harmonic is null and the source is -R tensor R / 16.
            assert momentum in ((2, 0, 6, 0), (6, 0, 2, 0))
            assert norm == ZERO
            field = tuple(tuple(phase(0).scale(Q(SIGNS[i], 32)) if i == j else ZERO
                                for j in range(4)) for i in range(4))
        assert einstein_symbol(covector, field) == value


def shift(cell, axis, amount):
    return tuple((value + amount) % 8 if i == axis else value for i, value in enumerate(cell))


def cosine(mode, cell):
    exponent = sum(component * index for component, index in zip(mode, cell))
    return (phase(exponent) + phase(-exponent)).scale(Q(1, 2))


def centered(field, cell, axis):
    return (field(shift(cell, axis, 1)) - field(shift(cell, axis, -1))).scale(Q(1, 2))


def split_derivative(field, x, y, axis):
    return (
        field(shift(x, axis, 1), shift(y, axis, -1))
        - field(shift(x, axis, -1), shift(y, axis, 1))
    ).scale(Q(1, 4))


def point_split_stress(state, amplitudes):
    weights = tuple(
        (p, q, jordan_entry(a, b, state)) for (p, a), (q, b) in product(amplitudes, repeat=2)
    )

    @cache
    def bilocal(x, y):
        return sum(((cosine(p, x) * cosine(q, y)).scale(weight) for p, q, weight in weights), ZERO)

    def diagonal(cell):
        return bilocal(cell, cell)

    def second(cell, i, j):
        return centered(lambda point: centered(diagonal, point, i), cell, j)

    def point(cell, i, j):
        kinetic = -split_derivative(
            lambda x, y: split_derivative(bilocal, x, y, j), cell, cell, i
        )
        improvement = second(cell, i, j)
        if i == j:
            wave = sum((second(cell, k, k).scale(sign) for k, sign in enumerate(SIGNS)), ZERO)
            improvement -= wave.scale(SIGNS[i])
        return kinetic + improvement.scale(Q(1, 4))

    return point


def check():
    first = diagonal_matrix((1, -1, -1))
    second = ((0, 1, 0), (1, 0, 0), (0, 0, -1))
    amplitudes = ((P, first), (Q_MODE, second))
    for amplitude in amplitudes:
        assert predicted_stress(0, (amplitude,)) == predicted_stress(2, (amplitude,))
    left = predicted_stress(0, amplitudes)
    right = predicted_stress(2, amplitudes)
    check_periodic_preimage(left)
    k = (3, 1, 0, 0)
    total, _, _ = scalar_stress_kernel(P, Q_MODE)
    assert total[0] == total[1] != ZERO
    assert lorentz_pair(total, total) == ZERO
    assert left[(k, 2, 2)] == left[(k, 3, 3)] == ZERO
    assert right[(k, 2, 2)] == phase(0).scale(Q(1, 8))
    assert right[(k, 3, 3)] == right[(k, 2, 3)] == ZERO
    assert all(left[(key, i, j)] == right[(key, i, j)] for key, i, j in left if key == (0, 0, 0, 0))
    for state, prediction in ((0, left), (2, right)):
        stress = point_split_stress(state, amplitudes)
        for cell in ((0, 0, 0, 0), (1, 2, 3, 4), (7, 1, 6, 0), (2, 0, 0, 0)):
            for i, j in product(range(4), repeat=2):
                expected = sum((
                    phase(sum(a * b for a, b in zip(momentum, cell))) * value
                    for (momentum, row, column), value in prediction.items() if (row, column) == (i, j)
                ), ZERO)
                assert stress(cell, i, j) == expected
            for j in range(4):
                exact_divergence = sum((
                    centered(lambda point: stress(point, i, j), cell, i).scale(sign)
                    for i, sign in enumerate(SIGNS)
                ), ZERO)
                assert exact_divergence == ZERO
    print("The point-split stress is conserved on the exact massless matter modes.")
    print("Both input states have the same isolated-mode stresses and mean stress.")
    print("After the same mean subtraction, only the first state admits a periodic preimage.")
    print("Their null screen differences disagree by 1/8 in the positive Fourier coefficient.")


if __name__ == "__main__":
    check()
