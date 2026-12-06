"""Exact shell-pair and cutoff tests for the centered scalar source."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


source = run_path(str(
    Path(__file__).resolve().parents[1] / "scalar-spin2-source" / "ch39-scalar-spin2-source.py"
))
ZERO = source["ZERO"]
sine = source["sine"]
phase = source["phase"]
lorentz_pair = source["lorentz_pair"]
einstein_symbol = source["einstein_symbol"]

SINE_SQUARE = (0, Q(1, 2), 1, Q(1, 2))
STRICT = (Q(1), Q(1, 2), Q(1, 2), Q(1, 2))
CUTOFF = (Q(1), Q(1, 3), Q(2, 3), Q(2, 3))


def angles_sum(p, q):
    return tuple((a + b) % 8 for a, b in zip(p, q))


def shell_norm(angles, ratios):
    squared = [ratio**2 * SINE_SQUARE[angle % 4] for angle, ratio in zip(angles, ratios)]
    return sum(squared[1:]) - squared[0]


def centered_zero(angles):
    return all(angle % 4 == 0 for angle in angles)


def covector(angles, ratios):
    return tuple(sine(angle).scale(ratio) for angle, ratio in zip(angles, ratios))


def kernel(p, q, ratios):
    total = covector(angles_sum(p, q), ratios)
    relative = tuple(sine(a - b).scale(ratio / 2) for a, b, ratio in zip(p, q, ratios))
    norm = lorentz_pair(total, total)
    assert lorentz_pair(total, relative) == ZERO
    metric_signs = (-1, 1, 1, 1)
    tensor = tuple(tuple(
        relative[i] * relative[j]
        - (total[i] * total[j] - (norm.scale(metric_signs[i]) if i == j else ZERO)).scale(Q(1, 4))
        for j in range(4)
    ) for i in range(4))
    return total, tensor


def period_eight_test():
    modes = tuple(mode for mode in product(range(4), repeat=4) if shell_norm(mode, STRICT) == 0)
    triples = 0
    nonzero_null_checks = 0
    for p, q in product(modes, repeat=2):
        r = angles_sum(p, q)
        if shell_norm(r, STRICT) != 0:
            continue
        triples += 1
        assert any(centered_zero(mode) for mode in (p, q, r))
        if not centered_zero(r):
            assert all(entry == ZERO for row in kernel(p, q, STRICT)[1] for entry in row)
            nonzero_null_checks += 1
    assert triples > nonzero_null_checks > 0

    # Moving all four phase angles by pi gives the other temporal and spatial branches.
    zero_base = (0, 0, 0, 0)
    nonzero_base = (1, 2, 2, 0)
    assert shell_norm(nonzero_base, STRICT) == 0
    for alias in product((0, 4), repeat=4):
        for q in (nonzero_base, angles_sum(nonzero_base, alias)):
            _, tensor = kernel(angles_sum(zero_base, alias), q, STRICT)
            assert all(entry == ZERO for row in tensor for entry in row)
    print(f"Strict CFL grid: {len(modes)} shell modes modulo pi, {triples} shell triples,"
          f" {nonzero_null_checks} zero kernels at nonzero null output.")


def cutoff_test():
    p = (1, 1, 0, 2)
    q = (1, 1, 2, 0)
    r = angles_sum(p, q)
    assert sum(ratio**2 for ratio in STRICT[1:]) == Q(3, 4)
    assert sum(ratio**2 for ratio in CUTOFF[1:]) == 1
    assert all(shell_norm(mode, CUTOFF) == 0 for mode in (p, q, r))
    assert not any(centered_zero(mode) for mode in (p, q, r))
    assert r == (2, 2, 2, 2)

    modes = (p, q, tuple(-a for a in p), tuple(-a for a in q))
    cross_pairs = [(a, b) for a, b in product(modes, repeat=2) if angles_sum(a, b) == r]
    assert cross_pairs == [(p, q), (q, p)]
    momentum, tensor = kernel(p, q, CUTOFF)

    # The two real screen vectors below have squared lengths 2 and 18.
    screen = ((0, 0, -1, 1), (0, 4, -1, -1))
    assert all(sum((component.scale(v) for component, v in zip(momentum, vector)), ZERO) == ZERO
               for vector in screen)

    def screen_difference(values):
        diagonals = [
            sum((values[i][j].scale(vector[i] * vector[j]) for i, j in product(range(4), repeat=2)),
                ZERO).scale(Q(1, sum(v * v for v in vector)))
            for vector in screen
        ]
        return diagonals[0] - diagonals[1]

    for i, j in product(range(4), repeat=2):
        basis = tuple(tuple(phase(0).scale(int((k, l) == (i, j) or (l, k) == (i, j)))
                            for l in range(4)) for k in range(4))
        assert screen_difference(einstein_symbol(momentum, basis)) == ZERO
    # Both ordered cosine pairs contribute weight 1/4.
    assert screen_difference(tensor).scale(Q(1, 2)) == phase(0).scale(Q(1, 9))
    print("CFL equality fixture: +r Fourier screen difference is 1/9, outside the periodic image.")


def massive_test():
    mass_squared = Q(1, 8)
    modes = tuple(
        mode for mode in product(range(4), repeat=4)
        if shell_norm(mode, STRICT) == -mass_squared
    )
    triples = 0
    for p, q in product(modes, repeat=2):
        r = angles_sum(p, q)
        if shell_norm(r, STRICT) == 0:
            assert centered_zero(r)
            triples += 1
    assert triples > 0

    # The shell is massive for both inputs and massless at the output.
    p = (2, 2, 2, 2)
    q = (1, 2, 0, 0)
    r = angles_sum(p, q)
    assert shell_norm(p, STRICT) == shell_norm(q, STRICT) == -Q(1, 4)
    assert shell_norm(r, STRICT) == 0 and not centered_zero(r)
    assert all(entry == ZERO for row in kernel(p, q, STRICT)[1] for entry in row)
    print("A positive mass preserves the null-kernel cancellation at its own CFL equality.")


if __name__ == "__main__":
    period_eight_test()
    cutoff_test()
    massive_test()
