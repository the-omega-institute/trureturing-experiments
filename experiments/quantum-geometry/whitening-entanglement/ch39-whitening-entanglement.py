"""Exact phase checks for Walsh whitening and path–side entanglement."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


GEOMETRY = Path(__file__).resolve().parent.parent
side = run_path(str(GEOMETRY / "walsh-quantum-side-clock" / "walsh_quantum_side_clock.py"))
walsh = run_path(str(GEOMETRY / "walsh-state-selected-clock" / "walsh_state_selected_clock.py"))
det2 = side["determinant"]
psd2 = side["positive_semidefinite"]
scale = side["scale"]
subtract = side["difference"]
trace_product = side["trace_product"]

I2 = side["IDENTITY"]
ZERO = scale(0, I2)
U = ((1, 0), (0, -1))
A = scale(Q(1, 5), ((4, 1), (1, 1)))
P_LOW = scale(Q(1, 5), ((1, -2), (-2, 4)))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, column)) for column in zip(*right))
        for row in left
    )


def transpose(matrix):
    return tuple(zip(*matrix))


def plus(left, right):
    return subtract(left, scale(-1, right))


def blocks(top_left, top_right, bottom_left, bottom_right):
    return tuple(a + b for a, b in zip(top_left, top_right)) + tuple(
        a + b for a, b in zip(bottom_left, bottom_right)
    )


def path_partial_transpose(matrix):
    return tuple(
        tuple(matrix[(j // 2) * 2 + i % 2][(i // 2) * 2 + j % 2] for j in range(4))
        for i in range(4)
    )


def conjugate(frame, matrix):
    return multiply(frame, multiply(matrix, transpose(frame)))


def verify_phase(a, u, maximum, eta):
    b = conjugate(u, a)
    assert u == transpose(u) and multiply(u, u) == I2
    assert all(psd2(s) and det2(s) > 0 and trace_product(I2, s) == 1 for s in (a, b))
    # Both extremal inequalities are positive semidefinite and singular.
    for first, second in ((a, b), (b, a)):
        endpoint = subtract(scale(maximum, first), second)
        assert psd2(endpoint) and det2(endpoint) == 0

    visibility = 1 - eta
    state = scale(Q(1, 2), blocks(a, scale(visibility, multiply(a, u)),
                                scale(visibility, multiply(u, a)), b))
    partial = path_partial_transpose(state)
    flipped = conjugate(blocks(I2, ZERO, ZERO, u), partial)
    assert flipped == scale(Q(1, 2), blocks(a, scale(visibility, b),
                                          scale(visibility, b), a))

    # The unnormalized path Hadamard gives an exact rational congruence.
    plus_block = plus(a, scale(visibility, b))
    minus_block = subtract(a, scale(visibility, b))
    path_hadamard = blocks(I2, I2, I2, scale(-1, I2))
    assert conjugate(path_hadamard, flipped) == blocks(plus_block, ZERO, ZERO, minus_block)
    assert psd2(plus_block)
    assert det2(minus_block) == det2(a) * (1 - maximum * visibility) * (
        1 - visibility / maximum
    )

    separable = psd2(minus_block)
    assert separable == (maximum * visibility <= 1)
    whitens = eta >= 2 / (maximum + 1)
    if not separable:
        assert det2(minus_block) < 0
    return separable, whitens


def verify_whitener(eta, b):
    """Check a single fixed side POVM followed by Walsh-label retention."""
    high = conjugate(U, P_LOW)
    odds = (2 - eta) / eta
    mix = (3 - odds) / (2 * (odds + 1))
    assert 0 <= mix <= 1
    effect_zero = scale(Q(5, 8), plus(scale(1 - mix, P_LOW), scale(mix, high)))
    effect_one = conjugate(U, effect_zero)
    rejected = subtract(subtract(I2, effect_zero), effect_one)
    assert rejected == ((Q(3, 4), 0), (0, 0))
    assert all(psd2(f) for f in (effect_zero, effect_one, rejected))

    acceptance = tuple(
        tuple(trace_product(state, effect) for effect in (effect_zero, effect_one))
        for state in (A, b)
    )
    expected_success = Q(4, 5) * (1 - eta / 2) * (eta / 2)
    for label in walsh["LABELS"]:
        row = walsh["pinched_walsh_row"](label, eta)
        accepted = tuple(
            mass * acceptance[label[0]][measured_spin]
            for (measured_spin, _), mass in zip(walsh["LABELS"], row)
        )
        assert sum(accepted) == expected_success > 0
        assert tuple(mass / expected_success for mass in accepted) == walsh["whiten"](row)
    return expected_success


def main():
    b = conjugate(U, A)
    assert multiply(A, b) != multiply(b, A)
    assert trace_product(subtract(scale(3, A), b), P_LOW) == 0

    cases = (
        (Q(2, 5), False, False, None),
        (Q(1, 2), False, True, Q(3, 20)),
        (Q(3, 5), False, True, Q(21, 125)),
        (Q(2, 3), True, True, Q(8, 45)),
        (Q(3, 4), True, True, Q(3, 16)),
        (Q(1), True, True, None),
    )
    for eta, separable, whitens, success in cases:
        assert verify_phase(A, U, Q(3), eta) == (separable, whitens)
        if success is not None:
            assert verify_whitener(eta, b) == success
        line = f"M=3, eta={eta}, separable={separable}, whitening feasible={whitens}"
        if success is not None:
            line += f", fixed-POVM success={success}"
        print(line)

    diagonal = ((Q(2, 3), 0), (0, Q(1, 3)))
    swap = ((0, 1), (1, 0))
    assert verify_phase(diagonal, swap, Q(2), Q(1, 2)) == (True, False)
    assert verify_phase(diagonal, swap, Q(2), Q(2, 3)) == (True, True)
    print("M=2, eta=1/2 is separable at equality and whitening is infeasible.")

    for eta, has_overlap in ((Q(7, 12), False), (Q(3, 5), True)):
        maximum = (2 - eta) / eta
        boundary_state = ((maximum / (maximum + 1), 0), (0, 1 / (maximum + 1)))
        assert verify_phase(boundary_state, swap, maximum, eta) == (has_overlap, True)
        assert ((2 - eta) * (1 - eta) <= eta) == has_overlap
    print("Rational overlap controls place 2-sqrt(2) between 7/12 and 3/5.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the exact replay with Python assertions enabled.")
    main()
