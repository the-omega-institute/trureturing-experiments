"""Exact finite standing-mode and homogeneous-line fixture.

Run with Python 3. The optional path argument selects the pinned #2226
Wick algebra. An auxiliary oscillator supplies the homogeneous canonical
pair. The vertices are finite fixtures for the contraction rules.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


WICK_SHA = "b7d6c41ead11c1821b566ee9a384d8cd6fc7ddca305a2f1c02fe58ed2556cb75"
ZERO = (0, 0)
SCALAR = "scalar"
TENSOR = "tensor"
HOMOGENEOUS = "homogeneous"


def momentum_sum(vectors):
    return tuple(sum(vector[axis] for vector in vectors) for axis in range(2))


def signed(vector, sign):
    return tuple(sign * component for component in vector)


def standing_signs(vectors):
    return [
        signs
        for signs in product(*((1,) if vector == ZERO else (-1, 1) for vector in vectors))
        if momentum_sum([signed(vector, sign) for vector, sign in zip(vectors, signs)]) == ZERO
    ]


def edge_momenta(left, right):
    left_edge = signed(momentum_sum(left), -1)
    right_edge = signed(momentum_sum(right), -1)
    assert momentum_sum([left_edge, right_edge]) == ZERO
    return left_edge, right_edge


def check_signs_and_reflection(wick):
    k, ell = (1, 0), (0, 1)
    assert standing_signs((ZERO, k, k)) == [(1, -1, 1), (1, 1, -1)]
    assert standing_signs((k, k, ell, ell)) == [
        (a, -a, b, -b) for a, b in product((-1, 1), repeat=2)
    ]
    assert standing_signs((ZERO, k, ell)) == []
    for a, b in product((-1, 1), repeat=2):
        left, right = (signed(k, a), signed(k, -a)), (signed(ell, b), signed(ell, -b))
        assert edge_momenta(left, right) == (ZERO, ZERO)

    left, right = (k, ell), (signed(k, -1), signed(ell, -1))
    internal = edge_momenta(left, right)
    assert internal == ((-1, -1), (1, 1))
    assert internal[0] in tuple(signed(internal[1], sign) for sign in (-1, 1))
    assert sum(component**2 for component in internal[0]) == 2
    print("Standing signs force a zero line for opposite pairs and opposite edge labels on a nonzero cut.")

    triad = k, ell, (-1, -1)
    choices = standing_signs(triad)
    assert choices == [(-1, -1, -1), (1, 1, 1)]
    assert len({frozenset((vector, signed(vector, -1))) for vector in triad}) == 3

    # Keep the common 1/sqrt(8) factor outside the unnormalized tensor sum.
    standing_state = {
        tuple(sorted(signed(vector, sign) for vector, sign in zip(triad, signs))): wick["Number"](Q(1))
        for signs in product((-1, 1), repeat=3)
    }
    coefficient = wick["Number"](Q(2, 3), Q(-1, 5))
    vertex = {
        (tuple(sorted(signed(vector, sign) for vector in triad)), ()): coefficient
        for sign in (-1, 1)
    }
    vacuum = {(): wick["Number"](Q(1))}
    image = wick["action"](vertex, vacuum)
    numerator = wick["ZERO"]
    for state, weight in standing_state.items():
        numerator += weight.conjugate() * wick["matrix_element"](state, image)
    denominator = sum(wick["occupation_norm_factor"](state) for state in standing_state)
    assert numerator == 2 * coefficient and denominator == 8
    assert (numerator.conjugate() * numerator).real / denominator == (
        coefficient.conjugate() * coefficient
    ).real / 2
    print("The two reflected travelling triples give a standing amplitude b/sqrt(2).")


def check_magnus(wick):
    add, multiply, adjoint = wick["add"], wick["normal_product"], wick["adjoint"]
    action, number, imaginary = wick["action"], wick["Number"], wick["I"]
    ns = ((SCALAR,), (SCALAR,))
    nt = ((TENSOR,), (TENSOR,))
    field = {
        ns: number(Q(1)),
        ((TENSOR, TENSOR), ()): number(Q(1, 2)),
        ((), (TENSOR, TENSOR)): number(Q(1, 2)),
    }
    x = {((HOMOGENEOUS,), ()): number(Q(1)), ((), (HOMOGENEOUS,)): number(Q(1))}
    p = {((HOMOGENEOUS,), ()): imaginary * Q(1, 2), ((), (HOMOGENEOUS,)): imaginary * Q(-1, 2)}
    early, late = multiply(x, field), multiply(p, field)
    assert early == adjoint(early) and late == adjoint(late)

    commutator = add((multiply(late, early), 1), (multiply(early, late), -1))
    squared = multiply(field, field)
    assert commutator == add((squared, -1 * imaginary))
    assert all(HOMOGENEOUS not in a + b for a, b in commutator)
    lower = {word: value for word, value in squared.items() if len(word[0]) + len(word[1]) < 4}
    highest = add((squared, 1), (lower, -1))
    assert lower == {((), ()): number(Q(1, 2)), ns: number(Q(1)), nt: number(Q(1))}
    assert highest and all(len(word[0]) + len(word[1]) == 4 for word in highest)

    # The degree-four symbol obtained when no homogeneous line is contracted.
    # For one homogeneous leg at each vertex, keeping both legs is equivalent
    # to replacing the X/P product by its jointly normal-ordered product.
    normal_xp = {}
    for (a, b), lhs in p.items():
        for (c, d), rhs in x.items():
            word = tuple(sorted(a + c)), tuple(sorted(b + d))
            normal_xp = add((normal_xp, 1), ({word: lhs * rhs}, 1))
    zero_line_deleted = add(
        (multiply(normal_xp, squared), 1), (multiply(squared, normal_xp), -1)
    )
    assert not zero_line_deleted

    cross_word = tuple(sorted((SCALAR, TENSOR, TENSOR))), (SCALAR,)
    assert highest[cross_word] == number(Q(1))
    common_modes = tuple(sorted((SCALAR, TENSOR)))
    genuine = {(common_modes, common_modes): number(Q(3, 7))}
    correction = add((lower, Q(1, 2)))
    omega_two = add(
        (commutator, Q(-1, 2)),
        (correction, -1 * imaginary),
        (genuine, -1 * imaginary),
    )
    assert omega_two == add((highest, Q(1, 2) * imaginary), (genuine, -1 * imaginary))
    assert omega_two[cross_word] == Q(1, 2) * imaginary
    assert omega_two[(common_modes, common_modes)] == Q(-3, 7) * imaginary
    assert adjoint(omega_two) == add((omega_two, -1))

    # Compute the second coefficient of exp(-i lambda^2 (H4+H2))
    # exp(-i lambda Q) exp(-i lambda P) independently with occupation ladders.
    total = add((early, 1), (late, 1))
    for state in ((), (SCALAR,), (TENSOR,), common_modes, (HOMOGENEOUS, SCALAR)):
        initial = {tuple(sorted(state)): number(Q(1))}
        first_p, first_q = action(early, initial), action(late, initial)
        direct = add(
            (action(early, first_p), Q(-1, 2)),
            (action(late, first_q), Q(-1, 2)),
            (action(late, first_p), -1),
            (action(add((genuine, 1), (correction, 1)), initial), -1 * imaginary),
        )
        logarithm = add((direct, 1), (action(total, action(total, initial)), Q(1, 2)))
        assert logarithm == action(omega_two, initial)
    print("Exact lower-degree subtraction preserves the homogeneous-line quartic and the genuine quartic.")
    print("Deleting the zero contraction removes the tree, and five occupation ladders verify the signs.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "wick_replay", nargs="?", type=Path,
        default=adjacent / "marked-radiation-weak-second-order/ch39-marked-radiation-weak-second-order.py",
    )
    source = parser.parse_args().wick_replay
    assert sha256(source.read_bytes()).hexdigest() == WICK_SHA
    wick = run_path(str(source))
    check_signs_and_reflection(wick)
    check_magnus(wick)


if __name__ == "__main__":
    main()
