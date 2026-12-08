"""Exact trace-slice Weyl commutators in three canonical pairs."""

from fractions import Fraction
from math import factorial
from pathlib import Path
from runpy import run_path


NEIGHBOR = Path(__file__).absolute().parent.parent / "relative-weyl-repair"
poly = run_path(str(NEIGHBOR / "ch39-relative-weyl-repair.py"))
add = poly["add"]
multiply = poly["multiply"]
derivative = poly["derivative"]
coordinate = poly["coordinate"]
powers = poly["powers"]

PAIRS = ((0, 2), (1, 3), (4, 5))
COUNT = 6
ZERO_POWER = (0,) * COUNT


def contraction(left, right, order):
    if order == 0:
        return multiply(left, right)
    terms = {}
    for q, p in PAIRS:
        for i, j, sign in ((q, p, 1), (p, q, -1)):
            a, b = derivative(left, i), derivative(right, j)
            if a and b:
                terms = add(terms, contraction(a, b, order - 1), sign)
    return terms


def bracket(left, right, hbar):
    maximum = min(max(map(sum, left)), max(map(sum, right)))
    result = {}
    for order in range(1, maximum + 1, 2):
        factor = (-1) ** (order // 2) * (hbar / 2) ** (order - 1) / factorial(order)
        result = add(result, contraction(left, right, order), factor)
    return result


def slice_at_zero_trace(symbol):
    return {exponents: value for exponents, value in symbol.items() if not any(exponents[:2])}


def main():
    q1, q2, p1, p2, x, y = (coordinate(COUNT, i) for i in range(COUNT))
    q_total = add(q1, q2)
    shift = multiply(x, q_total)
    generator = add({}, multiply(shift, q_total), Fraction(1, 2))
    probe = multiply(powers(p1, 2), y)
    hbar = Fraction(5, 3)

    first = add(p1, shift)
    second = add(p2, shift)
    assert bracket(first, second, hbar) == {}
    assert slice_at_zero_trace(first) == p1 and slice_at_zero_trace(second) == p2
    for momentum in (p1, p2):
        assert bracket(generator, momentum, hbar) == shift
    assert bracket(generator, shift, hbar) == {}

    assert slice_at_zero_trace(bracket(generator, probe, Fraction(0))) == {}
    assert slice_at_zero_trace(bracket(generator, probe, hbar)) == {
        ZERO_POWER: -hbar**2 / 4
    }

    stable = add(multiply(q1, q2), powers(q_total, 4))
    for observable in (p1, p2, powers(p1, 3), probe, multiply(powers(y, 3), powers(p2, 4))):
        assert slice_at_zero_trace(bracket(stable, observable, hbar)) == {}

    # An odd degree-five term vanishes in every lower-order jet at the origin.
    # The centered fifth-order conjugate probe isolates its Weyl derivative.
    fifth = slice_at_zero_trace(bracket(powers(q1, 5), powers(p1, 5), hbar))
    assert fifth == {ZERO_POWER: Fraction(15, 2) * hbar**4}
    print("commuting rows, classical and Weyl slice action, and odd fifth jet verified")


if __name__ == "__main__":
    main()
