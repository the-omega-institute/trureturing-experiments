"""Check the native Pell readout's sharp full-code total-variation obstruction."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


I = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
BINARY_LABELS = tuple(product((-1, 1), repeat=2))


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(lrow, rrow, strict=True))
                 for lrow, rrow in zip(left, right, strict=True))


def scale(factor, matrix):
    return tuple(tuple(factor * value for value in row) for row in matrix)


def check_projectors(left, right, parity, multiply, trace):
    # The pair stores the real and imaginary coefficient matrices of 4P.
    projectors = {
        (a, b): (add(I, scale(a*b, parity)), add(scale(a, left), scale(b, right)))
        for a, b in BINARY_LABELS
    }
    for (a, b), (real, imag) in projectors.items():
        assert tuple(zip(*real)) == real and tuple(zip(*imag)) == scale(-1, imag)
        assert projectors[-a, -b] == (real, scale(-1, imag))
        assert trace(real) == 4 and trace(imag) == 0
        assert add(multiply(real, real), scale(-1, multiply(imag, imag))) == scale(4, real)
        assert add(multiply(real, imag), multiply(imag, real)) == scale(4, imag)

        ideal = {}
        native = {}
        for label, (effect_real, effect_imag) in projectors.items():
            rr = trace(multiply(real, effect_real))
            ii = trace(multiply(imag, effect_imag))
            ideal[label] = Fraction(rr - ii, 16)
            native[label] = Fraction(rr, 16)
        assert ideal == {label: int(label == (a, b)) for label in BINARY_LABELS}
        assert native == {
            label: Fraction(1, 2) if label in ((a, b), (-a, -b)) else 0
            for label in BINARY_LABELS
        }
        assert sum(abs(native[label] - ideal[label]) for label in BINARY_LABELS) / 2 == Fraction(1, 2)


def main():
    here = Path(__file__).resolve().parent
    native = run_path(str(here / "ch39-folded-pell-preparation.py"))
    pinching = run_path(str(here / "ch39-folded-pell-positive-pinching.py"))
    quaternion = run_path(str(here.parents[1] / "quantum-geometry" / "replay"
                              / "folded-singlet-herald-transport.py"))
    multiply, trace = pinching["multiply"], pinching["trace"]
    product_quaternion = quaternion["quaternion_product"]
    _, i, j, k = I
    left_z = scale(-1, tuple(zip(*(product_quaternion(k, q) for q in I))))
    left_x = tuple(zip(*(product_quaternion(j, q) for q in I)))
    right_z = scale(-1, tuple(zip(*(product_quaternion(q, k) for q in I))))
    right_x = tuple(zip(*(product_quaternion(q, i) for q in I)))

    for axis in (left_z, left_x, right_z, right_x):
        assert multiply(axis, axis) == scale(-1, I)
        assert tuple(zip(*axis)) == scale(-1, axis)
    assert multiply(left_z, left_x) == scale(-1, multiply(left_x, left_z))
    assert multiply(right_z, right_x) == scale(-1, multiply(right_x, right_z))

    gates, recipes = native["folded_controls"]()
    assert len(gates) == 64
    for gate in gates.values():
        assert all(type(value) is int for row in gate for value in row)
    for (right, left), (u, v, signs) in zip(
        product((right_z, right_x), (left_z, left_x)), recipes, strict=True
    ):
        assert multiply(left, right) == multiply(right, left)
        parity = native["pullback"](gates[u, v], signs)
        assert parity == scale(-1, multiply(left, right))
        check_projectors(left, right, parity, multiply, trace)

    print("Four exact native parities match the complex spinor products.")
    print("Sixteen rank-one probe states certify the sharp real-readout TV gap of 1/2.")
    print("The native parity followed by a fair sign attains it and is exact on real inputs.")


if __name__ == "__main__":
    main()
