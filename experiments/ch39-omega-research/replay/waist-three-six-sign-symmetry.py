"""Check projective symmetries of the two fixed 3+6 polynomial systems."""

from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
MODEL = run_path(str(HERE / "waist-three-six-outer-projection.py"))


def pullback(ring, polynomial, inverse_axis, negate_c=False):
    degree = polynomial.degrees()[inverse_axis]
    assert degree % 2 == 0
    result = {}
    for exponents, coefficient in polynomial.to_dict().items():
        powers = list(exponents)
        powers[inverse_axis] = degree - exponents[inverse_axis]
        sign = (-1) ** (exponents[inverse_axis] + int(negate_c) * exponents[2])
        result[tuple(powers)] = sign * coefficient
    return ring.from_dict(result)


if __name__ == "__main__":
    for index in (4, 6):
        ring, reset, phase, _ = MODEL["equations"](index)
        transformations = ((0, True, 2, 1), (1, False, 5, -1), (2, False, 4, -1))
        for axis, negate_c, toggle, phase_sign in transformations:
            assert pullback(ring, reset, axis, negate_c) == reset
            for a, b, c, third, fifth in product((-1, 1), repeat=5):
                signs = (a, b, c, 1, third, fifth)
                changed = list(signs)
                changed[toggle] *= -1
                assert pullback(ring, phase(tuple(changed)), axis, negate_c) == phase_sign * phase(signs)
        print(index, "three independent projective involutions verified for all 32 sign charts.")
