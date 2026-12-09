"""Verify the finite generators and signed descent in the charge calculation."""

from itertools import product
from pathlib import Path
from runpy import run_path


proof = run_path(str(Path(__file__).with_name('native-quotient-two-parameter-optimum-replay.py')))
compose = proof['compose']
one = (2, 0, 0, 0)
i, j, k = (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2)
minus_one = (-2, 0, 0, 0)
left_231, right_231 = (1, -1, 1, -1), (1, 1, 1, -1)


def inverse(unit):
    return unit[0], *(-value for value in unit[1:])


assert compose(compose(right_231, i), inverse(right_231)) == inverse(k)
assert compose(compose(left_231, k), inverse(left_231)) == i
assert compose(compose(left_231, i), inverse(left_231)) == inverse(j)
assert compose(compose(compose(i, j), inverse(i)), inverse(j)) == minus_one

hurwitz = {tuple(2 * sign * (axis == index) for axis in range(4))
           for index, sign in product(range(4), (-1, 1))}
hurwitz.update(product((-1, 1), repeat=4))
generated = {one}
while True:
    extended = generated | {compose(unit, step) for unit, step in product(generated, (left_231, k))}
    if extended == generated:
        break
    generated = extended
assert generated == hurwitz
print('PASS. One native address and the guarded stabilizer supply the claimed left and right generators.')
print('The central left sign is a quaternion commutator.')
