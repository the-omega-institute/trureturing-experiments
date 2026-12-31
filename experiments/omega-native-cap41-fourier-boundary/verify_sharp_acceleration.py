"""Local sharp constant for the native two-increment matrix inequality."""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path
import sys

root = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_sharp_acceleration.py stationary-cap41-native.py")
kernel = Path(sys.argv[1]).resolve()
verifier = root / "verify_separator.py"
sys.argv = [str(verifier), str(kernel)]
checked = run_path(str(verifier))
compose = checked["compose"]
difference = checked["difference"]
gram = checked["gram"]
subsets = checked["subsets"]
terms = checked["terms"]
identity = checked["identity"]


def energies(g, h):
    first = difference(g, identity)
    second = difference(compose(h, g), g)
    a = gram(difference(second, first))
    b = tuple(tuple(x + y for x, y in zip(left, right))
              for left, right in zip(gram(first), gram(second)))
    return a, b


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c + 2 * b * d, a * d + b * c


def determinant(matrix, subset):
    x = y = 0
    for permutation, sign in terms[subset]:
        value = (1, 0)
        for i, j in zip(subset, permutation):
            value = multiply(value, matrix[i][j])
        x += sign * value[0]
        y += sign * value[1]
    return x, y


def nonnegative(a, b):
    if a >= 0 and b >= 0:
        return True
    if a <= 0 and b <= 0:
        return False
    return a * a >= 2 * b * b if a >= 0 else 2 * b * b >= a * a


count = 0
for g in checked["representatives"]:
    for h in checked["group"]:
        a, b = energies(g, h)
        test = tuple(tuple((3 * (x - y), 2 * y) for x, y in zip(left, right))
                     for left, right in zip(a, b))
        for subset in subsets:
            assert nonnegative(*determinant(test, subset))
            count += 1
assert count == 108000

a, b = energies(*(checked["alphabet"][j] for j in (2, 41)))
indices = (0, 1, 2, 3)
det_b = sum(sign * prod(b[i][j] for i, j in zip(indices, p))
            for p, sign in terms[indices])
assert det_b == 2304
# det(A-tB) and the proposed polynomial have the same leading coefficient det(B).
# Four exact evaluations determine their difference, which has degree at most three.
for t in indices:
    value = sum(sign * prod(a[i][j] - t * b[i][j] for i, j in zip(indices, p))
                for p, sign in terms[indices])
    assert value == det_b * (t - 1) ** 2 * ((t - 1) ** 2 - Q(8, 9))
print("The bound 1 - 2 sqrt(2)/3 is sharp for the local two-increment inequality.")
