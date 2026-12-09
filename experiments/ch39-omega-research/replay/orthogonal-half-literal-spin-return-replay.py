"""Verify positive and negative Spin(4) lifts with matching normal clocks."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    base = run_path(str(Path(__file__).with_name("orthogonal-half-literal-arc-replay.py")))
one, i, j, k = basis = base["basis"]
half, roots, regular, mul, star, dot, canonical = (
    base[key] for key in ("half", "roots", "regular", "multiply", "conjugate",
                         "dot", "canonical_step")
)
spin_numerators = [(3, *(int(2 * entry) for entry in d[1:])) for d in roots]


def trace(source, word):
    path = [source]
    left = right = one
    for index in word:
        x = path[-1]
        s = spin_numerators[index]
        path.append(mul(x, roots[index]))
        assert path[-1] in regular and dot(x, path[-1]) == half
        left = mul(mul(mul(x, s), star(x)), left)
        right = mul(star(s), right)
    common_scale = isqrt(12 ** len(word))
    assert common_scale ** 2 == 12 ** len(word)
    return path, left, right, common_scale


def verify_pair(source, negative_word, positive_word):
    negative, left, right, scale = trace(source, negative_word)
    assert negative[-1] == source
    assert left == right == (-scale, 0, 0, 0)
    positive, left, right, scale = trace(source, positive_word)
    assert positive[-1] == source
    assert left == right == (scale, 0, 0, 0)
    for x, y, z, w in zip(negative, negative[1:], positive, positive[1:]):
        projection = (*x[:2], *y[:2])
        comparison = (*z[:2], *w[:2])
        assert projection == comparison or projection == tuple(-entry for entry in comparison)
    return negative, positive


verify_pair(one, (0, 1, 1, 1, 1, 1, 1, 7), (0, 1, 1, 7, 2, 2, 4, 7))
print("PASS: matched eight-arc returns at 1 have Spin(4) factors (-1,-1) and (1,1).")


def integral_hurwitz(value):
    doubled = tuple(2 * entry for entry in value)
    if any(entry.denominator != 1 for entry in doubled):
        return False
    return len({int(entry) % 2 for entry in doubled}) == 1


def every_prefix_integral(path, vector):
    for x, y in zip(path, path[1:]):
        vector = canonical(x, y, vector)
        if not integral_hurwitz(vector):
            return False
    return True


for source, index in product((j, k), range(8)):
    d = roots[index]
    inverse = roots.index(star(d))
    negative, positive = verify_pair(source, (index,) * 6, (index,) * 3 + (inverse,) * 3)
    tangent_basis = [e for e in basis if e != source]
    normal_sum = tuple(a + b for a, b in zip(source, negative[1]))
    for coefficients in product(range(3), repeat=3):
        value = tuple(sum(a * e[column] for a, e in zip(coefficients, tangent_basis))
                      for column in range(4))
        enabled = int(2 * dot(normal_sum, value)) % 3 == 0
        assert every_prefix_integral(negative, value) == enabled
        assert every_prefix_integral(positive, value) == enabled
print("PASS: all 16 equatorial pairs match six-arc clocks and all 432 tangent guard residues.")
