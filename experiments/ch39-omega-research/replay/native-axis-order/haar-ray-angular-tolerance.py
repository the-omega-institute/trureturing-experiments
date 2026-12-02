"""Replay the native weights and the inner-product identity on rational rays."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

model = run_path(str(Path(__file__).with_name("even-depth-frame-harmonics.py")))
dot, multiply = model["dot"], model["multiply"]


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def main():
    # Each word here is four times a unit quaternion.
    words = [model["endpoint_word"](address) for address in range(64)]
    assert all(dot(q, q) == 16 for q in words)
    counts = Counter()
    rays = [(1, 0, 0, 0), (1, 1, 0, 0), (1, 2, 3, 4), (1, -1, 1, -1)]
    for left, right in product(words, repeat=2):
        counts[tuple(sorted((abs(left[0]), abs(right[0]))))] += 1
        right_bar = conjugate(right)
        for ray in rays:
            image = multiply(multiply(left, ray), right_bar)
            twice = multiply(multiply(left, image), right_bar)
            norm = dot(ray, ray)
            first = Fraction(dot(ray, image), 16 * norm)
            second = Fraction(dot(ray, twice), 256 * norm)
            # Use signed scalar parts because the word representatives are signed.
            assert second == (Fraction(left[0] * right[0], 4) * first
                              + 1 - Fraction(left[0]**2 + right[0]**2, 8))
    assert counts == {(0, 0): 576, (0, 2): 1536, (0, 4): 384,
                      (2, 2): 1024, (2, 4): 512, (4, 4): 64}
    print("4,096 address pairs, six exact weights, 16,384 rational ray checks")


if __name__ == "__main__":
    main()
