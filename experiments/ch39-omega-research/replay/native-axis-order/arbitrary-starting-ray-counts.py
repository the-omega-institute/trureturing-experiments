"""Compare the cube-incidence formula with the original depth-two gate enumeration."""
from collections import Counter
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

model = run_path(str(Path(__file__).with_name("even-depth-frame-harmonics.py")))
dot, multiply = model["dot"], model["multiply"]
vertices = tuple(product((-1, 1), repeat=3))


def conjugate(q):
    a, b, c, d = q
    return a, -b, -c, -d


def incidence(x):
    norm_squared = dot(x, x)
    count = 0
    for left in vertices:
        image = multiply(multiply(conjugate(x), (0, *left)), x)
        assert image[0] == 0
        count += sum(dot(image[1:], right) == -norm_squared for right in vertices)
    return count


def canonical(x):
    return gcd(*x) == 1 and next((a for a in x if a), 0) > 0


def main():
    words = [model["endpoint_word"](bits) for bits in range(64)]
    right_words = [conjugate(word) for word in words]
    single_side = Counter()
    for real, *imaginary in words:
        if abs(real) == 2:
            single_side[tuple(a // real for a in imaginary)] += 1
    assert single_side == Counter({vertex: 4 for vertex in vertices})

    maximizing = {
        x for x in product((-1, 0, 1), repeat=4)
        if canonical(x) and sum(a != 0 for a in x) in (1, 2, 4)
    }
    assert len(maximizing) == 24
    histogram = Counter()
    examples = {}
    for x in product(range(-5, 6), repeat=4):
        if canonical(x):
            count = incidence(x)
            assert (count == 24) == (x in maximizing)
            histogram[count] += 1
            examples.setdefault(count, x)
    assert histogram == {0: 5016, 2: 576, 4: 288, 12: 1024, 24: 24}
    trials = maximizing | set(examples.values()) | {(1, 2, 0, 0), (1, 2, 3, 4)}
    for x in trials:
        hits = model["event_spectrum"](x, words, right_words)[0]
        assert hits == 16 * incidence(x)
    assert incidence((1, 1, 0, 0)) == 24 and incidence((1, 2, 3, 4)) == 0
    print("Bounded integer ray counts", dict(sorted(histogram.items())))
    print("Direct 4,096-address replays", len(trials))


if __name__ == "__main__":
    main()
