"""Exact checks for the n=3 stationary null-convergence topology question.

The script has no external dependencies. It checks the Bass--Guivarc'h
degrees and evaluates the words in the explicit Heisenberg packing.
"""

import json


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def bass_guivarch_degree(lower_central_ranks):
    """Return D = sum_i i*rank(Gamma_i/Gamma_{i+1})."""
    return sum(index * rank for index, rank in enumerate(lower_central_ranks, 1))


IDENTITY = (0, 0, 0)
GENERATORS = {
    "X": (1, 0, 0),
    "x": (-1, 0, 0),
    "Y": (0, 1, 0),
    "y": (0, -1, 0),
}


def multiply(left, right):
    a, b, c = left
    x, y, z = right
    return a + x, b + y, c + z + a * y


def evaluate(word):
    point = IDENTITY
    for letter in word:
        point = multiply(point, GENERATORS[letter])
    return point


def commutator(first_power, second_power):
    return "X" * first_power + "Y" * second_power + "x" * first_power + "y" * second_power


def heisenberg_certificate(radius):
    """Pack distinct H(Z) elements into a word ball of the requested radius.

    H(Z) uses X=(1,0,0), Y=(0,1,0), Z=[X,Y]=(0,0,1). For
    c=m*q+r, [X^m,Y^q][X^r,Y] has central coordinate c and word length at
    most 6m-2. Adding X^aY^b gives the 8m-2 bound.
    """
    m = (radius + 2) // 8
    require(m >= 1, ("radius must allow a nonempty packing", radius))
    max_center_length = 0
    center_points = set()
    for c in range(m * m):
        quotient, remainder = divmod(c, m)
        word = commutator(m, quotient) + commutator(remainder, 1)
        point = evaluate(word)
        require(point == (0, 0, c), ("central coordinate", c, point))
        center_points.add(point)
        max_center_length = max(max_center_length, len(word))

    max_prefix_length = 0
    horizontal_points = set()
    for a in range(m + 1):
        for b in range(m + 1):
            word = "X" * a + "Y" * b
            point = evaluate(word)
            require(point == (a, b, a * b), ("prefix coordinates", a, b, point))
            horizontal_points.add(point[:2])
            max_prefix_length = max(max_prefix_length, len(word))

    # Center multiplication preserves (a,b) and adds c, so the counts multiply.
    packed = len(horizontal_points) * len(center_points)
    max_length = max_prefix_length + max_center_length
    require(packed == (m + 1)**2 * m**2, ("packed count", radius))
    require(max_length <= 8 * m - 2 <= radius, ("word length", radius, max_length))
    return {
        "radius": radius,
        "m": m,
        "distinct_elements": packed,
        "max_constructed_word_length": max_length,
    }


def main():
    degrees = {
        "finite": bass_guivarch_degree(()),
        "Z": bass_guivarch_degree((1,)),
        "Z^3": bass_guivarch_degree((3,)),
        "Heisenberg": bass_guivarch_degree((2, 1)),
    }
    require(degrees == {"finite": 0, "Z": 1, "Z^3": 3, "Heisenberg": 4},
            ("Bass--Guivarc'h degrees", degrees))
    result = {
        "bass_guivarch": degrees,
        "heisenberg_certificates": [
            heisenberg_certificate(radius) for radius in (6, 13, 14, 42, 82, 402)
        ],
    }
    print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
