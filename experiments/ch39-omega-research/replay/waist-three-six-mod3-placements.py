"""Check the finite three-adic edge-placement constraint for targets 4 and 6."""

from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path


def reduce_vector(vector, prime):
    return tuple(value.numerator * pow(value.denominator, -1, prime) % prime for value in vector)


def valuation_at_three(number):
    valuation = 0
    while number % 3 == 0:
        number //= 3
        valuation += 1
    return valuation


def placements(moves, final_axis):
    for moved in combinations(range(1, 7), moves):
        vertex, tangent, normal = 1, 2, 3
        for edge in range(1, 7):
            if edge in moved:
                vertex, tangent = tangent, vertex
            tangent, normal = normal, tangent
        if vertex == final_axis:
            yield moved


def main():
    geometry = run_path(str(Path(__file__).with_name("waist-three-six-all-clock-sectors.py")))
    for target in (4, 6):
        model, vertices, cosines, incoming, outgoing, _, _ = geometry["target_geometry"](target)
        start, finish = vertices[0], vertices[-1]
        initial_tangent = model["cross"](start, incoming)
        assert reduce_vector(start, 3) == (2, 0, 0) and reduce_vector(finish, 3) == (1, 0, 0)
        assert reduce_vector(incoming, 3) == (0, 0, 1)
        assert reduce_vector(initial_tangent, 3) == (0, 1, 0)
        assert reduce_vector(outgoing, 3) == (0, 1, 0)
        assert all(cosine.denominator % 3 for cosine in cosines)
        assert tuple(valuation_at_three(cosine.numerator) for cosine in cosines) == (1, 2, 1)
        assert reduce_vector(start, 2) == (1, 0, 0) and reduce_vector(finish, 2) == (0, 1, 0)
        assert reduce_vector(incoming, 2) == (0, 0, 1)
        assert reduce_vector(initial_tangent, 2) == (0, 1, 0)
        reset = prod(cosines)
        assert reset.denominator % 2 and reset.numerator % 8 == 4

    expected = ((1, 2, 3), (1, 2, 5), (1, 4, 5), (2, 3, 4),
                (2, 3, 6), (2, 5, 6), (3, 4, 5), (4, 5, 6))
    assert tuple(placements(3, 1)) == expected
    assert tuple(placements(1, 2)) == ((1,), (3,), (5,))
    print("Both fixed frames and all edge placements at primes 2 and 3 verified.")


if __name__ == "__main__":
    main()
