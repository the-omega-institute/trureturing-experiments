from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    native = run_path(str(Path(__file__).with_name(
        "orthogonal-state-independent-echo-replay.py"
    )))
action = native["action"]
dot = native["dot"]
multiply = native["multiply"]
conjugate = native["conjugate"]
catalogue = tuple(native["gate"](index) for index in range(64))
primes = (2, 3, 5, 7, 11, 13)


def coefficient_bounds(prime):
    t = Fraction(prime - 1, prime + 1)
    log_low = 2 * sum(t ** (2 * k + 1) / (2 * k + 1) for k in range(64))
    log_high = log_low + 2 * t**129 / (129 * (1 - t * t))
    scale = 10**15
    root_floor = isqrt(prime * scale * scale)
    root_low = Fraction(root_floor, scale)
    root_high = Fraction(root_floor + 1, scale)
    lower = log_low / root_high
    upper = log_high / root_low
    million = 10**6
    enclosure = Fraction(lower * million // 1, million)
    assert enclosure <= lower < upper < enclosure + Fraction(1, million)
    return enclosure, enclosure + Fraction(1, million)


def guarded_cells(normal):
    cells = defaultdict(list)
    for index, (left, right) in enumerate(catalogue):
        first = action(left, right, normal)
        second = action(left, right, first)
        inverse = action(*catalogue[index ^ 63], normal)
        assert second == inverse
        assert dot(normal, first) == dot(first, second) == dot(normal, inverse)
        if dot(normal, first) == Fraction(1, 2):
            tangent = tuple(a - b for a, b in zip(multiply(left, normal), multiply(normal, right)))
            # The two rotating components use the imaginary triples of the rotors.
            u = (0, *left[1:])
            v = (0, *right[1:])
            rotating = tuple((a + Fraction(4, 3) * b) / 2
                             for a, b in zip(normal, multiply(multiply(u, normal), v)))
            assert dot(rotating, rotating) == Fraction(1, 3)
            assert dot(tangent, tangent) == 1
            assert any(tangent[:2]) or any(rotating[:2])
            signs = tuple(1 - 2 * (index >> shift & 1) for shift in range(5, -1, -1))
            cells[first[:2]].append(signs)
    assert sum(map(len, cells.values())) == 24
    vectors = {cell: tuple(map(sum, zip(*rows))) for cell, rows in cells.items()}
    assert not any(map(sum, zip(*vectors.values())))
    return cells, vectors


def weight_bounds(vectors, coefficients):
    lower = upper = Fraction(0)
    exact = [0] * len(primes)
    for vector in vectors:
        low = sum(weight * bounds[weight < 0] for weight, bounds in zip(vector, coefficients))
        high = sum(weight * bounds[weight > 0] for weight, bounds in zip(vector, coefficients))
        if low >= 0:
            sign = 1
            lower += low
        elif high <= 0:
            sign = -1
            lower -= high
        else:
            sign = 0
        upper += max(abs(low), abs(high))
        exact = [total + sign * value for total, value in zip(exact, vector)]
    return lower, upper, tuple(exact)


def main():
    axis_units = {tuple(sign * value for value in axis)
                  for axis, sign in product(native["BASIS"], (-1, 1))}
    half_units = {tuple(Fraction(sign, 2) for sign in signs)
                  for signs in product((-1, 1), repeat=4)}
    units = axis_units | half_units
    coefficients = tuple(coefficient_bounds(prime) for prime in primes)
    maxima = {tuple(Fraction(value, 2) for value in (sign, sign * axis_i, sign, -sign))
              for sign, axis_i in product((-1, 1), repeat=2)}

    other_bounds = []
    winner_bounds = []
    for left, right in catalogue:
        for rotor in (left, right):
            assert multiply(rotor, rotor) == tuple(-value for value in conjugate(rotor))
    for normal in units:
        cells, vectors = guarded_cells(normal)
        lower, upper, sign_vector = weight_bounds(vectors.values(), coefficients)
        assert lower > 0
        if normal == native["ONE"]:
            assert sorted(map(len, cells.values())) == [12, 12]
            assert set(vectors.values()) == {(4, 0, 0, -4, 0, 0), (-4, 0, 0, 4, 0, 0)}
        if normal in maxima:
            assert sign_vector == (-4, 4, 4, 4, 4, 4)
            winner_bounds.append(lower)
        else:
            other_bounds.append(upper)
    assert len(winner_bounds) == 4 and len(other_bounds) == 20
    assert min(winner_bounds) > max(other_bounds)
    print("PASS: all 1,536 native inverses and guards, with 24 positive bias coefficients.")
    print("PASS: certified prime weights give exactly four maximizing signed starts.")


if __name__ == "__main__":
    main()
