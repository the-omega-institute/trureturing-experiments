"""Verify the dyadic angle harmonics using the relation zeta^64 = -1."""

from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path


registry = run_path(str(Path(__file__).with_name("orthogonal-native-waist-register-fractran-replay.py")))
degree = 64


def character(terms):
    coefficients = [0] * degree
    for exponent, coefficient in terms:
        wraps, power = divmod(exponent, degree)
        coefficients[power] += (-1 if wraps % 2 else 1) * coefficient
    return tuple(coefficients)


def multiply(left, right):
    return character((i + j, x * y) for i, x in enumerate(left) if x
                     for j, y in enumerate(right) if y)


def check_phase_order():
    primes = registry["address_a"]
    assert primes == (13, 11, 7, 5, 3, 2)
    for address in range(64):
        positive_divisor = prod(p for shift, p in enumerate(primes)
                                if address >> shift & 1 == 0)
        assert 30030 // positive_divisor == registry["encode"](address, 0, primes)


def check_harmonics():
    zero = (0,) * degree
    for bit in range(6):
        oscillation = 2 ** (5 - bit)
        alpha = -1 if bit < 5 else 1
        coefficient = character([(0, 2)])
        for lower in range(bit):
            shift = oscillation * 2**lower
            cosine = character([(shift, Q(1, 2)), (-shift, Q(1, 2))])
            coefficient = multiply(coefficient, cosine)

        scores = []
        for address in range(64):
            exponent = oscillation * (2 * address - 63)
            # i = zeta^32. The score is 2 F_j.
            scores.append(character([(32 + exponent, alpha), (32 - exponent, -alpha)]))
            residue = exponent % (2 * degree)
            assert residue not in (0, degree)
            sine_sign = 1 if residue < degree else -1
            assert -alpha * sine_sign == 1 - 2 * (address >> bit & 1)
        assert all(score == tuple(-x for x in scores[63 - address])
                   for address, score in enumerate(scores))
        assert tuple(map(sum, zip(*scores))) == zero
        for prime_bit in range(6):
            signed = tuple(
                tuple((1 - 2 * (address >> prime_bit & 1)) * value for value in row)
                for address, row in enumerate(scores)
            )
            gram = tuple(map(sum, zip(*signed)))
            assert gram == (tuple(64 * value for value in coefficient)
                            if prime_bit == bit else zero)
    print("PASS. All 64 exact sign readings, prime bit order, and six diagonal harmonic coefficients.")


if __name__ == "__main__":
    check_phase_order()
    check_harmonics()
