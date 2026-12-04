"""Compute the full two-descent bound for the reflected waist returns."""

from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
from runpy import run_path


def prime_factors(number):
    factors = []
    divisor = 2
    while divisor * divisor <= number:
        if number % divisor == 0:
            factors.append(divisor)
            while number % divisor == 0:
                number //= divisor
        divisor = 3 if divisor == 2 else divisor + 2
    if number > 1:
        factors.append(number)
    return factors


def square_class(value, prime):
    """Encode v mod 2 and the unit class in Q_p*/Q_p*² by XOR bits."""
    numerator, denominator = value.numerator, value.denominator
    assert numerator
    parity = 0
    while numerator % prime == 0:
        numerator //= prime
        parity ^= 1
    while denominator % prime == 0:
        denominator //= prime
        parity ^= 1
    modulus = 8 if prime == 2 else prime
    unit = numerator * pow(denominator, -1, modulus) % modulus
    if prime == 2:
        return parity ^ {1: 0, 3: 2, 5: 4, 7: 6}[unit]
    return parity ^ (0 if pow(unit, (prime - 1) // 2, prime) == 1 else 2)


def local_image(a, d, prime):
    r = d*d - a*a
    # The first two Kummer coordinates determine the third.
    image = {(0, 0)}

    def include(first, second):
        image.update({(x ^ first, y ^ second) for x, y in image})

    # At (0,0) replace x by the product of the two nonzero root differences.
    include(square_class(d*d*r, prime), square_class(-d*d, prime))
    point_x, point_y = d*(d + a), a*d*(d + a)
    assert point_y**2 == point_x * (point_x-d*d) * (point_x-r)
    include(square_class(point_x, prime), square_class(point_x-d*d, prime))

    expected_size = 8 if prime == 2 else 4
    roots = (0, d*d, r)
    rng = Random(prime)
    if len(image) != expected_size:
        for _ in range(4000):
            root = rng.choice(roots)
            depth = rng.randrange(-3, 12)
            unit = rng.randrange(1, 64 * prime)
            if unit % prime == 0:
                continue
            x = root + unit * Fraction(prime)**depth
            if x in roots:
                continue
            first, second, third = (square_class(x - root, prime) for root in roots)
            if first ^ second ^ third == 0:
                include(first, second)
                if len(image) == expected_size:
                    break
    assert len(image) == expected_size, (a, d, prime, image)
    return image


def divisors(primes):
    values = [1]
    for prime in primes:
        values += [prime * value for value in values]
    return values


def sum_of_two_squares(number):
    real, imag = 1, 0
    for prime in prime_factors(number):
        if prime % 4 == 3:
            while number % prime**2 == 0:
                real, imag = prime * real, prime * imag
                number //= prime**2
            assert number % prime
            continue
        for first in range(1, isqrt(prime) + 1):
            second = isqrt(prime - first**2)
            if first**2 + second**2 == prime:
                break
        else:
            raise AssertionError(prime)
        while number % prime == 0:
            real, imag = first*real - second*imag, first*imag + second*real
            number //= prime
    assert number == 1
    return real, imag


def square_root_at_two(number, precision):
    multiplier = 1
    while number % 4 == 0:
        number //= 4
        multiplier *= 2
    assert number % 8 == 1
    root = 1
    for exponent in range(3, precision + 1):
        if (root*root - number) % (2**exponent):
            root += 2**(exponent - 2)
        assert (root*root - number) % (2**exponent) == 0
    # Further lifts preserve all bits below 2**(precision-1).
    return multiplier * root


def certified_square_classes(forms, prime, known_digits):
    # An approximate nonzero form determines its unit only if enough
    # p-adic digits remain after its valuation is removed.
    unit_digits = 3 if prime == 2 else 1
    assert all(form % prime**(known_digits - unit_digits + 1) != 0 for form in forms)
    return tuple(square_class(form, prime) for form in forms)


def lift_odd_root(root, number, prime, precision):
    assert (root*root - number) % prime == 0 and root % prime
    inverse = pow(2*root, -1, prime)
    power = prime
    for _ in range(1, precision):
        root += power * ((number - root*root) // power * inverse % prime)
        power *= prime
    assert (root*root - number) % power == 0
    return root


def local_tangent_classes(a, d, prime, ell0, k0):
    """Evaluate the three tangent forms on the class (1,-1,-1)."""
    r = d*d - a*a
    if prime % 4 == 1:
        # A point at infinity. Choose the sign for which all three forms are units.
        for base in range(2, prime):
            i = pow(base, (prime - 1) // 4, prime)
            if i*i % prime == prime - 1:
                break
        if (-ell0-k0*i) % prime == 0:
            i = -i
        forms = (2*i, -ell0-k0*i, i)
        assert all(form % prime for form in forms)
        return certified_square_classes(forms, prime, 1)
    elif prime == 2:
        ell = 0 if r % 8 == 1 else 32
        precision = 36
        q = -square_root_at_two(d*d - ell*ell, precision)
        k = square_root_at_two(r - ell*ell, precision)
        forms = (k-q, r-ell0*ell-k0*k, d-q)
        return certified_square_classes(forms, 2, precision-1)
    elif a % prime == 0:
        # Take ell=0, q=-d and k congruent to d.
        precision = 6
        k = lift_odd_root(d % prime, r, prime, precision)
        forms = (k+d, r-k0*k, 2*d)
        return certified_square_classes(forms, prime, precision)
    else:
        assert d % prime != 0 and r % prime == 0
        assert ell0 % prime == k0 % prime == 0
        # Take ell=-ell0 and k=-k0. The first and third forms are units.
        assert (d*d-ell0**2) % prime == d*d % prime
        first, third = certified_square_classes((d-k0, 2*d), prime, 1)
        return first, square_class(2*r, prime), third


def hilbert_bit(first, second, prime):
    valuation_first = first & 1
    valuation_second = second & 1
    if prime != 2:
        return (valuation_first * valuation_second * ((prime - 1) // 2)
                + valuation_first * (second >> 1)
                + valuation_second * (first >> 1)) % 2
    unit_first = 1 + (first & 6)
    unit_second = 1 + (second & 6)
    return (((unit_first - 1) // 2) * ((unit_second - 1) // 2)
            + valuation_first * ((unit_second**2 - 1) // 8)
            + valuation_second * ((unit_first**2 - 1) // 8)) % 2


def cassels_pairing(a, d, primes, classes):
    r = d*d - a*a
    ell0, k0 = sum_of_two_squares(r)
    assert ell0**2 + k0**2 == r
    local_values = {
        p: local_tangent_classes(a, d, p, ell0, k0) for p in primes
    }
    obstructions = []
    for first, second in classes:
        # At infinity take ell=0, q=-d, k=sqrt(r), making every form positive.
        negatives = []
        for prime, tangents in local_values.items():
            other = [square_class(value, prime) for value in (first, second, first*second)]
            if sum(hilbert_bit(x, y, prime) for x, y in zip(tangents, other)) % 2:
                negatives.append(prime)
        if len(negatives) % 2:
            obstructions.append(((first, second), negatives))
    # The identity class and the covering class pair trivially.
    assert all(pair not in {(1, -1), (1, 1)} for pair, _ in obstructions)
    return (ell0, k0), obstructions


def selmer_classes(a, d):
    # The supports group by the root differences d², r, a². They are disjoint.
    a_primes = prime_factors(a)
    d_primes = prime_factors(d)
    r_primes = prime_factors(d - a)
    r_primes = sorted(set(r_primes + prime_factors(d + a)))
    primes = sorted(a_primes + d_primes + r_primes)
    assert len(set(primes)) == len(primes)
    local_checks = [(p, local_image(a, d, p)) for p in sorted(set(primes) | {2})]
    survivors = []
    for from_a, from_d, from_r in product(
        divisors(a_primes), divisors(d_primes), divisors(r_primes)
    ):
        # At infinity the sign of the first coordinate is always positive.
        first = from_d * from_r
        for sign in (1, -1):
            second = sign * from_a * from_d
            if all((square_class(first, p), square_class(second, p)) in image
                   for p, image in local_checks):
                survivors.append((first, second))
    assert len(survivors) > 0 and len(survivors) & (len(survivors) - 1) == 0
    return survivors, tuple(p for p, _ in local_checks)


def descent(a, d):
    r = d*d - a*a
    survivors, primes = selmer_classes(a, d)
    assert isqrt(r)**2 != r
    for p in (7, 11):
        if a*d*r % p == 0:
            continue
        count = 1
        for x in range(p):
            value = x*(x-d*d)*(x-r) % p
            if value == 0:
                count += 1
            elif pow(value, (p - 1) // 2, p) == 1:
                count += 2
        assert count == 8
        break
    else:
        raise AssertionError("No torsion bound")
    print(f"good torsion prime {p}, Selmer size {len(survivors)}, "
          f"rank <= {len(survivors).bit_length() - 3}, "
          f"reflected class in Selmer: {(1, -1) in survivors}")
    representation, obstructions = cassels_pairing(a, d, primes, survivors)
    print("sum of squares", representation)
    assert (1, -1) in survivors
    assert obstructions, "No obstruction for the reflected covering"
    witness, negative_primes = obstructions[0]
    print("nontrivial Cassels pairing", witness, negative_primes)
    return len(survivors), witness, negative_primes


if __name__ == "__main__":
    here = Path(__file__).parent
    core = run_path(str(here / "waist-right-loop-correction.py"))
    geometry = run_path(str(here / "waist-four-four-direct-scan.py"))["geometry"]
    add, scale, dot = (core[name] for name in ("add", "scale", "dot"))
    cases = (
        (Fraction(3, 14), -1, Fraction(22057931, 82054325), 16, (697, 697), [41]),
        (Fraction(3, 14), 1, Fraction(24979941, 58356325), 16, (859251145, 10455),
         [3, 41, 246557]),
        (Fraction(1, 3), -1, Fraction(156228, 296225), 16, (1105, 3995), [2, 13, 47]),
        (Fraction(1, 3), 1, Fraction(10283080732, 16164702025), 32, (2237329, 2237329),
         [41, 197, 277]),
    )
    for first, mounting, expected_delta, size, witness, negative_primes in cases:
        start, end, (u3, u1) = geometry(first, mounting, core)
        difference = add(start, scale(-1, end))
        reflected = add(u1, scale(-2*dot(u1, difference)/dot(difference, difference),
                                  difference))
        delta = abs(dot(u3, reflected))
        assert delta == expected_delta
        print(first, mounting, delta)
        assert descent(delta.numerator, delta.denominator) == (size, witness, negative_primes)
