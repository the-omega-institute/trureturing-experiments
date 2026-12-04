"""Sieve two-right-turn waist candidates without forming huge rational multiples."""

from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def division_seed(modulus):
    u, w = 6, 12
    b2, b4, b8 = -16, 24, -144
    fourth = (2*u**6 + b2*u**5 + 5*b4*u**4 + 10*b8*u**2
              + b2*b8*u + b4*b8)
    return [0, 1, 2*w % modulus, 2880 % modulus, 2*w*fourth % modulus]


def division_step(index, value, inverse, modulus):
    half = index//2
    left, center, right = value(half-1), value(half), value(half+1)
    following = value(half+2)
    if index % 2:
        return (following*center**3 - left*right**3) % modulus
    return (center*inverse*(following*left**2 - value(half-2)*right**2)) % modulus


def division_values(top, modulus):
    values = division_seed(modulus)
    inverse = pow(24, -1, modulus)
    for index in range(5, top+1):
        values.append(division_step(index, values.__getitem__, inverse, modulus))
    return values.__getitem__


def sparse_division_values(modulus):
    seed = division_seed(modulus)
    inverse = pow(24, -1, modulus)

    @lru_cache(maxsize=None)
    def value(index):
        if index < len(seed):
            return seed[index]
        return division_step(index, value, inverse, modulus)

    return value


def parameter_at(index, sign, value, modulus, inverse):
    z = value(index)
    x = (6*z*z-value(index-1)*value(index+1)) % modulus
    y = (value(index+2)*value(index-1)**2-value(index-2)*value(index+1)**2)
    y = (sign*y*inverse) % modulus
    return (y+2*x*z)*z % modulus, x*(x-2*z*z) % modulus


def valuation(value, prime):
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def obstructed(numerator, denominator, prime, digits):
    if not numerator or not denominator:
        return False
    top = valuation(numerator, prime)
    bottom = valuation(denominator, prime)
    if top != bottom:
        return (top-bottom) % 2 == 1
    numerator //= prime**top
    denominator //= prime**bottom
    norm = (2*numerator**2-numerator*denominator+denominator**2) % prime**(digits-top)
    return bool(norm) and valuation(norm, prime) % 2 == 1


class DyadicBall:
    """An exact rational center with absolute error in 2**precision Z_2."""

    def __init__(self, value, precision=180):
        value = Fraction(value)
        self.precision = precision
        if value:
            exponent = valuation(value.numerator, 2)-valuation(value.denominator, 2)
            self.valuation = min(exponent, precision)
        else:
            self.valuation = precision
        if self.valuation == precision:
            self.center = Fraction(0)
        else:
            scale = Fraction(2)**self.valuation
            unit = value/scale
            modulus = 2**(precision-self.valuation)
            self.center = (unit.numerator*pow(unit.denominator, -1, modulus) % modulus)*scale

    @staticmethod
    def coerce(other):
        return other if isinstance(other, DyadicBall) else DyadicBall(other)

    def __add__(self, other):
        other = self.coerce(other)
        return DyadicBall(self.center+other.center, min(self.precision, other.precision))

    __radd__ = __add__

    def __neg__(self):
        return DyadicBall(-self.center, self.precision)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        precision = min(self.precision+other.valuation, other.precision+self.valuation)
        return DyadicBall(self.center*other.center, precision)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        assert other.center
        inverse = DyadicBall(1/other.center, other.precision-2*other.valuation)
        return self*inverse

    def unit_mod_four(self):
        assert self.center and self.precision-self.valuation >= 2
        unit = self.center/Fraction(2)**self.valuation
        return unit.numerator*pow(unit.denominator, -1, 4) % 4


def real_parameter(point, sign):
    u, w = point
    assert not u.contains(0) and not (u-2).contains(0)
    value = (sign*w+2*u)/(u*(u-2))
    if value < 0:
        return False
    assert value > 0
    cosine = 1-2*value/(1+2*value*value)
    threshold = cosine**2*(1+cosine)-1
    if threshold < 0:
        return False
    assert threshold > 0 and 0 < cosine < 1
    return True


def add_point(left, right):
    if left is None:
        return right
    u, w = left
    v, z = right
    if left is right:
        slope = (3*u*u-8*u+12)/(2*w)
    else:
        slope = (z-w)/(v-u)
    coordinate = slope*slope+4-u-v
    return coordinate, slope*(u-coordinate)-w


def multiple(index, powers):
    point = None
    for bit, power in enumerate(powers):
        if index & (1 << bit):
            point = add_point(point, power)
    return point


def powers_of_two(point, top):
    powers = [point]
    for _ in range(1, top.bit_length()):
        powers.append(add_point(powers[-1], powers[-1]))
    return powers


def check_residue_formula(helpers):
    prime = 19
    modulus = prime*prime
    values = division_values(22, modulus)
    generator = (Fraction(6), Fraction(12))
    point = None
    for index in range(1, 21):
        point = helpers["add"](point, generator)
        if index < 2 or any(value.denominator % prime == 0 for value in point):
            continue
        u, w = point
        if u in (0, 2):
            continue
        for sign in (-1, 1):
            expected = (sign*w+2*u)/(u*(u-2))
            numerator, denominator = parameter_at(index, sign, values, modulus, pow(48, -1, modulus))
            a, b = expected.as_integer_ratio()
            assert (numerator*b-denominator*a) % modulus == 0


def main():
    ctx.prec = 256
    helpers = run_path(str(Path(__file__).with_name("waist-finite-norm-tests.py")))
    check_residue_formula(helpers)
    top = 5000
    remaining = {(index, sign) for index in range(241, top+1) for sign in (-1, 1)}
    for prime in helpers["inert_primes"](5000):
        if prime < 5:
            continue
        modulus = prime*prime
        values = division_values(top+2, modulus)
        inverse = pow(48, -1, modulus)
        remaining = {(index, sign) for index, sign in remaining
                     if not obstructed(*parameter_at(index, sign, values, modulus, inverse), prime, 2)}
    powers = powers_of_two((arb(6), arb(12)), top)
    survivors = [(index, sign) for index, sign in sorted(remaining)
                 if real_parameter(multiple(index, powers), sign)]
    assert len(survivors) == 21
    for prime in helpers["inert_primes"](200000):
        if prime < 5:
            continue
        modulus = prime**3
        values = sparse_division_values(modulus)
        inverse = pow(48, -1, modulus)
        survivors = [(index, sign) for index, sign in survivors
                     if not obstructed(*parameter_at(index, sign, values, modulus, inverse), prime, 3)]
    assert survivors == [(1186, 1), (1187, -1), (3098, 1), (3099, -1)]
    dyadic_powers = powers_of_two((DyadicBall(6), DyadicBall(12)), top)
    for index, sign in survivors:
        u, w = multiple(index, dyadic_powers)
        value = (sign*w+2*u)/(u*(u-2))
        assert value.unit_mod_four() == 3
    print("Certified rejection of every real admissible candidate for 241 <= |n| <= 5000.")


if __name__ == "__main__":
    main()
