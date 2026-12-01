"""Enclose the continuous zeta argument at twelve fixed dyadic heights."""

from argparse import ArgumentParser
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import comb, factorial, isqrt
from pathlib import Path
import sys


# Use the published fixed-point primitives without creating a local bytecode file.
sys.dont_write_bytecode = True
spec = spec_from_file_location("integer_hardy", Path(__file__).with_name(
    "ch39-integer-hardy-readout.py"
))
hardy = module_from_spec(spec)
spec.loader.exec_module(hardy)
Ball, UNIT, ONE, ZERO = hardy.Ball, hardy.UNIT, hardy.ONE, hardy.ZERO
integer, log_integer, times = hardy.integer, hardy.log_integer, hardy.times

# Input: the HEIGHTS tuple in ch39-prime-only-window-endpoints.py at 81a588da.
HEIGHTS = (
    ("58850-2^-20", 61708697599, 2**20),
    ("58850+2^-20", 61708697601, 2**20),
    ("e1-", 7898843997425, 2**27),
    ("e1+", 7898843997937, 2**27),
    ("e2-", 15797746643271, 2**28),
    ("e2+", 15797746643783, 2**28),
    ("e3-", 31595677209597, 2**29),
    ("e3+", 31595677211645, 2**29),
    ("e4-", 63191588501641, 2**30),
    ("e4+", 63191588501769, 2**30),
    ("58854-2^-20", 61712891903, 2**20),
    ("58854+2^-20", 61712891905, 2**20),
)
AXES = ("Re+", "Im+", "Re-", "Im-")
MAX_DEPTH = 16
REPORT_SCALE = 10**10


def atan_small(x):
    """Enclose atan(x) for |x| <= 1/2 by its alternating series."""
    if max(abs(x.lo), abs(x.hi)) > UNIT // 2:
        raise ArithmeticError("atan series outside its certified range")
    minus_square = -x.square()
    term, total = x, ZERO
    for j in range(32):
        total += term.scale(1, 2 * j + 1)
        term *= minus_square
    error = max(-term.lo, term.hi)
    radius = -(-error // 65)
    return total + Ball(-radius, radius)


# Machin's identity, with both small arctangents enclosed above.
PI = atan_small(ONE.scale(1, 5)).scale(16) - atan_small(ONE.scale(1, 239)).scale(4)


def atan_rational(numerator, denominator):
    if numerator < 0:
        return -atan_rational(-numerator, denominator)
    if numerator > denominator:
        return PI.scale(1, 2) - atan_rational(denominator, numerator)
    if 2 * numerator > denominator:
        return PI.scale(1, 4) + atan_small(
            ONE.scale(numerator - denominator, numerator + denominator)
        )
    return atan_small(ONE.scale(numerator, denominator))


def phase(angle):
    # The integer estimate selects a quadrant only. Subtraction uses the full PI interval.
    quadrant = (angle.lo + angle.hi + PI.lo // 2) // PI.lo
    small = angle - PI.scale(quadrant, 2)
    if max(abs(small.lo), abs(small.hi)) > UNIT:
        raise ArithmeticError("phase series outside its certified range")
    cosine, sine, term = ONE, ZERO, ONE
    for j in range(1, 33):
        term = (term * small).scale(1, j)
        if j % 2:
            sine += term.scale((-1)**(j // 2))
        else:
            cosine += term.scale((-1)**(j // 2))
    # The integral remainder of exp(i*x) has modulus <= 1/33! on |x| <= 1.
    radius = -(-UNIT // factorial(33))
    error = Ball(-radius, radius)
    rotations = (cosine, sine, -cosine, -sine)
    return rotations[-quadrant % 4] + error, rotations[(1 - quadrant) % 4] + error


def prime_factors(cutoff):
    factors = list(range(cutoff + 1))
    for prime in range(2, isqrt(cutoff) + 1):
        if factors[prime] == prime:
            for multiple in range(prime * prime, cutoff + 1, prime):
                if factors[multiple] == multiple:
                    factors[multiple] = prime
    return factors


def bernoulli_coefficients(order):
    numbers = [Fraction(1)]
    for n in range(1, 2 * order + 1):
        numbers.append(-sum(comb(n + 1, j) * numbers[j] for j in range(n)) / (n + 1))
    return [numbers[n] / factorial(n) for n in range(2, 2 * order + 1, 2)]


def polynomial(coefficients, x):
    value = coefficients[-1]
    for coefficient in reversed(coefficients[:-1]):
        value = value * x + coefficient
    return value


def power(x, exponent):
    value = ONE
    for _ in range(exponent):
        value *= x
    return value


class HorizontalModel:
    def __init__(self, cutoff, order, degree):
        self.cutoff, self.order, self.degree = cutoff, order, degree
        self.bernoulli = bernoulli_coefficients(order)
        self.factors = prime_factors(cutoff)
        self.primes = [n for n in range(2, cutoff + 1) if self.factors[n] == n]
        self.logs = [ZERO] * (cutoff + 1)
        self.weights = [ONE] * (cutoff + 1)
        for n in range(2, cutoff + 1):
            prime = self.factors[n]
            if prime == n:
                self.logs[n] = log_integer(n)
                # p^(-5/4) = 1 / (p * sqrt(sqrt(p))).
                self.weights[n] = integer(n).sqrt().sqrt().scale(n).reciprocal()
            else:
                self.logs[n] = self.logs[prime] + self.logs[n // prime]
                self.weights[n] = self.weights[prime] * self.weights[n // prime]
        root = integer(cutoff).sqrt()
        taylor_factor = power(self.logs[cutoff].scale(3, 4), degree + 1).scale(
            1, factorial(degree + 1)
        )
        self.sum_error = (root.scale(2) * taylor_factor).hi
        self.last_error = (root.reciprocal() * taylor_factor).hi
        self.last_coefficients = [self.weights[cutoff]]
        for j in range(1, degree + 1):
            self.last_coefficients.append(
                (self.last_coefficients[-1] * self.logs[cutoff]).scale(1, j)
            )

    def horizontal(self, height):
        cutoff, order, degree = self.cutoff, self.order, self.degree
        phases = [(ONE, ZERO)] * (cutoff + 1)
        real = [ONE] + [ZERO] * degree
        imag = [ZERO] * (degree + 1)
        for n in range(2, cutoff + 1):
            prime = self.factors[n]
            if prime == n:
                phases[n] = phase(-(height * self.logs[n]))
            else:
                phases[n] = times(phases[prime], phases[n // prime])
            if n == cutoff:
                break
            re, im = phases[n]
            weight, log = self.weights[n], self.logs[n]
            real[0] += re * weight
            imag[0] += im * weight
            for j in range(1, degree + 1):
                weight = (weight * log).scale(1, j)
                real[j] += re * weight
                imag[j] += im * weight

        ratio = (height.square() + integer((2 * order + 1)**2)).sqrt() * (
            PI.scale(2 * cutoff).reciprocal()
        )
        em_error = (
            integer(cutoff).sqrt() * power(ratio, 2 * order)
        ).scale(8, 4 * order - 1).hi
        error_radius = self.sum_error + em_error
        error = Ball(-error_radius, error_radius)

        def enclose(sigma):
            x = ONE.scale(5, 4) - sigma
            delta = sigma - ONE
            inverse_norm = (delta.square() + height.square()).reciprocal()
            tail_re = ONE.scale(1, 2) + (delta * inverse_norm).scale(cutoff)
            tail_im = -(height * inverse_norm).scale(cutoff)
            rising = (sigma.scale(1, cutoff), height.scale(1, cutoff))
            for k, coefficient in enumerate(self.bernoulli, 1):
                tail_re += rising[0].scale(coefficient.numerator, coefficient.denominator)
                tail_im += rising[1].scale(coefficient.numerator, coefficient.denominator)
                if k < order:
                    for shift in (2 * k - 1, 2 * k):
                        rising = times(rising, ((sigma + integer(shift)).scale(1, cutoff),
                                                height.scale(1, cutoff)))
            amplitude = polynomial(self.last_coefficients, x) + Ball(
                -self.last_error, self.last_error
            )
            tail = times(phases[cutoff], (amplitude * tail_re, amplitude * tail_im))
            return polynomial(real, x) + tail[0] + error, polynomial(imag, x) + tail[1] + error

        return enclose, ratio.hi, em_error


def signed_coordinates(value):
    real, imag = value
    return real, imag, -real, -imag


def cover(enclose, right, left, depth=0):
    """Yield certified closed segments in descending sigma order."""
    coordinates = signed_coordinates(enclose(Ball(left, right)))
    axis = max(range(4), key=lambda j: coordinates[j].lo)
    margin = coordinates[axis].lo
    if margin > 0:
        yield right, left, axis, margin
        return
    if depth == MAX_DEPTH:
        raise ArithmeticError(f"no half-plane on [{Fraction(left, UNIT)}, {Fraction(right, UNIT)}]")
    middle = (left + right) // 2
    yield from cover(enclose, right, middle, depth + 1)
    yield from cover(enclose, middle, left, depth + 1)


def rational_upper(endpoint, scale):
    return str(Fraction(-(-endpoint * scale // UNIT), scale))


def certify(model, label, numerator, denominator, coarse_pieces):
    height = ONE.scale(numerator, denominator)
    enclose, ratio, em_error = model.horizontal(height)
    index, margin, pieces = 0, None, []
    step = (3 * UNIT // 2) // coarse_pieces
    for start in range(2 * UNIT, UNIT // 2, -step):
        for right, left, axis, lower in cover(enclose, start, start - step):
            difference = (axis - index) % 4
            if difference == 2:
                raise ArithmeticError(f"{label}: opposite half-planes at shared endpoint")
            index += -1 if difference == 3 else difference
            margin = lower if margin is None else min(margin, lower)
            pieces.append({"sigma_left": str(Fraction(left, UNIT)), "axis": AXES[axis]})

    # Multiplying by i^(-index) makes the endpoint's certified coordinate real positive.
    endpoint = signed_coordinates(enclose(Ball(UNIT // 2, UNIT // 2)))
    rotated_real, rotated_imag = endpoint[index % 4], endpoint[(index + 1) % 4]
    if rotated_real.lo <= 0:
        raise ArithmeticError(f"{label}: could not enclose the final phase")
    quotient = rotated_imag * rotated_real.reciprocal()
    small_arg = Ball(atan_rational(quotient.lo, UNIT).lo, atan_rational(quotient.hi, UNIT).hi)
    value = ONE.scale(index, 2) + small_arg * PI.reciprocal()
    # The displayed rational endpoints strictly enclose even an exact grid value.
    lo = -(-value.lo * REPORT_SCALE // UNIT) - 1
    hi = value.hi * REPORT_SCALE // UNIT + 1
    turns = (lo + REPORT_SCALE) // (2 * REPORT_SCALE)
    if not (
        (2 * turns - 1) * REPORT_SCALE < lo <= hi < (2 * turns + 1) * REPORT_SCALE
        and 20 * (hi - lo) < REPORT_SCALE
    ):
        raise ArithmeticError(f"{label}: phase bound too wide or principal change unresolved")
    signed_lower = margin * REPORT_SCALE // UNIT
    if signed_lower <= 0:
        raise ArithmeticError(f"{label}: reported half-plane margin rounded to zero")
    return {
        "label": label,
        "t": str(Fraction(numerator, denominator)),
        "S_interval": [str(Fraction(lo, REPORT_SCALE)), str(Fraction(hi, REPORT_SCALE))],
        "principal_arg_turns": turns,
        "final_half_plane_index": index,
        "min_signed_coordinate_lower": str(Fraction(signed_lower, REPORT_SCALE)),
        "em_ratio_upper": rational_upper(ratio, REPORT_SCALE),
        "em_remainder_upper": rational_upper(em_error, 10**16),
        "segments": pieces,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recheck", action="store_true",
                        help="change the cutoff, Euler–Maclaurin order, Taylor degree and mesh")
    args = parser.parse_args()
    cutoff, order, degree, coarse_pieces = (16384, 28, 45, 16) if args.recheck else (12288, 52, 42, 8)
    model = HorizontalModel(cutoff, order, degree)
    rows = [certify(model, label, n, d, coarse_pieces) for label, n, d in HEIGHTS]
    print(json.dumps({
        "fixed_point_bits": UNIT.bit_length() - 1,
        "cutoff": cutoff,
        "prime_count": len(model.primes),
        "em_order": 2 * order,
        "horizontal_degree": degree,
        "dirichlet_polynomial_error_upper": rational_upper(model.sum_error, 10**16),
        "cutoff_amplitude_error_upper": rational_upper(model.last_error, 10**16),
        "endpoints": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
