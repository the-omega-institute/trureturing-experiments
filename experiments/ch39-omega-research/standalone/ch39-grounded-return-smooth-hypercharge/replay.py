"""Replay the finite return statistics with integer and rational arithmetic."""

from fractions import Fraction
import hashlib
import json
from math import factorial
from pathlib import Path
from struct import Struct

CUTS = {2048: 1561, 8192: 8049}
CHARGES = (1, 2, 3, 4, 6)
HEIGHT_BITS = 48
RECORD = Struct(">QQ")
TABLE = Path(__file__).with_name("heights.u64be")
CENTER = 1024
SCALE = 128
UNIT = 2**112
OUT = 10**12


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def read_heights():
    data = TABLE.read_bytes()
    require(len(data) == max(CUTS.values()) * RECORD.size, "height table size")
    rows = list(RECORD.iter_unpack(data))
    for j in (0, 1):
        require(14 * 2**HEIGHT_BITS < rows[0][j] and rows[-1][j] < 8193 * 2**HEIGHT_BITS,
                "height range")
        require(all(a[j] + 1 < b[j] for a, b in zip(rows, rows[1:])), "height ordering")
    for t, n in CUTS.items():
        require(rows[n - 1][0] + 1 < t * 2**HEIGHT_BITS, f"last included zero at {t}")
        if n < len(rows):
            require(t * 2**HEIGHT_BITS < rows[n][0], f"first excluded zero at {t}")
    return rows


def ceildiv(n, d):
    return -((-n) // d)


class Interval:
    """Closed endpoints in units of 2^-112, rounded outward."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        ends = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(ends) // UNIT, ceildiv(max(ends), UNIT))

    def __truediv__(self, other):
        require(other.lo > 0 or other.hi < 0, "interval divisor contains zero")
        reciprocal = Interval(UNIT**2 // other.hi, ceildiv(UNIT**2, other.lo))
        return self * reciprocal

    def scale(self, numerator, denominator=1):
        require(numerator >= 0 and denominator > 0, "positive rational scale")
        return Interval(self.lo * numerator // denominator,
                        ceildiv(self.hi * numerator, denominator))

    def fourth(self):
        square = self * self
        return square * square

    def out(self):
        return [self.lo * OUT // UNIT, ceildiv(self.hi * OUT, UNIT)]


def rational(n, d=1):
    return Interval(n * UNIT // d, ceildiv(n * UNIT, d))


ZERO = rational(0)
ONE = rational(1)


def atan_inverse(d):
    value = sum((Fraction((-1)**k, (2*k+1) * d**(2*k+1)) for k in range(27)), Fraction())
    error = Fraction(1, 55*d**55)
    return Interval(rational((value-error).numerator, (value-error).denominator).lo,
                    rational(value.numerator, value.denominator).hi)


def log_ratio(n, d):
    z = Fraction(n-d, n+d)
    value = sum((2*z**(2*k+1)/(2*k+1) for k in range(40)), Fraction())
    upper = value + 2*z**81/(81*(1-z*z))
    return Interval(rational(value.numerator, value.denominator).lo,
                    rational(upper.numerator, upper.denominator).hi)


HALF_PI = atan_inverse(5).scale(8) - atan_inverse(239).scale(2)
LOG19 = log_ratio(2, 1).scale(4) + log_ratio(19, 16)
SIN_COEFF = [rational((-1)**k, factorial(2*k+1)) for k in range(15)]
COS_COEFF = [rational((-1)**k, factorial(2*k)) for k in range(15)]
SINC_COEFF = SIN_COEFF
SINC_SLOPE_COEFF = [rational((-1)**k * 2*k, factorial(2*k+1)) for k in range(1, 15)]
TRIG_ERROR = ceildiv(UNIT, factorial(30))
ERROR = Interval(-TRIG_ERROR, TRIG_ERROR)


def polynomial(coefficients, argument):
    value = coefficients[-1]
    for coefficient in reversed(coefficients[:-1]):
        value = value * argument + coefficient
    return value


def sincos(t):
    middle = (t.lo + t.hi) // 2
    quantum = (HALF_PI.lo + HALF_PI.hi) // 2
    k = (middle + quantum // 2) // quantum
    reduction = HALF_PI.scale(abs(k))
    x = t - reduction if k >= 0 else t + reduction
    require(-UNIT <= x.lo <= x.hi <= UNIT, "trigonometric argument reduction")
    xx = x * x
    sin = x * polynomial(SIN_COEFF, xx)
    cos = polynomial(COS_COEFF, xx)
    sin, cos = sin + ERROR, cos + ERROR
    return ((sin, cos), (cos, -sin), (-sin, -cos), (-cos, sin))[k % 4]


def window(t, derivative=False):
    weight, slope = ZERO, ZERO
    for shift in (-CENTER, CENTER):
        x = (t + rational(shift)).scale(1, SCALE)
        if -UNIT <= x.lo <= x.hi <= UNIT:
            xx = x * x
            sinc = polynomial(SINC_COEFF, xx) + ERROR
            dsinc = x * polynomial(SINC_SLOPE_COEFF, xx) + ERROR
        else:
            sine, cosine = sincos(x)
            sinc = sine / x
            dsinc = (cosine - sinc) / x if derivative else ZERO
        weight = weight + sinc.fourth()
        if derivative:
            slope = slope + (sinc * sinc * sinc * dsinc).scale(4, SCALE)
    return weight, slope


def box(entry):
    scale = 2**(112-HEIGHT_BITS)
    return Interval(entry * scale, (entry + 1) * scale)


def finite():
    rows = read_heights()
    smooth_w, smooth_c = ZERO, ZERO
    linear_w, linear_c, square_sum = ZERO, ZERO, ZERO
    harmonics = {(q, s): [ZERO, ZERO] for q in CHARGES for s in sorted({1, q})}
    finite_rows = {}
    count_to_cut = {n: t for t, n in CUTS.items()}

    for n, (actual_lower, smooth_lower) in enumerate(rows, 1):
        gamma, smooth = box(actual_lower), box(smooth_lower)
        wa, _ = window(gamma)
        ws, dw = window(smooth, derivative=True)
        sin_s, cos_s = sincos(smooth * LOG19)
        delta = gamma - smooth
        smooth_w = smooth_w + ws
        smooth_c = smooth_c + ws * cos_s
        linear_w = linear_w + delta * dw
        linear_c = linear_c + delta * (dw * cos_s - ws * LOG19 * sin_s)
        square_sum = square_sum + delta * delta

        for q in CHARGES:
            _, cosine = sincos(gamma.scale(q) * LOG19)
            for dilation in sorted({1, q}):
                w = wa if dilation == 1 else window(gamma.scale(dilation))[0]
                sums = harmonics[q, dilation]
                sums[0] = sums[0] + w
                sums[1] = sums[1] + w * cosine
        if n not in count_to_cut:
            continue

        actual_w, actual_c = harmonics[1, 1]
        ma, ms = actual_c / actual_w, smooth_c / smooth_w
        base = rational(145, 162)
        first = ((linear_c - ms * linear_w) / actual_w).scale(17, 162)
        delta_mean = (ma - ms).scale(17, 162)
        rem = delta_mean - first
        require(delta_mean.hi < 0 and first.hi < 0 and rem.hi < 0,
                f"signed displacement comparison: {delta_mean.out()}, {first.out()}, {rem.out()}")
        finite_rows[count_to_cut[n]] = {
            "positive_count": n,
            "actual_mean": (base + ma.scale(17, 162)).out(),
            "smooth_mean": (base + ms.scale(17, 162)).out(),
            "smooth_minus_constant": ms.scale(17, 162).out(),
            "smooth_paired_weight": smooth_w.scale(2).out(),
            "actual_minus_smooth": delta_mean.out(),
            "signed_first_order": first.out(),
            "smooth_plus_first_order": (base + ms.scale(17, 162) + first).out(),
            "signed_remainder": rem.out(),
            "height_square_sum": square_sum.out(),
            "harmonics": {
                f"q{q}_s{d}": {
                    "paired_window": w.scale(2).out(),
                    "paired_cosine": c.scale(2).out(),
                    "mean": (base + (c/w).scale(17, 162)).out(),
                } for (q, d), (w, c) in harmonics.items()
            },
        }

    return {"units": "1e-12", "height_table_sha256": hashlib.sha256(TABLE.read_bytes()).hexdigest(),
            "cutoffs": finite_rows}


if __name__ == "__main__":
    print(json.dumps(finite(), indent=2))
