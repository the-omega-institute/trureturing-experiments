"""Exact global certificate for four-corner parity on identical pure inputs."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import prod


# Integer units for the global bisection. The cutoffs are exact rationals.
LIMIT = Fraction(641348926, 10**9)
UNIT = LIMIT.denominator << 60
BOUND = LIMIT.numerator << 60
MILLION = 10**6
CENTERS = (33955, 71932, 286719)
RADIUS = 4


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def localize(lower, upper, depth, counts):
    """Discard a mass box or prove that it lies inside the local neighborhood."""
    counts["boxes"] += 1
    counts["depth"] = max(depth, counts["depth"])
    a, x, y = lower
    a_hi, x_hi, y_hi = upper
    z = max(0, UNIT - sum(upper))
    z_hi = UNIT - sum(lower)
    if x > y_hi or y > z_hi or z_hi < 0:
        return

    mass_lo = (x, y, z)
    mass_hi = (x_hi, y_hi, z_hi)
    k_lo, k_hi = [], []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        room = BOUND - a - mass_lo[i]
        if room < 0:
            return
        dist = max(0, a - mass_hi[i], mass_lo[i] - a_hi)
        # k_i = 4 Re(conj(v_j) v_k)^2, in squared integer units.
        low = max(0, 4 * mass_lo[j] * mass_lo[k] + dist**2 - BOUND**2)
        high = min(4 * mass_hi[j] * mass_hi[k], room**2)
        if low > high:
            return
        k_lo.append(low)
        k_hi.append(high)

    # Squaring the planar Gram determinant identity gives F^2 = k1 k2 k3.
    f_lo = 4*x*y*z - sum(v*k for v, k in zip(mass_hi, k_hi))
    f_hi = 4*x_hi*y_hi*z_hi - sum(v*k for v, k in zip(mass_lo, k_lo))
    if max(0, f_lo, -f_hi)**2 > prod(k_hi) or max(f_lo**2, f_hi**2) < prod(k_lo):
        return

    if all((c-RADIUS)*UNIT <= MILLION*l and MILLION*h <= (c+RADIUS)*UNIT
           for c, l, h in zip(CENTERS, lower, upper)):
        counts["localized"] += 1
        return

    i = depth % 3
    mid = (lower[i] + upper[i]) // 2
    require(lower[i] < mid < upper[i], "unresolved global box")
    left_hi, right_lo = list(upper), list(lower)
    left_hi[i] = right_lo[i] = mid
    localize(lower, left_hi, depth + 1, counts)
    localize(right_lo, upper, depth + 1, counts)


@dataclass(frozen=True)
class Interval:
    lo: Fraction
    hi: Fraction

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        other = interval(other)
        values = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(values), max(values))

    __rmul__ = __mul__


def interval(value):
    return value if isinstance(value, Interval) else Interval(value, value)


def micro(low, high):
    return Interval(Fraction(low, MILLION), Fraction(high, MILLION))


def determinant(rows):
    if len(rows) == 1:
        return interval(rows[0][0])
    result = interval(0)
    for column, entry in enumerate(rows[0]):
        if entry != 0:
            minor = [row[:column] + row[column + 1:] for row in rows[1:]]
            result += (-1)**column * entry * determinant(minor)
    return result


def certify_minors():
    a, x, y = (micro(c-RADIUS, c+RADIUS) for c in CENTERS)
    z = 1-a-x-y
    # Choose signs of the three complex amplitudes so b,c are nonnegative.
    b, c, d = micro(267600, 267900), micro(160000, 160600), micro(-40, 40)
    b_hi = (LIMIT-a.lo-x.lo)/2
    c_hi = (LIMIT-a.lo-y.lo)/2
    d_abs = (LIMIT-a.lo-z.lo)/2
    require(b_hi <= b.hi and c_hi <= c.hi and d_abs <= d.hi, "pair bounds")
    require(x.lo > a.hi, "lower endpoint for |x-a|")
    require(4*y.lo*z.lo+(x.lo-a.hi)**2-LIMIT**2 > 4*b.lo**2, "lower bound for b")
    gram_low = x.lo*y.lo*z.lo - x.hi*b_hi**2 - z.hi*d_abs**2 - 2*b_hi*c_hi*d_abs
    require(gram_low > y.hi*c.lo**2, "lower bound for c")

    # Jacobian with columns a,x,y,b,c,d. The last row is the Gram constraint.
    rows = [
        [1, 1, 0, 2, 0, 0], [1, 0, 1, 0, 2, 0],
        [0, -1, -1, 0, 0, 2], [0, -1, -1, 0, 0, -2],
        [2*(a-x)-4*y, -2*(a-x)-4*y, 4*(z-y), -8*b, 0, 0],
        [4*(a-z), 2*(a-z)+4*y, 2*(a-z)+4*x, 0, 0, -8*d],
        [-x*y+d*d, y*(z-x)-b*b+d*d, x*(z-y)-c*c+d*d,
         2*c*d-2*x*b, 2*b*d-2*y*c, 2*b*c-2*z*d],
    ]
    for i in range(6):
        minor = (-1)**i * determinant(rows[:i] + rows[i+1:])
        require(minor.hi < 0, f"undetermined oriented cofactor {i+1}")
        # Outward rounding, solely for display, to thousandths.
        print(f"cofactor {i+1} in [{minor.lo*1000//1}, {-(-minor.hi*1000//1)}]/1000")


def isolate_rate():
    lo = Fraction(1184273103, 10**10)
    hi = Fraction(1184273104, 10**10)

    def polynomial(c):
        return c*(c+2)**3*(1-c)**2 + (c+1)**2 - 4*c*(c+2)**2

    require(polynomial(lo) > 0 > polynomial(hi), "root bracket")
    c = Interval(lo, hi)
    # Derivative of c^6 + 4 c^5 + c^4 - 14 c^3 - 19 c^2 - 6 c + 1.
    derivative = ((((6*c+20)*c+4)*c-42)*c-38)*c-6
    require(derivative.hi < 0, "root uniqueness")
    require(2/(3+lo) < LIMIT, "global cutoff must contain the constructed probe")


if __name__ == "__main__":
    isolate_rate()
    counts = Counter()
    localize((0, 0, 0), (UNIT, UNIT, UNIT), 0, counts)
    print(f"boxes {counts['boxes']}, localized {counts['localized']}, max depth {counts['depth']}")
    certify_minors()
    print("all exact checks passed")
