"""Mean and variance corrections at strong modulation in Appendix O.2.7.2.

The depth-nine trace sum and its analytic tail use outward-rounded integer
intervals. Run with Python 3 to print the two enclosures in natural-log units.
"""

from functools import lru_cache

ONE = 1 << 72  # One unit in the fixed-point representation.

class Interval:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = (lo * ONE, lo * ONE) if hi is None else (lo, hi)

    @staticmethod
    def coerce(value):
        return Interval(value) if isinstance(value, int) else value

    def __add__(self, other):
        other = self.coerce(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = self.coerce(other)
        corners = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(corners) // ONE, -(-max(corners) // ONE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        assert other.lo > 0
        corners = [(a * ONE, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(a // b for a, b in corners), max(-(-a // b) for a, b in corners))

    def decimal(self, digits):
        scale = 10 ** digits
        def show(n):
            sign = "-" if n < 0 else ""
            whole, frac = divmod(abs(n), scale)
            return f"{sign}{whole}.{frac:0{digits}d}"
        return [show(self.lo * scale // ONE), show(-(-self.hi * scale // ONE))]

def log_reduced(x):
    ratio = (x - 1) / (x + 1)
    assert 8 * max(-ratio.lo, ratio.hi) <= 3 * ONE
    assert 128 * 3 ** 49 * ONE < 49 * 55 * 8 ** 49
    power, square, total = ratio, ratio * ratio, Interval(0)
    for n in range(1, 48, 2):
        total += power / n
        power *= square
    return 2 * total + Interval(-1, 1)

LOG2 = log_reduced(Interval(2))
assert 10 * LOG2.hi < 7 * ONE

def log_point(n):
    shift = n.bit_length() - 73
    if shift < 0:
        lo = hi = n << -shift
    else:
        step = 1 << shift
        lo, hi = n // step, -(-n // step)
    return log_reduced(Interval(lo, hi)) + shift * LOG2

def log(x):
    assert x.lo > 0
    return Interval(log_point(x.lo).lo, log_point(x.hi).hi)

class Dual:
    def __init__(self, value, slope=0):
        self.value, self.slope = Interval.coerce(value), Interval.coerce(slope)

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Dual) else Dual(value)

    def __add__(self, other):
        other = self.coerce(other)
        return Dual(self.value + other.value, self.slope + other.slope)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.value, -self.slope)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = self.coerce(other)
        return Dual(self.value * other.value, self.slope * other.value + self.value * other.slope)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        value = self.value / other.value
        return Dual(value, (self.slope - value * other.slope) / other.value)

GRID = 1 << 44
DEPTH = 9

@lru_cache(maxsize=None)
def trace_f(parents, middle_seed):
    # The old query's side can be either color. Nonzero spectra agree.
    color = [0]
    for parent in parents:
        color.append(1 - color[parent])
    weights = [1 if middle_seed and j == 0 else 4 for j in range(len(parents))]  # Squared edge weights of 2B.
    factors = [2 * GRID * w for w in weights]

    def count_above(odd_threshold):
        # Negative inertia after leaf elimination counts eigenvalues above the threshold.
        num = [odd_threshold if c == 0 else 1 for c in color]
        den = [1] * len(color)
        count = 0
        for j in range(len(parents), 0, -1):
            assert num[j] != 0
            count += (num[j] < 0) != (den[j] < 0)
            parent = parents[j - 1]
            num[parent] = num[parent] * num[j] - factors[j - 1] * den[parent] * den[j]
            den[parent] *= num[j]
        assert num[0] != 0
        return count + ((num[0] < 0) != (den[0] < 0))

    assert sum(weights) < 64
    total = Interval(0)
    num_color_one = sum(color)
    for index in range(min(num_color_one, len(color) - num_color_one)):
        low, high = 0, sum(weights) * GRID + 1
        while low < high:
            mid = (low + high) // 2
            if count_above(2 * mid + 1) > index:
                low = mid + 1
            else:
                high = mid
        if low:
            center = low * (ONE // (4 * GRID))
            x = Interval(center, center)
            total += x * log(x)
        # True eigenvalue differs from the chosen center by at most 2^-47.
        error = 36 * (ONE >> 47)
        total += Interval(-error, error)
    return total

def integrals(middle_seed):
    values = [Interval(0) for _ in range(DEPTH)]
    initial = (0,) if middle_seed else ()
    def visit(parents, query, depth, old_trace):
        extended = parents + (query,)
        new_trace = trace_f(extended, middle_seed)
        values[depth] += new_trace - old_trace
        if depth + 1 < DEPTH:
            visit(extended, query, depth + 1, new_trace)
            visit(extended, len(extended), depth + 1, new_trace)
    visit(initial, 0, 0, trace_f(initial, middle_seed))
    return values

# The Perron root at zero tilt lies in (11, 12).
lower, upper = 11 * ONE, 12 * ONE
while upper - lower > 1:
    n = (lower + upper) // 2
    polynomial = n**3 - 11 * n*n*ONE - 5 * n*ONE**2 - ONE**3
    if polynomial < 0:
        lower = n
    else:
        upper = n
lam = Interval(lower, upper)
lam_squared = lam * lam
lam_slope = (4 * lam_squared + 6 * lam + 2) / (3 * lam_squared - 22 * lam - 5)
x, a, one = Dual(lam, lam_slope), Dual(1, 1), Dual(1)
det = x * x - 4 * x * a - a * a
vb, vc = 4 * a * x / det, 2 * a * (x + a) / det
wb, wc = (6 * x + 2 * a) / det, 4 * x / det
v_sum, norm = 1 + vb + vc, 1 + vb * wb + vc * wc
p = one / x
m = p / norm
b = 2 * m * v_sum
r0 = p * (4 + 4 * vb + 2 * vc) / v_sum
rM = p / v_sum
r1 = p * a * (6 + 5 * vb + 3 * vc) / v_sum
q = r1 / (1 - p)
W0, WM = b * (r0 + p * q), b * rM
mean_baseline = (b * (1 - q)).value * (1 + 2 * LOG2) / 2
mean_baseline += m.value * (1 + 4 * LOG2) / 8 - (b * a * wb * q).value
baseline = (b * (1 - q)).slope * (1 + 2 * LOG2) / 2
baseline += m.slope * (1 + 4 * LOG2) / 8 - (b * a * wb * q).slope

first, middle = integrals(False), integrals(True)
assert first[0].lo <= 0 <= first[0].hi
assert first[1].lo <= 4 * LOG2.lo <= 4 * LOG2.hi <= first[1].hi
special = (5 * log(Interval(5) / 4)) / 4 + LOG2 / 2
assert middle[0].lo <= special.lo <= special.hi <= middle[0].hi
bit_slope = (b * (1 - q) + m / 4).slope
published_bit_slope = (-87 * lam_squared + 1015 * lam - 568) / 3872
assert bit_slope.lo <= published_bit_slope.hi and published_bit_slope.lo <= bit_slope.hi

mean_finite = Interval(0)
power, finite = one, Interval(0)
for i0, iM in zip(first, middle):
    mean_finite += (W0 * power).value * i0 + (WM * power).value * iM
    finite += (W0 * power).slope * i0 + (WM * power).slope * iM
    power *= p
assert max(W0.slope.hi, WM.slope.hi, p.slope.hi) < 0
assert min(W0.value.lo, WM.value.lo, p.value.lo) > 0
A, B = -W0.slope - WM.slope, (W0.value + WM.value) * (-p.slope / p.value)
r = 2 * p.value
tail = (1 + log(Interval(3))) * (2 ** DEPTH) * power.value
tail *= (A + B * (DEPTH + r / (1 - r))) / (1 - r)
assert tail.hi > 0
scale = 2 * LOG2 / log(lam)
mean_tail = (1 + log(Interval(3))) * (2 ** DEPTH) * power.value * (W0.value + WM.value) / (1 - r)
c2 = (mean_baseline - (mean_finite + Interval(0, mean_tail.hi)) / 2) / log(lam)

v2 = scale * (baseline - (finite + Interval(-tail.hi, 0)) / 2)
if not (1877420 * ONE < 10**8 * c2.lo <= 10**8 * c2.hi < 1877422 * ONE):
    raise ValueError("Mean correction escaped the stated interval")
if not (-11120827 * ONE < 10**8 * v2.lo <= 10**8 * v2.hi < -11120822 * ONE):
    raise ValueError("Variance correction escaped the stated interval")
for name, value in [("baseline", baseline), ("finite_correction", finite), ("tail_bound", tail),
                    ("first_middle_integral", middle[0]), ("bit_slope", bit_slope), ("c2", c2), ("V2", v2)]:
    print(name, *value.decimal(15))
