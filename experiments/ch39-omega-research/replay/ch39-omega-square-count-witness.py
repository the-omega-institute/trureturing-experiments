"""Independent rational certificate for the two frozen count grids at n=76290."""

from fractions import Fraction as F
from math import isqrt
import json

N = 76290
START, STEP_DEN, ROWS = 16384, 16, 1310720
Q = 2**20
THRESHOLD = F(N) - F(1, 2) - F(1, 2*Q)
PRECISION = 2**112
REPORT_SCALE = 10**15
SERIES_TERMS = 40


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


class Interval:
    """Closed rational interval. Arithmetic is exact except explicit outward rounding."""

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(lo if hi is None else hi)
        assert self.lo <= self.hi

    @staticmethod
    def of(x):
        return x if isinstance(x, Interval) else Interval(x)

    def __add__(self, other):
        other = self.of(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return self.of(other) + (-self)

    def __mul__(self, other):
        other = self.of(other)
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.of(other)
        assert other.lo > 0 or other.hi < 0
        return self * Interval(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return self.of(other) / self

    def integer_bounds(self, scale):
        return [floor(self.lo*scale), ceil(self.hi*scale)]

    def rounded(self):
        lo, hi = self.integer_bounds(PRECISION)
        return Interval(F(lo, PRECISION), F(hi, PRECISION))

    def midpoint(self):
        return (self.lo+self.hi)/2


def atan_small(x):
    assert 0 <= x <= F(1, 5)
    assert SERIES_TERMS % 2 == 0
    power = x
    total = F(0)
    for k in range(SERIES_TERMS):
        total += (-1)**k * power / (2*k+1)
        power *= x*x
    return Interval(total, total+power/(2*SERIES_TERMS+1)).rounded()


PI = (16*atan_small(F(1, 5)) - 4*atan_small(F(1, 239))).rounded()


def log_unit(x):
    """log(x) on 1 <= x <= 2 by the positive atanh series."""
    assert 1 <= x <= 2
    w = (x-1)/(x+1)
    power = w
    total = F(0)
    for k in range(SERIES_TERMS):
        total += 2*power/(2*k+1)
        power *= w*w
    tail = 2*power/((2*SERIES_TERMS+1)*(1-w*w))
    return Interval(total, total+tail).rounded()


LOG_TWO = log_unit(F(2))


def log_positive(x):
    x = F(x)
    assert x > 0
    exponent = 0
    while x >= 2:
        x /= 2
        exponent += 1
    while x < 1:
        x *= 2
        exponent -= 1
    return (exponent*LOG_TWO + log_unit(x)).rounded()


LOG_PI = Interval(log_positive(PI.lo).lo, log_positive(PI.hi).hi)
LOGS = {p: log_positive(p) for p in (2, 3, 4, 5)}


def sqrt_integer(p):
    root = isqrt(p*PRECISION**2)
    assert root**2 <= p*PRECISION**2 < (root+1)**2
    return Interval(F(root, PRECISION), F(root+1, PRECISION))


WEIGHTS = {p: (1/sqrt_integer(p)).rounded() for p in (2, 3, 5)}
AMPLITUDE = F(631, 1000)


def theta(t):
    """Continuous imaginary log-Gamma minus (t/2)*log(pi).

    Stirling through 1/(12*z), with omitted term and remainder bounded
    together by 1/(72*y**3), y=t/2. See the accompanying derivation.
    """
    x, y = F(1, 4), t/2
    main = y*(log_positive(y)-LOG_PI-1) - PI/8
    main += y/2*log_positive(1+(x/y)**2) + atan_small(x/y)/4
    main -= y/(12*(x*x+y*y))
    error = 1/(72*y**3)
    return (main + Interval(-error, error)).rounded()


def smooth(j):
    t = F(START) + F(j, STEP_DEN)
    return (1+theta(t)/PI).rounded()


def sin_interval(angle):
    # The integer period can be chosen using interval midpoints. The
    # interval subtraction then encloses the true reduced angle.
    k = floor(angle.midpoint()/(2*PI.midpoint()) + F(1, 2))
    reduced = (angle - 2*k*PI).rounded()
    assert -4 <= reduced.lo <= reduced.hi <= 4
    x = reduced.midpoint()
    term = x
    total = F(0)
    for i in range(24):
        total += term
        term *= -x*x/F((2*i+2)*(2*i+3))
    # Taylor through degree 48, whose even coefficient is zero.
    # All real derivatives of sin have absolute value at most one.
    error = abs(term) + (reduced.hi-reduced.lo)/2
    return Interval(total-error, total+error).rounded()


def first_true(predicate):
    lo, hi = 0, ROWS
    while lo < hi:
        mid = (lo+hi)//2
        if predicate(mid):
            hi = mid
        else:
            lo = mid+1
    return lo


def classify(value):
    q_lo = floor(Q*value.lo+F(1, 2))
    q_hi = floor(Q*value.hi+F(1, 2))
    assert q_lo == q_hi
    q = q_lo
    c = (q+Q//2)//Q
    fine_margin = min(Q*value.lo-q+F(1, 2), q+F(1, 2)-Q*value.hi)
    assert fine_margin > 0
    delta = value - THRESHOLD
    assert delta.hi < 0 or delta.lo > 0
    assert (c < N) == (delta.hi < 0)
    margin = -delta if c < N else delta
    return {
        "q": q,
        "C": c,
        "q_minus_cutoff": q-Q*N+Q//2,
        "F_minus_threshold": delta.integer_bounds(REPORT_SCALE),
        "fine_margin_lower": floor(fine_margin*REPORT_SCALE),
    }, margin


def certify():
    assert N > 0 and Q % 2 == 0
    # Both prime polynomials divided by pi have absolute value < 16/25.
    amplitude = (sum(WEIGHTS.values())+F(1, 4))/PI
    assert amplitude.hi < AMPLITUDE
    # Stirling derivative bound in the proof of monotonicity.
    y_min = F(START, 2)
    assert y_min > 2*PI.hi and LOG_TWO.lo > F(1, 2)
    assert 1/(2*y_min)+1/(12*y_min**2)+1/(20*y_min**4) < F(1, 2)

    # Find short candidate interval. The certified adjacent endpoints
    # and strict monotonicity suffice even without trusting search decisions.
    left = first_true(lambda j: smooth(j).hi+AMPLITUDE >= THRESHOLD)
    right = first_true(lambda j: smooth(j).lo-AMPLITUDE > THRESHOLD)
    assert 0 < left < right < ROWS
    below = smooth(left-1)+AMPLITUDE-THRESHOLD
    above = smooth(right)-AMPLITUDE-THRESHOLD
    assert below.hi < 0 < above.lo
    exterior_margin = min(-below.hi, above.lo)

    names = ("base", "square")
    counts = dict.fromkeys(names, left)
    margins = {name: [] for name in names}
    included = {name: [] for name in names}
    rows = []
    for j in range(left, right):
        t = F(START) + F(j, STEP_DEN)
        base_poly = sum(WEIGHTS[p]*sin_interval(t*LOGS[p]) for p in WEIGHTS)
        base = smooth(j)-base_poly/PI
        correction = -sin_interval(t*LOGS[4])/(4*PI)
        row = {"j": j, "16t": START*STEP_DEN+j,
               "square_minus_base": correction.integer_bounds(REPORT_SCALE)}
        for name, value in zip(names, (base, base+correction)):
            row[name], margin = classify(value)
            margins[name].append((j, margin))
            if row[name]["C"] < N:
                counts[name] += 1
                included[name].append(j)
        rows.append(row)
    removed = sorted(set(included["base"])-set(included["square"]))
    added = sorted(set(included["square"])-set(included["base"]))
    assert counts["square"]-counts["base"] == len(added)-len(removed)
    prefixes = {name: included[name] == list(range(left, counts[name]))
                for name in names}

    # Certify which row attains the smallest absolute threshold distance
    # across the entire grid, using both exterior bounds.
    minima = {}
    for name in names:
        j, margin = min(margins[name], key=lambda entry: entry[1].hi)
        assert margin.hi < exterior_margin
        assert all(margin.hi < other.lo for k, other in margins[name] if k != j)
        minima[name] = {"j": j, "abs_F_minus_threshold": margin.integer_bounds(REPORT_SCALE)}

    assert counts == {"base": 679476, "square": 679475}
    assert prefixes == {"base": True, "square": True}
    assert removed == [679475] and not added
    assert all(entry["j"] == 679475 for entry in minima.values())

    return {
        "n": N,
        "grid_rows": ROWS,
        "Q": Q,
        "threshold": str(THRESHOLD),
        "report_scale": REPORT_SCALE,
        "amplitude_upper": str(AMPLITUDE),
        "candidate_j": [left, right],
        "left_endpoint_M_plus_A_minus_threshold": below.integer_bounds(REPORT_SCALE),
        "right_endpoint_M_minus_A_minus_threshold": above.integer_bounds(REPORT_SCALE),
        "local_rows": rows,
        "removed_j": removed,
        "added_j": added,
        "counts": counts,
        "is_contiguous_prefix": prefixes,
        "predicted_heights": {name: str(F(START)+F(counts[name], STEP_DEN)) for name in names},
        "global_minimum_threshold_margin": minima,
        "local_fine_margin_lower": {name: min(row[name]["fine_margin_lower"] for row in rows) for name in names},
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(json.dumps(certify(), sort_keys=True, separators=(",", ":")))
