"""Outward rational certificates for two finite native Pell histories."""

from dataclasses import dataclass
from fractions import Fraction as F
import json


C_MIN, C_MAX = F(16257, 20000), F(203233, 250000)
ALPHA, GAMMA = F(16, 25), F(11, 100)
CAP = F(137, 10000)
SIDE_GROWTH = F(11, 10)
SQUARE_SUM = 1 / (1 - SIDE_GROWTH**-2)
ZERO_STEPS = 140
DIRECT_SIDE_STEPS = 250
THRESHOLD = F(196, 25)
TAIL = "2312132132"
ACCEPTING_TAGS = {0, 2, 4, 10}
DFA = (
    (1, 2, 3), (4, 5, 6), (0, 5, 7), (0, 8, 6),
    (9, 10, 9), (1, 10, 11), (1, 12, 9), (13, 2, 11),
    (13, 12, 3), (4, 14, 14), (4, 14, 14), (15, 5, 14),
    (15, 14, 6), (15, 8, 7), (9, 10, 9), (9, 12, 11),
)


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F
    grid = 10**48

    def __init__(self, lo, hi=None):
        lo, hi = F(lo), F(lo if hi is None else hi)
        assert lo <= hi
        object.__setattr__(self, "lo", F((lo * self.grid).__floor__(), self.grid))
        object.__setattr__(self, "hi", F((hi * self.grid).__ceil__(), self.grid))

    @classmethod
    def wrap(cls, value):
        if isinstance(value, cls):
            return value
        if isinstance(value, Interval):
            return cls(value.lo, value.hi)
        return cls(value)

    def __add__(self, other):
        other = self.wrap(other)
        return type(self)(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return type(self)(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.wrap(other)

    def __rsub__(self, other):
        return self.wrap(other) + -self

    def __mul__(self, other):
        other = self.wrap(other)
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return type(self)(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.wrap(other)
        assert other.lo > 0
        return self * type(self)(1 / other.hi, 1 / other.lo)

    def square(self):
        lo = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return type(self)(lo, max(self.lo**2, self.hi**2))

    def ratio_share(self):
        """Map a nonnegative squared ratio x to x/(1+x)."""
        assert self.lo >= 0
        return type(self)(self.lo / (1 + self.lo), self.hi / (1 + self.hi))


class DirectInterval(Interval):
    # The inlet ratio after the row-3 prefix is of order 10^-108.
    grid = 10**165


def step(state, row, c):
    """One native row update in (R, s, t, h) coordinates."""
    ratio, radial, t, h = state
    interval = type(ratio)
    p = ratio.square().ratio_share()
    if row == "3":
        a, d, j, g = interval.wrap(1), c, t, h
        new_ratio, new_h = ratio * c, j * g
    else:
        e = (1 - c) / (1 + c)
        sign = 1 if row == "1" else -1
        a = (1 - e) / (1 + e * t)
        d = (1 + sign * e * h) / (1 + e * t)
        j = (e + t) / (1 + e * t)
        g = (e + sign * h) / (1 + sign * e * h)
        new_ratio = ratio * (1 + sign * e * h) / (1 - e)
        new_h = sign * j * g
    mass = 1 - radial.square()
    y = mass * p * d.square()
    z = mass * ((1 - p) * a.square() + p * d.square())
    return new_ratio, (1 - z) / (1 + z), (j.square() + g.square() * y) / (1 + z), new_h


def pure_run(ratio, word, c):
    interval = type(ratio)
    zero = interval.wrap(0)
    state = (ratio, zero, zero, zero)
    c = interval.wrap(c)
    for row in word:
        state = step(state, row, c)
    return state


def tag(state, word):
    for row in word:
        state = DFA[state][int(row) - 1]
    return state


def squared_score(state):
    r, s, t, _ = state
    return 4 * (1 - s.square()) * (1 + r).square() / ((1 + r.square()) * (1 + t).square())


def scaled(interval, scale):
    return [(interval.lo * scale).__floor__(), (interval.hi * scale).__ceil__()]


def inflate(interval, error):
    return Interval(interval.lo - error, interval.hi + error)


def audit_compression_constants():
    """Check the rectangle, row-1 bounds, and pre-hit error constants."""
    e_min = (1 - C_MAX) / (1 + C_MAX)
    e_max = (1 - C_MIN) / (1 + C_MIN)
    g_max = (e_max + CAP) / (1 + e_max * CAP)
    scale, side_floor = F(101, 100), F(89, 100)
    factor_floor, j_cap = F(4, 5), F(3, 25)
    assert g_max**2 < CAP and 2 * CAP**2 < CAP
    assert (1 - e_max) / (1 + e_max * CAP) >= side_floor
    assert (1 - e_max * CAP) / (1 + e_max * CAP) >= side_floor
    assert 1 + e_max * CAP <= scale and C_MIN >= factor_floor
    assert g_max <= j_cap and (1 - e_max * CAP)**-2 <= scale
    den = 1 + F(15, 16) * factor_floor**2
    assert den == F(8, 5)

    # At R=0, Z=(1-s^2)A^2 and the Y term vanishes.
    den_zero = 1 + F(15, 16) * side_floor**2
    z_derivatives = F(1, 2) + 2 * e_max
    s_derivatives = 2 * z_derivatives / den_zero**2
    t_derivatives = 2 * j_cap * scale / den_zero + j_cap**2 * z_derivatives / den_zero**2
    h_derivatives = 2 * j_cap * scale
    assert max(s_derivatives, t_derivatives, h_derivatives) < ALPHA

    # At fixed (s,t,h), |Z(R)-Z(0)| and Y are at most scale^2 R^2.
    assert 2 * scale**2 / den**2 < 2
    assert j_cap**2 * scale**2 * (1 / den + 1 / den**2) < 2
    assert e_max / (1 - e_max * CAP) <= GAMMA
    assert SIDE_GROWTH <= (1 - e_min * CAP) / (1 - e_min)
    assert GAMMA * (F(1, 4) + 2 * SQUARE_SUM) / (1 - ALPHA) < 4


def log_point(x):
    """Enclose log(x) for 1 <= x <= 2 with a 32-term atanh series."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    power, total = z, F(0)
    for index in range(32):
        total += 2 * power / (2 * index + 1)
        power *= z * z
    return Interval(total, total + 2 * power / (65 * (1 - z*z)))


def log_bounds(x):
    """Reduce by exact powers of two to keep the series ratio at most 1/3."""
    x = Interval.wrap(x)

    def endpoint(value):
        assert value > 0
        exponent = value.numerator.bit_length() - value.denominator.bit_length()
        reduced = value / F(2)**exponent
        if reduced < 1:
            reduced *= 2
            exponent -= 1
        assert 1 <= reduced < 2
        return log_point(reduced) + exponent * log_point(F(2))

    return Interval(endpoint(x.lo).lo, endpoint(x.hi).hi)


def zero_orbit(c):
    """Enclose the row-1 transverse fixed point and initial log drift."""
    e = Interval((1 - c) / (1 + c))

    def log_increment(h):
        return log_bounds((1 + e * h) / (1 - e))

    state = (Interval(0),) * 4
    transient_sum = Interval(0)
    for _ in range(ZERO_STEPS):
        transient_sum += log_increment(state[3])
        state = step(state, "1", Interval(c))
    fixed = tuple(inflate(axis, ALPHA**ZERO_STEPS / 4) for axis in state[1:])
    return fixed, log_increment(fixed[2]), transient_sum


def ratio_bracket(log_ratio, lo, hi):
    """Bracket the ratio using outward log comparisons."""
    assert log_bounds(lo).hi < log_ratio.lo <= log_ratio.hi < log_bounds(hi).lo
    for _ in range(42):
        midpoint = (lo + hi) / 2
        enclosure = log_bounds(midpoint)
        if enclosure.hi < log_ratio.lo:
            lo = midpoint
        elif enclosure.lo > log_ratio.hi:
            hi = midpoint
        else:
            break
    return Interval(lo, hi)


def direct_witness():
    eta, n, m = "0.187101096662", 1194, 2245
    c = 1 - F(eta)
    word = "3" * n + "1" * m + TAIL
    terminal = tag(0, word)
    assert terminal == 10 and terminal in ACCEPTING_TAGS
    state = pure_run(DirectInterval(F(3, 4)), word, c)
    margin = squared_score(state) - THRESHOLD
    assert margin.lo > F("194e-15")
    return {
        "eta": eta,
        "word": f"3^{n} 1^{m} {TAIL}",
        "rows": len(word),
        "terminal_tag": terminal,
        "grid": "1e-165",
        "terminal_R_in_units_1e_15": scaled(state[0], 10**15),
        "squared_margin_in_units_1e_15": scaled(margin, 10**15),
    }


def compressed_state(c, n, m, tail, cut_bracket):
    """Enclose the cut ratio and final payload for 3^n 1^m followed by tail."""
    compressed_steps = m - DIRECT_SIDE_STEPS
    assert C_MIN <= c <= C_MAX
    assert n >= 2000
    assert compressed_steps >= ZERO_STEPS

    # At the end of the row-3 block the last 1000 updates have
    # s' <= s/4 + R^2 and R <= (3/4)(5/6)^1000.
    prefix_radial_bound = F(1, 4)**1001 + (F(3, 4) * F(5, 6)**1000)**2 / F(3, 4)
    assert c < F(5, 6) and prefix_radial_bound < F("1e-50")
    r_ceiling = F("1e-10")
    fixed, fixed_increment, transient_sum = zero_orbit(c)
    prefix_log = log_bounds(F(3, 4)) + n * log_bounds(c)
    fixed_log_prediction = prefix_log + compressed_steps * fixed_increment
    assert fixed_increment.lo > 0
    # The increasing prediction and the <4 bound exclude a first hit
    # of the ceiling throughout the compressed part.
    assert fixed_log_prediction.hi + 4 < log_bounds(r_ceiling).lo

    log_error = GAMMA * (prefix_radial_bound + 2 * r_ceiling**2 * SQUARE_SUM) / (1 - ALPHA)
    excursion_error = GAMMA * ALPHA**ZERO_STEPS / (4 * (1 - ALPHA))
    log_ratio = prefix_log + transient_sum + (compressed_steps - ZERO_STEPS) * fixed_increment
    ratio = ratio_bracket(inflate(log_ratio, log_error + excursion_error), *cut_bracket)

    transverse_error = ALPHA**ZERO_STEPS / 4 + 2 * r_ceiling**2 / (1 - ALPHA)
    state = (ratio, *(inflate(axis, transverse_error) for axis in fixed))
    retention = Interval(c)
    for row in "1" * DIRECT_SIDE_STEPS + tail:
        state = step(state, row, retention)
    return ratio, state


def compressed_witness():
    eta, n, m = "0.1871010966621", 819222, 1539371
    assert n % 2 == 0 and m >= 3 and m % 2 == 1
    assert tag(0, "3333") == tag(14, "33") == 14
    assert tag(14, "1") == tag(9, "11") == 9
    terminal = tag(9, TAIL)
    assert terminal == 10 and terminal in ACCEPTING_TAGS

    _, state = compressed_state(1 - F(eta), n, m, TAIL, (F("9.37e-13"), F("9.38e-13")))
    margin = squared_score(state) - THRESHOLD
    assert margin.lo > F("103e-15")
    return {
        "eta": eta,
        "word": f"3^{n} 1^{m} {TAIL}",
        "rows": n + m + len(TAIL),
        "tags_after_side_run_and_at_finish": [9, terminal],
        "direct_rows": DIRECT_SIDE_STEPS + len(TAIL),
        "terminal_R_in_units_1e_15": scaled(state[0], 10**15),
        "squared_margin_in_units_1e_15": scaled(margin, 10**15),
    }


def main():
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")
    audit_compression_constants()
    return {
        "direct_witness": direct_witness(),
        "compressed_witness": compressed_witness(),
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
