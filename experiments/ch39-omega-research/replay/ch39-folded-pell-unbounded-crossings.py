"""Replay the exact numerical premises of the Pell unbounded-crossing proof."""

from dataclasses import dataclass
from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STEM = Path(__file__).stem
GRID = 10**48
THRESHOLD = F(14, 5)**2
SEED_RATIO = F(3, 4)
SIDE_GROWTH_MIN, SIDE_GROWTH_MAX = F(11, 10), F(6, 5)
MIRROR = str.maketrans("12", "21")


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __init__(self, lo, hi=None):
        lo, hi = F(lo), F(lo if hi is None else hi)
        assert lo <= hi
        object.__setattr__(self, "lo", F((lo * GRID).__floor__(), GRID))
        object.__setattr__(self, "hi", F((hi * GRID).__ceil__(), GRID))

    @staticmethod
    def wrap(value):
        return value if isinstance(value, Interval) else Interval(value)

    def __add__(self, other):
        other = self.wrap(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.wrap(other)

    def __rsub__(self, other):
        return self.wrap(other) + -self

    def __mul__(self, other):
        other = self.wrap(other)
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.wrap(other)
        assert other.lo > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def square(self):
        lo = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(lo, max(self.lo**2, self.hi**2))


def step(state, row, c):
    """Advance (R, s, t, h) on a single retained row."""
    ratio, radial, t, h = state
    ratio2 = ratio.square()
    p = Interval(ratio2.lo / (1 + ratio2.lo), ratio2.hi / (1 + ratio2.hi))
    e = (1 - c) / (1 + c)
    if row == "3":
        a, d, j, g = Interval(1), c, t, h
        new_ratio, new_h = ratio * c, j * g
    else:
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
    state = (ratio, Interval(0), Interval(0), Interval(0))
    retention = Interval(c)
    for row in word:
        state = step(state, row, retention)
    return state


def log_point(x):
    """Rigorous atanh-series logarithm with a positive remainder for x >= 1."""
    if x < 1:
        lo, hi = log_point(1 / x)
        return -hi, -lo
    z = (x - 1) / (x + 1)
    power, total = z, F(0)
    for index in range(32):
        total += 2 * power / (2 * index + 1)
        power *= z * z
    return total, total + 2 * power / (65 * (1 - z*z))


def audit_contraction(bounds):
    c_min, c_max = map(F, bounds["retention"])
    s_cap = F(bounds["radial_cap"])
    h_cap = F(bounds["t_and_abs_h_cap"])
    alpha = F(bounds["transverse_jacobian_bound"])
    beta = F(bounds["log_slope_to_transverse"])
    beta_c = F(bounds["retention_to_transverse"])
    gamma = F(bounds["h_to_log_slope_increment"])
    gamma_c = F(bounds["retention_to_log_slope_increment"])
    score_lip = F(bounds["score_lipschitz_at_fixed_slope"])
    q = F(bounds["matched_slope_decay"])
    weight = F(bounds["retention_weight"])

    e = (1 - c_min) / (1 + c_min)
    mob_cap = (e + h_cap) / (1 + e * h_cap)
    scale, side_min, axis_min = F(101, 100), F(89, 100), F(4, 5)
    j = F(3, 25)
    assert mob_cap**2 < h_cap and 2 * h_cap**2 < h_cap
    assert 2 * h_cap <= s_cap
    assert (1 - e) / (1 + e * h_cap) >= side_min >= axis_min
    assert (1 - e * h_cap) / (1 + e * h_cap) >= side_min
    assert 1 + e * h_cap <= scale and c_min >= axis_min
    assert mob_cap <= j and (1 - e * h_cap)**-2 <= scale
    mass_min = 1 - s_cap**2
    denom = 1 + mass_min * axis_min**2
    denom_side = 1 + mass_min * side_min**2
    assert 2 / denom - 1 <= s_cap

    e_c = 2 / (1 + c_min)**2
    a_c = (1 + h_cap) * e_c
    d_c = 2 * h_cap * scale * e_c
    jg_c = e_c / (1 - e * h_cap)**2
    z_s, z_t, z_h, z_l, z_c = map(F, ("13/25", "11/50", "11/50", "1/5", "101/50"))
    y_l = F(13, 25)
    assert 2 * scale * max(a_c, d_c, c_max) <= z_c
    assert 2 * s_cap * scale**2 <= z_s
    assert 2 * scale**2 * e <= z_t and 2 * scale * e <= z_h
    assert (scale**2 - axis_min**2) / 2 <= z_l and scale**2 / 2 <= y_l
    y_cap = F(103, 100)
    assert scale**2 <= y_cap

    z_sum = z_s + z_t + z_h
    numerator = j**2 * (1 + y_cap)
    assert max(2 * z_sum / denom_side**2, 2 * z_s / denom**2,
               (2 * j * scale * (1 + y_cap) + j**2 * z_sum) / denom
               + numerator * z_sum / denom**2,
               2 * j * scale) < alpha
    assert max(2 * z_l / denom**2,
               j**2 * y_l / denom + numerator * z_l / denom**2) <= beta
    assert max(2 * z_c / denom**2,
               (2 * j * jg_c * (1 + y_cap) + j**2 * z_c) / denom
               + numerator * z_c / denom**2,
               2 * j * jg_c) <= beta_c
    assert e / (1 - e * h_cap) <= gamma
    assert max(e_c * (1 / (1 - e) + h_cap / (1 - e * h_cap)), 1 / c_min) <= gamma_c
    assert 8 * (2 * s_cap + 2) <= score_lip

    assert (alpha + beta * gamma / (1 - q)) / q == F(524, 525)
    weighted_coefficient = (alpha + beta * gamma / (1 - weight)) / weight
    assert weighted_coefficient == F(91, 100)
    retention_forcing = beta_c + beta * gamma_c / (1 - weight)
    assert retention_forcing == 3
    score_error_factor = s_cap * score_lip
    retention_score_lip = score_lip * retention_forcing / (1 - weighted_coefficient)
    assert (score_error_factor, retention_score_lip) == (5, F(2000, 3))
    return score_error_factor, retention_score_lip


def guide_score(family, c, eta_width, q, score_error_factor, retention_score_lip):
    pin = F(family["terminal_ratio"])
    initial_lo, initial_hi = map(F, family["guide_initial_ratio"])
    suffix = "1" * family["guide_side_rows"] + family["guide_tail"]
    assert 0 < initial_lo < initial_hi
    assert pure_run(Interval(initial_lo), suffix, c)[0].hi < pin
    assert pin < pure_run(Interval(initial_hi), suffix, c)[0].lo
    _, radial, t, _ = pure_run(Interval(initial_lo, initial_hi), suffix, c)
    ratio_factor = 4 * (1 + pin)**2 / (1 + pin**2)
    guide = ratio_factor * (1 - radial.square()) / (1 + t).square()
    suffix_error = score_error_factor * q**len(suffix)
    guide_margin = guide.lo - THRESHOLD
    physical_margin = guide_margin - retention_score_lip * eta_width - suffix_error
    assert physical_margin > F("0.000000023")
    return suffix, guide_margin, physical_margin, suffix_error


def drift(c, count_ratio, alpha, s_cap):
    steps = 140
    _, _, _, h = pure_run(Interval(0), "1" * steps, c)
    error = alpha**steps * s_cap
    fixed_h = Interval(h.lo - error, h.hi + error)
    e = Interval((1 - c) / (1 + c))
    multiplier = (1 + e * fixed_h) / (1 - e)
    log_c = log_point(c)
    return (log_point(multiplier.lo)[0] + count_ratio * log_c[0],
            log_point(multiplier.hi)[1] + count_ratio * log_c[1])


def audit_slope_crossing(family, bounds):
    eta_low, eta_high = map(F, family["eta"])
    c_min, c_max = map(F, bounds["retention"])
    assert c_min <= 1 - eta_high < 1 - eta_low <= c_max
    s_cap = F(bounds["radial_cap"])
    h_cap = F(bounds["t_and_abs_h_cap"])
    alpha = F(bounds["transverse_jacobian_bound"])
    gamma = F(bounds["h_to_log_slope_increment"])
    n, m, k_min = (family[key] for key in ("n_per_k", "m_per_k", "minimum_k"))
    assert n >= 4 and n % 2 == m % 2 == 0 and m >= family["guide_side_rows"]
    e_min, e_max = ((1 - c) / (1 + c) for c in (c_max, c_min))
    assert SIDE_GROWTH_MIN <= (1 - e_min * h_cap) / (1 - e_min)
    assert (1 + e_max * h_cap) / (1 - e_max) <= SIDE_GROWTH_MAX

    # Bound the change from R=0 at identical transverse input by 2 R².
    scale_squared = F(101, 100)**2
    denom = 1 + (1 - s_cap**2) * F(4, 5)**2
    j_squared = F(3, 25)**2
    assert 2 * scale_squared / denom**2 < 2
    assert j_squared * scale_squared * (1 / denom + 1 / denom**2) < 2
    prehit_square_sum = 1 / (1 - SIDE_GROWTH_MIN**-2)
    error_bound = 4
    assert gamma * (s_cap + 2 * prehit_square_sum) / (1 - alpha) < error_bound

    low_eta_drift = drift(1 - eta_low, F(n, m), alpha, s_cap)
    high_eta_drift = drift(1 - eta_high, F(n, m), alpha, s_cap)
    drift_buffer = F(2, 10**13)
    assert low_eta_drift[1] < -drift_buffer < 0 < drift_buffer < high_eta_drift[0]

    # At a hypothetical low-end first hit, j <= mk. At the high end test
    # j = mk - 100 under the assumption that the hit has not yet happened.
    runway = 100
    assert k_min * m * drift_buffer == 120 and k_min * m > runway
    assert log_point(SIDE_GROWTH_MIN)[0] > 0
    assert log_point(SIDE_GROWTH_MAX)[1] < F(1, 5)
    assert log_point(SEED_RATIO * c_min)[0] > -1
    assert log_point(F(2))[1] < 1
    assert 120 - error_bound > runway
    assert 120 - 1 - F(runway, 5) - error_bound > 0

    tail = family["guide_tail"]
    side_rows = len(tail) - tail.count("3")
    assert SIDE_GROWTH_MAX**side_rows / 2**runway < F(1, 4)
    assert c_min**tail.count("3") * SIDE_GROWTH_MIN**runway > 4
    assert F(1, 4) < F(family["terminal_ratio"]) < 4
    assert (2 * (1 + F(1, 4)))**2 < THRESHOLD
    return low_eta_drift, high_eta_drift


def word_families(family):
    # Import only the pinned minimized alphabet and acceptance set.
    language = run_path(str(HERE / "ch39-folded-pell-native-language.py"))
    transitions, accepting = language["TRANSITIONS"], language["ACCEPTING"]

    def follow(state, word):
        for row in word:
            state = transitions[state][int(row) - 1]
        return state

    tail = family["guide_tail"]
    plus, minus = tail, tail.translate(MIRROR)
    assert follow(0, "3333") == follow(14, "33") == 14
    assert follow(14, "11") == follow(4, "11") == 4
    assert follow(4, plus[:-3]) == 14 and follow(14, plus[-3:]) == 10
    assert follow(0, "33333") == follow(9, "33") == 9
    assert follow(9, "22") == follow(10, "22") == 10
    assert follow(10, minus[:-3]) == 9 and follow(9, minus[-3:]) == 4
    assert {4, 10} <= accepting
    return {
        "minimum_k": family["minimum_k"],
        "n_per_k": family["n_per_k"],
        "m_per_k": family["m_per_k"],
        plus[-3:]: {"word": f"3^n 1^m {plus}", "inlet_tag": 14, "terminal_tag": 10},
        minus[-3:]: {"word": f"3^(n+1) 2^m {minus}", "inlet_tag": 9, "terminal_tag": 4},
    }


def main():
    inputs = json.loads((HERE / f"{STEM}-inputs.json").read_text(encoding="utf-8"))
    bounds = inputs["matched_terminal_slope"]
    family = inputs["crossing_family"]
    comparison = inputs["period_comparison"]
    earlier_lo, earlier_hi = map(F, comparison["sharper_finite_crossing_eta"])
    eta_low, eta_high = map(F, family["eta"])
    assert earlier_lo < earlier_hi < eta_low < eta_high < F(comparison["uniform_eta_ceiling"])

    score_factor, retention_lip = audit_contraction(bounds)
    suffix, guide_margin, physical_margin, suffix_error = guide_score(
        family, 1 - eta_low, eta_high - eta_low, F(bounds["matched_slope_decay"]),
        score_factor, retention_lip,
    )
    endpoint_drifts = audit_slope_crossing(family, bounds)

    def scaled_outward(interval, scale):
        lo, hi = interval
        return [(lo * scale).__floor__(), (hi * scale).__ceil__()]

    result = {
        "eta_interval": family["eta"],
        "terminal_R_pin": family["terminal_ratio"],
        "guide_suffix": suffix,
        "guide_margin_at_eta_low_floor_in_units_1e_12": (guide_margin * 10**12).__floor__(),
        "physical_margin_on_eta_interval_floor_in_units_1e_12": (physical_margin * 10**12).__floor__(),
        "contraction_error_ceiling_in_units_1e_15": (suffix_error * 10**15).__ceil__(),
        "log_slope_drift_at_eta_endpoints_in_units_1e_16": [
            scaled_outward(drift_bound, 10**16) for drift_bound in endpoint_drifts
        ],
        "word_families": word_families(family),
    }
    report = json.dumps(result, indent=2) + "\n"
    if report.encode("utf-8") != (HERE / f"{STEM}.json").read_bytes():
        raise SystemExit("Crossing certificate differs from the pinned R505 replay")
    print(report, end="")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run this certificate with assertions enabled")
    main()
