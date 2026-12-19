"""Check curvature and optimizer localization for matched Pell profiles."""
import argparse
from contextlib import redirect_stdout
from dataclasses import dataclass
from fractions import Fraction
from io import StringIO
import json
from pathlib import Path
from runpy import run_path

SCALE = 10**16
HERE = Path(__file__).resolve().parent
STEM = "ch39-folded-pell-"
RETENTION = (Fraction(16257, 20000), Fraction(203233, 250000))
RADIAL_CAP = Fraction(1, 4)
TRACE_CAP = Fraction(137, 10000)
FIRST_CAPS = (".146", ".006", ".001")
SECOND_CAPS = (".22", ".010", ".0019")
OPTIMIZER_RATIOS = ("1.00125", "1.00193")


@dataclass(frozen=True, slots=True)
class Interval:
    lo: int
    hi: int

    def __post_init__(self):
        if type(self.lo) is not int or type(self.hi) is not int:
            raise TypeError("Scaled interval endpoints must be integers")
        if self.lo > self.hi:
            raise ValueError("Interval lower endpoint exceeds upper endpoint")

    @classmethod
    def bounds(cls, lower, upper=None):
        lower = Fraction(lower) * SCALE
        upper = lower if upper is None else Fraction(upper) * SCALE
        if lower > upper:
            raise ValueError("Interval lower endpoint exceeds upper endpoint")
        return cls(lower.numerator // lower.denominator,
                   -(-upper.numerator // upper.denominator))

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        other = interval(other)
        products = (self.lo*other.lo, self.lo*other.hi,
                    self.hi*other.lo, self.hi*other.hi)
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    __rmul__ = __mul__

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        high = max(self.lo**2, self.hi**2)
        return Interval(low // SCALE, -(-high // SCALE))

    def reciprocal(self):
        if self.lo <= 0 <= self.hi:
            raise ValueError(f"Denominator contains zero: {self}")
        return Interval(SCALE**2 // self.hi, -(-SCALE**2 // self.lo))

    def __truediv__(self, other):
        return self * interval(other).reciprocal()

    def abs_upper(self):
        return max(-self.lo, self.hi)


def interval(value):
    return value if isinstance(value, Interval) else Interval.bounds(value)


@dataclass(frozen=True, slots=True)
class Jet:
    value: Interval
    first: Interval
    second: Interval

    def __add__(self, other):
        other = jet(other)
        return Jet(self.value+other.value, self.first+other.first,
                   self.second+other.second)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.value, -self.first, -self.second)

    def __sub__(self, other):
        return self + -jet(other)

    def __rsub__(self, other):
        return jet(other) + -self

    def __mul__(self, other):
        other = jet(other)
        return Jet(self.value*other.value,
                   self.first*other.value + self.value*other.first,
                   self.second*other.value + 2*self.first*other.first
                   + self.value*other.second)

    __rmul__ = __mul__

    def square(self):
        return Jet(self.value.square(), 2*self.value*self.first,
                   2*(self.first.square()+self.value*self.second))

    def reciprocal(self):
        inverse = self.value.reciprocal()
        first = -self.first*inverse.square()
        second = -(self.second*inverse+2*self.first*first)*inverse
        return Jet(inverse, first, second)

    def __truediv__(self, other):
        return self * jet(other).reciprocal()


def jet(value):
    return value if isinstance(value, Jet) else Jet(interval(value), interval(0), interval(0))


def cap(bound):
    return Interval.bounds(-Fraction(bound), Fraction(bound))


def fraction_to_p(r):
    return r*r/(1+r*r)


def p_jet(p):
    return Jet(p, 2*p*(1-p), 4*p*(1-p)*(1-2*p))


def row(z, p, retention, sign):
    """Propagate jets in log ratio through row 1 (+1), 2 (-1), or 3 (0)."""
    s, t, h = z
    p = p_jet(p)
    if sign:
        e = jet((1-retention)/(1+retention))
        a = (1-e)/(1+e*t)
        d = (1+sign*e*h)/(1+e*t)
        j = (e+t)/(1+e*t)
        g = (e+sign*h)/(1+sign*e*h)
        log_factor = 1+sign*e*h
        derivative = log_factor.first/log_factor.value
        x_first = 1+derivative
        x_second = log_factor.second/log_factor.value - derivative.square()
    else:
        a, d, j, g = jet(1), jet(retention), t, h
        x_first, x_second = interval(1), interval(0)
    radius_squared = 1-s.square()
    a2, d2 = a.square(), d.square()
    y = radius_squared*p*d2
    zz = radius_squared*(a2+p*(d2-a2))
    inverse = (1+zz).reciprocal()
    result = (2*inverse-1, (j.square()+g.square()*y)*inverse, j*g*(sign or 1))
    assert x_first.lo > 0
    return tuple(Jet(q.value, q.first/x_first,
                     (q.second-q.first*x_second/x_first)/x_first.square()) for q in result)


def split(lo, hi, n):
    """Cover ordered rational endpoints by n closed outward-rounded cells."""
    if type(n) is not int:
        raise TypeError("Subdivision count must be an integer")
    if n < 1:
        raise ValueError("Subdivision count must be positive")
    lo, hi = Fraction(lo), Fraction(hi)
    if lo > hi:
        raise ValueError("Subdivision lower endpoint exceeds upper endpoint")
    step = (hi-lo)/n
    return [Interval.bounds(lo+step*i, lo+step*(i+1)) for i in range(n)]


def audit_grid(n_p, n_s, slopes, curvatures, retention):
    """Bound all six output derivative coordinates on the signed rectangle."""
    domain = (split(-RADIAL_CAP, RADIAL_CAP, n_s),
              Interval.bounds(0, TRACE_CAP), cap(TRACE_CAP))
    p_cells = split(Fraction(0), Fraction(1), n_p)
    derivative_pins = list(zip(map(cap, slopes), map(cap, curvatures)))
    upper = {}
    for sign in (0, 1):
        row_upper = [[0, 0] for _ in range(3)]
        for s in domain[0]:
            z = tuple(Jet(v, d1, d2) for v, (d1, d2) in
                      zip((s, *domain[1:]), derivative_pins))
            for p in p_cells:
                result = row(z, p, retention, sign)
                for limits, q in zip(row_upper, result):
                    limits[0] = max(limits[0], q.first.abs_upper())
                    limits[1] = max(limits[1], q.second.abs_upper())
        upper[sign] = row_upper
    return upper


def intersect(left, right):
    return Interval(max(left.lo, right.lo), min(left.hi, right.hi))


def ratio_factor(h, retention, sign):
    if sign == 0:
        return retention
    e = (1-retention)/(1+retention)
    return (1+sign*e*h)/(1-e)


def p_box(r):
    """Enclose R^2/(1+R^2) for a nonnegative ratio, including R=0."""
    if r.lo < 0:
        raise ValueError("Ratio interval must be nonnegative")
    lo, hi = (Fraction(n, SCALE) for n in (r.lo, r.hi))
    return Interval.bounds(fraction_to_p(lo), fraction_to_p(hi))


def score_log_slope(r, states):
    s, t, _ = states
    balance = 2*r/(1+r) - 2*p_box(r)
    return balance - 2*s.value*s.first/(1-s.value.square()) - 2*t.first/(1+t.value)


def terminal_slope(value, signs, slopes, curvatures, retention, n_s, n_r):
    """Enclose d(log L^2)/d(log R) at a positive exact terminal ratio.

    Supply the row signs in chronological order and inlet derivative caps.
    The retention interval must be contained in the certified band. The
    subdivisions are closed in the first inlet's s and ratio coordinates.
    """
    output_ratio = Interval.bounds(value)
    ratio_bounds = [output_ratio]
    for sign in reversed(signs):
        ratio_bounds.append(ratio_bounds[-1]/ratio_factor(cap(TRACE_CAP), retention, sign))
    ratio_bounds.reverse()
    derivative_pins = tuple(zip(map(cap, slopes), map(cap, curvatures)))
    first = ratio_bounds[0]
    lower, upper = SCALE, -SCALE
    for s in split(-RADIAL_CAP, RADIAL_CAP, n_s):
        start = (s, Interval.bounds(0, TRACE_CAP), cap(TRACE_CAP))
        for ratio in split(Fraction(first.lo, SCALE), Fraction(first.hi, SCALE), n_r):
            z = tuple(Jet(v, d1, d2) for v, (d1, d2) in zip(start, derivative_pins))
            for index, sign in enumerate(signs):
                next_ratio = ratio*ratio_factor(z[2].value, retention, sign)
                allowed = ratio_bounds[index+1]
                if next_ratio.hi < allowed.lo or next_ratio.lo > allowed.hi:
                    break
                z = row(z, p_box(ratio), retention, sign)
                ratio = intersect(next_ratio, allowed)
            else:
                slope = score_log_slope(output_ratio, z)
                lower, upper = min(lower, slope.lo), max(upper, slope.hi)
    assert lower <= upper
    return Interval(lower, upper)


def derivative_certificate(refined=False):
    """Recompute the original fixed-grid certificate on either closed cover."""
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    n_p, n_s = (128, 40) if refined else (64, 20)
    n_terminal_s, n_terminal_r = (32, 16) if refined else (16, 8)
    c = Interval.bounds(*RETENTION)
    slopes, curvatures = FIRST_CAPS, SECOND_CAPS
    outputs = audit_grid(n_p, n_s, slopes, curvatures, c)
    for limits in outputs.values():
        for (d1, d2), slope, curvature in zip(limits, slopes, curvatures, strict=True):
            assert d1 < Fraction(slope)*SCALE
            assert d2 < Fraction(curvature)*SCALE

    # Common bounds after any final row, taken from the interval audit.
    s_first, s_second = Fraction(".145"), Fraction(".192")
    t_first, t_second = Fraction(".00471"), Fraction(".00666")
    for limits in outputs.values():
        for pair, first, second in zip(limits[:2],
                                       (s_first, t_first), (s_second, t_second), strict=True):
            assert pair[0] <= first*SCALE and pair[1] <= second*SCALE
    a = RADIAL_CAP
    trace = 2*(t_second+t_first**2)
    radial = 2*a*s_second/(1-a**2)
    upper_correction = trace + radial
    lower_correction = upper_correction + 2*(1+a**2)*s_first**2/(1-a**2)**2
    for lower_ratio, modulus in ((Fraction(1, 2), Fraction(1, 50)),
                                 (Fraction(3, 4), Fraction(3, 10))):
        balance_upper = Fraction(1, 2) - 4*lower_ratio**2/(1+lower_ratio**2)**2
        assert balance_upper + upper_correction < -modulus
    assert Fraction(5, 9) + lower_correction < Fraction(3, 4)
    assert Fraction(15, 2)/(1+TRACE_CAP)**2 > Fraction(36, 5)

    ratios = OPTIMIZER_RATIOS
    endpoint_slopes = {
        ratio: terminal_slope(ratio, (1, 0, -1), slopes, curvatures, c,
                              n_terminal_s, n_terminal_r)
        for ratio in ratios
    }
    assert endpoint_slopes[ratios[0]].lo >= 55575690558
    assert endpoint_slopes[ratios[1]].hi <= -71181081025
    return {
        "scale": SCALE,
        "retention": list(map(str, RETENTION)),
        "p_s_cells_per_row": [n_p, n_s],
        "terminal_s_r_cells_per_endpoint": [n_terminal_s, n_terminal_r],
        "graph_first_derivative_caps": slopes,
        "graph_second_derivative_caps": curvatures,
        "ordered_transverse_coordinates": ["s", "t", "h"],
        "derivative_absolute_upper_scaled": {"row_1": outputs[1], "row_3": outputs[0]},
        "log_score_curvature_on_half_to_two": ["-3/4", "-1/50"],
        "log_score_curvature_upper_on_threshold_interval": "-3/10",
        "terminal_132_log_score_slope_scaled": {
            r: [p.lo, p.hi] for r, p in endpoint_slopes.items()
        },
        "terminal_132_and_231_open_optimizer_ratio_interval": ratios,
    }


def check_source_premises():
    """Recompute the source premises used for profile limits and eligibility."""
    bounds = json.loads((HERE / f"{STEM}unbounded-crossings-inputs.json").read_text(
        encoding="utf-8"))["matched_terminal_slope"]
    assert tuple(map(Fraction, bounds["retention"])) == RETENTION
    assert Fraction(bounds["radial_cap"]) == RADIAL_CAP
    assert Fraction(bounds["t_and_abs_h_cap"]) == TRACE_CAP

    # The all-tags replay calls the signed-domain and contraction checks in
    # fixed-retention.py and recomputes the reverse DFA and disk bounds.
    closure = run_path(str(HERE / f"{STEM}all-tags-closure.py"))
    with redirect_stdout(StringIO()) as replay:
        closure["main"]()
    premises = json.loads(replay.getvalue())
    assert Fraction(premises["steering_premises"]["matched_terminal_decay"]) == Fraction(7, 10)
    assert Fraction(premises["score_envelope"]["threshold_squared"]) == Fraction(196, 25)

    threshold = run_path(str(HERE / f"{STEM}threshold.py"))
    assert RETENTION == (threshold["TWO_PREDECESSOR_RETENTION"],
                         1 - threshold["SEVENTEEN_BEAT_STRENGTH"])
    trace_floor, signed_floor, same_row_margin, _ = threshold["check_suffix_comparison"](
        RETENTION[1])
    assert trace_floor > Fraction(51667097, 10**12)
    assert signed_floor > Fraction(47620758, 10**12)
    margin_floor = Fraction(476292, 10**12)
    assert same_row_margin > margin_floor

    native = closure["load"]("native-language")
    tags = set(range(len(native["TRANSITIONS"])))
    assert closure["reachable"](native["TRANSITIONS"], 0) == tags
    routes = {}
    for word in ("132", "231"):
        terminals = ((tag, native["follow"](word, tag)) for tag in sorted(tags))
        routes[word] = [[a, b] for a, b in terminals if b in native["ACCEPTING"]]
    assert routes == {
        "132": [[4, 10], [7, 2], [8, 2], [14, 10], [15, 10]],
        "231": [[3, 0], [9, 4], [10, 4], [12, 4], [13, 0]],
    }
    return {
        "closure_replay": premises,
        "accepting_routes": routes,
        "same_row_comparison_strict_floor": str(margin_floor),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true", help="use the finer closed cover")
    parser.add_argument("--derivatives-only", action="store_true",
                        help="emit the original fixed-grid certificate on its own")
    args = parser.parse_args()
    certificate = derivative_certificate(args.refined)
    if not args.derivatives_only:
        certificate["source_premises"] = check_source_premises()
    print(json.dumps(certificate, indent=2))


if __name__ == "__main__":
    main()
