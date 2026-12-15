"""Fixed-defect rational interval and integral separation certificate."""
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import ceil, factorial, floor, gcd, isqrt
from pathlib import Path
from runpy import run_path
import json

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "inputs/r645/inputs"
ETA = Q(1, 2**30)
SCALE = 2**768
SIGNS = (1, -1, 0)
EPS = Q(1, 2**12)
BUDGET = Q(3443, 2**200)


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    @classmethod
    def bounds(cls, lo, hi):
        return cls(floor(lo * SCALE), ceil(hi * SCALE))

    @classmethod
    def exact(cls, x):
        return cls.bounds(x, x)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        values = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(values) // SCALE, -(-max(values) // SCALE))

    def __truediv__(self, other):
        assert other.lo > 0
        values = [Q(a * SCALE, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(floor(min(values)), ceil(max(values)))

    def sqrt(self):
        assert self.lo >= 0
        return Interval(isqrt(self.lo * SCALE), isqrt(self.hi * SCALE) + 1)

    def mid(self):
        return Q(self.lo + self.hi, 2 * SCALE)

    def limits(self):
        return Q(self.lo, SCALE), Q(self.hi, SCALE)


ZERO, ONE, TWO = map(Interval.exact, (0, 1, 2))
RETENTION, HALF = map(Interval.exact, (1 - ETA, ETA / 2))
SQRT_TWO = TWO.sqrt()


def trajectory(suffix, inlet_ratio):
    """Pure reference, rescaled to U=1 at each step."""
    p, q, v, t = (ONE + inlet_ratio * inlet_ratio).sqrt(), ZERO, inlet_ratio, ZERO
    for row in suffix:
        if row == 2:
            u, v, t = ONE, RETENTION * v, RETENTION * t
        else:
            side = Interval.exact(SIGNS[row])
            mass = HALF * (p + q)
            p, q = RETENTION * p + mass, RETENTION * q + mass
            v, t = RETENTION * v + HALF * (v + side * t), RETENTION * t + HALF * (t + side * v)
            u = RETENTION
        squared_u = TWO * p * u
        p, q, v, t = ((p * p + u * u + v * v) / squared_u,
                      (q * q + t * t) / squared_u,
                      (TWO * p * v) / squared_u,
                      (TWO * q * t) / squared_u)
    return v, ONE - (ONE + v) / (SQRT_TWO * (p + q))


def matched_loss(suffix, y):
    assert abs(y) < Q(1, 2**80)
    exp_polynomial = sum(y**i / factorial(i) for i in range(11))
    tail = 2 * abs(y)**11
    target = Interval.bounds(exp_polynomial - tail, exp_polynomial + tail)
    r = target.mid()
    # This is only a search for a bracket. Its correctness uses the two signs.
    for _ in range(22):
        value, _ = trajectory(suffix, Interval.exact(r))
        r += (target - value).mid()
    radius = Q(1, 2**530)
    a, b = Interval.exact(r - radius), Interval.exact(r + radius)
    assert Q(31, 32) < a.limits()[0] < b.limits()[1] < Q(33, 32)
    assert trajectory(suffix, a)[0].hi < target.lo
    assert trajectory(suffix, b)[0].lo > target.hi
    return trajectory(suffix, Interval(a.lo, b.hi))[1].limits()


def center_and_slope(suffix, center):
    step = Q(1, 2**180)
    lower = matched_loss(suffix, center - step)
    upper = matched_loss(suffix, center + step)
    # Average slope on a symmetric interval varies from the central slope
    # by at most (3/8) times the mean distance step/2.
    pad = Q(3, 16) * step
    slope = ((upper[0] - lower[1]) / (2 * step) - pad,
             (upper[1] - lower[0]) / (2 * step) + pad)
    return matched_loss(suffix, center), slope


def quadratic_bound(phase, slope, curvature, lower):
    """Endpoint or vertex of each sign-dependent quadratic."""
    values = []
    for a, b, positive in ((phase[0], min(0, phase[1]), False),
                           (max(0, phase[0]), phase[1], True)):
        if a > b:
            continue
        derivative = slope[int(positive != lower)]
        candidates = [a, b]
        if lower:
            candidates.append(max(a, min(b, -derivative / curvature)))
        values.extend(derivative * x + curvature * x*x / 2 for x in candidates)
    return (min if lower else max)(values)


def loss_interval(suffix, phase, reference, curvature, target):
    central, slope = reference
    transfer = 9 * 3**len(suffix) * ETA**(len(suffix) + 2)
    return (
        central[0] - target + quadratic_bound(phase, slope, curvature[0], True) - transfer,
        central[1] - target + quadratic_bound(phase, slope, curvature[1], False) + transfer,
    )


LAG_UNIT = ETA**3 / 8 + 7 * ETA**4 / 32
LOWER_LAG_UNIT = ETA**3 / 8 + 12 * ETA**4 / 32
UPPER_LAG_UNIT = ETA**3 / 8 + Q(22, 3) * ETA**4 / 32


def lag_pad(sides):
    return Q(3, 32) * max(0, sides - 1) * ETA**4 + 5 * sides * ETA**5


def structured_offsets(sides):
    remainder = 5 * sides * ETA**5
    return -3 * sides * ETA**4 / 32 - remainder, Q(8, 3) * sides * ETA**4 / 32 + remainder


def suffix_lag_cost(suffix):
    pairs = sum(a != 2 and b != 2 for a, b in zip(suffix, suffix[1:]))
    runs = sum(row != 2 for row in suffix) - pairs
    switches = sum(a != 2 and b != 2 and a != b for a, b in zip(suffix, suffix[1:]))
    return runs + 2 * switches


def verify_lattice(model, r644):
    r643 = run_path(str(INPUTS / "r643-audit.py"))
    table, multiply, transpose = (r644[name] for name in ("table", "multiply", "transpose"))
    pauli = table(model, "def square :", "/--")
    reader = tuple(a+b+c-d for a, b, c, d in zip(pauli[2], pauli[7], pauli[6], pauli[5], strict=True))
    identity = r644["IDENTITY"]
    frames = [identity, *table(model, "def frame :", "/--")]
    assert len(frames) == 3 and all(multiply(transpose(f), f) == identity for f in frames)
    assert multiply(multiply(reader, reader), reader) == tuple(8*x for x in reader)
    r643["verify_chart"]([tuple(2*x for x in f) for f in frames], reader)
    # Each symmetrized basis product of the integer lattice is again in it.
    basis = ((1, 1, 0, 0, 0), (1, -1, 0, 0, 0), (0, 0, 2, 0, 0),
             (0, 0, 0, 1, 1), (0, 0, 0, 1, -1))
    chart = r643["chart"]
    for left_idx, left in enumerate(basis):
        for right_idx, right in enumerate(basis[left_idx:], left_idx):
            lmat, rmat = chart(*left), chart(*right)
            result = multiply(lmat, rmat)
            if left_idx != right_idx:
                result = tuple(a + b for a, b in zip(result, multiply(rmat, lmat), strict=True))
            p, q, u, v, t = (Q(result[0]+result[5], 2), Q(result[10]+result[15], 2),
                             Q(result[1]), Q(result[0]-result[5], 2), Q(result[10]-result[15], 2))
            assert result == chart(p, q, u, v, t)
            assert all(x.denominator == 1 for x in ((p+q)/2, (p-q)/2, u/2, (v+t)/2, (v-t)/2))
    assert (10 + 0) // 2 == 5 < 8


def integral_row(row, state, primitive=False):
    p, q, u, v, t = state
    denominator = 2**30
    retained = denominator - 1
    if row == 2:
        p, q, u, v, t = denominator*p, denominator*q, denominator*u, retained*v, retained*t
    else:
        e = SIGNS[row]
        assert (p+q) % 2 == (v+t) % 2 == 0
        mass = (p+q)//2
        p, q, u, v, t = (retained*p+mass, retained*q+mass, retained*u,
                         retained*v+(v+e*t)//2, retained*t+(t+e*v)//2)
    p, q, u, v, t = p*p+u*u+v*v, q*q+t*t, 2*p*u, 2*p*v, 2*q*t
    if primitive:
        assert (p+q) % 2 == (v+t) % 2 == u % 2 == 0
        divisor = gcd((p+q)//2, (p-q)//2, u//2, (v+t)//2, (v-t)//2)
        assert divisor > 0 and all(c % divisor == 0 for c in (p, q, u, v, t))
        p, q, u, v, t = (c//divisor for c in (p, q, u, v, t))
    return p, q, u, v, t


def verify_quartic_short_words(box, log, ell):
    """Compare the general quartic interval with short exact row trajectories."""
    seed = (10, 0, 8, 6, 0)
    center_step = log(box.point(1 - ETA))
    tested = 0
    for word in product(range(3), repeat=5):
        history = [seed]
        lag, quartic = 0, Q(0)
        for j, row in enumerate(word):
            e = SIGNS[row]
            a = SIGNS[word[j-1]] if j > 0 else 0
            b = SIGNS[word[j-2]] if j > 1 else 0
            lag += e*a
            quartic += 6*e*a
            if e*a and b:
                p, q, _, v, _ = history[j-2]
                quartic += (1 + Q(v, p+q)**2)*e*a + 2*e*b
            history.append(integral_row(row, history[-1], primitive=True))
        sides = len(word) - word.count(2)
        _, _, u, v, _ = history[-1]
        phase = log(box.point(Q(4*v, 3*u)))
        geometric = ell.scale(sides) + center_step.scale(len(word)-sides)
        remainder = phase - geometric - box.point(lag*ETA**3/8 + quartic*ETA**4/32)
        assert max(map(abs, remainder.limits())) <= 5*sides*ETA**5 + Q(1, 2**290)
        assert 12*lag - 3*sides <= quartic <= Q(22*lag + 8*sides, 3)
        tested += 1
    return tested


def main():
    for name, record in json.loads((INPUTS / "provenance.json").read_bytes()).items():
        assert sha256((INPUTS / name).read_bytes()).hexdigest() == record["sha256"], name
    r644 = run_path(str(INPUTS / "r644-certificate.py"))
    r645 = run_path(str(INPUTS.parent / "certify.py"))
    r644["check_remainder_constants"]()
    defect_cap = Q(1, 100)
    assert 4 * defect_cap / (1 - 3 * defect_cap) < 3
    assert (3 / (2 - defect_cap)) / (1 - 3 * defect_cap**5 / (2 - defect_cap)) < 5
    n, m, k = (r644[name] for name in ("N", "M", "K"))
    box, log = r644["Box"], r644["log"]
    model = (INPUTS / "pinned-model.lean").read_text()
    verify_lattice(model, r644)
    jets = {d: json.loads((INPUTS / f"c{d}-jets.json").read_bytes()) for d in (38, 39)}
    p = {d: sum(Q(c) * ETA**i for i, c in enumerate(jets[d][f"P{d}_low_to_high"])) for d in jets}
    center = sum(Q(c) * ETA**i for i, c in enumerate(jets[39]["phase"]["Y20_low_to_high"]))
    assert 0 < p[38] < p[39] < Q(1, 2**31)
    unit = ETA**2 / 10**9
    h = log(box.point(Q(4, 3)))
    ell = log(box.point((1 - ETA / 2) / (1 - ETA)))
    delta = log(box.point((1 - ETA / 2)**2 / (1 - ETA)))
    short_row_checks = verify_quartic_short_words(box, log, ell)
    exclusions = r644["count_exclusion"]((h, ell, delta), center)
    short_phase = (-ETA**2, exclusions["m_below_target_upper"] * unit - center)
    assert (
        exclusions["k_below_Q_upper"] * unit - center < -ETA**2
        and exclusions["k_above_Q_lower"] * unit - center > ETA**2
        and short_phase[0] < short_phase[1] < 0
    )
    # Use the R645 Taylor curvature correction at zero and its analytic derivative bound.
    error = r645["curvature_error"](center)
    assert error < Q(1, 8)
    curvature = Q(1, 4) - error, Q(1, 4) + error
    far_floor = ETA**4 / 32 - 4096 * ETA**7
    references = {}

    def reference(suffix):
        if suffix not in references:
            references[suffix] = center_and_slope(suffix, center)
        return references[suffix]

    short_sides = k + 2 * (m - 1)
    short_baseline_hi = (-h + ell.scale(k) + delta.scale(m - 1) - box.point(center)).limits()[1]
    floors = []
    for prefix in product(range(3), repeat=4):
        suffix = (*prefix, 1)
        hi = short_baseline_hi + (short_sides - suffix_lag_cost(suffix)) * LAG_UNIT + lag_pad(short_sides)
        assert short_phase[0] < hi < short_phase[1]
        phase = short_phase[0], hi
        floors.append((loss_interval(suffix, phase, reference(suffix), curvature, p[39])[0], suffix))
    short_floor, worst = min(floors)
    assert short_floor < far_floor < Q(1, 1000) - p[39]
    assert short_floor > Q(5636704331, 10**12) * ETA**4
    short_bounds = {}
    for d, target in p.items():
        floor_value = short_floor + p[39] - target
        strict_lower = ceil(floor_value * 10**16 / ETA**4) - 1
        assert strict_lower * ETA**4 / 10**16 < floor_value
        short_bounds[d] = strict_lower

    baseline = (-h + ell.scale(k) + delta.scale(m) - box.point(center)).limits()
    # Local phase box inherited from the all-word envelope at the R644 upper budget.
    assert 32 * (BUDGET + 4096 * ETA**7) < ETA**4
    assert ETA**4 < Q(1, 2**26) and ETA**2 + abs(center) < EPS
    sides = n - m
    all_lag_radius = (sides - 1) * LAG_UNIT + lag_pad(sides)
    all_lags = baseline[0] - all_lag_radius, baseline[1] + all_lag_radius
    near_phase = max(all_lags[0], -ETA**2), min(all_lags[1], ETA**2)
    assert near_phase[0] < 0 < near_phase[1]
    # Reflection interchanges 0 and 1. Suffixes below represent both orientations.
    frontier = [(1,)]
    levels = []
    for depth in range(1, 7):
        surviving = []
        excluded_floor = None
        for suffix in frontier:
            # Ignore any ancestral branch already excluded by a shallower bound.
            lower = loss_interval(suffix, near_phase, reference(suffix), curvature, p[39])[0]
            if lower <= BUDGET:
                surviving.append(suffix)
            else:
                excluded_floor = lower if excluded_floor is None else min(excluded_floor, lower)
        levels.append({
            "depth": depth,
            "classes_checked_up_to_reflection": len(frontier),
            "classes_surviving_up_to_reflection": len(surviving),
            "excluded_class_strict_floor_units_2^-200": (
                ceil(excluded_floor * 2**200) - 1 if excluded_floor is not None else None
            ),
        })
        frontier = [(row, *suffix) for suffix in surviving for row in range(3)]
    # Required lags use the interval inequality for both signs of u.
    tau = Q(163, 1000) * ETA**3
    for suffix in surviving:
        central, slope = reference(suffix)
        transfer = 9 * 3**len(suffix) * ETA**(len(suffix) + 2)
        # Exact symmetric test outside |u| < tau within the near phase domain.
        for wing in ((near_phase[0], -tau), (tau, near_phase[1])):
            assert (central[0] - p[39] - transfer
                    + quadratic_bound(wing, slope, curvature[0], True)) > BUDGET
    assert surviving
    pad = lag_pad(sides)
    coarse_lags = (ceil((-tau - baseline[1] - pad) / LAG_UNIT),
                   floor((tau - baseline[0] + pad) / LAG_UNIT))
    lower_offset, upper_offset = structured_offsets(sides)
    lag_limits = (max(coarse_lags[0], ceil((-tau - baseline[1] - upper_offset) / UPPER_LAG_UNIT)),
                  min(coarse_lags[1], floor((tau - baseline[0] - lower_offset) / LOWER_LAG_UNIT)))
    lag_floors = {}
    for lag in range(lag_limits[0], lag_limits[1] + 1):
        phase = (max(near_phase[0], baseline[0] + LAG_UNIT * lag - pad,
                     baseline[0] + LOWER_LAG_UNIT * lag + lower_offset),
                 min(near_phase[1], baseline[1] + LAG_UNIT * lag + pad,
                     baseline[1] + UPPER_LAG_UNIT * lag + upper_offset))
        assert phase[0] <= phase[1]
        for degree, target in p.items():
            class_floors = []
            for suffix in surviving:
                lo, hi = loss_interval(suffix, phase, reference(suffix), curvature, target)
                class_floors.append(max(Q(0), lo, -hi))
            lag_floors.setdefault(lag, {})[degree] = floor(min(class_floors) * 2**200)

    height = {}
    prefix_depth = 5
    states = [(10, 0, 8, 6, 0)]
    for _ in range(prefix_depth):
        states = [integral_row(row, state, primitive=True) for state in states for row in range(3)]
    assert len(states) == 243 and all((p+q) % 2 == 0 for p, q, *_ in states)
    prefix_trace_bits = max(((p+q)//2).bit_length() for p, q, *_ in states)
    assert prefix_trace_bits == 1927
    for d, target in p.items():
        denom = (1 - target).denominator
        assert denom & (denom - 1) == 0 and denom >= 4
        height[d] = (f"2^-({prefix_trace_bits+62}*2^{n-prefix_depth+1}"
                     f"+{2*(denom.bit_length()-1)-123})")
    print(json.dumps({
        "eta": str(ETA),
        "duration": n,
        "strict_lower_at_length_n_both_losses": height,
        "primitive_prefix_depth": prefix_depth,
        "primitive_prefix_quarter_trace_bits": prefix_trace_bits,
        "strict_shorter_word_lower_in_eta^4_over_10^16": short_bounds,
        "shorter_bound_worst_suffix_up_to_reflection": "".join(map(str, worst)),
        "common_closed_duration_budget_upper_in_eta^4_over_10^16": min(short_bounds.values()),
        "suffix_exclusion_budget": str(BUDGET),
        "suffix_refinement": levels,
        "surviving_suffixes_up_to_reflection": ["".join(map(str, s)) for s in surviving],
        "surviving_depth_five_suffixes_up_to_reflection": sorted({"".join(map(str, s[-5:])) for s in surviving}),
        "phase_distance_limit": str(tau),
        "integer_lag_interval_before_run_and_switch_bounds": coarse_lags,
        "required_integer_lag_interval": lag_limits,
        "per_lag_lower_in_2^-200_for_surviving_suffixes": lag_floors,
        "matched_suffix_interval_checks": len(references),
        "short_row_word_quartic_checks": short_row_checks,
    }, indent=2))


if __name__ == "__main__":
    main()
