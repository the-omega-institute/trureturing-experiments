"""Certify the squared score and its strength derivative for one finite Pell word."""

from dataclasses import dataclass
from decimal import Clamped, Context, Decimal, ROUND_CEILING, ROUND_FLOOR, Subnormal, Underflow
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path


DOWN = Context(prec=64, rounding=ROUND_FLOOR)
UP = Context(prec=64, rounding=ROUND_CEILING)
for context in (DOWN, UP):
    for signal in (Clamped, Subnormal, Underflow):
        context.traps[signal] = True


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Decimal(lo) or Decimal(0)
        self.hi = self.lo if hi is None else (Decimal(hi) or Decimal(0))
        assert self.lo.is_finite() and self.hi.is_finite() and self.lo <= self.hi

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __add__(self, other):
        return Interval(DOWN.add(self.lo, other.lo), UP.add(self.hi, other.hi))

    def __sub__(self, other):
        return Interval(DOWN.subtract(self.lo, other.hi), UP.subtract(self.hi, other.lo))

    def __mul__(self, other):
        pairs = ((self.lo, other.lo), (self.lo, other.hi),
                 (self.hi, other.lo), (self.hi, other.hi))
        return Interval(min(DOWN.multiply(x, y) for x, y in pairs),
                        max(UP.multiply(x, y) for x, y in pairs))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Interval(DOWN.divide(1, other.hi), UP.divide(1, other.lo))

    def square(self):
        lo = Decimal(0) if self.lo <= 0 <= self.hi else min(
            DOWN.multiply(self.lo, self.lo), DOWN.multiply(self.hi, self.hi))
        return Interval(lo, max(UP.multiply(self.lo, self.lo), UP.multiply(self.hi, self.hi)))

    def ratio_share(self):
        assert self.lo >= 0
        # x/(1+x) increases with x. Round the denominators in the opposite directions.
        return Interval(DOWN.divide(self.lo, UP.add(1, self.lo)),
                        UP.divide(self.hi, DOWN.add(1, self.hi)))

    def bounds(self):
        return [str(self.lo), str(self.hi)]


@dataclass(frozen=True)
class Dual:
    value: Interval
    derivative: Interval = Interval(0)

    @classmethod
    def wrap(cls, value):
        return value if isinstance(value, cls) else cls(Interval(value))

    def __neg__(self):
        return Dual(-self.value, -self.derivative)

    def __add__(self, other):
        other = self.wrap(other)
        return Dual(self.value + other.value, self.derivative + other.derivative)

    __radd__ = __add__

    def __sub__(self, other):
        other = self.wrap(other)
        return Dual(self.value - other.value, self.derivative - other.derivative)

    def __rsub__(self, other):
        return self.wrap(other) - self

    def __mul__(self, other):
        other = self.wrap(other)
        return Dual(self.value * other.value,
                    self.derivative * other.value + self.value * other.derivative)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.wrap(other)
        value = self.value / other.value
        return Dual(value, (self.derivative - value * other.derivative) / other.value)

    def square(self):
        return Dual(self.value.square(), Interval(2) * self.value * self.derivative)

    def ratio_share(self):
        return Dual(self.value.ratio_share(), self.derivative / (Interval(1) + self.value).square())


def exact_interval(lower, upper):
    return Interval(
        DOWN.divide(Decimal(lower.numerator), Decimal(lower.denominator)),
        UP.divide(Decimal(upper.numerator), Decimal(upper.denominator)),
    )


def long_witness_endpoints(finite, language, here):
    """Enclose the long witness at two strengths using its compressed inlet."""
    competing = run_path(str(here / "ch39-folded-pell-competing-finite.py"))
    n, m, tail, cut_endpoints, _ = competing["WORDS"][0]
    cut_bracket = tuple(map(Fraction, cut_endpoints))
    jump = competing["repeated_row"]
    transitions = language["TRANSITIONS"]
    after_three = jump(transitions, 0, 3, n)
    after_one = jump(transitions, after_three, 1, m)
    terminal = language["follow"](tail, after_one)
    assert (after_three, after_one, terminal) == (9, 9, 10)
    assert terminal in language["ACCEPTING"]
    finite["audit_compression_constants"]()
    direct_side_rows = finite["DIRECT_SIDE_STEPS"]
    direct_rows = "1" * direct_side_rows + tail
    threshold = finite["THRESHOLD"]
    alpha = finite["ALPHA"]
    transverse_error = (
        alpha**finite["ZERO_STEPS"] / 4 + 2 * Fraction("1e-10")**2 / (1 - alpha)
    )

    def margin_at_cut(ratio, transverse, retention):
        state = (ratio, *transverse)
        for row in direct_rows:
            state = finite["step"](state, row, retention)
        return finite["squared_score"](state) - Dual(exact_interval(threshold, threshold))

    left, right = "0.1871010966621634849", "0.1871010966621634851"
    endpoints = []
    for eta in (left, right):
        c = 1 - Fraction(eta)
        cut, _ = finite["compressed_state"](c, n, m, tail, cut_bracket)
        fixed, _, _ = finite["zero_orbit"](c)
        transverse = tuple(
            Dual(exact_interval(axis.lo - transverse_error, axis.hi + transverse_error))
            for axis in fixed
        )
        retention = Dual(exact_interval(c, c))
        midpoint = (cut.lo + cut.hi) / 2
        radius = cut.hi - midpoint
        # For each admissible transverse state, use the same state at the
        # midpoint and in the derivative enclosure over the whole ratio box.
        reference = margin_at_cut(Dual(exact_interval(midpoint, midpoint)), transverse, retention)
        incoming = Dual(exact_interval(cut.lo, cut.hi), Interval(1))
        derivative = margin_at_cut(incoming, transverse, retention).derivative
        excess = reference.value + derivative * exact_interval(-radius, radius)
        endpoints.append((excess, derivative))

    assert endpoints[0][0].lo > Decimal("6.88e-20")
    assert endpoints[1][0].hi < Decimal("-8.35e-20")
    return {
        "word": f"3^{n} 1^{m} {tail}",
        "rows": n + m + len(tail),
        "native_tags_after_runs_and_tail": [after_three, after_one, terminal],
        "strength_bracket": [left, right],
        "squared_excess_at_endpoints": [excess.bounds() for excess, _ in endpoints],
        "radial_derivative_at_endpoints": [derivative.bounds() for _, derivative in endpoints],
    }


def main():
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")

    helper = Path(__file__).with_name("ch39-folded-pell-finite-excess.py").resolve()
    finite = run_path(str(helper))
    language = run_path(str(helper.with_name("ch39-folded-pell-native-language.py")))
    follow = language["follow"]
    n, m, tail = 30167, 56687, "2312312132132"
    first_run, second_run = "3" * n, "1" * m
    word = first_run + second_run + tail
    after_three = follow(first_run)
    after_one = follow(second_run, after_three)
    terminal = follow(tail, after_one)
    assert (after_three, after_one, terminal) == (9, 4, 10)
    assert terminal in language["ACCEPTING"] and len(word) == 86867

    def rational_constant(value):
        return Dual.wrap(value.numerator) / value.denominator

    threshold = rational_constant(finite["THRESHOLD"])

    def evaluate(inlet, lo, hi=None):
        eta = Dual(Interval(lo, hi), Interval(1))
        state = finite["pure_run"](inlet, word, 1 - eta)
        r, s, t, _ = state
        assert r.value.lo > 0 and s.value.square().hi < 1 and t.value.lo > -1
        return finite["squared_score"](state) - threshold

    start = "0.187101096662162"
    left = "0.1871010966621626"
    right = "0.1871010966621628"
    seed = Dual.wrap(3) / 4
    native_left = evaluate(seed, left).value
    native_right = evaluate(seed, right).value
    native_slope = evaluate(seed, start, right).derivative
    assert native_left.lo > 0 and native_right.hi < 0
    assert Decimal("-1.94982") < native_slope.lo <= native_slope.hi < Decimal("-1.94974")

    guide = Dual.wrap("0.75000002")
    guide_right = evaluate(guide, right).value
    guide_slope = evaluate(guide, start, right).derivative
    assert Decimal("1.4186e-15") < guide_right.lo <= guide_right.hi < Decimal("1.4187e-15")
    assert Decimal("-2") < guide_slope.lo <= guide_slope.hi < Decimal("-1.9")

    return {
        "word": f"3^{n} 1^{m} {tail}",
        "rows": len(word),
        "long_witness": long_witness_endpoints(finite, language, helper.parent),
        "native_tags_after_runs_and_tail": [after_three, after_one, terminal],
        "quantity": "L^2 - 196/25",
        "derivative_with_respect_to": "eta",
        "derivative_strength_interval": [start, right],
        "native_root_bracket": [left, right],
        "native_excess_at_left": native_left.bounds(),
        "native_excess_at_right": native_right.bounds(),
        "native_derivative": native_slope.bounds(),
        "auxiliary_guide": {
            "initial_R": "0.75000002",
            "excess_at_right": guide_right.bounds(),
            "derivative": guide_slope.bounds(),
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
