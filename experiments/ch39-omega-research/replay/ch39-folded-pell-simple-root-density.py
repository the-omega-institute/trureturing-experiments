"""Outward rational certificates for two finite Pell words with simple roots."""

import argparse
from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
import json
from pathlib import Path
from runpy import run_path

DOWN = Context(prec=48, rounding=ROUND_FLOOR)
UP = Context(prec=48, rounding=ROUND_CEILING)
BAND = (Decimal("0.187068"), Decimal("0.18715"))
THRESHOLD = "7.84"


@dataclass(frozen=True, slots=True)
class Interval:
    lo: Decimal
    hi: Decimal

    @classmethod
    def exact(cls, value):
        endpoint = Decimal(value)
        return cls(endpoint, endpoint)

    def __add__(self, other):
        return Interval(DOWN.add(self.lo, other.lo), UP.add(self.hi, other.hi))

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        ends = tuple((a, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi))
        return Interval(min(DOWN.multiply(a, b) for a, b in ends),
                        max(UP.multiply(a, b) for a, b in ends))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Interval(DOWN.divide(Decimal(1), other.hi),
                               UP.divide(Decimal(1), other.lo))

    def square(self):
        lo = min(DOWN.multiply(x, x) for x in (self.lo, self.hi))
        hi = max(UP.multiply(x, x) for x in (self.lo, self.hi))
        return Interval(Decimal(0) if self.lo <= 0 <= self.hi else lo, hi)

    def report(self, quantum):
        return [str(DOWN.quantize(self.lo, Decimal(quantum))),
                str(UP.quantize(self.hi, Decimal(quantum)))]


@dataclass(frozen=True, slots=True)
class Jet:
    value: Interval
    slope: Interval

    @classmethod
    def const(cls, value):
        return cls(Interval.exact(value), Interval.exact(0))

    def __add__(self, other):
        return Jet(self.value + other.value, self.slope + other.slope)

    def __neg__(self):
        return Jet(-self.value, -self.slope)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        return Jet(self.value * other.value,
                   self.slope * other.value + self.value * other.slope)

    def __truediv__(self, other):
        value = self.value / other.value
        return Jet(value, (self.slope - value * other.slope) / other.value)

    def square(self):
        return Jet(self.value.square(), TWO.value * self.value * self.slope)


ZERO, ONE, TWO, FOUR = map(Jet.const, (0, 1, 2, 4))


def proportion(ratio_squared):
    """Use monotonicity for P(R²) and the exact derivative of u/(1+u)."""
    u, du = ratio_squared.value, ratio_squared.slope
    lo = DOWN.divide(u.lo, UP.add(Decimal(1), u.lo))
    hi = UP.divide(u.hi, DOWN.add(Decimal(1), u.hi))
    return Jet(Interval(lo, hi), du / (ONE.value + u).square())


def score(word, low, high, inlet="0.75"):
    eta = Jet(Interval(Decimal(low), Decimal(high)), ONE.value)
    c = ONE - eta
    e = eta / (TWO - eta)
    ratio, s, t, h = Jet.const(inlet), ZERO, ZERO, ZERO
    for row in word:
        p = proportion(ratio.square())
        if row == "3":
            a, d, j, g = ONE, c, t, h
            ratio, h = ratio * c, j * g
        else:
            h_signed = h if row == "1" else -h
            transverse = ONE + e * t
            a = (ONE - e) / transverse
            scale = ONE + e * h_signed
            d = scale / transverse
            j, g = (e + t) / transverse, (e + h_signed) / scale
            ratio = ratio * (scale / (ONE - e))
            h = j * g if row == "1" else -(j * g)
        mass = ONE - s.square()
        a2, d2 = a.square(), d.square()
        y = mass * p * d2
        denominator = ONE + mass * (a2 + p * (d2 - a2))
        s = TWO / denominator - ONE
        t = (j.square() + g.square() * y) / denominator
    h_score = FOUR * (ONE + ratio).square() * (ONE - s.square())
    h_score = h_score / ((ONE + ratio.square()) * (ONE + t).square())
    return h_score - Jet.const(THRESHOLD)


def isolate(word, lo, hi, direction):
    left, right = (score(word, eta, eta).value for eta in (lo, hi))
    slope = score(word, lo, hi).slope
    if direction == "ascending":
        assert left.hi < 0 < right.lo and slope.lo > 0, (left, right, slope)
    else:
        assert right.hi < 0 < left.lo and slope.hi < 0, (left, right, slope)
    return {
        "orientation": direction,
        "eta": [lo, hi],
        "H_minus_threshold_at_lower": left.report("1e-18"),
        "H_minus_threshold_at_upper": right.report("1e-18"),
        "dH_deta_throughout": slope.report("1e-6"),
    }


def tail_witness(follow):
    # At each strength use the terminal ratio of this short pure guide.
    # Finite accepted words with unbounded runs stabilize its all-1 extension.
    suffix = "1" * 66 + "32132"
    assert follow("3333") == 14 and follow("11", 14) == 4
    assert follow("11", 4) == 4 and follow("32132", 4) == 10
    inlet = "0.0007583762650"
    grid = tuple(str(Decimal(i).scaleb(-9))
                 for i in (*range(187068100, 187101080, 500), 187101080))
    slopes = [score(suffix, lo, hi, inlet).slope
              for lo, hi in zip(grid, grid[1:])]
    cap = max(slope.hi for slope in slopes)
    assert cap < 0, cap
    high = score(suffix, grid[-1], grid[-1], inlet).value
    error = Interval.exact(5)
    for _ in suffix:
        error = error * Interval.exact("0.7")
    assert high.lo > error.hi
    return {
        "eta": [grid[0], grid[-1]],
        "profile": "...11132132",
        "tag": 10,
        "pure_guide_inlet": inlet,
        "guide_prefix_ones": 66,
        "upper_eta_guide_H_minus_threshold": high.report("1e-18"),
        "guide_derivative_upper": cap.to_eng_string(),
        "guide_to_profile_H_error": error.report("1e-18"),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--native-language", type=Path, default=Path(__file__).with_name(
        "ch39-folded-pell-native-language.py"))
    args = ap.parse_args()
    follow = run_path(str(args.native_language))["follow"]

    family = (
        (10, 2228, 4190, "", "32132", "0.1870967366",
         ("0.18706965070", "0.18706965079"), ("0.18710048652", "0.18710048660")),
        (4, 2038, 3767, "2" * 66, "31231", "0.18709913245",
         ("0.18706944470", "0.18706944480"), ("0.18710097161", "0.18710097170")),
    )
    witness = tail_witness(follow)
    examples = []
    for tag, n, m, extra, end, pin, ascending, descending in family:
        word = "3" * n + "1" * m + extra + end
        assert n >= 4 and n % 2 == 0 and follow(word) == tag
        window = tuple(map(Decimal, witness["eta"]))
        assert BAND[0] < window[0] < Decimal(ascending[0]) < Decimal(ascending[1])
        assert Decimal(ascending[1]) < Decimal(pin) < Decimal(descending[0])
        assert Decimal(descending[0]) < Decimal(descending[1]) < window[1] < BAND[1]
        excess = score(word, pin, pin).value
        assert excess.lo > 0
        examples.append({
            "tag": tag, "depth": len(word), "row3_prefix": n, "row1_run": m,
            "row2_run": len(extra), "end": end, "strict_sample_eta": pin,
            "strict_sample_H_minus_threshold": excess.report("1e-18"),
            "roots": [isolate(word, *ascending, "ascending"),
                      isolate(word, *descending, "descending")],
        })
    print(json.dumps({"strict_accepted_tail_witness": witness, "finite_words": examples},
                     indent=2))


if __name__ == "__main__":
    main()
