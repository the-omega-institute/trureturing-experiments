"""Outward interval replay for the continuum Dirac traces and thermal signs."""

from collections import Counter
from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GAP = "ch39-equal-action-fermion-gap.py"
GAP_SHA256 = "89d3bf769d45a72ec0a5eb6e058f868c20269460ff8a5acccf41bb854b9e6cb5"
DOWN = Context(prec=42, rounding=ROUND_FLOOR)
UP = Context(prec=42, rounding=ROUND_CEILING)
NEAREST = Context(prec=42)

SMALL = Decimal("0.000010")
HEAT_NEGATIVE = Decimal("0.000100")
CROSS_LEFT = Decimal("0.000373")
CROSS_RIGHT = Decimal("0.000374")
KERNEL_TAIL = Decimal("0.002")
PAIR_TAIL = Decimal("0.006")
HEAT_ABS = 200_000_000
HOT_NEGATIVE = -40_000_000
COLD_POSITIVE = 100_000_000


@dataclass(frozen=True)
class Interval:
    lo: Decimal
    hi: Decimal

    @classmethod
    def point(cls, x):
        x = Decimal(x)
        return cls(x, x)

    @classmethod
    def fraction(cls, x):
        n, d = Decimal(x.numerator), Decimal(x.denominator)
        return cls(DOWN.divide(n, d), UP.divide(n, d))

    def __add__(self, other):
        return Interval(DOWN.add(self.lo, other.lo), UP.add(self.hi, other.hi))

    def __sub__(self, other):
        return Interval(DOWN.subtract(self.lo, other.hi), UP.subtract(self.hi, other.lo))

    def __mul__(self, other):
        ends = ((self.lo, other.lo), (self.lo, other.hi),
                (self.hi, other.lo), (self.hi, other.hi))
        return Interval(min(DOWN.multiply(x, y) for x, y in ends),
                        max(UP.multiply(x, y) for x, y in ends))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Interval(DOWN.divide(Decimal(1), other.hi),
                               UP.divide(Decimal(1), other.lo))

    def sqrt(self):
        # Decimal sqrt and exp are correctly rounded to nearest. Moving one
        # representable value outward gives a directed enclosure.
        assert self.lo > 0
        return Interval(DOWN.next_minus(NEAREST.sqrt(self.lo)),
                        UP.next_plus(NEAREST.sqrt(self.hi)))

    def exp(self):
        return Interval(DOWN.next_minus(NEAREST.exp(self.lo)),
                        UP.next_plus(NEAREST.exp(self.hi)))


I = Interval.point
ZERO, ONE, TWO = map(I, (0, 1, 2))


def frequencies(q, p, pi):
    discriminant = I(q*q - 20*p*p).sqrt()
    high = (I(q) + discriminant) / TWO
    low = I(5*p*p) / high
    return low.sqrt() / pi, high.sqrt() / pi


def traces(sector, time, derivative):
    """K and, where requested, H-prime. Each positive Dirac pair enters K once."""
    paired, slope = ZERO, ZERO
    for degeneracy, a, b in sector:
        x, y = (ZERO - time*a).exp(), (ZERO - time*b).exp()
        dx, dy = ONE - x, ONE - y
        paired = paired + degeneracy * (x+y) / (dx*dy)
        if derivative:
            cx, cy = (ONE+x)/dx, (ONE+y)/dy
            rx, ry = TWO*a*x/(dx*dx), TWO*b*y/(dy*dy)
            slope = slope - degeneracy * (rx*cy + cx*ry)
    return paired, slope


def cover(lo, hi, predicate):
    """Bisect a closed interval until every closed child passes."""
    assert lo < hi
    todo = [(lo, hi, 0)]
    count, depth_max = 0, 0
    while todo:
        left, right, depth = todo.pop()
        if predicate(Interval(left, right)):
            count += 1
            depth_max = max(depth_max, depth)
            continue
        assert depth < 24, (left, right)
        mid = NEAREST.divide(NEAREST.add(left, right), Decimal(2))
        assert left < mid < right
        todo.extend(((left, mid, depth+1), (mid, right, depth+1)))
    return {"closed_interval": [str(lo), str(hi)], "cells": count, "max_depth": depth_max}


def exp_lower(x, terms):
    return sum(x**k / factorial(k) for k in range(terms))


def main():
    gap_file = HERE / GAP
    assert sha256(gap_file.read_bytes()).hexdigest() == GAP_SHA256
    archive = run_path(str(gap_file))
    inherited = archive["main"]()
    records = inherited["witnesses"]
    assert len(records) == 2
    arctan = archive["arctan_bounds"]
    a0, a1 = arctan(F(1, 5), terms=40)
    b0, b1 = arctan(F(1, 239), terms=40)
    pi = Interval(Interval.fraction(16*a0-4*b1).lo, Interval.fraction(16*a1-4*b0).hi)

    sectors, rows = [], []
    for record in records:
        indices = [entry["pfaffian"] for entry in record["lines"]]
        inputs = Counter((entry["two_form_norm_squared"], abs(entry["pfaffian"]))
                         for entry in record["lines"])
        first_lower = min(entry["first_positive_mass_squared_over_M_KK_squared_open_interval"][0]
                         for entry in record["lines"])
        first_upper = min(entry["first_positive_mass_squared_over_M_KK_squared_open_interval"][1]
                         for entry in record["lines"])
        kernel = [sum(p for p in indices if p > 0), sum(-p for p in indices if p < 0)]
        assert kernel[0] - kernel[1] == record["continuous_index"]
        assert sum(kernel) == record["continuous_kernel_dimension"]
        rows.append({
            "a_b": record["a_b"],
            "line_Pfaffians": indices,
            "kernel_positive_negative": kernel,
            "kernel_total": sum(kernel),
            "signed_heat": record["continuous_index"],
            "sum_Q": sum(count*q for (q, p), count in inputs.items()),
            "sum_35_Pfaffian_squared_minus_Q_squared": sum(
                count*(35*p*p-q*q) for (q, p), count in inputs.items()),
            "first_frequency_open_interval": [first_lower, first_upper],
            "first_pair_multiplicity": record["first_positive_pair_multiplicity"],
        })
        sectors.append([(I(count*p), *frequencies(q, p, pi))
                        for (q, p), count in inputs.items()])

    left, right = rows
    n_a, n_b = left["kernel_total"], right["kernel_total"]
    delta_n = n_a - n_b
    delta_q = left["sum_Q"] - right["sum_Q"]
    quartic = "sum_35_Pfaffian_squared_minus_Q_squared"
    delta_quartic = left[quartic] - right[quartic]
    assert delta_n == 164_754_720
    assert delta_q == -527_215_104 and delta_quartic == 8_736_600_201_079_458_240
    assert delta_n < HEAT_ABS

    # z coth z is bounded by 1 + z^2/3 and 1 + z^2/3 - z^4/45.
    # Bound each product after cancelling the shared leading term.
    def errors(record):
        pq = [(r["pfaffian"], r["two_form_norm_squared"]) for r in record["lines"]]
        return (sum(F(5*p*p, 9) for p, q in pq),
                sum(F(q*q-10*p*p, 45) for p, q in pq))

    upper_a, lower_a = errors(records[0])
    upper_b, lower_b = errors(records[1])
    small_factor = F(SMALL)**2 / 36  # 2*pi > 6
    assert F(delta_q, 3) + small_factor*(upper_a+lower_b) < F(9, 4)*HOT_NEGATIVE
    assert F(delta_q, 3) - small_factor*(lower_a+upper_b) > -2*HEAT_ABS

    a_sector, b_sector = sectors

    def difference(time, derivative=False):
        ka, ha_prime = traces(a_sector, time, derivative)
        kb, hb_prime = traces(b_sector, time, derivative)
        paired = ka-kb
        return paired, I(delta_n)+TWO*paired, ha_prime-hb_prime

    # A spectrum with K_A<K_B already gives an upper bound of delta_n on H_A-H_B.
    def check(time, heat_lower=-HEAT_ABS, heat_upper=HEAT_ABS, rising=False):
        paired, heat, slope = difference(time, derivative=rising)
        return (paired.hi < 0 and heat.lo > heat_lower
                and heat.hi < heat_upper and (not rising or slope.lo > 0))

    assert difference(I(CROSS_LEFT))[1].hi < 0
    assert difference(I(CROSS_RIGHT))[1].lo > 0
    covers = {
        "heat_below_minus_40_million": cover(
            SMALL, HEAT_NEGATIVE, lambda t: check(t, heat_upper=HOT_NEGATIVE)),
        "heat_strictly_negative": cover(
            HEAT_NEGATIVE, CROSS_LEFT, lambda t: check(t, heat_upper=0)),
        "heat_strictly_increasing": cover(
            CROSS_LEFT, CROSS_RIGHT, lambda t: check(t, rising=True)),
        "heat_strictly_positive": cover(
            CROSS_RIGHT, KERNEL_TAIL, lambda t: check(t, heat_lower=0)),
        "positive_pairs_B_above_A": cover(
            KERNEL_TAIL, PAIR_TAIL, lambda t: difference(t)[0].hi < 0),
    }

    a_low = left["first_frequency_open_interval"][0]
    b_low, b_high = right["first_frequency_open_interval"]
    assert exp_lower(F(KERNEL_TAIL)*b_low, 10) > 250
    x = F(1, 250)
    assert delta_n - 4*n_b*x/(1-x)**2 > COLD_POSITIVE
    assert exp_lower(F(PAIR_TAIL)*a_low, 3) > 2
    assert 8*n_a < 47*right["first_pair_multiplicity"]
    assert exp_lower(F(PAIR_TAIL)*(a_low-b_high), 7) > 47

    # W(z) lies between e^-z - e^-4z and e^-z. Verify the rational
    # bounds used for the endpoint-independent scaled thermal integrals.
    # For e^2, bound the terms starting at k=5 by a geometric tail of ratio 1/3.
    e2_upper = exp_lower(F(2), 5) + F(2**5, factorial(5)) / (1-F(1, 3))
    assert e2_upper < 8 and exp_lower(F(4), 8) > 50
    winding_lower = F(1, 8) - F(1, 50)
    cold_beta, hot_beta = F(1, 8), F(1, 100)
    assert cold_beta**2 / (4 * F(3, 2)) >= F(KERNEL_TAIL)
    assert cold_beta**2 / (4 * F(CROSS_RIGHT)) >= 10
    assert COLD_POSITIVE * F(5, 8)*winding_lower > HEAT_ABS * F(11, 2**10)
    hot_z = hot_beta**2 / (4 * F(HEAT_NEGATIVE))
    assert hot_z == F(1, 4)
    assert -HOT_NEGATIVE * F(3, 2)*winding_lower > HEAT_ABS * hot_z**2/2
    return {
        "source_sha256": {GAP: GAP_SHA256, archive["SOURCE"]: inherited["source_sha256"]},
        "sectors_A_B": rows,
        "A_minus_B": {
            "kernel_total": delta_n,
            "sum_Q": delta_q,
            quartic: delta_quartic,
            "complete_heat_crossing_open_interval": [str(CROSS_LEFT), str(CROSS_RIGHT)],
            "complete_heat_sign_before_after_crossing": [-1, 1],
            "positive_paired_heat_sign_for_all_positive_time": -1,
            "complete_heat_absolute_bound": HEAT_ABS,
            "complete_heat_above_for_t_at_least_0.002": COLD_POSITIVE,
            "complete_heat_below_for_0_less_than_t_at_most_0.0001": HOT_NEGATIVE,
        },
        "closed_interval_replay": covers,
        "thermal_free_energy_A_minus_B": {
            "negative_for_positive_T_over_M_KK_at_most": str(1/cold_beta),
            "positive_for_T_over_M_KK_at_least": str(1/hot_beta),
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
