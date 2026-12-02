"""Certified binary readouts and Farey bounds for the original near-wall clock calibration."""
import json
from fractions import Fraction
from pathlib import Path
from math import gcd
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "ch39-common-clock-height-two-billion.py"))
REPEAT = run_path(str(HERE / "ch39-common-clock-repeatability.py"))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational_ball(value):
    return arb(value.numerator) / value.denominator


def simplest_scale(lo, hi):
    # Approximate proposals are verified against both exact Farey parents below.
    denominator = 1 << 150
    scaled = ((lo + hi) / 2 * denominator).floor()
    midpoint = Fraction(BASE["integer"](scaled), denominator)
    def inside(value):
        return lo < rational_ball(value) < hi
    ceiling = 1
    while not inside(midpoint.limit_denominator(ceiling)):
        ceiling *= 2
        require(ceiling <= denominator, "insufficient midpoint precision")
    lower = ceiling // 2
    while lower + 1 < ceiling:
        bound = (lower + ceiling) // 2
        if inside(midpoint.limit_denominator(bound)):
            ceiling = bound
        else:
            lower = bound
    value = midpoint.limit_denominator(ceiling)
    p, q = value.as_integer_ratio()
    left_q = pow(p, -1, q)
    left_p = (p * left_q - 1) // q
    right_p, right_q = p - left_p, q - left_q
    require(left_q > 0 and right_q > 0 and right_p * left_q - left_p * right_q == 1,
            "invalid Farey parents")
    require(rational_ball(Fraction(left_p, left_q)) < lo < rational_ball(value) < hi
            < rational_ball(Fraction(right_p, right_q)), "inconclusive determinant certificate")
    return {"scale":[p,q], "parents":[[left_p,left_q],[right_p,right_q]]}


def bins(intervals, origin, bits):
    scale = 1 << bits
    ranges = [(BASE["integer"](((a + origin) * scale).floor()),
               BASE["integer"](((b + origin) * scale).floor()), n) for a,b,k,n,ix in intervals]
    collisions = set()
    for i,(lo,hi,n) in enumerate(ranges):
        for left,right,m in ranges[i+1:]:
            if m != n and max(lo,left) <= min(hi,right):
                collisions.add((min(n,m),max(n,m),max(lo,left)))
    return sorted(collisions)


def calibrations():
    small = run_path(str(HERE / "ch39-wilson-clock-stability.py"))
    original = small["certify"](True)
    ctx.prec, ctx.threads = 192, 1
    v, ratio = BASE["clocks"]()
    cases = []
    for k,n in original["candidate_windings_and_ordinals"]:
        j, windows = BASE["admitted"](k,ratio,arb(1)/1024)
        cases.append([k,n,j,windows])
    intervals = list(REPEAT["allowed_intervals"](cases,arb(2)**-28))
    return v, ratio, intervals


def enumerate_near_one(intervals, v, bound):
    witnesses = []
    max_offset = BASE["integer"]((bound * arb(2)**-28 / v).floor())
    for low, high, k, n, ix in intervals:
        if high < 0:
            lower_magnitude, upper_magnitude, sign = -high/v, -low/v, -1
        else:
            require(low > 0, "interval contains the original frequency")
            lower_magnitude, upper_magnitude, sign = low/v, high/v, 1
        for h in range(1, max_offset+1):
            first_q = BASE["integer"]((h / upper_magnitude).ceil())
            last_q = min(bound, BASE["integer"]((h / lower_magnitude).floor()))
            for q in range(first_q, last_q+1):
                if gcd(h,q) == 1:
                    witnesses.append((q, q+sign*h, n, ix))
    return sorted(witnesses)


def certify():
    v, ratio, intervals = calibrations()
    encodings = {}
    for label,origin in [("detuning",arb(0)),("absolute_speed",v)]:
        for bits in range(81):
            collisions = bins(intervals,origin,bits)
            if not collisions:
                break
            previous = collisions
        require(0 < bits < 80, "no separating depth found")
        encodings[label] = {"first_bits":bits, "previous_collisions":previous}
    intervals_by_speed = sorted(intervals,key=lambda x:x[0].mid())
    pairs = [(right[0]-left[1],left,right)
             for i,left in enumerate(intervals_by_speed) for right in intervals_by_speed[i+1:]
             if left[3]!=right[3]]
    gap, left, right = min(pairs,key=lambda row:row[0].mid())
    require(gap > 0 and all(gap < x for x,a,b in pairs if a is not left or b is not right),
            "ambiguous noise radius")
    rows = []
    for lower, upper, k, n, ix in intervals:
        entry = simplest_scale(1 + lower/v, 1 + upper/v)
        p,q = entry["scale"]
        s = arb(p)/q
        gamma = acb.zeta_zero(n).imag
        theta = k - s*v*gamma
        a,b = BASE["WINDOWS"][ix]
        wall = ratio*s*v*gamma
        j = BASE["integer"]((wall + arb(1)/2).floor())
        require(arb(a)/BASE["D"] < theta < arb(b)/BASE["D"] and
                abs(wall-j) < arb(1)/1024 and abs((s-1)*v) < arb(2)**-28, f"witness {n}")
        rows.append(dict(k=k,n=n,window=ix,**entry))
    by_denominator = sorted(rows,key=lambda e:e["scale"][1])
    by_height = sorted(rows,key=lambda e:max(e["scale"]))
    require(by_denominator[0]["scale"][1] < by_denominator[1]["scale"][1],
            "nonunique minimum denominator")
    require(max(by_height[0]["scale"]) < max(by_height[1]["scale"]),"nonunique minimum height")
    small_rationals = enumerate_near_one(intervals, v, 100_000_000)
    require(len(small_rationals) >= 2, "fewer than two rational scales in the scan")
    first_q, first_p, first_n, first_ix = small_rationals[0]
    require([first_p, first_q] == by_denominator[0]["scale"] and first_q < small_rationals[1][0]
            and (first_n,first_ix) == (by_denominator[0]["n"],by_denominator[0]["window"]),
            "independent bounded rational scan disagrees")
    return {"small_rationals_count":len(small_rationals), "rational_witnesses_through_one_hundred_million": [
                {"p":p,"q":q,"ordinal":n,"window":ix} for q,p,n,ix in small_rationals],
            "height_cap":10**6, "interval_count":len(rows), "ordinals":len({row["n"] for row in rows}),
            "binary_codes":encodings, "independent_error_radius":(gap/2).str(25),
            "ambiguous_reported_detuning":((left[1]+right[0])/2).str(25),
            "nearest_ordinals":[left[3],right[3]],"minimum_denominator":by_denominator[0],
            "minimum_projective_height":by_height[0],
            "farey_certificates":rows}


if __name__ == "__main__":
    print(json.dumps(certify(),indent=2))
