"""Replay the fixed finite prime sum at three certified phase-window hits."""

import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


source = run_path(str(Path(__file__).with_name("ch39-first-actual-references-near-gauge-triple.py")))
controls = source["upstream"]
ticks = source["enclose_ticks"]


def theta(t):
    return acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2


def theta_prime(t):
    return (acb(arb(1)/4, t/2).digamma().real - arb.pi().log())/2


def smooth_midpoint(n, actual):
    floor = source["floor_int"](actual)
    left, right = arb(floor-2), arb(floor+2)
    target = (n-arb(3)/2)*arb.pi()
    assert theta(left) < target < theta(right) and theta_prime(left.union(right)) > 0
    for _ in range(70):
        mid = (left+right)/2
        value = theta(mid)-target
        if value < 0:
            left = mid
        elif value > 0:
            right = mid
        else:
            raise ArithmeticError("Indeterminate midpoint sign")
    return left.union(right)


def score(hit, frequencies, center):
    n = hit["ordinal"]
    actual = acb.zeta_zero(n).imag
    smooth = smooth_midpoint(n, actual)
    band = 2**(source["floor_int"](smooth).bit_length()-1)
    assert band < smooth < 2*band
    q = arb(band).log()
    cutoff = (q/q.log()**2).exp()
    assert 7 < cutoff < 11
    prime_sum = sum((smooth*arb(p).log()).sin()/arb(p).sqrt() for p in (2, 3, 5, 7))
    correction = prime_sum/theta_prime(smooth)
    assert correction > 0
    tol = arb(1)/hit["tolerance_denominator"]

    lower, upper, base_errors, unit_errors = [], [], [], []
    for nu, winding, angle in zip(frequencies, hit["windings"], center, strict=True):
        error = nu*smooth - winding - angle
        shift = nu*correction
        assert abs(error)+2*shift < arb(1)/2
        assert abs(nu*actual-winding-angle) < tol
        lower.append((-tol-error)/shift)
        upper.append((tol-error)/shift)
        base_errors.append(error)
        unit_errors.append(error+shift)

    outer_left = max(x.lower() for x in lower)
    outer_right = min(x.upper() for x in upper)
    inner_left = max(x.upper() for x in lower)
    inner_right = min(x.lower() for x in upper)
    assert -2 < outer_left <= inner_left < inner_right <= outer_right < 2
    assert any(abs(x)>tol for x in base_errors) and any(abs(x)>tol for x in unit_errors)
    scale = 10**12
    return dict(ordinal=n, band=band, cutoff_e12=ticks(cutoff,scale),
                prime_correction_e12=ticks(correction,scale),
                actual_minus_smooth_e12=ticks(actual-smooth,scale),
                actual_minus_corrected_e12=ticks(actual-smooth-correction,scale),
                smooth_errors_e12=[ticks(x,scale) for x in base_errors],
                corrected_errors_e12=[ticks(x,scale) for x in unit_errors],
                multiplier_outer_e12=ticks(outer_left.union(outer_right),scale),
                multiplier_inner_e12=[source["ceil_int"](inner_left*scale),
                                      source["floor_int"](inner_right*scale)])


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so all certificate checks execute")
    ctx.prec = 160
    angle = controls["theta"]
    frequencies = [(angle(d)-angle(244))/arb.pi() for d in (724,804)]
    center = [2*x for x in controls["phase_boxes"]()]
    windows = [(1000,657482,410000),(10000,8950460,4510000),
               (100000,191716669,78530000)]
    hits = [source["first_hit"](*frequencies,*center,*window) for window in windows]
    rows = [score(hit,frequencies,center) for hit in hits]
    outer = [row["multiplier_outer_e12"] for row in rows]
    assert outer[2][1] < 0 < outer[1][0] <= outer[1][1] < outer[0][0]
    print(json.dumps(rows, sort_keys=True, separators=(",",":")))


if __name__ == "__main__":
    main()
