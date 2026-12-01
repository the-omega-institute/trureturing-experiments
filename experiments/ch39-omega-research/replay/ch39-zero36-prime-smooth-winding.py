"""Certify the h=75 magnetic comparison at gamma_36 and the smooth midpoint g_36."""

from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from io import StringIO
import json
import os
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
BASELINE = "b54bd8af"
SOURCES = {
    "ch39-zero36-small-magnetic-winding": "a229c3f2c281e1435a81acc6551833306f36ae2bdb5c916259ebed800824f977",
    "ch39-prime-hardy-gram-gauge": "a9b250a24ba140cce58d825666d2c570f6b0349571c05c125cda6b590fc08e28",
}
GAUGE_SHA = "222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc"
WINDING = 75
BISECTIONS = 80
TOLERANCE_SCALE = 10**9
GAUGE_RECTS = {
    36: ((130586, 130589), (133998, 134001), 262144),
    35: ((22133, 22136), (21566, 21569), 65536),
}


def emit(kind, **record):
    print(json.dumps({"kind": kind, **record}, sort_keys=True, separators=(",", ":"),
                     allow_nan=False), flush=True)


def outward(ball, scale):
    return [int((ball*scale).lower().floor().unique_fmpz()),
            int((ball*scale).upper().ceil().unique_fmpz())]


def sign(ball):
    if ball > 0:
        return 1
    if ball < 0:
        return -1
    raise ArithmeticError(f"Unresolved sign: {ball}")


def bisect(left, right, left_value, right_value, evaluate):
    left_sign, right_sign = sign(left_value), sign(right_value)
    assert left_sign == -right_sign
    sign_lower = min(abs(left_value).lower(), abs(right_value).lower())
    for _ in range(BISECTIONS):
        center = (left + right)/2
        assert center.is_exact() and left < center < right
        value = evaluate(center)
        sign_lower = min(sign_lower, abs(value).lower())
        if sign(value) == left_sign:
            left = center
        else:
            right = center
    return left, right, sign_lower


def smooth_midpoint():
    def discrepancy(t):
        phase = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
        return phase - 69*arb.pi()/2

    left, right = arb(114), arb(115)
    # For x>0, Re psi(x+iy) increases with y>0 by its convergent partial
    # fraction series. The derivative at the left endpoint bounds the bracket.
    speed = (acb(arb(1)/4, left/2).digamma().real - arb.pi().log())/2
    assert speed > 0
    initial_values = discrepancy(left), discrepancy(right)
    assert initial_values[0] < 0 < initial_values[1]
    left, right, _ = bisect(left, right, *initial_values, discrepancy)
    box = left.union(right)
    assert (acb(arb(1)/4, box/2).digamma().real - arb.pi().log())/2 > 0
    emit("smooth_height", index=36, height_e27=outward(box, 10**27),
         dyadic_bounds=[list(map(int, end.man_exp())) for end in (left, right)],
         initial_bracket=[114, 115], theta_derivative_e12=outward(speed, 10**12))
    return box


def prime_heights(hardy_source):
    cutoff, order = hardy_source["N"], hardy_source["M"]
    assert (cutoff, order) == (4096, 32)
    logs = hardy_source["logs"]

    # The remainder bound is monotone in positive t by the moduli of the factors.
    s = acb(arb(1)/2, 115)
    rising = abs(s.rising(2*order))
    tail = (abs(hardy_source["berns"][order-1])*rising
            * arb(cutoff)**(arb(1)/2-2*order)/(2*order-arb(1)/2))
    tail_bound = arb(10)**-146
    assert tail < tail_bound
    evaluate = hardy_source["hardy"]
    heights = {}
    for index, left, right in ((35, arb(223)/2, arb(112)), (36, arb(114), arb(115))):
        crude = [str(left.mid()), str(right.mid())]
        counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (left, right)]
        assert counts == [index-1, index]
        values = evaluate(left), evaluate(right)
        left, right, margin = bisect(left, right, *values, evaluate)
        assert right-left <= arb(2)**-BISECTIONS
        assert margin > tail_bound
        heights[index] = left.union(right)
        emit("prime_height", index=index, cutoff=cutoff, order=order, prime_count=len(logs),
             largest_prime=max(logs), tail_upper_1e_minus_146=1, sign_calls=BISECTIONS+2,
             initial_bracket=crude, endpoint_counts=counts, endpoint_signs=list(map(sign, values)),
             height_e27=outward(heights[index], 10**27),
             dyadic_bounds=[list(map(int, end.man_exp())) for end in (left, right)],
             hardyz_margin_e30=outward(margin, 10**30))
    return heights


def gauge_certificate(heights, slopes, wrapped):
    def counted_height(index):
        # Adapter for the legacy reference import and tower_rectangle.
        return acb(arb(1)/2, heights[int(index)])

    capture = StringIO()
    with redirect_stdout(capture), patch.object(acb, "zeta_zero", side_effect=counted_height):
        run_path(str(ROOT/"ch39-all-strength-gauge-root-neighborhood.py"), run_name="__main__")
    raw = capture.getvalue().encode()
    assert sha256(raw).hexdigest() == GAUGE_SHA
    record = json.loads(raw)
    assert record["root_count_lower"] == 1 and record["strength"] == [0, 1]
    assert record["charges"] == [1, -4, 6, 2, -3]

    gauge_radii = {}
    for index, key in ((36, "target"), (35, "reference")):
        x, y, denominator = GAUGE_RECTS[index]
        tile = record[key]
        assert (tile["zero"], tile["endpoints"], tile["denominator"]) == (
            index, [list(x), list(y)], denominator)
        turns = wrapped(tuple(heights[index]*slope for slope in slopes))
        angles = []
        radii = []
        for turn, (a, b), slope in zip(turns, (x, y), slopes, strict=True):
            lower, upper = arb(a)/denominator, arb(b)/denominator
            assert lower < turn < upper and slope > 0
            angles.append(outward(turn, 10**18))
            radii.append(min((turn-lower).lower(), (upper-turn).lower())/slope)
        gauge_radii[index] = min(radius.lower() for radius in radii)
        emit("gauge_box", index=index, phase_box=tile, turns_e18=angles,
             height_radius_limit_e9=outward(gauge_radii[index], TOLERANCE_SCALE))

    emit("gauge_proof", neighborhood_sha256=GAUGE_SHA, strength=record["strength"],
         window=[["-0.435", "-0.427"], ["28.51", "28.76"]],
         strict_inward_margins_e12=record["strict_inward_margins_e12"],
         root_parameter_image_e12=record["root_parameter_image_e12"], scale_gev=record["scale_gev"])
    return gauge_radii


def certify_magnetic(heights, slopes, gauge_radii, baseline):
    magnetic = import_module("ch39-free-torus-magnetic-cover")
    numerical = import_module("ch39-newton-remainder-magnetic")
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    kernel = numerical.Kernel(numerical.prepare())
    inverse = magnetic.INVERSE_ERROR
    data = kernel.base, arb(inverse.numerator)/inverse.denominator, kernel.hops, kernel.links
    scale = certifier.SCALE
    frequencies = [2*arb.pi()*slope for slope in slopes]

    row_rates = defaultdict(arb)
    for x, y, _, p, q in kernel.links:
        rate = abs(p*frequencies[0]+q*frequencies[1])
        row_rates[x] += rate
        row_rates[y] += rate
    rate = max(row.upper() for row in row_rates.values())
    assert rate > 0

    indices = {}
    actual_gaps = []
    for label, height in heights.items():
        indices[label] = []
        for power in range(1, 5):
            turns = baseline["wrapped"](tuple(WINDING*power*height*slope for slope in slopes))
            record = baseline["arb_contract"](certifier, data, turns)
            indices[label].append(record["I"])
            emit("magnetic", height=label, winding=WINDING, power=power,
                 turns_e18=[outward(t, 10**18) for t in turns], **record)
            if label == "prime36":
                actual_gaps.append(arb(record["schur_ticks"])/scale)
    assert indices["prime36"] == [3, 3, 0, 1], indices
    assert indices["smooth36"][:2] != [3, 3], indices

    magnetic_radius = min((gap/(power*WINDING*rate)).lower()
                          for power, gap in enumerate(actual_gaps, 1))
    radii = {}
    for index, ceiling in ((36, min(magnetic_radius, gauge_radii[36])), (35, gauge_radii[35])):
        # Leave at least half the certified distance to a change of reading.
        ticks = int((ceiling*TOLERANCE_SCALE/2).lower().floor().unique_fmpz())
        assert ticks > 0
        radii[index] = Fraction(ticks, TOLERANCE_SCALE)
    delta = arb(radii[36].numerator)/radii[36].denominator
    assert delta < gauge_radii[36]
    assert arb(radii[35].numerator)/radii[35].denominator < gauge_radii[35]
    margins = [gap-power*WINDING*rate*delta for power, gap in enumerate(actual_gaps, 1)]
    assert all(margin > 0 for margin in margins)
    emit("height_tolerance", simultaneous_height_radii={i: str(r) for i, r in radii.items()},
         schur_rate_per_unit_height_before_winding_e12=outward(rate, 10**12),
         perturbed_schur_gap_lowers_e12=[outward(x, 10**12)[0] for x in margins])
    return indices


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 384, 1
    for source, expected in SOURCES.items():
        assert sha256((ROOT/f"{source}.py").read_bytes()).hexdigest() == expected, source
    baseline = run_path(str(ROOT/"ch39-zero36-small-magnetic-winding.py"))
    for source, expected in baseline["SOURCES"].items():
        assert sha256((ROOT/f"{source}.py").read_bytes()).hexdigest() == expected, source
    clock = import_module("ch39-free-reference-real-zero-candidates")
    slopes = clock.arb_slopes()
    with patch.object(acb, "zeta_zero", side_effect=AssertionError("indexed zero lookup")), \
         patch.object(acb, "zeta_zeros", side_effect=AssertionError("indexed zeros lookup")), \
         patch.object(acb, "zeta", side_effect=AssertionError("direct complex zeta lookup")):
        hardy = run_path(str(ROOT/"ch39-prime-hardy-gram-gauge.py"))
        heights = prime_heights(hardy)
        smooth = smooth_midpoint()
        emit("height_difference", gamma36_minus_g36_e18=outward(heights[36]-smooth, 10**18))
        gauge_radii = gauge_certificate(heights, slopes, baseline["wrapped"])
        with ctx.workprec(128):
            indices = certify_magnetic({"prime36": heights[36], "smooth36": smooth},
                                       slopes, gauge_radii, baseline)
    emit("summary", baseline=BASELINE, indices=indices, smooth_joint_double_three=False)


if __name__ == "__main__":
    main()
