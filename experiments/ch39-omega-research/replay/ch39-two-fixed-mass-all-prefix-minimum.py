"""Replay all closed lift windows between the two Ch. 39 prefix anchors."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json

from flint import __FLINT_VERSION__, __version__, acb, acb_series, arb, ctx


FIRST, STOP = 886121, 1409037
BLOCK = 8192
BRIDGE_RADIUS = "5.30e-9"
COUNT_DENOMINATOR = 2**62
OLD_ORDINAL, CUTOFF_COUNT, NEW_ORDINAL = 138053051, 248008025, 406099704
OLD_NUMERATOR = 272484994476216823188820224579
EXPECTED_HIT = (1409036, 733312234662234662248349018,
                733312234662240178863758685, NEW_ORDINAL - 1, NEW_ORDINAL)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(ball):
    value = ball.unique_fmpz()
    require(value is not None, f"could not determine a unique integer: {ball}")
    return int(value)


def theta(label):
    return (1 - arb(label) / 1734).acos()


def frequencies():
    return ((theta(724) - theta(244)) / (2 * arb.pi()),
            (theta(804) - theta(724)) / (2 * arb.pi()))


def count(height):
    return integer(height.zeta_nzeros())


def hardy_sign(height):
    t = height / 2
    phase = acb(arb(1) / 4, t).lgamma().imag - t * arb.pi().log()
    value = (acb(0, phase).exp() * acb(arb(1) / 2, height).zeta()).real
    require(value > 0 or value < 0, f"unresolved Hardy Z sign at {height}")
    return 1 if value > 0 else -1


def dyadic(numerator, denominator):
    point = arb(numerator) / denominator
    require(point.is_exact(), "rounded counting endpoint")
    return point


def anchor(n, k, lower, upper, denominator, *, refine=0):
    left, right = (dyadic(x, denominator) for x in (lower, upper))
    require([count(left), count(right)] == [n - 1, n], f"ordinal {n}")
    sign_left, sign_right = hardy_sign(left), hardy_sign(right)
    require(sign_left == -sign_right, f"Hardy signs at ordinal {n}")
    for _ in range(refine):
        mid = (left + right) / 2
        require(mid.is_exact(), "rounded bisection point")
        if hardy_sign(mid) == sign_left:
            left = mid
        else:
            right = mid
    height = left.union(right)
    alpha, v = frequencies()
    lift = arb(k) - v * height
    phase = alpha * height
    phase_lift = integer(phase.floor())
    phase -= phase_lift
    require(abs(lift) < arb(1) / 2, f"nearest integer at {n}")
    require(arb("0.02") < phase < arb("0.48"), f"common stable set at {n}")
    return height, phase, lift, phase_lift, (sign_left, sign_right)


def certify_endpoints():
    ctx.prec = 192
    _, v = frequencies()
    cutoff = arb(10**8)
    step = arb(2)**-72
    require([count(t) for t in (cutoff - step, cutoff, cutoff + step)] ==
            [CUTOFF_COUNT] * 3, "old height cutoff count")
    # The earlier, wider census starts at the positive half of k=0.
    old_radius = arb("5.78e-8")
    require((-1 + old_radius) / v < 0 < old_radius / v, "initial positive lift")
    require((FIRST - 1 + old_radius) / v < cutoff < (FIRST - old_radius) / v,
            "join at the old cutoff and k=886120/886121")
    require(count(arb(0)) == 0, "initial count")

    old_t, old_u, old_d, old_lift, old_signs = anchor(
        OLD_ORDINAL, 511300, OLD_NUMERATOR, OLD_NUMERATOR + 3, 2**72)
    require(0 < old_t < cutoff, "first anchor outside initial census")
    require(arb("-1.8733403566e-9") < old_d < arb("-1.8733403563e-9"), "first anchor angle")
    require(arb("0.47409") < old_u < arb("0.47410"), "first anchor phase")

    k, lower, upper, _, _ = EXPECTED_HIT
    new_t, new_u, new_d, new_lift, new_signs = anchor(
        NEW_ORDINAL, k, lower, upper, COUNT_DENOMINATOR, refine=44)
    rho = arb(BRIDGE_RADIUS)
    require(cutoff < new_t < (STOP - rho) / v, "later anchor and next lift")
    require(arb("159011743.5861") < new_t < arb("159011743.5863"), "later height")
    require((k - rho) / v < new_t < (k + rho) / v, "later root in the closed window")
    require(arb("6.01062861e-10") < new_d < arb("6.01062865e-10"), "later anchor angle")
    require(new_lift == 10429425 and arb("0.08065") < new_u < arb("0.08066"),
            "later anchor phase")

    anchors = []
    for n, t, u, d, lift, signs in (
        (OLD_ORDINAL, old_t, old_u, old_d, old_lift, old_signs),
        (NEW_ORDINAL, new_t, new_u, new_d, new_lift, new_signs),
    ):
        anchors.append(dict(ordinal=n, height=t.str(32), first_clock=u.str(24),
                            first_clock_lift=lift, d=d.str(24), hardy_signs=signs))
    return dict(height_cutoff=10**8, cutoff_count=CUTOFF_COUNT, anchors=anchors)


def certify_energy_comparisons():
    lower, upper = Fraction("4.25661"), Fraction("33.88854")
    near = Fraction("93.49e-9")
    far_floor = Fraction("0.0081858") * near**2
    comparisons = (("1.874e-9", BRIDGE_RADIUS), ("6.011e-10", "1.70e-9"))
    for anchor_angle, limit in comparisons:
        anchor_ceiling = upper * Fraction(anchor_angle)**2 / 2
        require(anchor_ceiling < far_floor, "anchor does not exclude the far segment")
        require(anchor_ceiling < lower * Fraction(limit)**2 / 2, "small-angle comparison")
    old_ceiling = upper * Fraction("1.874e-9")**2 / 2
    require(min(far_floor, lower * Fraction("5.408e-9")**2 / 2)
            > Fraction("1.04603") * old_ceiling, "first prefix ordering")
    require(Fraction("1.70e-9") < Fraction("1.874e-9"), "later angular bound outside flow domain")
    require(min(Fraction("0.0088425"), Fraction("0.00118")) > Fraction("0.001"),
            "gauge mismatch bounds")


def scan_block(bounds):
    ctx.prec = 112
    ctx.threads = 1
    first, stop = bounds
    _, v = frequencies()
    h = arb(BRIDGE_RADIUS) / v
    require(0 < 4*h < 1, "Cauchy radius")
    require(0 < FIRST / v and (STOP - 1) / v < 160000006, "Euler summation height bound")
    offset = arb(0, h.upper())
    maximum = 12 * arb(160000010).sqrt().sqrt()**3
    tail = maximum * (4*h)**2 / (1 - 4*h)
    error = arb(0, tail.upper())
    half = arb(1) / 2
    tally, hits = Counter(), []
    digest = sha256()
    for k in range(first, stop):
        center = k / v
        segment = center + offset
        if not acb(half, segment).zeta().contains(0):
            tally["direct"] += 1
            digest.update(b"D")
            continue
        jet = acb_series([acb(half, center), acb(0, 1)], 2).zeta()
        if not (jet[0] + offset*jet[1] + acb(error, error)).contains(0):
            tally["taylor"] += 1
            digest.update(b"T")
            continue
        a = integer((segment.lower()*COUNT_DENOMINATOR).floor()) - 1
        b = integer((segment.upper()*COUNT_DENOMINATOR).ceil()) + 1
        left = dyadic(a, COUNT_DENOMINATOR)
        right = dyadic(b, COUNT_DENOMINATOR)
        require(left < segment < right, f"counting enclosure at lift {k}")
        low, high = count(left), count(right)
        require(low <= high, f"invalid counting order at lift {k}")
        if high > low:
            hits.append((k, a, b, low, high))
        tally["count"] += 1
        digest.update(f"C {low} {high}\n".encode("ascii"))
    require(tally.total() == stop - first, f"incomplete block starting {first}")
    return (first, stop), dict(tally), hits, digest.hexdigest()


def scan(processes):
    bounds = [(k, min(STOP, k + BLOCK)) for k in range(FIRST, STOP, BLOCK)]
    # Arithmetic subprocesses only, joined before emitting the certificate.
    if processes == 1:
        blocks = list(map(scan_block, bounds))
    else:
        with ProcessPoolExecutor(max_workers=processes) as pool:
            blocks = list(pool.map(scan_block, bounds))
    totals = Counter()
    all_hits = []
    next_lift = FIRST
    for (first, stop), tally, hits, _ in blocks:
        require(first == next_lift and sum(tally.values()) == stop - first,
                f"incomplete block starting {first}")
        next_lift = stop
        totals.update(tally)
        all_hits.extend(hits)
    require(blocks[-1][0][1] == STOP and totals.total() == STOP - FIRST, "incomplete lift range")
    require(all_hits == [EXPECTED_HIT], f"unexpected nonempty guards: {all_hits}")
    require(totals == {"direct": 495743, "taylor": 27126, "count": 47}, f"unexpected counts: {totals}")
    return dict(first=FIRST, stop=STOP, totals=dict(totals), hits=all_hits, blocks=blocks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--endpoints-only", action="store_true",
                        help="verify anchors and exact comparisons without repeating the window census")
    parser.add_argument("--processes", type=int, default=1,
                        help="arithmetic subprocesses within this replay")
    args = parser.parse_args()
    require(args.processes >= 1, "positive arithmetic process count required")
    require(__version__ == "0.9.0" and __FLINT_VERSION__ == "3.6.0",
            "use python-flint 0.9.0 with FLINT 3.6.0 for the published block digests")
    ctx.threads = 1
    output = certify_endpoints()
    certify_energy_comparisons()
    if not args.endpoints_only:
        output["bridge"] = scan(args.processes)
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
