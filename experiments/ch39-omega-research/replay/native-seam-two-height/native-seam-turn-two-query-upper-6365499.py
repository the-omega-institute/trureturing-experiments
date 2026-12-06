"""Replay the fixed reports giving a two-reading collision at speed ratio 6.365499."""

from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
RATIO = Fraction(6365499, 1000000)
# Left and right endpoints are ticks of the associated first-time denominator.
# Heights have denominator 10**6.
NOISY_GROUPS = (
    (40000000, 13352400, 13352478, -273346),
    (40000000, 13352478, 13354000, -394298),
    (10000000, 3338500, 3342500, -394400),
)
EXACT_NEAR_FINISH = (
    (333750, 333780, -273270),
    (333780, 333790, -273280),
    (333790, 333800, -273285),
    (333800, 333810, -273295),
)


def main():
    previous = run_path(str(ROOT / "native-seam-turn-two-query-upper-636599.py"))
    with redirect_stdout(StringIO()):
        native = run_path(str(ROOT / "native-seam-turn-single-height.py"))
    ctx.prec = 240
    helper = run_path(str(ROOT / "native-seam-turn-height-reachability.py"))
    verifier = run_path(str(ROOT / "native-seam-turn-height-635.py"))
    exact, inward, inner_second = (
        previous[k] for k in ("exact", "inward_first_angles", "inner_second_heights")
    )
    alpha, beta, length = (native[k] for k in ("alpha", "beta", "L"))
    short = helper["backward_profile"](native["Flegs"], (alpha, beta))
    long = helper["backward_profile"](native["Qlegs"], (alpha, beta, alpha))
    arcs = short, long
    pieces = [verifier["harmonic_pieces"](arc) for arc in arcs]
    ratio, duration, error = exact(RATIO), arb(21)/25, arb(1)/20000
    start, finish = (previous[k] for k in ("SECOND_START", "SECOND_END"))
    assert alpha/(ratio-1) < exact(finish) < exact(Fraction(33381, 100000))
    assert ratio*exact(start) < min(alpha, beta)
    assert 2*(short[0][3] + long[0][3])*exact(start) < 2*error
    assert (length+alpha)/ratio < duration < length

    def certify_middle(first_left, first_right, angles):
        def cover(left, right, depth=0):
            second_left, second_right = exact(left), exact(right)
            first_images, second_images = [
                list(inner_second(route, route_angles, first_left, first_right,
                                  second_left, second_right, ratio))
                for route, route_angles in zip(arcs, angles, strict=True)
            ]
            gap = arb(2)
            for a, b in first_images:
                for c, d in second_images:
                    gap = gap.min((a-d).max(c-b)).upper()
            if gap < 2*error:
                return 1, gap
            assert depth < 26, (first_left, left, right)
            middle = (left+right)/2
            first_count, first_gap = cover(left, middle, depth+1)
            second_count, second_gap = cover(middle, right, depth+1)
            return first_count+second_count, first_gap.max(second_gap).upper()

        return cover(start, finish)

    endpoint = Fraction(33381, 100000)
    largest_gap = -arb(2)
    rectangle_count = 0
    slabs = 0
    for scale, left, right, report_tick in NOISY_GROUPS:
        assert Fraction(left, scale) == endpoint
        endpoint = Fraction(right, scale)
        report = arb(report_tick)/10**6
        first_shallow = native["inv"](report)
        assert (native["H"](first_shallow) - report).contains(0)
        first_angles = [
            inward(arc, parts, verifier["inverse_clamped"], report, error)
            for arc, parts in zip(arcs, pieces, strict=True)
        ]
        for tick in range(left, right):
            first_left, first_right = arb(tick)/scale, arb(tick+1)/scale
            span = first_left.union(first_right)
            assert first_right < first_shallow < beta
            assert alpha+first_shallow < ratio*first_left
            assert duration-span < length-first_shallow < ratio*(duration-span)
            assert alpha+first_shallow-ratio*first_left+(ratio-1)*exact(start) < 0
            clipped = []
            for route_length, intervals in zip((length, length+alpha), first_angles, strict=True):
                low = max(first_right.upper(), (route_length-ratio*(duration-first_right)).upper())
                high = min((ratio*first_left).lower(), (route_length-(duration-first_left)).lower())
                clipped.append([(max(a, low), min(b, high)) for a, b in intervals
                                if max(a, low) < min(b, high)])
            assert all(clipped)
            count, gap = certify_middle(first_left, first_right, clipped)
            rectangle_count += count
            largest_gap = largest_gap.max(gap).upper()
        slabs += right-left
    assert endpoint == Fraction(1337, 4000)
    assert slabs == 5600 and rectangle_count == 199054
    assert largest_gap < arb("0.000099999834")
    print(f"PASS noisy reports at {RATIO}: {slabs} first-time slabs, {rectangle_count} rectangles.")
    print(f"Maximum inner-image gap {largest_gap}, strictly less than {2*error}.")

    early = run_path(str(ROOT / "native-seam-turn-early-reading-obstruction.py"))
    exact_count, exact_overlap = early["check_exact_reports"](RATIO, EXACT_NEAR_FINISH)
    assert EXACT_NEAR_FINISH[0][0] == 333750 and EXACT_NEAR_FINISH[-1][1] == 333810
    print(f"PASS exact first-time interval [0.33375,0.33381] in {exact_count} rectangles.")
    assert exact_count == 672
    print(f"Minimum overlap {exact_overlap}.")

    bridge = ((334250, 334300, -394400),)
    bridge_count, bridge_overlap = early["check_exact_reports"](RATIO, bridge)
    assert bridge_count == 60 and bridge_overlap > arb("0.00009429")
    print(f"PASS exact bridge [0.33425,0.3343] in {bridge_count} rectangles.")
    print(f"Minimum bridge overlap {bridge_overlap}.")


if __name__ == "__main__":
    main()
