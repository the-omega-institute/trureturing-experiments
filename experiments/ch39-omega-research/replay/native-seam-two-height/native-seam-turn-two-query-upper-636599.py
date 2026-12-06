"""Verify noisy two-query collisions in the central first-time interval at 6.36599."""

from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
HEIGHT_ERROR = Fraction(1, 20000)
FIRST_START = 3338100
FIRST_END = 3338500
SECOND_START = Fraction(1, 200000)
SECOND_END = Fraction(111, 500)
# First-time group endpoints and report heights are in millionths.
REPORT_GROUPS = (
    (333815, -273347), (333817, -394230), (333819, -394225),
    (333822, -394220), (333825, -394215), (333827, -394210),
    (333830, -394205), (333832, -394200), (333835, -394195),
    (333837, -394190), (333840, -394185), (333842, -394180),
    (333844, -394175), (333847, -394171), (333849, -394166),
    (333850, -394161),
)


def exact(value):
    return arb(str(value))


def inward_first_angles(arcs, pieces, inverse_clamped, report, error):
    # Leave room for outward rounding when rechecking on each exact leg.
    inside_error = error - arb("0.000000001")
    low_height, high_height = report-inside_error, report+inside_error
    intervals = []
    for piece in pieces:
        left, right, center, _, _, increasing = piece
        if increasing is None:
            continue
        lower_height, upper_height = (low_height, high_height) if increasing else (high_height, low_height)
        inner_left = inverse_clamped(piece, lower_height)[1]
        inner_right = inverse_clamped(piece, upper_height)[0]
        for start, stop, arc_center, amplitude, phase in arcs:
            # A piece belongs to one leg. The intersection can omit stationary endpoints.
            if not center.overlaps(arc_center):
                continue
            low = max(left, inner_left, start.upper())
            high = min(right, inner_right, stop.lower())
            if low >= high:
                continue
            # This direct enclosure proves the report bound independently of the inversion.
            heights = arc_center + amplitude*(2*(stop-low.union(high))-phase).cos()
            if heights.lower() > report-error and heights.upper() < report+error:
                intervals.append((low, high))
    return intervals


def inner_second_heights(arcs, first_angles, first_left, first_right, second_left, second_right, ratio):
    for first_low, first_high in first_angles:
        low = max(second_right.upper(), (first_low-ratio*(first_left-second_right)).upper())
        high = min((ratio*second_left).lower(), (first_high-(first_right-second_left)).lower())
        if low >= high:
            continue
        values = []
        for start, stop, center, amplitude, phase in arcs:
            left = max(low, start.upper())
            right = min(high, stop.lower())
            if left <= right:
                values.extend(center + amplitude*(2*(stop-angle)-phase).cos()
                              for angle in (left, (left+right)/2, right))
        if values:
            lower, upper = min(value.upper() for value in values), max(value.lower() for value in values)
            if lower <= upper:
                yield lower, upper


def main():
    ctx.prec = 240
    with redirect_stdout(StringIO()):
        source = run_path(str(ROOT / "native-seam-turn-single-height.py"))
    helper = run_path(str(ROOT / "native-seam-turn-height-reachability.py"))
    verifier = run_path(str(ROOT / "native-seam-turn-height-635.py"))
    alpha, beta, length = (source[key] for key in ("alpha", "beta", "L"))
    ratio, duration, error = arb(636599)/100000, arb(21)/25, exact(HEIGHT_ERROR)
    short = helper["backward_profile"](source["Flegs"], (alpha, beta))
    long = helper["backward_profile"](source["Qlegs"], (alpha, beta, alpha))
    pieces = [verifier["harmonic_pieces"](arcs) for arcs in (short, long)]
    assert alpha/(ratio-1) < exact(SECOND_END) < arb(FIRST_START)/10**7

    # On the final two legs each sinusoid has derivative bounded by twice its amplitude.
    assert ratio*exact(SECOND_START) < min(alpha, beta)
    assert (short[0][3] + long[0][3])*2*exact(SECOND_START) < 2*error
    assert (length+alpha)/ratio < duration < length
    rectangles = 0
    largest_gap = -arb(2)

    def certify_middle(first_left, first_right, first_angles):
        def cover(left, right, depth=0):
            second_left, second_right = exact(left), exact(right)
            shallow = list(inner_second_heights(
                short, first_angles[0], first_left, first_right, second_left, second_right, ratio))
            longer = list(inner_second_heights(
                long, first_angles[1], first_left, first_right, second_left, second_right, ratio))
            best = arb(2)
            for a, b in shallow:
                for c, d in longer:
                    best = best.min((a-d).max(c-b)).upper()
            if best < 2*error:
                return 1, best
            if depth == 23:
                return None
            midpoint = (left+right)/2
            before = cover(left, midpoint, depth+1)
            if before is None:
                return None
            after = cover(midpoint, right, depth+1)
            if after is None:
                return None
            return before[0]+after[0], max(before[1], after[1])

        return cover(SECOND_START, SECOND_END)

    left = FIRST_START
    for right, report_ticks in REPORT_GROUPS:
        right *= 10
        assert left < right
        report = arb(report_ticks)/10**6
        x = source["inv"](report)
        assert (source["H"](x) - report).contains(0)
        inner = [
            inward_first_angles(arcs, route_pieces, verifier["inverse_clamped"], report, error)
            for arcs, route_pieces in zip((short, long), pieces)
        ]
        for ticks in range(left, right):
            first_left, first_right = arb(ticks)/10**7, arb(ticks+1)/10**7
            first_interval = first_left.union(first_right)
            assert first_right < x < beta and alpha+x < ratio*first_left
            assert duration-first_interval < length-x < ratio*(duration-first_interval)
            # Choose exact common-prefix first positions at height report. The same
            # positions reach backward angle v on each tail for very small v.
            assert alpha+x-ratio*first_left+(ratio-1)*exact(SECOND_START) < 0
            first_angles = []
            for route_length, intervals in zip((length, length+alpha), inner):
                lower = max(first_right.upper(), (route_length-ratio*(duration-first_right)).upper())
                upper = min((ratio*first_left).lower(), (route_length-(duration-first_left)).lower())
                first_angles.append([(max(a, lower), min(b, upper)) for a, b in intervals
                                     if max(a, lower) < min(b, upper)])
            assert all(first_angles)
            result = certify_middle(first_left, first_right, first_angles)
            assert result is not None, (ticks, report_ticks)
            count, gap = result
            rectangles += count
            largest_gap = max(largest_gap, gap)
        left = right
        print("group", right, "rectangles", rectangles, flush=True)
    assert left == FIRST_END
    print("PASS at ratio 6.36599, duration 21/25, error 1/20000 per report")
    print(f"First times [0.33381,0.33385]. {FIRST_END-FIRST_START} slabs, {rectangles} middle rectangles.")
    print(f"Maximum certified inner-image gap {largest_gap}, strictly less than {2*error}.")


if __name__ == "__main__":
    main()
    early_obstruction = run_path(str(ROOT / "native-seam-turn-early-reading-obstruction.py"))
    check_exact_reports = early_obstruction["check_exact_reports"]
    ratio = Fraction(636599, 100000)
    near_finish = (
        (333750, 333780, -273270),
        (333780, 333790, -273280),
        (333790, 333800, -273285),
        (333800, 333810, -273295),
    )
    early = (
        (333850, 333880, -394350),
        (333880, 333910, -394500),
        (333910, 333930, -394650),
        (333930, 333970, -394800),
        (333970, 334010, -395000),
        (334010, 334300, -395200),
    )
    assert near_finish[0][0] == 333750 and near_finish[-1][1] == 333810
    assert early[0][0] == 333850 and early[-1][1] == 334300
    left_count, left_overlap = check_exact_reports(ratio, near_finish)
    right_count, right_overlap = check_exact_reports(ratio, early)
    print(f"PASS exact flanks in {left_count + right_count} rectangles, "
          f"with minimum overlap {min(left_overlap, right_overlap)}.")
