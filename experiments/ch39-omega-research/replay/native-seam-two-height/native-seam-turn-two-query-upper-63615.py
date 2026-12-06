"""Replay the registered two-height obstruction at speed ratio 6.3615."""

from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
RATIO = Fraction(12723, 2000)
START, SWITCH, END = 333750, 334055, 334300


def attained_images(route, angles, first, second, ratio):
    first_left, first_right = first
    second_left, second_right = second
    for first_low, first_high in angles:
        low = max(second_right.upper(), (first_low-ratio*(first_left-second_right)).upper())
        high = min((ratio*second_left).lower(), (first_high-(first_right-second_left)).lower())
        if low >= high:
            continue
        values = []
        for start, stop, center, amplitude, phase, stationary in route:
            left, right = max(low, start.upper()), min(high, stop.lower())
            if left <= right:
                points = (left, (left+right)/2, right)
                points += tuple(point for point in stationary if left <= point <= right)
                values.extend(center+amplitude*(2*(stop-point)-phase).cos() for point in points)
        if values:
            lower = min(value.upper() for value in values)
            upper = max(value.lower() for value in values)
            if lower <= upper:
                yield lower, upper


def main():
    roots = run_path(str(ROOT / "native-seam-turn-two-query-upper-636599.py"))
    with redirect_stdout(StringIO()):
        native = run_path(str(ROOT / "native-seam-turn-single-height.py"))
    helper = run_path(str(ROOT / "native-seam-turn-height-reachability.py"))
    verifier = run_path(str(ROOT / "native-seam-turn-height-635.py"))
    ctx.prec = 240
    exact = roots["exact"]
    alpha, beta, length = (native[key] for key in ("alpha", "beta", "L"))
    arcs = (helper["backward_profile"](native["Flegs"], (alpha, beta)),
            helper["backward_profile"](native["Qlegs"], (alpha, beta, alpha)))
    pieces = tuple(verifier["harmonic_pieces"](route) for route in arcs)
    stationary_arcs = tuple(
        tuple((*leg, tuple((leg[1]-(leg[4]+n*arb.pi())/2).mid() for n in range(-5, 6)))
              for leg in route)
        for route in arcs
    )
    ratio, duration, error = exact(RATIO), arb(21)/25, arb(1)/20000
    second_start, second_end = (roots[key] for key in ("SECOND_START", "SECOND_END"))
    assert alpha/(ratio-1) < exact(second_end) < arb(START)/10**6
    assert ratio*exact(second_start) < min(alpha, beta)
    assert 2*(arcs[0][0][3]+arcs[1][0][3])*exact(second_start) < 2*error
    assert (length+alpha)/ratio < duration < length

    def middle(first, angles, left, right, depth=0):
        second = exact(left), exact(right)
        images = [list(attained_images(route, residents, first, second, ratio))
                  for route, residents in zip(stationary_arcs, angles, strict=True)]
        least_gap = arb(2)
        for low, high in images[0]:
            for other_low, other_high in images[1]:
                least_gap = least_gap.min((low-other_high).max(other_low-high)).upper()
        if least_gap < 2*error:
            return 1, least_gap
        assert depth < 27, (first, left, right, least_gap)
        midpoint = (left+right)/2
        left_count, left_gap = middle(first, angles, left, midpoint, depth+1)
        right_count, right_gap = middle(first, angles, midpoint, right, depth+1)
        return left_count+right_count, left_gap.max(right_gap).upper()

    def candidate(right):
        if right > SWITCH:
            return arb(-394111)/10**6
        endpoint = length+alpha-ratio*(duration-arb(right)/10**6)
        _, stop, center, amplitude, phase = arcs[1][0]
        value = center+amplitude*(2*(stop-endpoint)-phase).cos()-error+arb("4e-9")
        index = (value*10**10).upper().ceil().unique_fmpz()
        return arb(int(index))/10**10

    slabs, rectangles, largest_gap = 0, 0, -arb(2)
    for left in range(START, END):
        u0, u1 = arb(left)/10**6, arb(left+1)/10**6
        span = u0.union(u1)
        report = candidate(left+1)
        x = native["inv"](report)
        assert (native["H"](x)-report).contains(0)
        assert u1 < x < beta and alpha+x < ratio*u0
        assert duration-span < length-x < ratio*(duration-span)
        assert alpha+x-ratio*u0+(ratio-1)*exact(second_start) < 0
        first_angles = []
        for route, part, route_length in zip(arcs, pieces, (length, length+alpha), strict=True):
            intervals = roots["inward_first_angles"](route, part, verifier["inverse_clamped"],
                                                      report, error)
            low = max(u1.upper(), (route_length-ratio*(duration-u1)).upper())
            high = min((ratio*u0).lower(), (route_length-(duration-u0)).lower())
            first_angles.append([(max(a, low), min(b, high)) for a, b in intervals
                                 if max(a, low) < min(b, high)])
        assert all(first_angles)
        count, gap = middle((u0, u1), first_angles, second_start, second_end)
        slabs += 1
        rectangles += count
        largest_gap = largest_gap.max(gap).upper()
    assert slabs == 550 and rectangles == 32228
    assert largest_gap < arb("0.000099981") < 2*error
    print(f"PASS ratio {RATIO}: {slabs} contiguous central slabs, {rectangles} rectangles")
    print(f"Maximum outward gap {largest_gap}")
    print(f"Central interval [{Fraction(START, 10**6)}, {Fraction(END, 10**6)}]")


if __name__ == "__main__":
    main()
