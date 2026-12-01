"""Certify the first actual zero entering each doubled-phase square."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


SOURCE = Path(__file__).with_name("ch39-billion-height-actual-reference-exclusion.py")
SOURCE_SHA = "dec8b060229822a4251a15e88f53e3832d1a7ced7e4de80186366a119bce4ba2"
if sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA:
    raise ValueError("The phase-box source does not match the published certificate")
upstream = run_path(str(SOURCE))
floor_int = upstream["integer_floor"]
ceil_int = upstream["integer_ceil"]
floor_sum = upstream["floor_sum"]
SCALE = 2**100
HEIGHT_SCALE = 2**28


def candidate_windings(last, ratio, u, v, tolerance):
    slope = floor_int(SCALE * ratio)
    offset = ratio*u-v
    width = (1+ratio)*tolerance
    lower = floor_int((SCALE*(offset-width)).lower())-1
    upper = ceil_int((SCALE*(offset+width)).upper())+last+1
    assert upper-lower < SCALE

    def count(n):
        return (floor_sum(n, SCALE, slope, upper)
                - floor_sum(n, SCALE, slope, lower-1))

    for rank in range(1, count(last+1)+1):
        first, end = 0, last
        while first < end:
            middle = (first+end)//2
            if count(middle+1) >= rank:
                end = middle
            else:
                first = middle+1
        yield first


def zero_count(height):
    count = height.zeta_nzeros().unique_fmpz()
    if count is None:
        raise ArithmeticError("Indeterminate strip count at a dyadic endpoint")
    return int(count)


def enclose_ticks(interval, scale):
    return [floor_int((interval*scale).lower()), ceil_int((interval*scale).upper())]


def first_hit(nu1, nu2, u, v, denominator, expected, height_cap):
    ratio = nu2/nu1
    tolerance = arb(1)/denominator
    assert tolerance < u < 1-tolerance and tolerance < v < 1-tolerance
    last = ceil_int((nu1*height_cap).upper())
    tested = 0
    for k in candidate_windings(last, ratio, u, v, tolerance):
        second = ratio*(k+u)-v
        slack = (1+ratio)*tolerance
        ell_min = ceil_int((second-slack).lower())
        ell_max = floor_int((second+slack).upper())
        assert ell_max-ell_min <= 0
        for ell in range(ell_min, ell_max+1):
            starts = [(k+u-tolerance)/nu1, (ell+v-tolerance)/nu2]
            ends = [(k+u+tolerance)/nu1, (ell+v+tolerance)/nu2]
            left = max(t.lower() for t in starts)
            right = min(t.upper() for t in ends)
            if left > right:
                continue
            tested += 1
            outer_left = floor_int(left*HEIGHT_SCALE)-1
            outer_right = ceil_int(right*HEIGHT_SCALE)+1
            before = zero_count(arb(outer_left)/HEIGHT_SCALE)
            after = zero_count(arb(outer_right)/HEIGHT_SCALE)
            if before == after:
                continue

            # This strict inner interval belongs to every possible root square.
            inner_left = ceil_int(max(t.upper() for t in starts)*HEIGHT_SCALE)+1
            inner_right = floor_int(min(t.lower() for t in ends)*HEIGHT_SCALE)-1
            inner = [arb(x)/HEIGHT_SCALE for x in (inner_left, inner_right)]
            assert before+1 == after == expected
            assert zero_count(inner[0]) == before and zero_count(inner[1]) == after
            zero = acb.zeta_zero(after)
            assert zero.real == arb(1)/2 and inner[0] < zero.imag < inner[1] < height_cap
            errors = [nu1*zero.imag-k-u, nu2*zero.imag-ell-v]
            assert all(abs(error) < tolerance for error in errors)
            return dict(tolerance_denominator=denominator, ordinal=after,
                        windings=[k, ell], empty_preceding_slabs=tested-1,
                        outer_height_ticks=[outer_left, outer_right],
                        inner_height_ticks=[inner_left, inner_right],
                        strip_counts=[before, after],
                        height_e9=enclose_ticks(zero.imag, 10**9),
                        doubled_phase_errors_e12=[enclose_ticks(x, 10**12) for x in errors])
    raise ArithmeticError("The certified height range yielded no hit")


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O to execute all checks")
    ctx.prec = 160
    theta = upstream["theta"]
    nu1, nu2 = [(theta(d)-theta(244))/arb.pi() for d in (724, 804)]
    u, v = [2*x for x in upstream["phase_boxes"]()]
    windows = [(1000, 657482, 410000),
               (10000, 8950460, 4510000),
               (100000, 191716669, 78530000)]
    hits = [first_hit(nu1, nu2, u, v, *window) for window in windows]
    print(json.dumps(dict(height_tick_denominator=HEIGHT_SCALE, hits=hits),
                     sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
