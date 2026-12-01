"""复算固定规范三元组的有理双钟矩形首次两次入窗。"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


ROOT_SHA = "f8939b159ed13713df20e8077b0052286208527003b6428b40d7ba7c6670adc2"
WINDING_SHA = "dec8b060229822a4251a15e88f53e3832d1a7ced7e4de80186366a119bce4ba2"
WINDING_PIN = "5ec2d3b6afc1d8da2a30e368f89b8cf4df960e37"
WINDING_SCALE = 10**40
FREQUENCY_SCALE = 10**60
PHASE_SCALE = 10**18
HEIGHT_SCALE = 10**30
MAX_WINDING = 10**15
CUT = 507219364650432


def checked_bytes(path, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return data


def dyadic(value):
    exact = value.fmpq()
    return Fraction(int(exact.p), int(exact.q))


def outward_ticks(value, scale):
    return [floor(scale * dyadic(value.lower())), ceil(scale * dyadic(value.upper()))]


def select_winding(count, rank):
    lo, hi = 0, MAX_WINDING
    assert count(lo) < rank <= count(hi + 1)
    while lo < hi:
        middle = (lo + hi) // 2
        if count(middle + 1) < rank:
            lo = middle + 1
        else:
            hi = middle
    assert (count(lo), count(lo + 1)) == (rank - 1, rank)
    return lo


def height_entry(k, ell, phase, frequency):
    # 正频率使固定相位端点的高度随频率递减。
    starts, ends = [], []
    for winding, (phase_lo, phase_hi), (nu_lo, nu_hi) in zip(
        (k, ell), phase, frequency, strict=True
    ):
        starts.append(((winding + phase_lo) / nu_hi, (winding + phase_lo) / nu_lo))
        ends.append(((winding + phase_hi) / nu_hi, (winding + phase_hi) / nu_lo))
    start_lo = max(row[0] for row in starts)
    start_hi = max(row[1] for row in starts)
    end_lo = min(row[0] for row in ends)
    end_hi = min(row[1] for row in ends)
    outer = [floor(HEIGHT_SCALE * start_lo), ceil(HEIGHT_SCALE * end_hi)]
    inner = [ceil(HEIGHT_SCALE * start_hi), floor(HEIGHT_SCALE * end_lo)]
    assert outer[0] <= inner[0] < inner[1] <= outer[1]
    # 每个交集端点由哪一只钟确定，也用互不相交的端点界来证。
    start_axis = next(i for i in (0, 1) if starts[i][0] > starts[1-i][1])
    end_axis = next(i for i in (0, 1) if ends[i][1] < ends[1-i][0])
    return dict(windings=[k, ell], controlling_axes=[start_axis + 1, end_axis + 1],
                outer_height_e30=outer, inner_height_e30=inner)


def orbit(root_path, winding_path):
    record = json.loads(checked_bytes(root_path, ROOT_SHA))
    assert record["certified"] is True
    assert record["targets"] == [99596, 4194321]
    assert record["fixed_reference"] == 132 and record["first_strength"] == "0.77845"
    phase_ticks = [[2*a, 2*b] for a, b in record["refined_triple_root_e18"][3:5]]
    assert all(0 < a < b < PHASE_SCALE for a, b in phase_ticks)
    phase = [[Fraction(t, PHASE_SCALE) for t in row] for row in phase_ticks]

    checked_bytes(winding_path, WINDING_SHA)
    pinned = run_path(str(winding_path))
    theta, floor_sum = pinned["theta"], pinned["floor_sum"]
    ctx.prec, ctx.threads = 256, 1
    nu = [(theta(chord) - theta(244)) / arb.pi() for chord in (724, 804)]
    frequency_ticks = [outward_ticks(turns, FREQUENCY_SCALE) for turns in nu]
    frequency = [[Fraction(t, FREQUENCY_SCALE) for t in row] for row in frequency_ticks]
    (nu1_lo, nu1_hi), (nu2_lo, nu2_hi) = frequency
    assert 0 < nu1_lo <= nu1_hi < nu2_lo <= nu2_hi
    ratio_lo, ratio_hi = nu2_lo / nu1_hi, nu2_hi / nu1_lo

    # 消去高度后，整数 ell 落在 r*k + [r*a_- - b_+, r*a_+ - b_-]。
    (a_lo, a_hi), (b_lo, b_hi) = phase
    p = floor(WINDING_SCALE * ratio_lo)
    assert floor(WINDING_SCALE * ratio_hi) == p
    lower = floor(WINDING_SCALE * (ratio_lo * a_lo - b_hi))
    upper = ceil(WINDING_SCALE * (ratio_hi * a_hi - b_lo)) + MAX_WINDING
    assert 0 <= upper - lower < WINDING_SCALE

    def count(n):
        assert 0 <= n <= MAX_WINDING + 1
        return (floor_sum(n, WINDING_SCALE, p, upper)
                - floor_sum(n, WINDING_SCALE, p, lower - 1))

    entries = []
    for rank in (1, 2):
        k = select_winding(count, rank)
        ell = (p * k + upper) // WINDING_SCALE
        assert p * k + lower <= WINDING_SCALE * ell <= p * k + upper
        entry = height_entry(k, ell, phase, frequency)
        entry["outer_prefix_counts"] = [count(k), count(k + 1)]
        entries.append(entry)
    assert entries[0]["windings"] == [66536046253866, 75525197980287]
    first_left = entries[0]["outer_height_e30"][0]
    assert CUT * HEIGHT_SCALE < first_left < (CUT + 1) * HEIGHT_SCALE
    return dict(root_sha256=ROOT_SHA, winding_source_commit=WINDING_PIN,
                winding_source_sha256=WINDING_SHA, first_strength=record["first_strength"],
                targets=record["targets"], fixed_reference=record["fixed_reference"],
                doubled_phase_e18=phase_ticks, frequency_e60=frequency_ticks,
                count_scale=WINDING_SCALE, count_winding_cap=MAX_WINDING,
                count_slope=p, count_offsets=[lower, upper],
                outer_candidates_through_cap=count(MAX_WINDING + 1),
                real_height_excluded_through=CUT, entries=entries)


def critical_line(entry):
    ctx.prec = 128
    lo, hi = (arb(t) / HEIGHT_SCALE for t in entry["outer_height_e30"])
    value = acb(arb(1) / 2, lo.union(hi)).zeta()
    assert value.is_finite()
    bounds = outward_ticks(abs(value), 10**6)
    return dict(abs_zeta_e6=bounds, nonzero=bounds[0] > 0)


def main():
    if not __debug__:
        raise SystemExit("复算须启用 Python 断言")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root_certificate", type=Path)
    parser.add_argument("pinned_winding_source", type=Path)
    parser.add_argument("--critical-line", type=int, choices=(1, 2),
                        help="只对所选的一段作一次临界线 ζ 区间求值")
    args = parser.parse_args()
    result = orbit(args.root_certificate, args.pinned_winding_source)
    if args.critical_line:
        entry = result["entries"][args.critical_line - 1]
        entry["critical_line"] = critical_line(entry)
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
