"""Verify exact inclusions and strict numerical witnesses for the joined guards."""

import json
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
NEW = run_path(str(HERE / "central-outer-connected-guard.py"))
M, Y, Z, B = (NEW[key] for key in ("M", "Y", "Z", "B"))


def read_receipt(name, expected):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == expected, name
    return json.loads(data)


def inside(value, ends):
    lo, hi = map(Q, ends)
    return lo <= value <= hi


def spectrum(point):
    y, z, first, second, fourth, fifth = point
    trace = M - y + z
    third = trace - first - second - fourth - fifth
    x = first, second, third, fourth, fifth
    assert 1 > first > second > third > fourth > fifth > 0
    assert sum(x) == trace
    return x


def rect(*bounds):
    return tuple(tuple(map(Q, row.split())) for row in bounds)


def verify_box(bounds, *guards):
    assert all(lo < hi for lo, hi in bounds)
    third = []
    for point in product(*bounds):
        x = spectrum(point)
        assert all(guard(point, x) for guard in guards)
        third.append(x[2])
    return dict(y_z_x1_x2_x4_x5=bounds, corners=len(third),
                x3=(min(third), max(third)), volume=prod(hi - lo for lo, hi in bounds))


def gram_row(row):
    _, head, fourth, fifth, _ = row

    def guard(point, x):
        return (inside(point[0], Y) and inside(point[1], Z) and x[1] >= head
                and inside(x[3], fourth) and inside(x[4], fifth))

    return guard


def main():
    central = read_receipt("central-remaining-connected-guard.json",
                           "151de520cb4528e7f1003e127b4dd1ffa0b82f8d7c4fc5a13380d6ce90e1a30f")
    bridge = read_receipt("asymmetric-connected-bridge.json",
                          "2f78804faf5a76f42f3704f85e9f9368c77b032b607d9a18994260b404126a13")
    # Recheck the R451 fixed pooled guard with the canonical charged comparison.
    old_y = Q(147, 500), B
    old_head = Q(2497, 2500), Q(9989, 10000)
    old_fifth = Q(111, 1000), Q(1119, 10000)
    old_fourth_cap = Q(137, 1000)
    old_tail_sum_cut = Q("493139544675106328682343529/1979274929705196282880000000")
    bounds = (Z, (old_head[0], Q(1)), old_head, (old_fifth[0], old_fourth_cap), old_fifth)
    latitudes = [old_y[0] + (old_y[1] - old_y[0]) * i / 64 for i in range(65)]
    margin = min(NEW["pooled_gap"](((lo, hi), *bounds))[0]
                 for lo, hi in zip(latitudes, latitudes[1:]))
    assert margin >= Q(697, 10**6)
    NEW["bridge"]["seams"]()
    old_central_y = bridge["y"]
    assert tuple(map(Q, bridge["z"])) == Z

    def old_outer(point, x):
        return (inside(point[0], old_y) and inside(point[1], Z)
                and inside(x[1], old_head) and x[3] <= old_fourth_cap
                and inside(x[4], old_fifth))

    def in_bridge(row, point, x):
        trace, fourth, fifth = row["trace_fourth_fifth_root"]
        return (inside(point[0], old_central_y) and inside(point[1], Z) and inside(sum(x), trace)
                and 2 - x[0] - x[1] <= Q(row["head_sum_deficit_max"])
                and inside(x[3], fourth) and inside(x[4], fifth))

    def in_3718(row, point, x):
        trace, fourth, fifth = row["trace_fourth_fifth"]
        return (inside(point[0], old_central_y) and inside(point[1], Z) and inside(sum(x), trace)
                and inside(x[1], row["head"]) and inside(x[3], fourth) and inside(x[4], fifth))

    def new_pooled(point, x):
        return all(inside(value, ends) for value, ends in zip(point, NEW["POOLED_ROOT"], strict=True))

    low, middle, high = map(gram_row, NEW["GRAM_ROWS"])
    low_join = rect(".3056 .3059", ".056 .064", ".999997 .999998",
                    ".999991 .999993", ".051 .054", ".0036 .0039")
    low_checks = [low, *(lambda p, x, row=r: in_bridge(row, p, x) for r in bridge["central"]),
                  *(lambda p, x, row=r: in_3718(row, p, x) for r in central["panels"])]
    high_join = rect(".351 .357", ".056 .064", ".9992 .9994",
                     ".99882 .99888", ".117 .124", ".11172 .11188")
    joins = {
        "bridge_central_and_3718_to_low": verify_box(low_join, *low_checks),
        "low_to_middle": verify_box(rect(".312 .335", ".056 .064", ".99997 .99999",
                                         ".99992 .99995", ".055 .065", ".036 .039"), low, middle),
        "middle_to_high": verify_box(rect(".312 .335", ".056 .064", ".9992 .9994",
                                          ".99882 .99888", ".081 .084", ".076 .079"), middle, high),
        "high_to_both_pooled": verify_box(high_join, high, old_outer, new_pooled),
    }
    samples = {}
    for label, values, guard in (
        ("low_gram", ".320 .06 .99998 .99993 .060 .006", low),
        ("middle_gram", ".326 .061 .9992 .99885 .070 .048", middle),
        ("outer_gram", ".330 .061 .9992 .99885 .107 .090", high),
        ("pooled_tail", ".355 .060 .9992 .99885 .1365 .1129", new_pooled),
    ):
        point = tuple(map(Q, values.split()))
        x = spectrum(point)
        y, z = point[:2]
        assert Q(".307") < y < B and Z[0] < z < Z[1]
        assert guard(point, x) and not old_outer(point, x)
        assert not any(in_bridge(row, point, x) for row in bridge["central"])
        assert not any(in_3718(row, point, x) for row in central["panels"])
        assert x[4] > Q(bridge["all_trace"]["x5_max"])
        assert x[4] < Q(".114")
        if label == "pooled_tail":
            assert x[4] > old_fifth[1]
            assert x[3] + x[4] > old_tail_sum_cut
        samples[label] = dict(y=y, z=z, x=x, trace=sum(x), tail_sum=sum(x[3:]))
    print(json.dumps(dict(joins=joins, strict_sample_lifts=samples), default=str, indent=2, sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
