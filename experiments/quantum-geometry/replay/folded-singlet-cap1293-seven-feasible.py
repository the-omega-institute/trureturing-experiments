"""Replay the exact seven-record continuous risk witness at paid cap 1293."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as F
from functools import cache
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from tempfile import TemporaryDirectory

LAB = Path("experiments/quantum-geometry/replay")
BASE = "folded-singlet-cap1293-six-record"
SIX = "folded-singlet-cap1293-six-feasible"
Q, U, W, K = 10**24, 2**48 - 1, 10**18, 16000
LEAF, PARENT = 1284, 1291
CHARGE, LIMIT = F(809539, 13750809539), F(1, 100)
HORIZONS = range(LEAF, PARENT + 1)
SOURCE = Path(__file__).resolve()
WIDTH = 2 * K + 1
GRID_SHA = "490ed593487ba66b174aee65d170afaf064f45cf070e5237fe24c9a1b14857c2"
FIXTURE_SHA = "2c235e95afdf6ed9573dc6d3253f3898db230ede2778157503904e8d4169705e"
LAB_PINS = {
    f"{BASE}.py": "e5733bd6247cad9b639989bdaef41f1bd4643cf07b342ff325e47842dea565c7",
    f"{BASE}.json.gz": "544553e80924e9628bb5264562666a33b3c5b5ea1042c5c5cde07da23e147c31",
    f"{SIX}.py": "70e8886a5bee2772d4c7668d1924cb4c1b77d366fc3617ede325759748f77acb",
    f"{SIX}.json.gz": "8dc09a6676be7906c56cbb19fb04bb1e80fbab262a86c0236a333b71489ed22b",
}
NATIVE_PINS = {
    "certificate.in": "b84d9a8751738ef3f47d7992eceedce095931bb485ca1e5cb974862bab6a36c5",
    "support-output.cpp": "61a398e4884d3b46605ea332af8626db1704695c9279208238c621f6ffa64964",
    "support.in": "92662f2b616084736a2d4f8522965dc380733cce8c9d1accb328ff1274b97283",
}


def checked(data, digest, label):
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"{label} hash mismatch")
    return data


def ceil(value):
    return -((-value) // 1)


def load_predecessor(root):
    directory = root / LAB
    for name, digest in LAB_PINS.items():
        checked((directory / name).read_bytes(), digest, name)
    report = subprocess.run(
        [sys.executable, "-IB", str(directory / f"{SIX}.py"), "--lab-root", str(root)],
        check=True, stdout=subprocess.PIPE,
    ).stdout
    checked(report, "3776631760c27940b50f5dd2a868167091877ad45be7e27e0d47294145834a59",
            "accepted six-record report")
    lab = run_path(str(directory / f"{BASE}.py"))
    fixtures = [json.loads(decompress((directory / f"{name}.json.gz").read_bytes()))
                for name in (BASE, SIX)]
    return lab, json.loads(report), *fixtures


def capture_payload(lines):
    rows = {h: [] for h in HORIZONS}
    summaries = {}
    for line in lines:
        h, *entries = map(int, line.split())
        if h not in rows or not entries or not 0 <= entries[-1] <= U:
            raise ValueError("native capture sample out of range")
        if len(entries) == 2:
            j, c = entries
            if not -K <= j <= K or j + K != len(rows[h]):
                raise ValueError("native capture row is out of order")
            rows[h].append(c)
        elif len(entries) == 1 and h not in summaries:
            summaries[h] = entries[0]
        else:
            raise ValueError("invalid native capture line")
    if any(len(row) != WIDTH for row in rows.values()):
        raise ValueError("incomplete native capture")
    if summaries != {h: rows[h][K + 2] for h in range(PARENT - 4, PARENT + 1)}:
        raise ValueError("native capture summary mismatch")
    return b"".join(c.to_bytes(6, "big") for row in rows.values() for c in row)


def load_grid(recompute, cxx, native_capture):
    if native_capture is not None:
        with native_capture.open("rb") as stream:
            payload = capture_payload(stream)
    elif recompute:
        source = SOURCE.with_name(f"{SOURCE.stem}-grid")
        for name, digest in NATIVE_PINS.items():
            checked((source / name).read_bytes(), digest, name)
        with TemporaryDirectory(prefix="folded-seven-grid-", dir=Path.cwd()) as temp:
            exe = Path(temp).resolve() / "support"
            capture = exe.with_name("capture.tsv")
            subprocess.run([cxx, "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                            "support-output.cpp", "-o", str(exe)], cwd=source, check=True)
            with (source / "certificate.in").open("rb") as inp, capture.open("wb") as out:
                subprocess.run([str(exe), "1289", "0", "2", "support.in"],
                               cwd=source, stdin=inp, stdout=out, check=True)
            with capture.open("rb") as stream:
                payload = capture_payload(stream)
    else:
        payload = decompress(SOURCE.with_suffix(".bin.gz").read_bytes())
    checked(payload, GRID_SHA, "full directed grid")
    assert len(payload) == len(HORIZONS) * WIDTH * 6
    return {h: [int.from_bytes(payload[i:i + 6], "big")
                for i in range(offset, offset + WIDTH * 6, 6)]
            for h, offset in zip(HORIZONS, range(0, len(payload), WIDTH * 6), strict=True)}


def likelihood_levels(null, signal):
    ratios = tuple(n / s for n, s in zip(null, signal, strict=True))
    masses = [Counter({F(1): F(1)})]
    counts = Counter({F(1): 1})
    for depth in range(1, 8):
        weights, multiplicities = Counter(), Counter()
        for r, mass in masses[-1].items():
            for ratio, s in zip(ratios, signal, strict=True):
                weights[r * ratio] += mass * s
                multiplicities[r * ratio] += counts[r]
        assert sum(weights.values()) == sum(r * mass for r, mass in weights.items()) == 1
        assert sum(multiplicities.values()) == 9**depth
        masses.append(weights)
        counts = multiplicities
    assert list(map(len, masses)) == [1, 5, 15, 35, 70, 126, 210, 330]
    return ratios, masses, counts


@cache
def power(exponent):
    return F(1001, 1000)**exponent


def power_interval(ratio):
    low, high = -K, K
    assert power(low) <= ratio < power(high)
    while high - low > 1:
        mid = (low + high) // 2
        if power(mid) <= ratio:
            low = mid
        else:
            high = mid
    return [low, high]


def likelihood_table(masses, counts, weights, slopes):
    def grid_interval(price):
        j = bisect_right(weights, price * W) - 1
        assert 0 <= j < WIDTH - 1
        assert F(weights[j], W) <= price < F(weights[j + 1], W)
        return [j - K, j + 1 - K]

    return [dict(depth=depth, null_to_signal=r, signal_mass=mass, null_mass=r * mass,
                 ordered_leaves=counts[r] if depth == 7 else None,
                 power_interval=power_interval(r),
                 tilted_grid_intervals={str(v): grid_interval(v * r) for v in slopes})
            for depth, level in enumerate(masses) for r, mass in sorted(level.items())]


def verify_tree(layers, dispatch, envelopes, cells, weights, rows, raw_lines):
    usage = Counter(dispatch)
    report = {}
    for h in reversed(HORIZONS):
        nodes = layers[h]
        assert set(usage) == set(range(len(nodes))) and all(type(i) is int for i in usage)
        assert len(nodes) == len({(a, b, tuple(kids)) for a, b, kids in nodes})
        assert sum(usage.values()) == 81 * 9**(PARENT - h)
        next_usage, min_paste = Counter(), [F(1), F(1)]
        min_grid = F(1)
        by_size = {}
        for i, (a, b, kids) in enumerate(nodes):
            assert type(a) is type(b) is int and 0 <= a <= Q and 0 <= b <= Q
            by_size[a] = min(b, by_size.get(a, b))
            ordinate = envelopes[h].ordinate(F(a, Q))
            min_grid = min(min_grid, F(b, Q) - ordinate)
            if h == LEAF:
                assert kids == [] and b == ceil(Q * ordinate)
                continue
            assert type(kids) is list and len(kids) == 9
            child_layer = layers[h - 1]
            assert all(type(j) is int and 0 <= j < len(child_layer) for j in kids)
            x, y = [sum(p * child_layer[j][k] for p, j in zip(row, kids, strict=True))
                    for k, row in enumerate(rows)]
            assert a >= x and b >= y
            if h < PARENT:
                assert a == ceil(x) and b == max(ceil(y), ceil(Q * ordinate))
            min_paste = [min(min_paste[0], F(a - x, Q)), min(min_paste[1], F(b - y, Q))]
            for j in kids:
                next_usage[j] += usage[i]
        assert min_grid >= 0
        # For a fixed A, the least B suffices for a direct scan of all lines.
        if raw_lines:
            lines = tuple((U * w, W * Q * c)
                          for w, c in zip(weights, cells[h], strict=True))
            raw = min(min(slope * a - intercept for slope, intercept in lines) + U * W * b
                      for a, b in by_size.items())
            raw = min(F(raw, U * W * Q), F(min(by_size.values()), Q))
            assert raw == min_grid
        report[h] = dict(stored=len(nodes), expanded=sum(usage.values()),
                         min_grid=min_grid, min_paste=min_paste if h > LEAF else [],
                         occupied_sizes=len(by_size), grid_lines=WIDTH,
                         raw_line_checks=len(by_size) * WIDTH if raw_lines else 0)
        usage = next_usage
    assert not usage and sum(row["stored"] for row in report.values()) == 12532
    return report


def bank_risk(matrix, bank):
    assert len(matrix) == 9 and all(len(branch) == 9 for branch in matrix)
    assert all(type(x) is int and 0 <= x <= Q for branch in matrix for x in branch)
    assert len(bank) == 6 and all(len(row) == 9 and min(row) >= 0 and sum(row) == 2000
                                 for row in bank)
    inner_all = [[sum(x * y for x, y in zip(row, branch, strict=True)) for row in bank]
                 for branch in matrix]
    inner = list(map(max, inner_all))
    outer = [sum(x * y for x, y in zip(row, inner, strict=True)) for row in bank]
    denominator = 2000**2 * Q
    good = F(max(outer), denominator)
    charged = CHARGE + (1 - CHARGE) * good
    assert charged < LIMIT
    return dict(inner_all=inner_all, inner_maxima=inner, outer_dots=outer,
                dot_denominator=denominator, maximizing_outer_rows=[i for i, v in enumerate(outer)
                                                                     if v == max(outer)],
                good_risk=good, charged_risk=charged, charged_slack=LIMIT - charged,
                good_slack=(LIMIT - CHARGE) / (1 - CHARGE) - good)


def verify(lab, six_report, base, addition, fixture, cells, raw_lines):
    assert (lab["CAP"], lab["PARENT"], lab["LEAF"], lab["Q"], lab["U"], lab["W"], lab["K"]) == (
        1293, PARENT, LEAF + 1, Q, U, W, K)
    assert (lab["CHARGE"], lab["TARGET"], base["bank_denominator"]) == (CHARGE, LIMIT, 2000)
    weights = lab["grid_weights"]()
    assert len(weights) == WIDTH and all(a < b for a, b in zip(weights, weights[1:]))
    for source in (base["grid_cells"], addition["grid_additions"]):
        assert all(cells[int(h)][j] == c for h, row in source.items() for j, c in row)
    envelopes = {h: lab["Envelope"](list(zip(weights, row, strict=True))) for h, row in cells.items()}
    null, signal = lab["physical_rows"]()
    assert null == tuple(F(n, 1250) for n in (62, 62, 124, 76, 76, 200, 200, 225, 225))
    assert signal == tuple(F(n, 100) for n in (7, 3, 10, 6, 6, 16, 16, 18, 18))
    assert signal[0] - signal[1] == F(1, 25)
    ratios, masses, counts = likelihood_levels(null, signal)
    witness = fixture["witness"]
    old = addition["witness"]
    assert witness["denominator"] == old["denominator"] == Q
    assert witness["leaf_likelihood_ratio_groups"] == len(masses[-1])
    size, miss = witness["size_numerators"], witness["miss_numerators"]
    assert size == old["size_numerators"]
    layers = {int(h): nodes for h, nodes in witness["layers_by_horizon"].items()}
    assert sorted(layers) == list(HORIZONS)
    dispatch = witness["parent_dispatch_row_major"]
    prefixes = lab["PREFIXES"]
    assert len(dispatch) == len(prefixes) == 81
    layer_report = verify_tree(layers, dispatch, envelopes, cells, weights, (null, signal), raw_lines)

    @cache
    def support(h, v):
        return envelopes[h].support(v)

    @cache
    def nested(terminal, h, v):
        ordinary = support(h, v)
        if h == terminal:
            return ordinary
        pasted = sum(s * nested(terminal, h - 1, v * r)
                     for s, r in zip(signal, ratios, strict=True))
        return max(ordinary, pasted)

    cuts = [tuple(map(F, cut)) for cut in base["inherited_cuts"]]
    assert len(cuts) == 8
    for v in lab["SLOPES"]:
        cuts.extend((v, nested(h, PARENT, v)) for h in (1287, 1286, 1285))
    prior_rejections = set()
    cut_reports = []
    for cut in fixture["cuts"]:
        v = F(cut["slope"])
        rhs = nested(LEAF, PARENT, v)
        assert Q * rhs // 1 == cut["floor"]
        rejected = [[i, j] for i, j in prefixes if (v * size[i][j] + old["miss_numerators"][i][j]) / Q < rhs]
        assert rejected == cut["excluded"]
        prior_rejections.update(map(tuple, rejected))
        cut_reports.append(dict(slope=v, floor_intercept_numerator=cut["floor"],
                                previously_excluded=rejected))
        cuts.append((v, rhs))

    changes, slacks = [], []
    for (i, j), k, (al, ah, bl, bh) in zip(prefixes, dispatch, base["incumbent_bounds"], strict=True):
        a, b, _ = layers[PARENT][k]
        A, B, prior = size[i][j], miss[i][j], old["miss_numerators"][i][j]
        assert 0 <= a <= A == ah <= Q and 0 <= b <= B <= Q
        if (i, j) in prior_rejections:
            assert (a, b) == (A, B) and prior < B < bl
            changes.append(dict(prefix=[i, j], size=A, prior_miss=prior, repaired_miss=B,
                                incumbent_headroom=bl - B))
        else:
            assert (a, b, B, prior) == (al, bl, bh, bh)
        for v, rhs in cuts:
            slack = (v * a + b) / Q - rhs
            assert 0 <= slack <= (v * A + B) / Q - rhs
            slacks.append(slack)
    assert len(changes) == len(prior_rejections) == 12 and len(cuts) == 18

    banks = base["banks"]
    budgets = {}
    for name, matrix, prior, bank, prior_risk in zip(
            ("size", "miss"), (size, miss), (old["size_numerators"], old["miss_numerators"]),
            banks, six_report["charged_risks"], strict=True):
        budget = bank_risk(matrix, bank)
        before = bank_risk(prior, bank)["charged_risk"]
        assert before == F(prior_risk)
        budget.update(prior_charged_risk=before, charged_increase=budget["charged_risk"] - before)
        budgets[name] = budget
    assert budgets["size"]["charged_increase"] == 0 and budgets["miss"]["charged_increase"] > 0
    assert [str(b["charged_risk"]) for b in budgets.values()] == fixture["construction"]["charged"]
    assert [str(b["charged_slack"]) for b in budgets.values()] == fixture["construction"]["charged_slacks"]

    reserve = verify_reserve(layers, dispatch, ratios, masses[-1], null, signal,
                             envelopes[LEAF], support, nested, fixture["construction"]["edit_diagnostics"])
    slopes = sorted({F(c["slope"]) for c in fixture["cuts"]} |
                    {F(d["search_price"]) for d in fixture["construction"]["edit_diagnostics"].values()})
    intervals = likelihood_table(masses, counts, weights, slopes)
    return dict(outcome="EXACT_FEASIBLE_CONTINUOUS_DEPTH_SEVEN_OUTER_RELAXATION",
                paid_cap=1293, deterministic_cap1293="open", deterministic_bracket=[1293, 1294],
                parent_horizon=PARENT, leaf_horizon=LEAF, layers=layer_report,
                grid_sha256=GRID_SHA, grid_cells=WIDTH * len(HORIZONS),
                stored_nodes=sum(row["stored"] for row in layer_report.values()),
                ordered_parents=len(dispatch), leaves_per_parent=9**7,
                expanded_leaves=layer_report[LEAF]["expanded"],
                parent_sizes_preserved=81, other_displayed_misses_preserved=69, changes=changes,
                explicit_cut_count=len(cuts), r163_cut_comparisons=cut_reports,
                minimum_cut_slack=min(slacks), minimum_cut_slack_floor_numerator=Q * min(slacks) // 1,
                root_banks=banks, budgets=budgets, reserve=reserve,
                stable_parameters=dict(pre_active_charge=CHARGE, charged_limit=LIMIT,
                    good_limit=(LIMIT - CHARGE) / (1 - CHARGE), lattice_denominator=Q,
                    ordinary_intercept_denominator=U, ordinary_slope_denominator=W,
                    root_bank_denominator=2000, paid_cap=1293, parent_horizon=PARENT, leaf_horizon=LEAF),
                likelihood=dict(null=null, signal=signal, ratios=ratios,
                    one_record_power_intervals=[power_interval(r) for r in ratios],
                    distinct_ratios_by_depth=list(map(len, masses)),
                    seven_record_range=[min(masses[-1]), max(masses[-1])],
                    seven_record_endpoint_power_intervals=[power_interval(min(masses[-1])),
                                                          power_interval(max(masses[-1]))],
                    interval_table_sha256=sha256(encode(intervals)).hexdigest(),
                    interval_count=len(intervals))), intervals


def verify_reserve(layers, dispatch, ratios, masses, null, signal, leaf, support, nested, diagnostics):
    reserve = []
    for root in sorted(set(dispatch)):
        a, b, kids = layers[PARENT][root]
        frontier = {(F(1), root)}
        for h in range(PARENT, LEAF, -1):
            frontier = {(r * tilt, k) for r, idx in frontier
                        for tilt, k in zip(ratios, layers[h][idx][2], strict=True)}
        group = dict(frontier)
        assert len(frontier) == len(group) == len(masses) and group.keys() == masses.keys()
        rounded = sum(r * s * layers[LEAF][group[r]][0] for r, s in masses.items())
        pasted = sum(p * layers[PARENT - 1][k][0] for p, k in zip(null, kids, strict=True))
        target = a - 8
        assert target <= rounded < target + 1 and rounded <= pasted <= a
        assert 0 <= pasted - target < 8
        item = dict(root=root, size_numerator=a, reserved_size_numerator=target,
                    rounded_leaf_size_numerator=rounded, pasted_parent_size_numerator=pasted,
                    parent_size_supply_numerator=a - pasted)
        diagnostic = diagnostics.get(str(a))
        if diagnostic:
            price = F(diagnostic["search_price"])
            radius = F(100, 2**71)
            low, high = price - radius, price + radius
            assert (low * 2**70 / 100).denominator == 1
            level = sorted(masses.items())
            left = [leaf.minimizer(high * r) for r, _ in level]
            right = [leaf.minimizer(low * r) for r, _ in level]
            balance = F(target, Q) - sum(r * s * x for (r, s), x in zip(level, left, strict=True))
            assert balance >= 0
            flat, exact_size, revealed = F(0), F(0), set()
            for (r, s), x, u in zip(level, left, right, strict=True):
                p = r * s
                if u != x:
                    first, last = leaf.points.index(x), leaf.points.index(u)
                    assert last == first + 1
                    revealed.add(-leaf.gradients[first] / r)
                allocation = min(balance, p * (u - x))
                x += allocation / p
                balance -= allocation
                assert ceil(Q * x) == layers[LEAF][group[r]][0]
                exact_size += p * x
                flat += s * leaf.ordinate(x)
            assert balance == 0 and exact_size == F(target, Q)
            exact_price, = revealed
            assert low <= exact_price <= high
            assert flat == sum(s * support(LEAF, exact_price * r) for r, s in level) - exact_price * exact_size
            flat_dual = sum(s * support(LEAF, price * r) for r, s in level) - price * F(a, Q)
            nested_dual = nested(LEAF, PARENT, price) - price * F(a, Q)
            pasted_miss = ceil(sum(p * layers[PARENT - 1][k][1] for p, k in zip(signal, kids, strict=True)))
            assert (ceil(Q * flat), Q * flat_dual // 1, Q * nested_dual // 1, pasted_miss, b) == (
                diagnostic["flat_at_reserved_size_ceil"], diagnostic["flat_size_adjusted_dual_floor"],
                diagnostic["nested_size_adjusted_dual_floor"], diagnostic["pasted_miss_numerator"],
                diagnostic["required_miss_numerator"])
            item.update(exact_flat_price=exact_price, sampled_search_price=price,
                        search_price_interval=[low, high], flat_miss_at_reserved_size=flat,
                        pasted_miss_numerator=pasted_miss)
        reserve.append(item)
    assert len(reserve) == 28 and sum("exact_flat_price" in item for item in reserve) == 2
    return reserve


def stringify(value):
    if isinstance(value, F):
        return str(value)
    raise TypeError(type(value))


def encode(value):
    return (json.dumps(value, default=stringify, indent=2, allow_nan=False) + "\n").encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lab-root", type=Path, default=SOURCE.parents[3],
                        help="root containing the accepted six-record replay")
    parser.add_argument("--regenerate-grid", action="store_true",
                        help="run the pinned C++17 recurrence instead of reading the packed grid")
    parser.add_argument("--cxx", default="g++", help="C++17 compiler for native regeneration")
    parser.add_argument("--native-capture", type=Path,
                        help="reuse a previously regenerated eight-row TSV capture")
    parser.add_argument("--direct-lines", action="store_true",
                        help="also scan all ordinary lines at every distinct occupied size")
    parser.add_argument("--likelihood-table", type=Path, help="write the exact likelihood interval table")
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("run Python with assertions enabled")
    if args.regenerate_grid and args.native_capture is not None:
        parser.error("choose one native grid source")
    try:
        # Large exact numerators may occur in the tilted support values.
        if hasattr(sys, "set_int_max_str_digits"):
            sys.set_int_max_str_digits(100000)
        lab, prior, base, addition = load_predecessor(args.lab_root.resolve())
        raw = checked(decompress(SOURCE.with_suffix(".json.gz").read_bytes()), FIXTURE_SHA, "seven-record fixture")
        cells = load_grid(args.regenerate_grid, args.cxx, args.native_capture)
        result, intervals = verify(lab, prior, base, addition, json.loads(raw), cells, args.direct_lines)
    except (OSError, ValueError, EOFError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))
    if args.likelihood_table is not None:
        args.likelihood_table.write_bytes(encode(intervals))
    print(encode(result).decode(), end="")


if __name__ == "__main__":
    main()
