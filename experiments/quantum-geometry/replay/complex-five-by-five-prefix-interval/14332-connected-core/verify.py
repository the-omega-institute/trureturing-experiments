"""Replay the connected regional exclusion for the 14.332 trial."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, permutations
import json
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TILE = HERE.parent / "14332-mixed-core"
TRIAL = F(3583, 250)
MARK = F(5427, 20000)
A = 3 - TRIAL / 5
ZERO, ONE = F(0), F(1)
DEFICITS = ((ZERO, ONE),) * 2
NARROW_F = (F(19999, 10**9), F(20001, 10**9))
HIGH_Q = (F(1, 2), F(13, 25))
BROAD_Y = (F(339999, 10**6), F(340001, 10**6))
BROAD_Q = (F(489999, 10**6), F(490001, 10**6))
LOW_Q = (F(12, 25), BROAD_Q[0])
BRIDGE_Q = (BROAD_Q[0], HIGH_Q[0])
Y_CUTS = tuple(F(i, 1000) for i in (305, 311, 317, 323, 327, 331, 334, 337, 339, 341, 343)) + (
    F(173189999, 500000000),
)
L_CUTS = (ZERO, F(1, 1000), F(1, 200), F(47, 4000))
BROAD_F_CUTS = tuple(map(F, ("0", ".0003", ".001", ".0015", ".002", ".0024",
                            ".0028", ".0032", ".0034", ".0036")))
BROAD_L_CUTS = (ZERO, F(1, 1000), F(1, 400), F(1, 200), F(47, 4000))
BROAD_MINIMUM = 10**6
BROAD_MAX_DEPTH = 20
LOW_MAX_DEPTH = 15


def split_pair(pair):
    left,right=pair
    mid=(left+right)/2
    return (left,mid),(mid,right)


def path_box(path):
    ds=((ZERO,ONE),(ZERO,ONE))
    for depth,bit in enumerate(path):
        axis=depth%2
        ds=ds[:axis]+(split_pair(ds[axis])[int(bit)],)+ds[axis+1:]
    return ds


def verify_tree(leaves):
    """A complete binary tree proves closed coverage, including shared faces."""
    paths={row[0] for row in leaves}
    assert len(paths)==len(leaves)
    pending=['']
    seen=set()
    while pending:
        path=pending.pop()
        if path in paths:
            seen.add(path)
        else:
            assert any(p.startswith(path) for p in paths)
            pending.extend((path+'0',path+'1'))
    assert seen==paths


def refined_floor(core, mixed, box, band):
    """R266 signed floor plus R270's mixed credit on the full deficit square."""
    _, y_hi, f_lo, f_hi, q_lo, _ = box
    l_lo, l_hi = band
    tile = core['tile'](box, l_hi)
    data = mixed(core, box, l_hi)
    lo, hi = core['lo'], core['hi']

    mean_k_lo = data['kernel_mean_trace_lower']
    center_hi = 3 - A + tile['z'][1] + y_hi / 4
    deviation_hi = data['perp_trace_deviation_upper']
    mean_k_hi = center_hi + deviation_hi / 3
    axis_trace_hi = center_hi + deviation_hi
    channel_trace_lo = 2 - A - y_hi - f_hi - tile['dy'] * tile['spread'][1] + f_lo * tile['bl']
    assert 1 < channel_trace_lo < 3 and mean_k_lo > 2
    # Drop the nonnegative a_i in each kernel trace lower bound.
    kernel_retained_hi = min(F(2), hi(mean_k_hi - 2 * channel_trace_lo / 3))
    axis_retained_hi = min(F(2), hi(axis_trace_hi - q_lo))
    remainder_hi = (
        (2 * tile['inv'] + data['axis_retained_trace_upper']) * kernel_retained_hi
        + data['kernel_retained_trace_upper'] * axis_retained_hi
    )
    assert 0 < remainder_hi < data['mixed_remainder_upper']
    amplitude_lo = lo(q_lo * (mean_k_lo - 2)) - tile['ku'] * remainder_hi
    assert amplitude_lo > 0 and tile['weight'] > 0
    gain = F(3, 4) * tile['weight'] * amplitude_lo**2
    base = core['floor'](box, DEFICITS, l_hi, slack_lower=l_lo)
    return core['bracket'](base + gain)


def crossing_margins(y_lo, y_hi):
    low, high = F(2097, 10000), F(3727, 10000)
    moving = ((1 - A - y_hi) / 2, (1 - A - y_lo) / 2)
    assert low <= moving[0] <= moving[1] <= high
    margins = []
    for lower, upper in ((low, low), (high, high), moving, (MARK, MARK)):
        assert 0 < lower <= upper < F(1, 2)
        count_low = 1 - A - A / lower
        count_high = 1 - A * (1 / lower - 1)
        unmarked = 1 - A - y_hi - upper
        assert min(count_low, count_high, unmarked) > 0
        margins.append(dict(level_closed=(lower, upper), lower_count=count_low,
                            upper_count=count_high, unmarked_excess=unmarked))
    return margins


def clip_ordered(deficits):
    (ul, uh), (vl, vh) = deficits
    if ul > vh:
        return None
    return ((ul, min(uh, vh)), (max(vl, ul), vh))


def evaluate_leaf(core, box, deficits, band):
    yl, yu, fl, fu, ql, qu = box
    lower, cap = band
    lo, hi = core['lo'], core['hi']
    t = core['tile'](box, cap)
    z_hi, spread_hi = t['z'][1], t['spread'][1]
    assert 0 <= z_hi < yl and fu < F(1,20) and 1-fu-qu > 0
    deviation = hi(F(15,16) * (2*yu-z_hi)*z_hi)
    center_hi = 3-A+z_hi+yu/4
    kernel_mean_lower = 3-A+(yl-z_hi)/4-deviation/3
    kernel_mean_upper = center_hi+deviation/3
    axis_trace_upper = center_hi+deviation
    assert kernel_mean_lower > 2

    cap_lower, cap_upper = 1-t['bu'], 1-t['bl']
    assert 0 < cap_lower <= cap_upper < 1
    mass_lower = tuple(cap_lower*(1-upper) for _, upper in deficits)
    mass_upper = tuple(cap_upper*(1-lower) for lower, _ in deficits)
    trace_base = 2-A-yu-fu-t['dy']*spread_hi+fl*t['bl']
    trace_lower = tuple(trace_base+cap_lower*lower for lower, _ in deficits)
    rayleigh_upper = 3-A+z_hi+hi(yu**2+4*spread_hi/5)
    trace_upper = tuple(min(F(3), rayleigh_upper-fl-ql-g) for g in mass_lower)
    assert all(1 < low <= high <= 3 for low, high in zip(trace_lower, trace_upper, strict=True))
    angle_u, angle_v = (hi(g/(ql+g)) for g in mass_upper)

    # R270 trace debit, with the axial RMS term using both axial mass lower bounds.
    kernel_rms_upper = min(F(2), hi(kernel_mean_upper-sum(trace_lower)/3))
    axis_norm_upper = min(F(2), hi(axis_trace_upper-ql-sum(mass_lower)))
    trace_kernel = t['trace_cap']
    trace_axis = trace_kernel+t['shift']
    remainder = (2*t['inv']+trace_axis)*kernel_rms_upper+trace_kernel*axis_norm_upper

    # The two one-sided projection bounds may improve the rank-two bound.
    rank_two = kernel_mean_lower-2
    row = kernel_mean_lower-1-trace_upper[0]/3-angle_v
    column = kernel_mean_lower-1-trace_upper[1]/3-angle_u
    amplitude = max(F(0), lo(ql*max(rank_two, row, column))-t['ku']*remainder)
    rank_two_amplitude = max(F(0), lo(ql*rank_two)-t['ku']*remainder)
    factor = F(3,4)*t['weight']
    baseline = core['floor'](box, deficits, cap, slack_lower=lower)
    return baseline+factor*amplitude**2, baseline+factor*rank_two_amplitude**2


def cover_broad(core, box, band):
    pending = [('', DEFICITS)]
    leaves = {}
    ablation = None
    while pending:
        path, raw = pending.pop()
        deficits = clip_ordered(raw)
        if deficits is None:
            leaves[path] = (path, 'reflected', None)
            continue
        value, rank_two = evaluate_leaf(core, box, deficits, band)
        lower, upper = core['bracket'](value)
        if lower >= BROAD_MINIMUM:
            leaves[path] = (path, 'certified', lower)
            rank_two_bracket = core['bracket'](rank_two)
            if rank_two_bracket[1] < 0 and (
                ablation is None or rank_two_bracket[1] < ablation['rank_two_floor_bracket_1e12'][1]
            ):
                ablation = dict(path=path, f_closed=box[2:4], L_closed=band,
                                normalized_deficits_closed=deficits,
                                rank_two_floor_bracket_1e12=rank_two_bracket,
                                axis_aware_floor_bracket_1e12=[lower, upper])
            continue
        assert len(path) < BROAD_MAX_DEPTH, (box, band, path, lower)
        axis = len(path) % 2
        for index, child in reversed(tuple(enumerate(split_pair(raw[axis])))):
            pending.append((path+str(index), raw[:axis]+(child,)+raw[axis+1:]))

    rows = list(leaves.values())
    verify_tree(rows)
    for path, kind, _ in rows:
        assert (clip_ordered(path_box(path)) is None) == (kind == 'reflected')
    floor, path = min((value, path) for path, kind, value in rows if kind == 'certified')
    counts = Counter(kind for _, kind, _ in rows)
    result = dict(L_closed=band, counts=counts, minimum_floor_down_1e12=floor,
                  minimizing_path=path, max_depth=max(map(len, leaves)),
                  tree_sha256=sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest())
    return result, ablation


def first_order_identity():
    """Check every entry of the derivative directly by cofactor expansion."""
    diagonal = (F(1), F(9, 10), F(1, 2), F(2, 5), F(7, 100))
    entries = tuple(tuple(F(7*i - 3*j + i*j - 1, 61) for j in range(5)) for i in range(5))
    retained_det = diagonal[0] * diagonal[1] * diagonal[2] * diagonal[3]
    retained_trace = sum(entries[i][i] / diagonal[i] for i in range(4))
    k = diagonal[4]
    for i in range(5):
        for j in range(5):
            rows = tuple(r for r in range(5) if r != j)
            columns = tuple(c for c in range(5) if c != i)
            actual = F(0)
            for perm in permutations(range(4)):
                inversions = sum(perm[a] > perm[b] for b in range(4) for a in range(b))
                for changed, row in enumerate(rows):
                    term = (-1)**(i+j+inversions) * entries[row][columns[perm[changed]]]
                    for h, other in enumerate(rows):
                        if h != changed:
                            term *= diagonal[other] if other == columns[perm[h]] else 0
                    actual += term
            if i == j == 4:
                expected = retained_det * retained_trace
            elif i == j:
                expected = retained_det * (
                    entries[4][4] + k*(retained_trace-entries[i][i]/diagonal[i])
                ) / diagonal[i]
            elif i == 4 or j == 4:
                retained_index = min(i, j)
                expected = -retained_det * entries[i][j] / diagonal[retained_index]
            else:
                expected = -k*retained_det*entries[i][j]/(diagonal[i]*diagonal[j])
            assert actual == expected
    return 25


def first_order_credit(core, box, band):
    yl, yu, fl, fu, ql, qu = box
    tile = core['tile'](box, band[1])
    assert 0 <= band[0] <= band[1] <= F(47, 4000)
    assert tile['d'][1] < F(1, 20) and tile['z'][1] < yl
    assert 0 < fu < tile['rlo'] and fu + tile['rhi'] < 1
    assert 0 < ql <= qu < 1-fu and 0 < tile['c']
    spread = tile['spread'][1]
    m_lower = 3-core['A']
    one_dim_spread = core['hi'](yu**2+4*spread/5)
    two_dim_spread = core['hi'](F(3, 2)*yu**2+F(6, 5)*spread)
    total_retained = 2*m_lower+yl-tile['z'][1]+2*fl+ql-2*one_dim_spread
    diagonal_cap = 2-core['S']-tile['wl']
    off_diagonal = max(F(0), total_retained-diagonal_cap)
    off_diagonal_per_low_side = max(F(0), 2*m_lower-two_dim_spread-4)
    low_square_upper = max(core['S'], tile['rhi'])
    weighted = off_diagonal+2*(1/low_square_upper-1)*off_diagonal_per_low_side
    return tile['weight']*fl*weighted/4


def cover_low(core, box, band):
    credit = first_order_credit(core, box, band)
    pending = [('', DEFICITS)]
    leaves = []
    negative_comparisons = []
    while pending:
        path, raw = pending.pop()
        deficits = clip_ordered(raw)
        if deficits is None:
            leaves.append((path, 'reflected', None))
            continue
        inherited, _ = evaluate_leaf(core, box, deficits, band)
        lower, upper = core['bracket'](inherited+credit)
        if lower > 0:
            leaves.append((path, 'certified', lower))
            before = core['bracket'](inherited)
            if before[1] < 0:
                negative_comparisons.append((before[1], path, dict(
                    box_y_f_q=box, L_closed=band, path=path, normalized_deficits=deficits,
                    without_retained_credit_1e12=before,
                    retained_credit_1e12=core['bracket'](credit),
                    with_retained_credit_1e12=[lower, upper],
                )))
            continue
        assert len(path) < LOW_MAX_DEPTH, (box, band, deficits, lower)
        axis = len(path) % 2
        for index, child in reversed(tuple(enumerate(split_pair(raw[axis])))):
            pending.append((path+str(index), raw[:axis]+(child,)+raw[axis+1:]))

    verify_tree(leaves)
    for path, kind, _ in leaves:
        assert (clip_ordered(path_box(path)) is None) == (kind == 'reflected')
    minimum, minimum_path = min((value, path) for path, kind, value in leaves if kind == 'certified')
    return (dict(
        L_closed=band, first_order_credit_1e12=core['bracket'](credit),
        minimum_floor_down_1e12=minimum, minimizing_path=minimum_path,
        counts=Counter(kind for _, kind, _ in leaves), max_depth=max(len(row[0]) for row in leaves),
        negative_comparisons=len(negative_comparisons),
        tree_sha256=sha256(json.dumps(leaves, separators=(',', ':')).encode()).hexdigest(),
    ), min(negative_comparisons, default=None))


def check_directed_arithmetic(core):
    shared = core['tile'].__wrapped__.__globals__
    root_grid, floor_scale = core['GRID'], core['SCALE']
    assert (root_grid, floor_scale) == (10**14, 10**12)
    old_lo, old_hi, old_bracket = (core[key] for key in ('lo', 'hi', 'bracket'))
    counts = dict(lower_roots=0, upper_roots=0, floor_brackets=0)
    step = F(1, root_grid)

    def lower_root(x):
        root = old_lo(x)
        assert (root * root_grid).denominator == 1 and 0 <= root
        assert root**2 <= x < (root + step)**2
        counts['lower_roots'] += 1
        return root

    def upper_root(x):
        root = old_hi(x)
        assert (root * root_grid).denominator == 1 and x <= root**2
        assert root == 0 or (root - step)**2 < x
        counts['upper_roots'] += 1
        return root

    def bracket(x):
        lo, hi = old_bracket(x)
        assert lo <= x * floor_scale < lo + 1
        assert hi - 1 < x * floor_scale <= hi
        counts['floor_brackets'] += 1
        return [lo, hi]

    wrappers = dict(lo=lower_root, hi=upper_root, bracket=bracket)
    core.update(wrappers)
    shared.update(wrappers)
    return counts


def load_floor(q_upper):
    # Each panel family uses a fresh cache and its own closed q domain.
    core = runpy.run_path(str(TILE / "core_floor.py"))
    core["tile"].__wrapped__.__globals__["QU"] = q_upper
    assert (core["A"], core["S"]) == (A, MARK)
    return core


def published_tile():
    expected = (TILE / "exact.json").read_bytes()
    replay = subprocess.run([sys.executable, "-IBS", str(TILE / "verify_mixed_core.py")],
                            capture_output=True, check=True)
    assert not replay.stderr and replay.stdout == expected
    return json.loads(replay.stdout), sha256(expected).hexdigest()


def horizontal_panels(core, mixed, q, y_panels, slack_bands):
    return [
        dict(y_closed=y, latitude_floor_brackets_1e12=[
            refined_floor(core, mixed, y + NARROW_F + q, band) for band in slack_bands
        ])
        for y in y_panels
    ]


def minimum_bracket(panels):
    return min(lower for panel in panels for lower, _ in panel["latitude_floor_brackets_1e12"])


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    tile, tile_digest = published_tile()
    mixed = runpy.run_path(str(TILE / "verify_mixed_core.py"))["mixed"]
    y_panels = tuple(pairwise(Y_CUTS))
    slack_bands = tuple(pairwise(L_CUTS))
    broad_f_bands = tuple(pairwise(BROAD_F_CUTS))
    broad_l_bands = tuple(pairwise(BROAD_L_CUTS))
    assert all(lower < upper for lower, upper in (*y_panels, *slack_bands, *broad_f_bands, *broad_l_bands))
    assert LOW_Q[1] == BRIDGE_Q[0] and BRIDGE_Q[1] == HIGH_Q[0]
    y = (Y_CUTS[0], Y_CUTS[-1])
    slack = (L_CUTS[0], L_CUTS[-1])
    assert slack == (BROAD_L_CUTS[0], BROAD_L_CUTS[-1]) == (ZERO, F(47, 4000))
    narrow = (y, NARROW_F, (LOW_Q[0], HIGH_Q[1]))
    broad = (BROAD_Y, (BROAD_F_CUTS[0], BROAD_F_CUTS[-1]), BROAD_Q)
    intersection = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(narrow, broad, strict=True))
    assert all(lower <= upper for lower, upper in intersection)
    assert tuple(str(x) for interval in intersection for x in interval) == tuple(tile["y_f_q_closed"])
    assert all(1 - f_band[1] - q_band[1] > 0 for _, f_band, q_band in (narrow, broad))
    trace_margins = {
        name: (1-A-y[1]-NARROW_F[1]-q_band[1])/2
        for name, q_band in (("extension", LOW_Q), ("bridge", BRIDGE_Q), ("horizontal", HIGH_Q))
    }
    assert min(trace_margins.values()) > 0
    guards = {name: crossing_margins(*y_bounds) for name, y_bounds in (("narrow", y), ("broad", BROAD_Y))}

    core = load_floor(BROAD_Q[1])
    broad_panels, comparisons = [], []
    for f_band in broad_f_bands:
        rows = [cover_broad(core, BROAD_Y + f_band + BROAD_Q, band) for band in broad_l_bands]
        broad_panels.append(dict(f_closed=f_band, bands=[row for row, _ in rows]))
        comparisons.extend(comparison for _, comparison in rows if comparison is not None)
    broad_floor = min(row["minimum_floor_down_1e12"] for panel in broad_panels for row in panel["bands"])
    ablation = min(comparisons, key=lambda row: row["rank_two_floor_bracket_1e12"][1])

    core = load_floor(HIGH_Q[1])
    horizontal = horizontal_panels(core, mixed, HIGH_Q, y_panels, slack_bands)
    horizontal_floor = minimum_bracket(horizontal)

    core = load_floor(HIGH_Q[1])
    rounding = check_directed_arithmetic(core)
    bridge = horizontal_panels(core, mixed, BRIDGE_Q, y_panels, slack_bands)
    bridge_floor = minimum_bracket(bridge)
    bridge_count = len(y_panels) * len(slack_bands)
    bridge_result = dict(y_panels=bridge, minimum_floor_down_1e12=bridge_floor,
                         cell_count=bridge_count, directed_rounding_checks=rounding,
                         slack_bands_closed=slack_bands)

    core = load_floor(F(49, 100))
    assert ZERO < NARROW_F[0] < NARROW_F[1] < min(MARK, core["H"]-y[1]-NARROW_F[1])
    rounding = check_directed_arithmetic(core)
    derivative_entries = first_order_identity()
    panels = [dict(y_closed=y_band, L_rows=[
        cover_low(core, y_band + NARROW_F + LOW_Q, band)[0] for band in slack_bands
    ]) for y_band in y_panels]
    rows = [row for panel in panels for row in panel["L_rows"]]
    leaf_counts = sum((row["counts"] for row in rows), Counter())
    low_floor, y_at_floor, l_at_floor, path_at_floor = min(
        (row["minimum_floor_down_1e12"], panel["y_closed"], row["L_closed"], row["minimizing_path"])
        for panel in panels for row in panel["L_rows"]
    )
    low_result = dict(
        panels=panels, minimum_floor_down_1e12=low_floor, closed_outer_cells=len(rows),
        maximum_deficit_tree_depth=max(row["max_depth"] for row in rows), deficit_leaf_counts=leaf_counts,
        directed_rounding_checks=rounding, cofactor_derivative_entries_checked=derivative_entries,
        minimizing_leaf=dict(y_closed=y_at_floor, L_closed=l_at_floor, path=path_at_floor),
        L_band_minima_down_1e12=[min(row["minimum_floor_down_1e12"] for row in rows if row["L_closed"] == band)
                               for band in slack_bands],
    )
    assert (bridge_count, len(rows), leaf_counts, derivative_entries) == (33, 33, {"certified": 39}, 25)
    narrow_floor = min(low_floor, bridge_floor, horizontal_floor)
    union_floor = min(narrow_floor, broad_floor)
    assert union_floor > 0
    print(json.dumps(dict(
        trial=TRIAL, marked_square=MARK, floor_scale=core["SCALE"], root_grid=core["GRID"],
        closed_projection_union=(narrow, broad), intersection=intersection, L_closed=slack,
        normalized_deficits_closed=DEFICITS, q_seams=(LOW_Q[1], BRIDGE_Q[1]),
        crossing_guards=guards, strict_trace_margins=trace_margins, published_exact_sha256=tile_digest,
        minima_down_1e12=dict(lower_q=low_floor, bridge=bridge_floor, horizontal=horizontal_floor,
                             broad_f=broad_floor, tile=tile["minimum_combined_floor_1e12"]),
        narrow_f_floor_down_1e12=narrow_floor, union_floor_down_1e12=union_floor,
        broad_f=dict(panels=broad_panels, same_leaf_ablation=ablation), horizontal=horizontal,
        bridge=bridge_result, lower_q=low_result,
    ), indent=2, default=str, allow_nan=False))


if __name__ == "__main__":
    main()
