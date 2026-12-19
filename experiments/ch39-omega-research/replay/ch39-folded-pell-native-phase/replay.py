"""Replay the native phase identity and the bounded depth-124 screen."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, pairwise, product
import json
from math import ceil, comb, floor
from pathlib import Path
import sys


if not __debug__:
    raise RuntimeError("Replay requires Python assertions.")

HERE = Path(__file__).resolve().parent
INPUT_PATH = HERE / "inputs.json"
INPUTS = json.loads(INPUT_PATH.read_bytes())


def import_landed(source_name):
    source = INPUTS["sources"][source_name]
    path = HERE.parent / source["relative_file"]
    data = path.read_bytes()
    if sha256(data).hexdigest() != source["sha256"]:
        raise ValueError(f"Landed source SHA-256 mismatch for {path}")
    spec = spec_from_file_location(f"_book8453_{source_name}", path)
    module = module_from_spec(spec)
    sys.modules[spec.name] = module
    # Execute the verified source bytes directly so imports require no bytecode cache.
    exec(compile(data, str(path), "exec", dont_inherit=True), vars(module))
    return module


RECURRENCE = import_landed("landed_recurrence")
NATIVE_DFA = import_landed("landed_dfa")
step, follow = RECURRENCE.step, NATIVE_DFA.follow
Interval, DirectInterval = RECURRENCE.Interval, RECURRENCE.DirectInterval
GRID = DirectInterval.grid

ETA_LO, ETA_HI = map(F, INPUTS["strength_bracket_eta"])
C_LO, C_HI = 1 - ETA_HI, 1 - ETA_LO
E_LO, E_HI = ETA_LO / (2 - ETA_LO), ETA_HI / (2 - ETA_HI)
G_LO, G_HI = 1 / (1 - E_LO), 1 / (1 - E_HI)
M, CAP = F(".0137"), F(".01361")
L0, U0, U1 = map(F, (".000954", ".001405", ".00001912"))
R_SEED = F(3, 4)
R0 = F(INPUTS["ratio_window_center"])
RADIUS = sum(map(F, INPUTS["ratio_window_radius_terms"]))
WINDOW = R0 / (1 + 2 * RADIUS), R0 * (1 + 2 * RADIUS)
MIRROR = str.maketrans("12", "21")
EVEN = {0, 4, 5, 6, 7, 8, 14, 15}


class ExactPoint(Interval):
    """Use the landed interval operations on exact rational singletons."""

    def __init__(self, lo, hi=None):
        lo = F(lo)
        assert hi is None or lo == hi
        object.__setattr__(self, "lo", lo)
        object.__setattr__(self, "hi", lo)


def seed(interval_type):
    return tuple(interval_type(x) for x in (R_SEED, 0, 0, 0))


def chart_constants():
    assert F(16257, 20000) <= C_LO < C_HI <= F(203233, 250000)
    assert 0 < CAP < M < E_LO < E_HI < 1
    slacks = {
        "side_cap": CAP - ((E_HI + CAP) / (1 + E_HI * CAP))**2,
        "adjacent_lower": E_LO**2 * (E_LO - M) / (1 - E_LO * M) - L0,
        "adjacent_upper": U0 - E_HI * CAP,
        "positive_gap_upper": U1 - E_HI * CAP**2,
    }
    assert min(slacks.values()) > 0 and L0 > U1 > 0
    assert WINDOW[1] / WINDOW[0] < G_LO / C_HI

    # R536 drift bound evaluated at d=151 and d-3K=-1.
    epsilon = F(".001414")
    p_lower = C_LO * G_LO**2
    q_lower, q_upper = G_LO / C_HI, G_HI / C_LO
    drift_base = p_lower * (1 - epsilon)**2
    assert epsilon > U0 and drift_base > 1 and q_lower * (1 - epsilon) > 1
    assert R_SEED**3 * drift_base**151 / (q_upper * (1 - epsilon)) > WINDOW[1]**3
    return {
        "slacks_floor_in_units_1e_12": {k: int(v * 10**12) for k, v in slacks.items()},
        "phase_window_width_below_one": True,
        "offset_upper_from_depth_151": -2,
    }


def select_center_count(phase_numerator, q, window, depth):
    """Select the feasible integer in [0, depth] with rational comparisons."""
    lo, hi = window
    assert 0 < lo <= hi and hi < lo * q
    for centers in range(depth + 1):
        if lo <= phase_numerator <= hi:
            return centers
        if lo > phase_numerator:
            break
        lo, hi = lo * q, hi * q
    return None


def check_exact_phase():
    gap_counts = Counter()
    actual_windows = Counter()
    endpoint_tests = 0
    shifted_tests = 0
    trajectories = 0
    for eta in (ETA_LO, ETA_HI):
        c = ExactPoint(1 - eta)
        e = eta / (2 - eta)
        g = 1 / (1 - e)
        q = g / c.lo

        @lru_cache(maxsize=None)
        def at_prefix(prefix):
            if not prefix:
                return seed(ExactPoint)
            return step(at_prefix(prefix[:-1]), prefix[-1], c)

        for length in range(5):
            for word in map("".join, product("123", repeat=length)):
                mirrored = word.translate(MIRROR)
                state = at_prefix("")
                x, y, phase = F(1), F(0), F(1)
                previous, gap = 0, 0
                for index, row in enumerate(word, 1):
                    t, h = (coordinate.lo for coordinate in state[2:])
                    state = at_prefix(word[:index])
                    assert at_prefix(mirrored[:index]) == (*state[:3], -state[3])
                    if row == "3":
                        y *= t
                        gap += 1
                        if previous:
                            assert state[3].lo * previous > 0 and state[2].lo > 0
                    else:
                        sign = 1 if row == "1" else -1
                        j = (e + t) / (1 + e * t)
                        correction = sign * e * h
                        if previous:
                            assert correction * previous * sign > 0
                            assert abs(correction) <= e * CAP**(2**gap)
                            if gap == 0:
                                assert L0 < abs(correction) < U0
                            gap_counts[f"{gap}_{'same' if sign == previous else 'opposite'}"] += 1
                        else:
                            assert correction == 0
                        x, y = x + sign * e * y, j * (sign * e * x + y)
                        phase *= 1 + correction
                        assert state[3].lo * sign > 0 and state[2].lo > 0
                        previous, gap = sign, 0
                    assert x == phase > 0 and y == state[3].lo * phase
                    assert 0 <= state[2].lo <= CAP and abs(state[3].lo) <= CAP
                centers = word.count("3")
                numerator = R_SEED * g**length * phase
                ratio = state[0].lo
                assert ratio == numerator / q**centers
                selected = select_center_count(numerator, q, WINDOW, length)
                in_window = WINDOW[0] <= ratio <= WINDOW[1]
                assert (selected == centers) == in_window
                actual_windows["ratio_hits" if in_window else "ratio_misses"] += 1

                width = 1 + 2 * RADIUS
                for window in ((ratio, ratio * width), (ratio / width, ratio)):
                    assert select_center_count(numerator, q, window, length) == centers
                    endpoint_tests += 1
                if centers < length:
                    shifted = ratio / q
                    assert select_center_count(
                        numerator, q, (shifted, shifted * width), length
                    ) == centers + 1
                    assert shifted * width < ratio
                    shifted_tests += 1
                trajectories += 1
        at_prefix.cache_clear()
    assert set(gap_counts) == {f"{gap}_{sign}" for gap in range(3)
                               for sign in ("same", "opposite")}
    return {
        "depths": [0, 4],
        "strengths": "both exact eta endpoints",
        "trajectories": trajectories,
        "side_adjacencies_by_gap_and_relation": dict(gap_counts),
        "actual_window_results": {key: actual_windows[key] for key in ("ratio_hits", "ratio_misses")},
        "constructed_closed_endpoint_tests": endpoint_tests,
        "constructed_wrong_center_candidate_tests": shifted_tests,
    }


def check_tags(suffixes):
    transitions = NATIVE_DFA.TRANSITIONS
    assert NATIVE_DFA.ACCEPTING == {0, 2, 4, 10}
    assert len(transitions) == 16 and all(len(edges) == 3 for edges in transitions)
    for tag, targets in enumerate(transitions):
        assert all(0 <= target < 16 and (tag in EVEN) != (target in EVEN)
                   for target in targets)
    for suffix in suffixes:
        mirrored = suffix.translate(MIRROR)
        for tag in range(16):
            assert follow(suffix, tag) == (14 if tag in EVEN else 10)
            assert follow(mirrored, tag) == (4 if tag in EVEN else 9)
        assert follow("2" + suffix) == 10 and follow(mirrored) == 4

    loops = ("31", "32" + "31"*14, "32" + "31"*15, "21")
    pairs = [len(loop) // 2 for loop in loops]
    centers = [loop.count("3") for loop in loops]
    assert all(len(loop) % 2 == 0 and follow(loop) == 0 for loop in loops)
    assert pairs == [1, 15, 16, 1] and centers == [1, 15, 16, 0]
    kernel = [1, 1, -1, 0]
    assert all(sum(x * y for x, y in zip(kernel, counts)) == 0
               for counts in (pairs, centers))
    return {
        "edges": 48, "suffix_start_checks": 2 * 16 * len(suffixes),
        "canonical_odd_tag": 10, "physical_mirror_even_tag": 4,
        "steering_loop_pairs": pairs, "steering_loop_centers": centers, "length_center_kernel": kernel,
    }


def prefix_class(word):
    sides = [(i, row) for i, row in enumerate(word) if row != "3"]
    zero = same = 0
    for (i, row), (j, next_row) in zip(sides, sides[1:]):
        if j == i + 1:
            zero += 1
            same += row == next_row
    return len(word) - len(sides), zero, same


@lru_cache(maxsize=None)
def class_sizes(length, centers):
    sides = length - centers
    if not sides:
        return {(0, 0): 1}
    counts = {}
    for zero in range(max(0, sides - 1 - centers), sides):
        positive = sides - 1 - zero
        placements = comb(sides - 1, zero) * comb(centers + 1, sides - zero)
        for same in range(zero + 1):
            counts[zero, same] = placements * comb(zero, same) * 2**(1 + positive)
    assert sum(counts.values()) == comb(length, centers) * 2**sides
    return counts


def check_class_sizes():
    for length in range(8):
        observed = Counter(prefix_class(rows) for rows in product("123", repeat=length))
        predicted = {(centers, z, u): n for centers in range(length + 1)
                     for (z, u), n in class_sizes(length, centers).items()}
        assert observed == predicted
    return sum(3**length for length in range(8))


@lru_cache(maxsize=None)
def ratio_box(centers, sides, zero, same):
    positive = sides - 1 - zero
    switches = zero - same
    lower = (R_SEED * C_LO**centers * G_LO**sides
             * (1 + L0)**same * (1 - U0)**switches * (1 - U1)**positive)
    upper = (R_SEED * C_HI**centers * G_HI**sides
             * (1 + U0)**same * (1 - L0)**switches * (1 + U1)**positive)
    return lower, upper


def overlap(left, right):
    return left[0] <= right[1] and right[0] <= left[1]


def depth_124_screen():
    lo_side, hi_side = G_LO * (1 - U0), G_HI * (1 + U0)
    assert C_LO < lo_side and C_HI < hi_side
    assert R_SEED * C_LO**41 * lo_side**83 > WINDOW[1]
    assert R_SEED * C_HI**43 * hi_side**81 < WINDOW[0]
    grid = INPUTS["r529_cut_grid"]
    archived_window = tuple(F(i, grid) for i in INPUTS["r529_outer_window_grid_bounds"])
    assert archived_window[0] <= WINDOW[0] <= WINDOW[1] <= archived_window[1]
    suffixes = INPUTS["suffixes"]
    assert len(suffixes) == 58
    assert all(len(suffix) == 74 and set(suffix) <= set("123") for suffix in suffixes)
    assert len(set(suffixes) | {suffix.translate(MIRROR) for suffix in suffixes}) == 116

    cuts, live_classes = {}, {}
    initial = 0
    for suffix, record in suffixes.items():
        cut = tuple(F(i, grid) for i in record["cut"])
        assert 0 < cut[0] <= cut[1]
        if F(record["signed_upper"]) <= 0:
            continue
        cuts[suffix] = cut
        centers = 42 - suffix.count("3")
        counts = class_sizes(50, centers)
        initial += sum(counts.values())
        live_classes[suffix] = [
            [z, u, n] for (z, u), n in counts.items()
            if overlap(ratio_box(centers, 50 - centers, z, u), cut)
        ]

    totals = {suffix: sum(cell[2] for cell in cells) for suffix, cells in live_classes.items()}
    digest = sha256(json.dumps(live_classes, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    return cuts, live_classes, {
        "center_count": 42,
        "frontier_pairs": len(suffixes),
        "signed_surviving_pairs": len(cuts),
        "class_surviving_pairs": sum(n > 0 for n in totals.values()),
        "before_class_cut": initial,
        "after_class_cut": sum(totals.values()),
        "live_classes_canonical_json_sha256": digest,
        "retained_by_canonical_suffix": totals,
    }


C_INTERVAL = DirectInterval(C_LO, C_HI)


def advance(word, state):
    for row in word:
        state = step(state, row, C_INTERVAL)
    return state


def endpoints(interval):
    return interval.lo, interval.hi


def grid_bounds(interval):
    scaled = [endpoint * GRID for endpoint in endpoints(interval)]
    assert all(endpoint.denominator == 1 for endpoint in scaled)
    return [int(endpoint) for endpoint in scaled]


def check_anchor(cuts, live_classes):
    word = INPUTS["anchor_physical_word"]
    prefix, suffix = word[:50], word[50:].translate(MIRROR)
    assert len(word) == 124 and word.count("3") == 42 and follow(word) == 4
    assert prefix == "3"*15 + "2"*35
    _, z, u = prefix_class(prefix)
    assert any(cell[:2] == [z, u] for cell in live_classes[suffix])

    middle = advance(prefix, seed(DirectInterval))
    terminal = advance(word[50:], middle)
    assert middle[0].lo > cuts[suffix][1] and terminal[0].lo > WINDOW[1]
    return {
        "physical_word": word, "physical_tag": 4, "grid": GRID,
        "prefix_ratio_grid_bounds": grid_bounds(middle[0]),
        "terminal_ratio_grid_bounds": grid_bounds(terminal[0]),
        "required_prefix_ratio": list(map(str, cuts[suffix])),
    }, middle[0], terminal[0]


def test_single_side_run(cuts, live_classes):
    """Exhaust every initially retained class with z=u=m-1."""
    anchor = INPUTS["anchor_physical_word"]
    by_suffix = {}
    prefix_states = {}
    surviving_words = []
    for suffix, cells in live_classes.items():
        centers = 42 - suffix.count("3")
        sides = 50 - centers
        size = next((n for z, u, n in cells if z == u == sides - 1), 0)
        if not size:
            continue
        reflected = suffix.translate(MIRROR)
        words = ["3"*before + row*sides + "3"*(centers - before)
                 for row in "12" for before in range(centers + 1)]
        assert len(set(words)) == size
        result = Counter()
        for prefix in words:
            word = prefix + reflected
            assert prefix_class(prefix) == (centers, sides - 1, sides - 1)
            assert len(word) == 124 and word.count("3") == 42 and follow(word) == 4
            if prefix not in prefix_states:
                prefix_states[prefix] = advance(prefix, seed(DirectInterval))
            middle = prefix_states[prefix]
            if not overlap(endpoints(middle[0]), cuts[suffix]):
                result["prefix_disjoint"] += 1
                result["anchor"] += word == anchor
                continue
            terminal = advance(reflected, middle)[0]
            if not overlap(endpoints(terminal), WINDOW):
                result["terminal_disjoint"] += 1
            else:
                outcome = ("ratio_hit_entire_bracket" if WINDOW[0] <= terminal.lo
                           and terminal.hi <= WINDOW[1] else "unresolved")
                result[outcome] += 1
                surviving_words.append({
                    "physical_word": word, "outcome": outcome,
                    "terminal_ratio_grid_bounds": grid_bounds(terminal),
                })
        assert size == sum(result[key] for key in (
            "prefix_disjoint", "terminal_disjoint", "ratio_hit_entire_bracket", "unresolved"
        ))
        by_suffix[suffix] = {"tested": size, **result}

    totals = {key: sum(record.get(key, 0) for record in by_suffix.values()) for key in (
        "tested", "prefix_disjoint", "terminal_disjoint", "ratio_hit_entire_bracket", "unresolved", "anchor"
    )}
    assert totals["anchor"] == 1
    return {
        **totals,
        "additional_excluded_after_anchor": totals["prefix_disjoint"] + totals["terminal_disjoint"] - 1,
        "distinct_prefixes": len(prefix_states),
        "suffix_pairs": len(by_suffix),
        "by_canonical_suffix": by_suffix,
        "overlapping_terminal_words": surviving_words,
    }


FOUR_RUN_SUFFIX = "22223132231132231132231132231131322311322311322311322311322312312312132132"
FOUR_RUN_CAP = F("0.01361")
FOUR_RUN_GRID = 10**30


def run_upper_bounds(c_lo, c_hi, e_hi):
    # Each stored cap is an integer numerator on FOUR_RUN_GRID.
    a_min = (1 - e_hi) / (1 + e_hi * FOUR_RUN_CAP)
    d_max = 1 + e_hi * FOUR_RUN_CAP
    cap = int(FOUR_RUN_CAP * FOUR_RUN_GRID)

    def side_map(x):
        return (e_hi * FOUR_RUN_GRID + x) / (FOUR_RUN_GRID + e_hi * x)

    assert side_map(cap)**2 < FOUR_RUN_CAP and FOUR_RUN_CAP**2 < FOUR_RUN_CAP
    assert d_max**2 < F(5, 3)
    assert F(15, 16) * min(a_min, c_lo)**2 > F(3, 5)
    side_gain = d_max / (1 - e_hi)
    baseline = ceil(FOUR_RUN_GRID * F(3, 4) * c_hi**18 / (1 - e_hi)**32)
    loss = {}
    for side in range(32):
        for gaps in range(4):
            r_cap = F(3, 4) * side_gain**side * c_hi**gaps
            bound = F(15, 16) * a_min**2 / ((1 + r_cap**2) * (1 + d_max**2))
            loss[side, gaps] = floor(FOUR_RUN_GRID * bound)
            assert 0 < loss[side, gaps] < FOUR_RUN_GRID

    for cuts in combinations(range(1, 32), 3):
        bounds = (0, *cuts, 32)
        ratio_bound = baseline
        t = h = 0
        for gaps, (left, right) in enumerate(pairwise(bounds)):
            t = h = ceil(F(max(t, h)**2, FOUR_RUN_GRID))
            for side in range(left, right):
                ratio_bound = ceil(ratio_bound * (1 + e_hi * F(h, FOUR_RUN_GRID)))
                j, g = side_map(t), side_map(h)
                t = min(cap, ceil(max(j, g)**2 * (FOUR_RUN_GRID - loss[side, gaps])))
                h = min(cap, ceil(j * g * FOUR_RUN_GRID))
        yield ratio_bound, tuple(b - a for a, b in pairwise(bounds))

def exclude_four_runs(cuts, live_classes, direct):
    suffix = FOUR_RUN_SUFFIX
    centers = 42 - suffix.count("3")
    sides = 50 - centers
    assert (centers, sides) == (18, 32)
    one_run = (sides - 1, sides - 1)
    four_runs = (sides - 4, sides - 4)
    cells = {(zero, same): count for zero, same, count in live_classes[suffix]}
    assert one_run != four_runs
    assert direct["by_canonical_suffix"][suffix]["tested"] == cells[one_run]
    assert INPUTS["anchor_physical_word"][50:] != suffix.translate(MIRROR)
    total = comb(sides - 1, 3) * comb(centers + 1, 4) * 2**4
    assert total == cells[four_runs]
    composition_bounds = list(run_upper_bounds(C_LO, C_HI, E_HI))
    assert len(composition_bounds) == comb(sides - 1, 3)
    numerator, composition = max(composition_bounds, key=lambda bound: bound[0])
    cap = F(numerator, FOUR_RUN_GRID)
    separation = cuts[suffix][0] - cap
    assert separation > 0
    return {
        "canonical_suffix": suffix,
        "physical_suffix": suffix.translate(MIRROR),
        "phase_class": four_runs,
        "compared_compositions": len(composition_bounds),
        "maximum_ratio_upper": str(cap),
        "worst_composition": composition,
        "inlet_separation": str(separation),
        "excluded_joins": total,
    }


def main():
    constants = chart_constants()
    phase = check_exact_phase()
    tags = check_tags(INPUTS["suffixes"])
    small_word_count = check_class_sizes()
    cuts, live_classes, depth = depth_124_screen()
    anchor, prefix_ratio, terminal_ratio = check_anchor(cuts, live_classes)
    expected = INPUTS["expected_from_r536_and_r538"]
    depth["after_anchor_removal_upper"] = depth["after_class_cut"] - 1
    for name, bound in (("anchor_prefix_open", prefix_ratio), ("anchor_terminal_open", terminal_ratio)):
        lo, hi = map(F, expected[name])
        assert lo < bound.lo <= bound.hi < hi
        depth[name] = expected[name]
    assert all(depth[key] == value for key, value in expected.items())

    direct = test_single_side_run(cuts, live_classes)
    remaining = depth["retained_by_canonical_suffix"].copy()
    for suffix, result in direct["by_canonical_suffix"].items():
        remaining[suffix] -= result.get("prefix_disjoint", 0) + result.get("terminal_disjoint", 0)
    assert min(remaining.values()) >= 0
    assert sum(remaining.values()) == (
        depth["after_anchor_removal_upper"] - direct["additional_excluded_after_anchor"]
    )
    depth["after_bounded_direct_test_upper"] = sum(remaining.values())
    depth["pairs_after_bounded_direct_test"] = sum(n > 0 for n in remaining.values())
    four = exclude_four_runs(cuts, live_classes, direct)
    remaining[four["canonical_suffix"]] -= four["excluded_joins"]
    assert min(remaining.values()) >= 0
    depth["after_disjoint_run_cuts_upper"] = sum(remaining.values())

    receipt = {
        "scope": {
            "seed_chart": ["3/4", 0, 0, 0],
            "root_tag": 0,
            "eta_closed_bracket": INPUTS["strength_bracket_eta"],
            "window_center": INPUTS["ratio_window_center"],
            "window_radius_terms": INPUTS["ratio_window_radius_terms"],
            "finite_cut_hypotheses": "Pinned R528/R529 suffix cover, signed exclusions and outward inlet cuts",
            "direct_test_grid": GRID,
        },
        "input_sha256": sha256(INPUT_PATH.read_bytes()).hexdigest(),
        # Historical provenance for R540's receipt format.
        "landed_excerpt_sha256": INPUTS["landed_excerpt_sha256"],
        "chart_constants": constants,
        "exact_phase": phase,
        "tag_parity": tags,
        "class_formula_enumeration_words_through_depth_7": small_word_count,
        "depth_124": depth,
        "anchor": anchor,
        "uninterrupted_identical_side_run_test": direct,
        "four_run_test": four,
    }
    print(json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
