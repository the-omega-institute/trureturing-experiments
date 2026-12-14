"""Check the rooted census and replay its boundary words in the landed recurrence."""

from collections import Counter
from fractions import Fraction
from math import ceil, floor


DIRECTIONS = ("below", "above", "overlap")


def examine(args, capture, landed, tie):
    expected = {}
    phases = []
    for row in args["phase_counts"]:
        phase = row["z"], row["u"]
        phases.append(phase)
        expected.update({(*phase, tag, trailing): n for tag, trailing, n in row["by_tag_context"]})
    edges = landed.NATIVE_DFA.TRANSITIONS
    dp = tie.prefix_counts(edges, args["prefix_centers"], phases)
    assert expected == {(*phase, tag, trailing): n for phase in phases
                        for (tag, trailing), n in dp[phase].items()}
    grid = args["native_grid"]
    window_lo, window_hi = args["native_window"]
    exact_window = tuple(Fraction(n, args["ratio_window"]["denominator"])
                         for n in args["ratio_window"]["numerators"])
    assert [floor(exact_window[0] * grid), ceil(exact_window[1] * grid)] == args["native_window"]
    c = landed.DirectInterval(*map(Fraction, args["retention"]))
    suffix = args["suffix"]
    assert landed.RECURRENCE.THRESHOLD == Fraction(196, 25)

    def check_word(key, prefix):
        z, u, tag, trailing = key
        assert len(prefix) == args["cut_row"] and set(prefix) <= set("123")
        assert landed.prefix_class(prefix) == (args["prefix_centers"], z, u)
        assert min(2, len(prefix) - len(prefix.rstrip("3"))) == trailing
        word = prefix + suffix
        assert len(word) == args["depth"] and word.count("3") == args["centers"]
        assert landed.follow(prefix) == tag and landed.follow(word) == 4
        assert landed.follow(word.translate(landed.MIRROR)) == 14
        return word

    def replay(word, lo, hi):
        state = mirror = landed.seed(landed.DirectInterval)
        for row in word:
            state = landed.step(state, row, c)
            mirror = landed.step(mirror, row.translate(landed.MIRROR), c)
            assert state == (*mirror[:3], -mirror[3])
        ratio = state[0]
        assert Fraction(lo, grid) <= ratio.lo <= ratio.hi <= Fraction(hi, grid)
        return ratio

    completed = []
    branch_totals = Counter()
    phase_totals = {phase: Counter({name: 0 for name in DIRECTIONS}) for phase in phases}
    overlaps = {}
    overlaps_by_branch = Counter()
    boundaries = {}
    stdout = capture / "tail.stdout"
    for line in stdout.read_text(encoding="ascii").splitlines():
        record, z, u, *fields = line.split()
        phase = int(z), int(u)
        assert phase == phases[len(completed)]
        if record == "done":
            assert not fields
            completed.append(phase)
        elif record == "overlap":
            tag, trailing, lo, hi = map(int, fields[:-1])
            prefix = fields[-1]
            key = (*phase, tag, trailing)
            assert key in expected and prefix not in overlaps
            word = check_word(key, prefix)
            assert 0 < lo <= hi and lo <= window_hi and hi >= window_lo
            ratio = replay(word, lo, hi)
            exact_direction = "below" if ratio.hi < exact_window[0] else (
                "above" if ratio.lo > exact_window[1] else "overlap"
            )
            overlaps[prefix] = {
                "prefix": prefix, "word": word, "phase": phase, "row50_tag": tag,
                "trailing_centers_capped_at_two": trailing, "native_terminal_box": [lo, hi],
                "direct_terminal_box_e165": [int(ratio.lo * 10**165), int(ratio.hi * 10**165)],
                "direct_window_comparison": exact_direction,
            }
            overlaps_by_branch[key] += 1
        else:
            assert record == "branch"
            tag, trailing, direction, n, gap, lo, hi = map(int, fields[:-1])
            prefix = fields[-1]
            key = (*phase, tag, trailing)
            assert key in expected and (*key, direction) not in boundaries
            assert n > 0 and 0 < lo <= hi and 0 <= direction < len(DIRECTIONS)
            word = check_word(key, prefix)
            if direction == 0:
                assert gap == window_lo - hi > 0
            elif direction == 1:
                assert gap == lo - window_hi > 0
            else:
                assert gap == 0 and lo <= window_hi and hi >= window_lo
                assert prefix in overlaps and overlaps_by_branch[key] == n
            ratio = replay(word, lo, hi)
            name = DIRECTIONS[direction]
            branch_totals[key] += n
            phase_totals[phase][name] += n
            boundaries[*key, direction] = {
                "phase": phase, "row50_tag": tag, "trailing_centers_capped_at_two": trailing,
                "direction": name, "joins": n, "minimum_gap_numerator": gap,
                "prefix": prefix, "word": word, "native_terminal_box": [lo, hi],
                "direct_terminal_box_e35": [floor(ratio.lo * 10**35), ceil(ratio.hi * 10**35)],
            }

    assert completed == phases and branch_totals == expected
    total = Counter({name: 0 for name in DIRECTIONS})
    for phase in phases:
        total.update(phase_totals[phase])
    assert len(overlaps) == total["overlap"] and sum(total.values()) == args["ceiling"]
    refined = Counter(row["direct_window_comparison"] for row in overlaps.values())
    cut = total["below"] + total["above"] + refined["below"] + refined["above"]
    assert cut > 0 and args["ceiling"] - cut == refined["overlap"]
    min_gaps = {name: min(row["minimum_gap_numerator"] for row in boundaries.values()
                         if row["direction"] == name) for name in DIRECTIONS[:2] if total[name]}
    return {
        "depth": args["depth"], "cut_row": args["cut_row"], "center_count": args["centers"],
        "prefix_centers": args["prefix_centers"], "physical_suffix": suffix, "exchange_suffix": args["exchange"],
        "strength_bracket": args["strength_bracket"], "ratio_window": args["ratio_window"],
        "native_window": args["native_window"], "native_grid": grid,
        "conditional_ceiling_before": args["ceiling"], "newly_excluded": cut,
        "conditional_ceiling_after": args["ceiling"] - cut,
        "native_direction_counts": dict(total),
        "refined_overlap_counts": {name: refined[name] for name in DIRECTIONS},
        "phase_counts": [{"z": z, "u": u, **phase_totals[z, u]} for z, u in phases],
        "minimum_native_gap_numerator": min(min_gaps.values()),
        "minimum_native_gaps_by_direction": min_gaps,
        "boundary_witnesses": list(boundaries.values()),
        "native_overlap_words": list(overlaps.values()),
        "disjointness": {
            "seed_suffix": args["seed_suffix"], "seed_removed": args["seed_removed"],
            "earlier_phase_keys_checked": args["earlier_phase_keys"],
            "earlier_whole_suffix_keys_checked": args["earlier_whole_suffix_keys"],
            "earlier_sample_keys_checked": args["earlier_sample_keys"],
            "earlier_partial_suffix": args["earlier_partial_suffix"],
            "overlapping_joins_with_inherited_ledger": 0,
        },
    }
