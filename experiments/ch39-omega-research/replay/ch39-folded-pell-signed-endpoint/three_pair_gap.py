"""Replay the signed three-pair Pell endpoint bound using outward integers."""
from collections import Counter
from fractions import Fraction as Q
import json

from native_census import MIRROR, ROWS, TRANSITIONS, check_mirror, family, predecessors
import signed_budget as budget
from signed_budget import I, SWAP, T, ZERO, adjoint, blend, dot, follow, intersect
from signed_budget import matched_path, native_pauli, pair, row_data

GRID = 10**105
V = "2311322311322311322311322312312312132132"
BRACKET = (
    Q("0.1871010966621635361442339354994812366283408444686970436993084599703193"),
    Q("0.187101096662163536144233935499481236628340844486726034276229843177192744057248"),
)
ANCHOR = Q("1.00155661247005355152590421080527037820301919654065")
ANCHOR_RADIUS = Q("3.4e-42")
HIT_RADIUS = Q("4.627e-29")
TRIAL_RATIO_LOWER = 100155661247005355152590421080527037820301719342742504480594291757019082302764328
Q_SUFFIX = "223113132" + V
# Period, ending, loop tag, and root access to the loop in each orientation.
PROFILES = {
    "A": ("113223", "323" + "113223"*6 + "12312312132132", 14, "1112", "111"),
    "B": ("31", Q_SUFFIX, 0, "", "2"),
    "C": ("31", "13" + Q_SUFFIX, 0, "", "2"),
}


def compare(reference, old_states, candidate, states, terminal, c, e, cells):
    """Integrate candidate minus reference log score at the same terminal R."""
    common = 0
    for a, b in zip(reversed(reference), reversed(candidate)):
        if a != b:
            break
        common += 1
    assert common > 0
    old, new = old_states[-common-1], states[-common-1]
    difference = tuple(v-u for u, v in zip(old, new, strict=True))
    total = ZERO
    for i in range(cells):
        parameter = I.make(Q(i, cells), Q(i+1, cells))
        inlet = tuple(blend(parameter, u, v) for u, v in zip(old, new, strict=True))
        _, suffix_states, tables = matched_path(candidate[-common:], terminal, inlet, c, e)
        total += dot(adjoint(tables, suffix_states[-1]), difference)
    return common, total / cells


def anchor_slope(word, c, e):
    target = I.make(ANCHOR)
    _, states, tables = matched_path(word, target, budget.BROAD, c, e, passes=15)
    # The first cap uses d(s^2)/dx = 2s ds/dx and |s| <= 1/4.
    caps = tuple(I.make(-cap, cap) for cap in map(Q, (".073", ".006", ".001")))
    p = caps
    for fx, columns, gamma in tables:
        speed = 1 + dot(gamma, p)
        assert speed.lo > 0
        p = tuple(intersect((force + dot(row, p))/speed, cap)
                  for force, row, cap in zip(fx, zip(*columns, strict=True), caps, strict=True))
    k, t, _ = states[-1]
    return 2*target/(1+target) - 2*target.sq().probability() - p[0]/(1-k) - 2*p[1]/(1+t)


def profile_word(name, copies):
    period, ending, tag, access, mirror_access = PROFILES[name]
    assert follow(access) == follow(period, tag) == tag
    assert follow(ending, tag) == 10
    assert follow(mirror_access) == follow(period.translate(SWAP), MIRROR[tag]) == MIRROR[tag]
    assert follow(ending.translate(SWAP), MIRROR[tag]) == 4
    return period*copies + ending


def predecessor_partition(terminal, c, e):
    reference = profile_word("A", 12)
    _, old_states, _ = matched_path(reference, terminal, budget.BROAD, c, e)
    assert reference.endswith(V)
    pending = list(reversed(ROWS))
    records, frontier = [], {}
    while pending:
        prefix = pending.pop()
        word = prefix + V
        _, states, _ = matched_path(word, terminal, budget.BROAD, c, e)
        common, gain = compare(reference, old_states, word, states, terminal, c, e, 8)
        if gain.hi < 0:
            status = "excluded"
        elif len(prefix) == 9:
            status = "frontier"
            frontier[prefix] = (gain.hi, states)
        else:
            status = "split"
            pending.extend(row + prefix for row in reversed(ROWS))
        records.append({"prepend": prefix, "shared_suffix_length": common,
                        "log_gain_over_A_e105": pair(gain), "disposition": status})
    assert Counter(row["disposition"] for row in records) == {
        "excluded": 39, "split": 104, "frontier": 172,
    }
    leaves = {row["prepend"] for row in records if row["disposition"] != "split"}
    assert len(leaves) == 211
    for prefix in predecessors(9):
        assert sum(prefix[-n:] in leaves for n in range(1, 10)) == 1
    return records, frontier


def chart_ratio_score(word, c, e):
    ratio, state = I.make(Q(3, 4)), (ZERO,)*3
    for row in word:
        multiplier, state, *_ = row_data(row, ratio, state, c, e)
        ratio *= multiplier
    k, t, _ = state
    return ratio, (8 - 4*(ratio-1).sq()/(1+ratio.sq()))*(1-k)/(1+t).sq()


def rooted_ratio_screen(suffixes, c, e):
    padding = 1 + 2*(HIT_RADIUS + ANCHOR_RADIUS)
    necessary = I.make(ANCHOR/padding, ANCHOR*padding)
    depths = []
    for depth in range(50, 54):
        counts = {4: 0, 10: 0}
        nearest = None
        for word, tag in family(suffixes, depth):
            assert follow(word) == tag
            counts[tag] += 1
            ratio, _ = chart_ratio_score(word, c, e)
            pauli, _ = native_pauli(word, c)
            intersect(ratio, pauli)
            separation = max(necessary.lo-ratio.hi, ratio.lo-necessary.hi)
            assert Q(separation, GRID) > Q(".00389"), (word, tag, separation)
            if nearest is None or separation < nearest["separation_lower_e105"]:
                nearest = {"word": word, "tag": tag, "ratio_e105": pair(ratio),
                           "separation_lower_e105": separation}
        assert counts[10 if depth % 2 else 4] == 3**(depth-48)
        assert counts[4 if depth % 2 else 10] == 0
        depths.append({"depth": depth, "accepted_by_tag": counts, "nearest": nearest})
    return pair(necessary), depths


def main():
    if not __debug__:
        raise SystemExit("Run the replay with Python assertions enabled.")
    budget.configure_grid(GRID)
    a, b = BRACKET
    assert Q(46767, 250000) < a < b < Q(3743, 20000)
    c = I.make(1-b, 1-a)
    e = (1-c)/(1+c)
    # The earlier cutoff report derives these adjacent outward trial numerators.
    rlo, rhi = (Q(n, 10**80) for n in (TRIAL_RATIO_LOWER, TRIAL_RATIO_LOWER + 1))
    pad = 1 + Q("2e-21")
    terminal = I.make(rlo/pad, rhi*pad)
    assert Q(3, 4) < Q(terminal.lo, GRID) < Q(terminal.hi, GRID) < Q(4, 3)
    assert Q(terminal.lo, GRID)*(1 + 2*ANCHOR_RADIUS) < ANCHOR < Q(terminal.hi, GRID)
    assert budget.WINDOW[0] < ANCHOR < budget.WINDOW[1]
    assert len(V) == 40
    check_mirror(V)
    for tag, edges in enumerate(TRANSITIONS):
        for row, target in zip(ROWS, edges, strict=True):
            assert follow(row, tag) == target
            assert follow(row.translate(SWAP), MIRROR[tag]) == MIRROR[target]

    words = {name: profile_word(name, copies)
             for name, copies in (("A", 32), ("B", 95), ("C", 95))}
    states = {name: matched_path(word, terminal, budget.BROAD, c, e, passes=10)[1]
              for name, word in words.items()}
    gains = {}
    loss = Q(3, 8)*ANCHOR_RADIUS**2
    for old, new, shared, lower in (("A", "B", 43, "1.47e-53"), ("B", "C", 49, "6.2e-59")):
        common, gain = compare(words[old], states[old], words[new], states[new], terminal, c, e, 8)
        assert common == shared and Q(gain.lo, GRID)-loss > Q(lower)
        gains[new] = gain
    slopes = {name: anchor_slope(word, c, e) for name, word in words.items()}
    assert all(-Q(3, 10)*ANCHOR_RADIUS < Q(slope.lo, GRID) <= Q(slope.hi, GRID) < 0
               for slope in slopes.values())

    representative = PROFILES["C"][1]
    assert len(representative) == 51 and follow(representative) == 10
    ratio, score = native_pauli(representative, c)
    chart_ratio, chart_score = chart_ratio_score(representative, c, e)
    intersect(ratio, chart_ratio)
    intersect(score, chart_score)
    assert Q(".9055") < Q(ratio.lo, GRID) <= Q(ratio.hi, GRID) < Q(".9057")
    assert Q("7.8200") < Q(score.lo, GRID) <= Q(score.hi, GRID) < Q("7.8201") < T

    partition, frontier = predecessor_partition(terminal, c, e)
    ledger, survivors = [], {}
    for prefix, (old_upper, path) in frontier.items():
        upper = old_upper - gains["B"].lo - gains["C"].lo
        record = {"prepend": prefix, "rebased_upper_e105": upper}
        status = "excluded_by_rebasing"
        if upper > 0:
            word = prefix + V
            for cells in (1, 8, 32):
                common, gain = compare(words["C"], states["C"], word, path, terminal, c, e, cells)
                upper = min(upper, gain.hi)
                if upper <= 0:
                    break
            status = "excluded_by_direct_comparison" if upper <= 0 else "open"
            record.update(direct_cells=cells, direct_shared_suffix_length=common,
                          direct_log_gain_e105=pair(gain), final_upper_e105=upper)
            if status == "open":
                check_mirror(word)
                survivors[word] = upper
        ledger.append(dict(record, disposition=status))
    counts = Counter(row["disposition"] for row in ledger)
    assert counts == {"excluded_by_rebasing": 10, "excluded_by_direct_comparison": 159, "open": 3}
    assert set(survivors) == {p + V for p in ("213113132", "123113132", "223113132")}

    gain = Q(max(survivors.values()), GRID)
    radius_squared = Q(20, 3)*gain
    native_log_rate = Q(17, 200)*2/(2-a)**2
    gap = gain/native_log_rate
    assert 0 < gain < Q("3.211e-58")
    assert 0 < radius_squared < HIT_RADIUS**2
    assert 0 < gap < Q("6.208e-57")
    necessary_ratio, depths = rooted_ratio_screen(survivors, c, e)
    return {
        "grid_denominator": GRID,
        "closed_eta_bracket": list(map(str, BRACKET)),
        "localized_ratio_e105": pair(terminal),
        "profiles": {name: {"period": p, "ending": w, "loop_tag": tag, "root_access": r,
                            "mirror_root_access": m}
                     for name, (p, w, tag, r, m) in PROFILES.items()},
        "same_ratio_log_gains_e105": {"B/A": pair(gains["B"]), "C/B": pair(gains["C"])},
        "optimizer": {"anchor": str(ANCHOR), "log_radius_upper": str(ANCHOR_RADIUS),
                      "log_loss_upper": str(loss), "slope_e105": {k: pair(v) for k, v in slopes.items()}},
        "rooted_C_ending": {"word": representative, "tag": 10, "ratio_e105": pair(ratio),
                            "score_e105": pair(score)},
        "predecessor_partition": partition,
        "dispositions_per_orientation": dict(counts),
        "comparison_ledger": ledger,
        "tagged_pairs": [{"canonical": [word, 10], "mirror": [word.translate(SWAP), 4],
                          "signed_log_gain_upper_e105": upper} for word, upper in survivors.items()],
        "maximum_signed_log_gain_upper": str(gain),
        "log_ratio_radius_squared_upper": str(radius_squared),
        "native_log_rate_in_eta_lower": str(native_log_rate),
        "strength_gap_upper": str(gap),
        "necessary_native_ratio_e105": necessary_ratio,
        "rooted_ratio_exclusions": depths,
        "first_depth_left_by_this_replay": 54,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True, allow_nan=False))
