#!/usr/bin/env python3
"""Check three fair-vote first-stop guards against the landed #3282 controller.

Keep the landed controller outside the three guard events. At the indicated
paid count on each event, stop and use vote ticks zero with the same
independent fair grid coin. Couple the controllers on full paid histories.
A stopped law extends using legal nominal rows after its stop, and a
baseline law restricts to the history the new rule observes. The difference
in conditional error on a guard is the fixture label times the normalized
baseline first-stop vote divided by two. The exact fine-row recursion
prices that signed difference before a reach bound is applied.

On the same histories the three guards save at least 3, 3 and 1 payments,
respectively. Their uniform positive reach bounds give a uniform strictly
positive improvement in expected payments against #3282.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
import json
import os

OWNER = "flat-product-phase-r163-stopped-cap.py"
OWNER_SHA = "602a0a70d29c84a2f3a7909fa0f106a51b58b703e2212698c7b703102d676442"
UPPER_SHA = "277c53d74e9efaded788f280a5e9ce410c5214794366fd9ae57ef97bb2041b90"
# Digest of the ordered physical rows certified by the prior exact cap-five audit.
ACTION_SHA = "762aed41d394005af7abcb7e0e084a60f712afc1282e0cb0471ab86c92d2f22f"
NEUTRAL = ((0, 0),)
POSITIVE_HIT = ((3, 4), (4, 3))
NEGATIVE_HIT = ((3, 3), (4, 4))
REPORTS = tuple(product(range(5), repeat=2))
GUARDS = {
    # Zero-score checkpoint, number of neutral reports, successive hit groups.
    275: (266, 8, (POSITIVE_HIT,)),
    276: (266, 8, (NEGATIVE_HIT, POSITIVE_HIT)),
    277: (268, 8, (POSITIVE_HIT,)),
}
LEAVES = {
    275: [(278, 0, 4913), (279, -1, 41920), (279, 0, 183960), (279, 1, 41920)],
    276: [(279, -1, 3098), (279, 0, 9429), (279, 1, 3098)],
    277: [(278, 0, 17), (279, -1, 16), (279, 0, 168), (279, 1, 16)],
}

QUERY_MAIN = r"""
int main() {
    const Geometry g({5,5,5,5,5,5});
    const Planner model(g.cap,50000,50000);
    auto actions = plan(g,model);
    const auto fixtures = fixed_fixtures(g,model);
    std::vector<int64_t> initial(g.dense);
    const auto state = orient(g,model,initial);
    certify(g,actions,state,std::move(initial),ANCHOR,fixtures);
    for (int h=1; h<=H; ++h) {
        for (int i=0; i<g.dense; ++i) {
            Score score{};
            int norm=0;
            for (int e=0; e<6; ++e) {
                score[e] = (i/g.stride[e])%11 - 5;
                norm += std::abs(score[e]);
            }
            if (h+norm>H) continue;
            const auto [slot,swap] = g.key(score);
            const auto action = actions[h][slot];
            std::cout << "action " << h;
            for (const auto s:score) std::cout << ' ' << s;
            std::cout << ' ' << (swap ? perm[action] : action) << '\n';
        }
    }
}
"""


def local_actions(source, scratch):
    # Each dependency keeps |score|_1 + h <= 5 under score steps, sign
    # reflections and the pair swap. At h > 0 all axes remain live in
    # both geometries, and the comparison of the x/y pairs is lexicographic.
    body, boundary, _ = source.partition(b"\nint main() {")
    horizon = b"constexpr int H = 279;"
    assert boundary and body.count(horizon) == 1
    program = body.replace(horizon, b"constexpr int H = 5;") + QUERY_MAIN.encode()
    compiler = check_output(["g++", "-dumpfullversion"], text=True).strip()
    with TemporaryDirectory(dir=scratch) as work:
        binary = str(Path(work) / "query")
        for contraction in ("fast", "off"):
            run(["g++", "-O3", "-march=x86-64-v3", f"-ffp-contract={contraction}",
                 "-std=c++17", "-fopenmp", "-Wall", "-Wextra", "-Werror",
                 "-x", "c++", "-", "-lcrypto", "-o", binary], input=program, check=True)
            stdout = check_output([binary], env={**os.environ, "OMP_NUM_THREADS": "1"})
            rows = b"".join(line for line in stdout.splitlines(keepends=True)
                            if line.startswith(b"action "))
            assert sha256(rows).hexdigest() == ACTION_SHA, (compiler, contraction)
    actions = {}
    for line in rows.splitlines():
        remaining, *score, action = map(int, line.split()[1:])
        assert 1 <= remaining <= 5 - sum(map(abs, score)) and 0 <= action < 6
        actions[remaining, tuple(score)] = action
    assert len(actions) == 1765
    return actions, compiler


def replay(phase, model, actions, radius):
    settings, root, grid, horizon = (phase[name] for name in
                                    ("SETTINGS", "ROOT", "VOTE_GRID", "HORIZON"))
    update, vote, can_stop = (phase[name] for name in
                              ("observed_update", "terminal_vote", "can_stop"))
    bases = tuple(map(model["pvm_basis"], range(5)))
    denominator, minimum, plus, minus = (model[name] for name in
                                          ("BORN_DEN", "RAW_MIN", "PLUS", "MINUS"))
    neutral = Q(5, denominator)
    assert (denominator, minimum, plus, minus) == (125, 3, 14, 6)
    assert horizon == 279 and settings == model["ACTION_SETTINGS"]
    assert all(update(root, setting, NEUTRAL[0], bases) == root for setting in settings)
    assert all(not can_stop(h, root) for h in range(3, horizon + 1))

    @cache
    def stop(remaining, score):
        return remaining == 0 or can_stop(remaining, score)

    @cache
    def row(remaining, score):
        setting = settings[actions[remaining, score]]
        # The authenticated Born weights below use the raw, all-axes-live row.
        assert all(abs(s) < cap for s, cap in zip(score, phase["CAPS"]))
        return tuple(update(score, setting, report, bases) for report in REPORTS)

    def advance(remaining, score, reports):
        assert not stop(remaining, score)
        children = row(remaining, score)
        child, = {children[REPORTS.index(report)] for report in reports}
        return child

    @cache
    def leaf_counts(remaining, score):
        if stop(remaining, score):
            ticks = vote(score)
            assert ticks in (-grid, 0, grid)
            return Counter({(horizon - remaining, ticks // grid): 1})
        counts = Counter()
        for child in row(remaining, score):
            counts.update(leaf_counts(remaining - 1, child))
        return counts

    # Lift the guard words to their common starting time, immediately after 274.
    prefix_time = 274
    prefixes, targets, counts, reaches = {}, {}, {}, {}
    for paid, (checkpoint, neutrals, hits) in GUARDS.items():
        last_neutral = checkpoint + neutrals
        assert paid == last_neutral + len(hits)
        word = (NEUTRAL,) * (last_neutral - prefix_time) + hits
        remaining, score = horizon - prefix_time, root
        for reports in word:
            score = advance(remaining, score, reports)
            remaining -= 1
        assert not stop(remaining, score) and vote(score) == 0
        counts[paid] = leaf_counts(remaining, score)
        assert [(p, v, n) for (p, v), n in sorted(counts[paid].items())] == LEAVES[paid]
        assert sum(n * 25**(horizon - p) for (p, _), n in counts[paid].items()) == 25**remaining
        prefixes[paid], targets[paid] = word, (remaining, score)
        reaches[paid] = (neutral - radius)**last_neutral * (Q(minus, denominator) - radius)**len(hits)
        assert reaches[paid] > 0
    assert sum(len(word[0]) for word in prefixes.values()) == len(
        {report for word in prefixes.values() for report in word[0]}
    )

    a = targets[275][1]
    b_minus = advance(5, root, NEGATIVE_HIT)
    assert (a, b_minus, targets[276][1], targets[277][1]) == (
        (0, 0, 0, 0, 0, 1), (0, 0, 0, 0, 0, -1),
        (1, 0, 0, 0, 0, -1), (0, 0, 0, 0, 0, 1),
    )
    assert actions[5, root] == actions[3, root] == 5 and actions[4, b_minus] == 0
    assert all(actions[h, a] == 0 for h in (4, 3, 2))
    assert all(row(h, a).count(a) == 17 for h in (4, 3, 2))
    assert not stop(2, a) and stop(1, a)
    # All 17^3 triples of stay cells at A end at 278 and exhaust its 278 leaves.
    assert counts[275][278, 0] == 17**3
    # At C, the 17 first-row stays exhaust the early leaves. The 8 hits
    # continue to 279, and each such branch has positive conditional mass.
    assert sum(stop(1, child) for child in row(2, a)) == row(2, a).count(a) == 17
    for child in set(row(2, a)) - {a}:
        assert not stop(1, child)
        assert actions[1, child] == (2 if child[0] else 1)

    def fine_row_upper(remaining, score, payoffs, marks):
        probabilities = tuple(
            Q(5 + 2 * sum(mark * (t - s) for mark, s, t in zip(marks, score, child)),
              denominator)
            for child in row(remaining, score)
        )
        assert sum(probabilities) == 1
        assert all(radius < p < 1 - radius for p in probabilities)
        # Under half-L1 TV, move radius from a minimizing cell to a maximizing
        # cell. This attains the support bound on each nonconstant payoff row.
        return sum(p * v for p, v in zip(probabilities, payoffs)) + radius * (
            max(payoffs) - min(payoffs)
        )

    conditional, termwise, shared = {}, {}, {}
    n = neutral + radius
    for x, y, c, z in product((-1, 1), repeat=4):
        marks, label = (x, y, x*c, y*c, c, z), x*y*c*z

        @cache
        def tail(remaining, score):
            if stop(remaining, score):
                return Q(label * vote(score), 2 * grid)
            values = [tail(remaining - 1, child) for child in row(remaining, score)]
            return fine_row_upper(remaining, score, values, marks)

        def joint(remaining, score, words):
            if not words:
                return Q(0)
            if not words[0]:
                assert words == ((),)
                return tail(remaining, score)
            assert not stop(remaining, score)
            values = [
                joint(remaining - 1, child, tuple(word[1:] for word in words if cell in word[0]))
                for cell, child in zip(REPORTS, row(remaining, score))
            ]
            return fine_row_upper(remaining, score, values, marks)

        def hit_upper(sign):
            return Q(10 + 4*sign, denominator) + radius

        da, db, dc = (tail(*targets[paid]) for paid in GUARDS)
        positive_c = Q(16073880547, 3906250000000)
        assert dc == z*Q(64, 15625) + radius*Q(48, 125)
        assert z < 0 or da > positive_c
        assert x*z > 0 or db > positive_c
        key = z, x
        assert conditional.setdefault(key, (da, db, dc)) == (da, db, dc)
        charge = n**8 * (hit_upper(z) * (max(0, da) + max(0, dc))
                         + hit_upper(-z) * hit_upper(x) * max(0, db))
        assert termwise.setdefault(key, charge) == charge
        c_only = max(0, joint(5, root, (prefixes[277],)))
        all_eligible = joint(5, root, tuple(prefixes.values()))
        # Given zero at 268, earlier A/B eligibility requires the particular
        # neutral reports at 267 and 268. Its unconditional mass is <= n^2.
        # Both cohorts must then see six neutrals from 269 to 274.
        charge = n**6 * (c_only + n**2 * max(0, all_eligible - c_only))
        assert shared.setdefault(key, charge) == charge
        tail.cache_clear()

    return counts, reaches, conditional, termwise, shared


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--dependency", type=Path, default=Path(__file__).resolve().parent,
                        help="directory containing the landed #3282 replay and its supports")
    path = parser.parse_args().dependency.resolve() / OWNER
    data = path.read_bytes()
    if sha256(data).hexdigest() != OWNER_SHA:
        raise SystemExit(f"SHA-256 mismatch for {path}")
    phase = {"__file__": str(path), "__name__": "<authenticated-r163>"}
    exec(compile(data, str(path), "exec"), phase)
    base = phase["load_base"]()
    anchor, born, nominal_278, nominal_279 = phase["authenticate_base"](base)
    probe, = (probe for probe in phase["PROBES"] if probe[0] == phase["TARGET_PPM"])
    target = phase["check_probe"](probe, base, anchor[-1], nominal_279)
    assert target["passes"] and target["exact_upper_sha256"] == UPPER_SHA
    radius = Q(target["radius"])
    scale = target["scale"]
    baseline_upper = Q(target["risk_upper_enclosure"][1], scale)
    assert radius == Q(24626849, 500000000000) and nominal_278 > Q(1, 20)

    model_name = base["PREFIX"] + "r128-split-residual.py"
    model_path = path.with_name(model_name)
    model = base["checked_module"](
        model_path, base["checked"](model_path, base["SUPPORTS"][model_name])
    )
    source = base["checked"](base["SOURCE"], base["SOURCE_SHA"])
    actions, compiler = local_actions(source, Path(__file__).resolve().parent)
    counts, reaches, conditional, termwise, shared = replay(phase, model, actions, radius)

    enclose = phase["enclosure"]
    assert max(termwise, key=termwise.get) == max(shared, key=shared.get) == (1, -1)
    assert enclose(max(termwise.values())) == [173335345, 173335346]
    assert enclose(max(shared.values())) == [173322453, 173322454]
    assert max(shared.values()) < max(termwise.values())
    total_upper = baseline_upper + Q(enclose(max(shared.values()))[1], scale)
    slack = Q(1, 20) - total_upper
    assert slack == Q(4420899, scale) > 0

    savings = {paid: sorted({baseline - paid for baseline, _ in counts[paid]})
               for paid in GUARDS}
    assert savings == {275: [3, 4], 276: [3], 277: [1, 2]}
    assert sum(savings[paid][0] * reaches[paid] for paid in GUARDS) > 0

    print(json.dumps({
        "radius": str(radius),
        "policy_sha256": base["POLICY_SHA"],
        "endpoint_certificate_sha256": target["exact_upper_sha256"],
        "selector": {"compiler": compiler, "physical_queries": len(actions), "sha256": ACTION_SHA},
        "born_rows_fine_cells_projections": born,
        "nominal_278_lower": str(nominal_278),
        "minimum_hard_cap": 279,
        "guard_rows": [
            {"stop_paid": paid, "zero_score_after": GUARDS[paid][0],
             "neutral_reports": GUARDS[paid][1], "hit_groups": GUARDS[paid][2],
             "baseline_first_stop_vote_multiplicities": LEAVES[paid],
             "baseline_payments_saved": savings[paid],
             "positive_reach_lower": (
                 f"(1/25-r)^{GUARDS[paid][0] + GUARDS[paid][1]}*(6/125-r)^{len(GUARDS[paid][2])}"
             )}
            for paid in reaches
        ],
        "fixture_rows_z_x_conditional_275_276_277_termwise_and_shared": [
            [z, x, list(map(str, values)), enclose(termwise[z, x]), enclose(shared[z, x])]
            for (z, x), values in sorted(conditional.items())
        ],
        "uniform_expected_savings_lower": "3*reach_275 + 3*reach_276 + reach_277",
        "enclosure_scale": scale,
        "baseline_risk_upper_numerator": str(int(baseline_upper * scale)),
        "triple_risk_upper_numerator": str(int(total_upper * scale)),
        "risk_slack_lower_numerator": int(slack * scale),
    }, indent=2))


if __name__ == "__main__":
    main()
