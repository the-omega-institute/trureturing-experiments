"""Exact support on a reachable time-271 source cylinder of the R127 policy."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from runpy import run_path

TEMPLATE_HASH = "944b6774a4611cd11e0579283b6e14ac6d1e5c205bb39b660d2cb2755556cf23"
CAPTURE = "phase-r127-policy-captures/54132256.txt"
CAPTURE_HASH = "c752a48f6a7e066d99b29ad1cc270c3e4ecc33c45816b25617621045f0bc6569"
OLD_PREFIX = (2,) * 117 + (1,) * 81 + (2,) * 75
PREFIX = OLD_PREFIX[:270] + (1,)
TAIL = (1, 1, 1, 1, 2)
VARIED = (272, 273, 274)
UPPER = F(1114027793260366689113, 209715200000000000000)
LOWER = -F(672, 125)


def support(model, rows, start):
    """Extremize the cubic coefficients with a single last row at each score."""
    scale = (125 * (model["TARGET"] + model["ANCHOR"])).denominator
    cubic = int(125 * scale * (model["TARGET"] + model["ANCHOR"]))
    grid = model["G"]
    denominator = 125 * scale * 2 * grid
    options = {}
    last_rows = {}
    for key, (children, probs, _) in rows.items():
        units = tuple(int(125 * x) for x in probs)
        assert tuple(F(x, 125) for x in units) == probs
        choices = tuple((pair, model["signed_row"](len(probs), pair))
                        for pair in model["transfers"](len(probs)))
        options[key] = children, units, choices
        if key[0] == VARIED[-1]:
            losses = tuple(grid - model["vote"](s) for s in children)
            nominal = sum(x * y for x, y in zip(units, losses))
            deltas = [(sum(x * y for x, y in zip(vec, losses)), pair)
                      for pair, vec in choices]
            last_rows[key[1]] = (nominal, min(deltas, key=lambda d: d[0]),
                                 max(deltas, key=lambda d: d[0]))
    children, first_probs, first_choices = options[272, start]
    second_rows = [options[273, score] for score in children]
    second_choices = [row[2] for row in second_rows]
    last_scores = sorted(last_rows)
    last_index = {score: i for i, score in enumerate(last_scores)}
    second_indices = [tuple(last_index[s] for s in row[0]) for row in second_rows]
    count = 0
    low = high = None
    low_table = high_table = None
    for first_pair, first_delta in first_choices:
        for selected in product(*second_choices):
            count += 1
            incoming = [[0, 0, 0] for _ in last_scores]
            for i, ((_, second_probs, _), indices, (_, second_delta)) in enumerate(
                    zip(second_rows, second_indices, selected)):
                for j, k in enumerate(indices):
                    qd, dq, dd = incoming[k]
                    incoming[k] = [
                        qd + first_probs[i] * second_delta[j],
                        dq + first_delta[i] * second_probs[j],
                        dd + first_delta[i] * second_delta[j],
                    ]
            lower = upper = 0
            lower_last, upper_last = [], []
            for score, (qd, dq, dd) in zip(last_scores, incoming):
                nominal, lo, hi = last_rows[score]
                nominal_term = scale * dd * nominal
                delta_weight = scale * (qd + dq) + cubic * dd
                if delta_weight < 0:
                    lo, hi = hi, lo
                lower += nominal_term + delta_weight * lo[0]
                upper += nominal_term + delta_weight * hi[0]
                lower_last.append(lo[1])
                upper_last.append(hi[1])
            if low is None or high is None or lower < low or upper > high:
                common = {(272, start): first_pair}
                common.update({(273, s): pair for s, (pair, _) in zip(children, selected)})
                if low is None or lower < low:
                    low = lower
                    low_table = common | {(274, s): pair for s, pair in zip(last_scores, lower_last)}
                if high is None or upper > high:
                    high = upper
                    high_table = common | {(274, s): pair for s, pair in zip(last_scores, upper_last)}
    counts = [len(first_choices)] + [len(x) for x in second_choices]
    assert counts == [21, 21, 7, 7, 7, 7]
    assert count == prod(counts) == 1058841
    assert F(low, denominator) == LOWER and F(high, denominator) == UPPER
    return low_table, high_table, counts, count


def main():
    if not __debug__:
        raise SystemExit("Run this replay with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path(__file__).resolve().parent,
                        help="directory containing the four pinned inputs")
    parser.add_argument("--template", type=Path)
    args = parser.parse_args()
    template = args.template or args.source_dir / "flat-product-phase-r146-reachable-dual.py"
    code = template.read_bytes()
    if sha256(code).hexdigest() != TEMPLATE_HASH:
        raise SystemExit(f"Pinned source mismatch for {template.name}")
    # R127 switches on h <= 64. Evaluate its existing recurrence through h=9.
    guard = b"assert 1 <= h <= 6"
    assert code.count(guard) == 1
    model = {"__name__": "phase_r146_template"}
    exec(compile(code.replace(guard, b"assert 1 <= h <= 9"), str(template), "exec"), model)
    for name, digest in (model["PINNED_SOURCES"] | {CAPTURE: CAPTURE_HASH}).items():
        if sha256((args.source_dir / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Pinned source mismatch for {name}")
    physical = run_path(str(args.source_dir / "flat-product-phase-product-converse.py"))
    zero = model["ZERO"]
    start = zero[:-1] + (1,)
    tilts = model["TILTS"]
    _, anchor, target = tilts
    assert 0 < anchor < target < model["M"]
    assert OLD_PREFIX == model["PREFIX"] and OLD_PREFIX[270:] == (2, 2, 2)
    assert len(PREFIX) == 271 and PREFIX[116:127].count(2) == 1
    assert TAIL[-3:] == model["TAIL"]
    words = model["WORDS"]

    def physical_row(shot, score):
        action = model["action_at"](280 - shot, score)
        return model["nominal_row"](physical, score, action)

    def stay_pair(row, letter):
        return None if len(row[0]) == 1 else ((0, 1) if letter == 1 else (1, 0))

    # The same prescription works for every action on the common 270-shot prefix.
    assert min(model["audit_stay"](model["nominal_row"](physical, zero, action),
                                   zero, letter)
               for action, letter in product(range(6), (1, 2))) == F(1, 25)
    split_row = physical_row(271, zero)
    assert model["action_at"](9, zero) == 5
    assert split_row[0] == (zero, start, zero[:-1] + (-1,))
    assert split_row[1] == (F(105, 125), F(14, 125), F(6, 125))
    split_pair = (1, 0)
    model["audit_row"](split_row, split_pair)
    split_kernels = model["kernels"](split_row[1], split_pair)
    assert split_kernels[0][1] == split_kernels[1][0] == 1
    child, mass = split_row[2][3 * 5 + 4]
    assert child == start and mass == F(7, 125)
    assert mass / split_row[1][1] == F(1, 2)

    varied = {}
    shared_table = {(271, zero): split_pair}
    new_layers = [{start}]
    physical_rows = {(271, zero): split_row}
    for shot in range(272, 280):
        following = set()
        for score in sorted(new_layers[-1]):
            row = physical_row(shot, score)
            physical_rows[shot, score] = row
            if shot in VARIED:
                varied[shot, score] = row
                for pair in model["transfers"](len(row[0])):
                    model["audit_row"](row, pair)
                following.update(row[0])
            else:
                letter = TAIL[shot - 275]
                model["audit_stay"](row, score, letter)
                shared_table[shot, score] = stay_pair(row, letter)
                following.add(score)
        new_layers.append(following)
    assert [len(layer) for layer in new_layers] == [1, 5, 13, 41, 41, 41, 41, 41, 41]
    assert {s[5] for scores in new_layers for s in scores} == {1}
    assert {model["vote"](s) for s in new_layers[-1]} == {-model["G"], 0, model["G"]}

    # Complete one common table on both branches. The earlier proof's varied
    # rows and its score-zero prefix are disjoint from our three free layers.
    for shot in (272, 273):
        assert (shot, zero) not in varied
        row = physical_row(shot, zero)
        physical_rows[shot, zero] = row
        model["audit_stay"](row, zero, 2)
        shared_table[shot, zero] = stay_pair(row, 2)
    old_rows, old_counts = model["branch_rows"](physical)
    assert varied.keys().isdisjoint(old_rows)
    for shot, score in old_rows:
        row = physical_row(shot, score)
        physical_rows[shot, score] = row
        model["audit_row"](row, shared_table.setdefault((shot, score), None))
    old_final_scores = {s for (shot, _), (children, _) in old_rows.items()
                        if shot == 276 for s in children}
    for shot, letter in enumerate(TAIL[-3:], 277):
        for score in sorted(old_final_scores):
            row = physical_row(shot, score)
            physical_rows[shot, score] = row
            pair = stay_pair(row, letter)
            assert shared_table.setdefault((shot, score), pair) == pair
            model["audit_stay"](row, score, letter)
    assert varied.keys().isdisjoint(shared_table)
    assert physical_rows.keys() == varied.keys() | shared_table.keys()
    old_losses = model["table_losses"](old_rows, shared_table)
    coeff = model["contrast_coefficients"]()
    old_value = model["pairing"](coeff, old_losses)
    assert old_value <= F(108, 125)
    b = (18, -6, 113)
    old_facet = sum(-b[i] * b[j] * model["D"][k] * old_losses[i, j, k]
                    for i, j, k in words)
    assert old_facet >= -1664

    def loss_vector(table, first_shot, first_score, tail):
        result = {}
        for word in words:
            distribution = {first_score: F(1)}
            letters = tuple(i + 1 for i in word) + tail
            assert first_shot + len(letters) == 280
            for shot, letter in enumerate(letters, first_shot):
                following = defaultdict(F)
                for score, weight in distribution.items():
                    row = physical_rows[shot, score]
                    law = model["kernels"](row[1], table[shot, score])[letter - 1]
                    for child, mass in zip(row[0], law):
                        if mass:
                            following[child] += weight * mass
                assert sum(following.values()) == 1 and min(following.values()) > 0
                distribution = following
            grid = model["G"]
            result[word] = sum(weight * F(grid - model["vote"](s), 2 * grid)
                               for s, weight in distribution.items())
        return result

    low_table, high_table, choices, count = support(model, varied, start)
    neutral = shared_table | dict.fromkeys(varied)
    assert loss_vector(neutral, 274, zero, TAIL[-3:]) == old_losses
    baseline_set = set(loss_vector(neutral, 272, start, TAIL).values())
    assert baseline_set == {F(382561, 781250)}
    baseline, = baseline_set
    mass = {t: model["source_mass"](PREFIX + TAIL, t) for t in tilts}
    for t in tilts:
        q1, q2, _ = model["source_law"](t)
        assert mass[t] == q1**86 * q2**190
        assert 0 < mass[t] < F(1, 20)**276
        atoms = {word: model["source_mass"](PREFIX + tuple(i + 1 for i in word) + TAIL, t)
                 for word in words}
        assert sum(atoms.values()) == mass[t]
        assert all(atoms[word] == mass[t] * model["word_mass"](word, t) for word in words)
    lam = mass[target] / mass[anchor] * target / anchor
    mu = mass[target] / mass[0] * (target / anchor - 1)
    scale = mass[target] * target * (target - anchor)
    for word in words:
        weighted_coefficient = (
            mass[target] * model["word_mass"](word, target)
            - lam * mass[anchor] * model["word_mass"](word, anchor)
            + mu * mass[0] * model["word_mass"](word, 0)
        )
        assert weighted_coefficient == scale * coeff[word]

    def weighted_contrast(losses):
        contributions = {t: mass[t] * model["conditional_loss"](losses, t) for t in tilts}
        return contributions[target] - lam * contributions[anchor] + mu * contributions[0]

    endpoint_data = {}
    for name, free_table, bound in (("lower", low_table, LOWER), ("upper", high_table, UPPER)):
        table = shared_table | free_table
        losses = loss_vector(table, 272, start, TAIL)
        assert all(0 <= x <= 1 for x in losses.values())
        assert loss_vector(table, 274, zero, TAIL[-3:]) == old_losses
        assert model["conditional_loss"](losses, 0) == baseline
        assert model["pairing"](coeff, losses) == bound
        assert weighted_contrast(losses) == scale * bound
        endpoint_data[name] = {
            "bound": str(bound), "varied_table": model["table_data"](free_table),
            "all_27_losses": {model["word_label"](w): str(x) for w, x in losses.items()},
            "conditional_moments": {str(t): str(model["conditional_loss"](losses, t)) for t in tilts},
        }

    # A separating rational point of the loss-vector relaxation, spliced into
    # the common physical neutral completion only on the new source words.
    witness = {word: F(coefficient > 0) for word, coefficient in coeff.items()}
    raw0 = model["conditional_loss"](witness, 0)
    rawa = model["conditional_loss"](witness, anchor)
    m, s = model["M"], model["S"]
    difference = (raw0 - rawa) / (3 * s*s * anchor)
    x = (1 + difference) / 2
    y = (1 - difference) / 2
    z = (baseline - raw0 - 3 * m * s*s) / s**3
    for word, coefficient in coeff.items():
        if coefficient == 0:
            assert word.count(2) >= 2
            witness[word] = x if 0 in word else y if 1 in word else z
    assert all(0 <= loss <= 1 for loss in witness.values())
    assert model["conditional_loss"](witness, 0) == model["conditional_loss"](witness, anchor) == baseline
    assert model["pairing"](coeff, witness) == F(714, 125)
    gap = F(714, 125) - UPPER
    assert gap > 0
    assert weighted_contrast(witness) == scale * F(714, 125)

    print(json.dumps({
        "prefix": "2^117 1^81 2^72 1",
        "tail": "11112",
        "varied_shots": VARIED,
        "fixture": model["FIXTURE"],
        "conditional_fine_prefix_lower": "25^-270 / 2",
        "initial_nonzero_score": start,
        "new_score_layer_counts": [len(layer) for layer in new_layers],
        "old_score_layer_counts": old_counts,
        "source_event_mass": "(6/125+t)^86*(6/125-t)^190",
        "option_counts_first_two_shots": choices,
        "enumerated_tables_first_two_shots": count,
        "all_varied_rows": [
            {"shot": shot, "score": score,
             "action": model["action_at"](280 - shot, score),
             "children": row[0], "nominal": list(map(str, row[1]))}
            for (shot, score), row in sorted(varied.items())
        ],
        "shared_rows_271_onward": model["table_data"](shared_table),
        "other_rows": "Use the prefix stay rule on zero at shots 1-270. Use zero transfers at unspecified time-score keys.",
        "current_and_previous_free_rows_disjoint": True,
        "old_time273_loss_vector": {model["word_label"](w): str(x) for w, x in old_losses.items()},
        "old_time273_divided_difference": str(old_value),
        "old_time273_R144_facet": str(old_facet),
        "conditional_nominal": str(baseline),
        "tilts": list(map(str, tilts)),
        "coefficients": {model["word_label"](w): str(x) for w, x in coeff.items()},
        "endpoint_data": endpoint_data,
        "weighted_contrast": {
            "anchor_a": str(anchor),
            "target_r": str(target),
            "w(t)": "(6/125+t)^86*(6/125-t)^190",
            "lambda": "w(r)/w(a)*(r/a)",
            "mu": "w(r)/w(0)*(r/a-1)",
            "contrast": "J(r)-lambda*J(a)+mu*J(0)",
            "positive_scale": "w(r)*r*(r-a)",
            "lower": f"w(r)*r*(r-a)*({LOWER})",
            "upper": f"w(r)*r*(r-a)*({UPPER})",
            "relaxation_witness": "w(r)*r*(r-a)*(714/125)",
            "relaxation_excess": f"w(r)*r*(r-a)*({gap})",
        },
        "minimax_question": {
            "status": "open",
            "question": "Can a 279-shot full-history controller guarantee worst-fixture "
                        "error at most 1/20 at raw conditional joint TV 52 ppm?",
            "replay_scope": "Fixed R127 policy and specified common decoder tables on two source cylinders.",
        },
        "witness": {
            "losses": {model["word_label"](w): str(x) for w, x in witness.items()},
            "matched_nominal_and_anchor_conditional_losses": str(baseline),
            "contrast": "714/125",
            "conditional_excess": str(gap),
            "permutations_of_133_233_and_333": list(map(str, (x, y, z))),
        },
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
