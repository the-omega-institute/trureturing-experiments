"""Replay a shared shot-276 cut for the registered 279-shot R127 policy."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

TEMPLATE = "flat-product-phase-r146-reachable-dual.py"
TEMPLATE_HASH = "944b6774a4611cd11e0579283b6e14ac6d1e5c205bb39b660d2cb2755556cf23"
TIME271 = "flat-product-phase-r149-time271-cut.py"
TIME271_HASH = "876bf190194dc449c5f877e4eb82c04744e15986cd44f52b2d1043515f165f8f"
CAPTURE = "phase-r127-policy-captures/54132256.txt"
CAPTURE_HASH = "c752a48f6a7e066d99b29ad1cc270c3e4ecc33c45816b25617621045f0bc6569"
BETA = F(661042961260366689113, 209715200000000000000)


def pinned_bytes(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise SystemExit(f"Pinned source mismatch for {path.name}")
    return data


def supports(model, rows, shots, start, payoff, shared=None):
    """Return exact upper supports with a common final row at each score."""
    scale = (125 * (model["ANCHOR"] + model["TARGET"])).denominator
    cubic = int(125 * scale * (model["ANCHOR"] + model["TARGET"]))

    def prepare(key):
        children, probs, _ = rows[key]
        units = tuple(int(125 * prob) for prob in probs)
        assert tuple(F(unit, 125) for unit in units) == probs
        choices = [(pair, model["signed_row"](len(probs), pair))
                   for pair in model["transfers"](len(probs))]
        return children, units, choices

    last_rows = {}
    shared_choices = (None,)
    for key in sorted(rows):
        if key[0] != shots[2]:
            continue
        children, units, choices = prepare(key)
        losses = [int(2 * payoff(child)) for child in children]
        assert [F(loss, 2) for loss in losses] == [payoff(child) for child in children]
        if not any(losses):
            continue
        nominal = sum(prob * loss for prob, loss in zip(units, losses))
        deltas = [(pair, sum(d * loss for d, loss in zip(direction, losses)))
                  for pair, direction in choices]
        last_rows[key[1]] = (nominal, deltas)
        if key == shared:
            shared_choices = tuple(pair for pair, _ in deltas)
    first_children, first_units, first_choices = prepare((shots[0], start))
    parents = []
    for i, parent in enumerate(first_children):
        children, units, choices = prepare((shots[1], parent))
        edges = [(j, child) for j, child in enumerate(children) if child in last_rows]
        if edges:
            parents.append((i, parent, units, choices, edges))

    count = 0
    maxima = {}
    for first_pair, first_direction in first_choices:
        for middle_choices in product(*(parent[3] for parent in parents)):
            count += 1
            incoming = {score: [0, 0, 0] for score in last_rows}
            common = {(shots[0], start): first_pair}
            for (i, parent, units, _, edges), (pair, direction) in zip(parents, middle_choices):
                common[shots[1], parent] = pair
                for j, child in edges:
                    totals = incoming[child]
                    totals[0] += first_units[i] * direction[j]
                    totals[1] += first_direction[i] * units[j]
                    totals[2] += first_direction[i] * direction[j]
            rest = 0
            conditioned = {None: 0}
            for score, (qd, dq, dd) in incoming.items():
                key = shots[2], score
                nominal, deltas = last_rows[score]
                mass = scale * dd * nominal
                direction = scale * (qd + dq) + cubic * dd
                values = {pair: mass + direction * delta for pair, delta in deltas}
                if key == shared:
                    conditioned = values
                else:
                    best = max(values, key=values.get)
                    rest += values[best]
                    common[key] = best
            for pair in shared_choices:
                total = rest + conditioned[pair]
                if pair not in maxima or total > maxima[pair][0]:
                    table = common.copy()
                    if shared:
                        table[shared] = pair
                    maxima[pair] = total, table
    return {pair: (F(total, 250 * scale), table)
            for pair, (total, table) in maxima.items()}, count


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--template", type=Path)
    args = parser.parse_args()
    template = args.template or args.source_dir / TEMPLATE
    code = pinned_bytes(template, TEMPLATE_HASH)
    # The registered late selector applies here through h=9. The landed
    # predecessor uses it through h=6 and remains byte-identical on disk.
    guard = b"assert 1 <= h <= 6"
    assert code.count(guard) == 1
    model = {"__name__": "phase_reachable_dual"}
    exec(compile(code.replace(guard, b"assert 1 <= h <= 9"), str(template), "exec"), model)
    pins = model["PINNED_SOURCES"] | {CAPTURE: CAPTURE_HASH, TIME271: TIME271_HASH}
    for path, digest in pins.items():
        pinned_bytes(args.source_dir / path, digest)
    earlier_source = run_path(str(args.source_dir / TIME271))
    assert earlier_source["TEMPLATE_HASH"] == TEMPLATE_HASH
    assert (earlier_source["CAPTURE"], earlier_source["CAPTURE_HASH"]) == (CAPTURE, CAPTURE_HASH)
    physical = run_path(str(args.source_dir / "flat-product-phase-product-converse.py"))
    zero = model["ZERO"]
    z = zero[:-1] + (1,)
    shared_score = (1, 0, 0, 0, 0, 1)
    shared = (276, shared_score)

    @lru_cache(None)
    def row(shot, score):
        return model["nominal_row"](physical, score, model["action_at"](280-shot, score))

    def stay_pair(shot, score, letter):
        physical_row = row(shot, score)
        model["audit_stay"](physical_row, score, letter)
        if len(physical_row[0]) == 1:
            return None
        return (0, 1) if letter == 1 else (1, 0)

    prefix = model["PREFIX"]
    new_prefix = earlier_source["PREFIX"]
    old_tail = model["TAIL"]
    new_tail = earlier_source["TAIL"]
    assert prefix == (2,) * 117 + (1,) * 81 + (2,) * 75
    assert prefix == earlier_source["OLD_PREFIX"]
    assert new_prefix == prefix[:270] + (1,) and prefix[270:] == (2, 2, 2)
    assert old_tail == (1, 1, 2)
    assert new_tail == (1, 1) + old_tail
    assert new_prefix[116:127].count(2) == prefix[116:127].count(2) == 1
    assert min(model["audit_stay"](model["nominal_row"](physical, zero, a), zero, letter)
               for a, letter in product(range(6), (1, 2))) == F(1, 25)
    assert model["action_at"](9, zero) == 5
    split = row(271, zero)
    assert split[0] == (zero, z, zero[:-1] + (-1,))
    assert split[1] == (F(105, 125), F(14, 125), F(6, 125))
    assert split[2][19] == (z, F(7, 125))
    common = {(271, zero): (1, 0)}
    for shot in (272, 273):
        common[shot, zero] = stay_pair(shot, zero, 2)
    common[275, shared_score] = stay_pair(275, shared_score, 1)
    assert model["kernels"](split[1], common[271, zero])[0][1] == 1
    assert model["kernels"](split[1], common[271, zero])[1][0] == 1
    assert split[2][0] == (zero, F(1, 25))

    def varied_rows(start, shots):
        layer = {start}
        rows = {}
        counts = [len(layer)]
        for shot in shots:
            for score in sorted(layer):
                rows[shot, score] = row(shot, score)
                for pair in model["transfers"](len(rows[shot, score][0])):
                    model["audit_row"](rows[shot, score], pair)
            layer = {child for (t, _), (children, _, _) in rows.items()
                     if t == shot for child in children}
            counts.append(len(layer))
        return rows, layer, counts

    old_shots, new_shots = model["VARIED"], earlier_source["VARIED"]
    assert old_shots == (274, 275, 276) and new_shots == (272, 273, 274)
    old_rows, old_final, old_counts = varied_rows(zero, old_shots)
    new_rows, new_final, new_counts = varied_rows(z, new_shots)
    assert old_counts == [1, 3, 11, 27] and new_counts == [1, 5, 13, 41]
    assert old_rows.keys().isdisjoint(new_rows)
    assert shared_score in new_final and (275, shared_score) not in old_rows
    children, probs, fine = old_rows[shared]
    assert model["action_at"](4, shared_score) == 2
    assert children == (shared_score, (1, 0, 0, 1, 0, 1), (1, 0, 0, -1, 0, 1))
    assert probs == (F(21, 25), F(14, 125), F(6, 125))

    # The older loss uses the original held tail. The gated newer loss
    # uses the same tail at the shared score, which belongs to old_final.
    assert shared_score in old_final
    for shot, letter in enumerate(old_tail, 277):
        for score in sorted(old_final):
            common[shot, score] = stay_pair(shot, score, letter)
    for key, pair in common.items():
        model["audit_row"](row(*key), pair)
    assert common.keys().isdisjoint(old_rows.keys() | new_rows.keys())
    grid = model["G"]

    def terminal_loss(score):
        return F(grid - model["vote"](score), 2 * grid)

    assert tuple(map(terminal_loss, children)) == (F(1, 2), F(0), F(1))
    old_max, old_count = supports(model, old_rows, old_shots, zero, terminal_loss, shared)
    hit_max, new_count = supports(model, new_rows, new_shots, z,
                                  lambda score: F(score == shared_score))
    beta, hit_table = hit_max[None]
    assert beta == BETA and old_count == 21609 and new_count == 3087
    coeff = model["contrast_coefficients"]()
    words = model["WORDS"]
    cut_cap, stay_price = F(108, 125), F(7, 125)
    result = []

    def advance(distribution, shot, letter, table, required=None):
        following = defaultdict(F)
        for score, weight in distribution.items():
            children, probs, _ = row(shot, score)
            law = model["kernels"](probs, table.get((shot, score)))[letter - 1]
            for child, mass in zip(children, law):
                if mass and (required is None or child == required):
                    following[child] += weight * mass
        return following

    def one_path(start, shots, word, table, target, forced=None):
        # Retain a positive fine path for each reachable score up to the row.
        states = {start: ([], F(1))}
        for shot, letter in zip(shots, word):
            following = {}
            for score, (ports, mass) in states.items():
                children, probs, fine = row(shot, score)
                law = model["kernels"](probs, table.get((shot, score)))[letter - 1]
                for index, (child, nominal_fine) in enumerate(fine):
                    k = children.index(child)
                    if law[k] and (forced is None or shot not in forced or child == forced[shot]):
                        following.setdefault(child, (ports + [divmod(index, 5)],
                                                     mass * law[k] * nominal_fine / probs[k]))
            states = following
        return states.get(target)

    def check_weighted(losses, fixed, contrast, expected_exponents):
        mass = {t: model["source_mass"](fixed, t) for t in model["TILTS"]}
        for t, wt in mass.items():
            a, b, _ = model["source_law"](t)
            assert wt == a**expected_exponents[0] * b**expected_exponents[1]
        a, r = model["ANCHOR"], model["TARGET"]
        ja = mass[a] * model["conditional_loss"](losses, a)
        j0 = mass[F(0)] * model["conditional_loss"](losses, F(0))
        jr = mass[r] * model["conditional_loss"](losses, r)
        lam = mass[r] / mass[a] * r / a
        mu = mass[r] / mass[F(0)] * (r / a - 1)
        assert jr - lam * ja + mu * j0 == mass[r] * r * (r - a) * contrast

    for pair, (upper, old_table) in old_max.items():
        k = model["kernels"](probs, pair)[0][0]
        assert upper + stay_price * k <= cut_cap
        table = common | hit_table | old_table
        assert len(table) == len(common) + len(hit_table) + len(old_table)
        old_loss, hit, gated = {}, {}, {}
        for word in words:
            letters = tuple(i+1 for i in word)
            earlier, later = {z: F(1)}, {zero: F(1)}
            for shot, letter in zip(new_shots, letters):
                earlier = advance(earlier, shot, letter, table)
            for shot, letter in zip(old_shots, letters):
                later = advance(later, shot, letter, table)
            old_pre_tail = later
            for shot, letter in enumerate(old_tail, 277):
                later = advance(later, shot, letter, table)
            assert later == old_pre_tail and sum(later.values()) == 1
            old_loss[word] = sum(weight * terminal_loss(child) for child, weight in later.items())
            hit[word] = earlier.get(shared_score, F(0))
            earlier = {shared_score: hit[word]}
            for shot, letter in enumerate(new_tail, 275):
                required = shared_score if shot in (275, 276) else None
                earlier = advance(earlier, shot, letter, table, required)
            gated[word] = sum(weight * terminal_loss(child) for child, weight in earlier.items())
            assert gated[word] == hit[word] * k / 2
        assert model["table_losses"]({key: rr[:2] for key, rr in old_rows.items()}, table) == old_loss
        assert model["pairing"](coeff, old_loss) == upper
        assert model["pairing"](coeff, hit) == beta
        assert model["pairing"](coeff, gated) == beta * k / 2
        check_weighted(old_loss, prefix + old_tail, upper, (83, 193))
        check_weighted(gated, new_prefix + new_tail, beta * k / 2, (86, 190))
        record = {"row": pair, "K1_stay": str(k), "old_max": str(upper),
                  "gated_new_max": str(beta*k/2),
                  "joint_frontier_value": str(upper + stay_price*k)}
        if upper + stay_price * k == cut_cap:
            witness = {}
            for name, start, shots, suffix, forced in (
                ("time271", z, range(272, 276), (1,), {274: shared_score}),
                ("time273", zero, range(274, 276), (), None),
            ):
                for varied in product((1, 2, 3), repeat=len(shots)-len(suffix)):
                    path = one_path(start, shots, varied+suffix, table, shared_score, forced)
                    if path:
                        labels, conditional_mass = path
                        assert conditional_mass > 0
                        witness[name] = {"letters_after_prefix": varied+suffix,
                                         "fine_labels_after_prefix": labels,
                                         "conditional_fine_mass_after_prefix": str(conditional_mass)}
                        break
                assert name in witness
            record.update(common_table=model["table_data"](table), fine_path_to_shared=witness,
                          old_losses={model["word_label"](w): str(x) for w,x in old_loss.items()},
                          gated_losses={model["word_label"](w): str(x) for w,x in gated.items()})
        result.append(record)
    assert [F(record["old_max"]) for record in result] == [
        F(numerator, 125) for numerator in (98, 101, 101, 101, 108, 101, 108)
    ]
    assert [F(record["K1_stay"]) for record in result] == [
        F(21, 25), F(1), F(1), F(0), F(0), F(0), F(0)
    ]
    coefficient = 2 * stay_price / beta
    assert coefficient == F(23488102400000000000, 661042961260366689113)
    endpoints = {}
    for index, record in enumerate(result):
        point = F(record["old_max"]), F(record["gated_new_max"])
        lhs = point[0] + coefficient * point[1]
        assert lhs == F(record["joint_frontier_value"])
        if lhs == cut_cap:
            assert "common_table" in record
            endpoints.setdefault(point, index)
    assert endpoints.keys() == {(cut_cap, F(0)), (F(101, 125), beta / 2)}
    corner = (
        max(F(record["old_max"]) for record in result),
        max(F(record["gated_new_max"]) for record in result),
    )
    assert corner == (cut_cap, beta / 2)
    corner_lhs = corner[0] + coefficient * corner[1]
    assert corner_lhs == F(23, 25)
    excess = corner_lhs - cut_cap
    assert excess == F(7, 125)
    q1, q2, _ = model["source_law"](model["TARGET"])

    print(json.dumps({
        "pins": pins | {TEMPLATE: TEMPLATE_HASH},
        "fixture": model["FIXTURE"],
        "tilts": [str(t) for t in model["TILTS"]],
        "prefixes": {"common": "2^117 1^81 2^72", "time271_extra": "1", "time273_extra": "222"},
        "raw_prefix": {"common": "(0,0)^270", "time271_extra": "(3,4)",
                       "time273_extra": "(0,0)^3", "lower_probabilities": ["25^-270/2", "25^-273"]},
        "tails": {"time271": "11112", "time273": "112"},
        "layer_counts": {"time271": new_counts, "time273": old_counts},
        "enumerated_first_two_layers": {"time271": new_count, "time273": old_count},
        "shared_row": {"shot": shared[0], "score": shared_score, "action": 2,
                       "setting": model["SETTINGS"][2], "children": children,
                       "nominal": [str(x) for x in probs], "stay_fine_port_00_given_stay": str(fine[0][1]/probs[0])},
        "time271_arrival_support": str(beta),
        "joint_inequality": {"time273_coefficient": "1", "gated_time271_coefficient": str(coefficient),
                             "rhs": str(cut_cap), "independent_corner_excess": str(excess)},
        "profiles_and_tight_witnesses": result,
        "supporting_line": {
            "coordinate_order": ["S273", "S271_gated"],
            "endpoints": [
                {"point": [str(value) for value in point], "common_decoder_profile_index": index}
                for point, index in sorted(endpoints.items(), reverse=True)
            ],
            "separate_support_corner": [str(value) for value in corner],
            "corner_lhs": str(corner_lhs),
            "corner_excess": str(excess),
            "source_weighted_D271_coefficient": str(coefficient * (q2 / q1)**3),
        },
    }, separators=(",", ":"), sort_keys=True))


if __name__ == "__main__":
    main()
