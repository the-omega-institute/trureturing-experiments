"""Replay the R146 divided-difference support on the time-273 phase cylinder."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
from struct import pack, unpack
import json

# R127 slice reconstruction from the R139 exact reader. The C++ selector
# switches from the fixed planner only in the last 64 paid shots. We use
# this reconstruction only for the last six. For the fixed prefix, every
# possible selected action admits the same score-stay prescription.
CAPS = (14, 14, 14, 14, 5, 14)
AXES = ((0, 1), (2,), (3,), (), (4,), (5,))
SETTINGS = ((4, 0), (2, 3), (1, 2), (0, 0), (0, 1), (3, 4))
PERM = (0, 2, 1, 3, 4, 5)
FLIPS = (0, 5, 10, 15, 28, 25, 22, 19)
CLASSES = (1, -1, -1, 1, -1, 1, 1, -1)
PLANNER_TUNE = SHARED_PENALTY = 50000
TRANSFER = (SHARED_PENALTY,) * 2 + (2 * PLANNER_TUNE,) * 4
A = tuple(2_000_000_000 * 14 // 125 - transfer for transfer in TRANSFER)
B = tuple(2_000_000_000 * 6 // 125 + transfer for transfer in TRANSFER)
HORIZON = 279
Q, G, TV = 2**30, 2**40, 54132256
ZERO = (0,) * 6
FIXTURE = (1,) * 4


def move(score, axis, direction):
    return score[:axis] + (score[axis] + direction,) + score[axis+1:]


def flip(score, mask):
    return tuple(-value if (mask >> axis) & 1 else value
                 for axis, value in enumerate(score))


def key(score):
    magnitudes = tuple(map(abs, score))
    swap = (magnitudes[0], magnitudes[2]) > (magnitudes[1], magnitudes[3])
    if swap:
        score = tuple(score[i] for i in (1, 0, 3, 2, 4, 5))
        magnitudes = tuple(map(abs, score))
    mask = sum(1 << i for i, value in enumerate(score[:5]) if value < 0)
    support = sum(1 << i for i, value in enumerate(score[:5]) if value)
    return flip(magnitudes, min((mask ^ f) & support for f in FLIPS)), swap


def sign(value):
    return (value > 0) - (value < 0)


@lru_cache(None)
def posterior(score):
    weights = tuple(prod((B[i] if value < 0 else A[i])**abs(value)
                         for i, value in enumerate(flip(score, mask)[:5]))
                    for mask in FLIPS)
    mass = sum(weights)
    margin = sum(weight * cls for weight, cls in zip(weights, CLASSES))
    positive = tuple(sum(weight for mask, weight in zip(FLIPS, weights)
                         if not (mask >> i) & 1) for i in range(5))
    return mass, margin, positive


@lru_cache(None)
def planner(h, rep):
    mass, margin, positive = posterior(rep)
    za, zb = A[5]**rep[5], B[5]**rep[5]
    if h == 0:
        return None, abs(margin) * (za - zb) * Q // (mass * (za + zb))
    stay = planner(h-1, rep)[1]
    deltas = [0] * 6
    for axis, value in enumerate(rep):
        if abs(value) == CAPS[axis]:
            continue
        total, plus = (mass, positive[axis]) if axis < 5 else (za + zb, za)
        for direction, aligned in ((1, plus), (-1, total - plus)):
            weight = Q * (B[axis] * total + (A[axis] - B[axis]) * aligned) // (2_000_000_000 * total)
            child = key(move(rep, axis, direction))[0]
            deltas[axis] += weight * (planner(h-1, child)[1] - stay)
    costs = [sum(deltas[i] for i in axes) for axes in AXES]
    choice = costs.index(max(costs))
    gain = costs[choice]
    return choice, stay + sign(gain) * (abs(gain) // Q)


def vote(score):
    mass, margin, _ = posterior(score)
    return sign(score[5]) * sign(margin) * min(G, 10000 * abs(margin) * G // mass)


def raw_weight(rep, mask):
    weight = 1.0
    for axis, value in enumerate(flip(rep, mask)):
        if value < 0:
            ratio = 1.0
            for _ in range(-value):
                ratio = ratio * float(B[axis]) / float(A[axis])
            weight *= ratio
    return unpack("f", pack("f", weight))[0]


def groups(score, action):
    return (score,) + tuple(move(score, i, direction) for i in AXES[action]
                           if abs(score[i]) < CAPS[i] for direction in (1, -1))


@lru_cache(None)
def selector(h, rep):
    assert 1 <= h <= 6
    base = planner(h, rep)[0]
    rounded = [0.0] * 6
    exact = [F(0)] * 6
    for z in (0, 1):
        for mask in FLIPS:
            signs = mask | (z << 5)
            oriented = flip(rep, signs)
            weight = raw_weight(rep, signs)
            for action in (0, 1, 2, 4, 5):
                values = [before(h-1, child) for child in groups(oriented, action)]
                delta = sum((14 if i % 2 == 0 else 6) * (value - values[0])
                            for i, value in enumerate(values[1:]))
                span = max(values) - min(values)
                rounded[action] += weight * (float(delta) / 125 - float(TV) / G * float(span))
                exact[action] += F(weight) * (F(delta, 125) - F(TV * span, G))

    # Match the source's binary64 order and first-maximum tie rule using
    # its binary32 fixture weights. Check the switch margin and the gap
    # from every strictly lower action with rational arithmetic.
    error = F(1, 1000)
    assert all(abs(F(actual) - real) < error for actual, real in zip(rounded, exact))
    best = rounded.index(max(rounded))
    exact_best = max(exact)
    gap = exact_best - exact[base] - F(1, 50)
    assert abs(gap) > 2 * error
    switch = rounded[best] > rounded[base] + 0.02
    assert switch == (gap > 0)
    if switch:
        assert exact[best] == exact_best
        assert all(value == exact_best or exact_best - value > 2 * error for value in exact)
    return best if switch else base


def action_at(h, score):
    rep, swap = key(score)
    action = selector(h, rep)
    return PERM[action] if swap else action


@lru_cache(None)
def before(h, score):
    if h == 0:
        return vote(score)
    children = groups(score, action_at(h, score))
    values = [before(h-1, child) for child in children]
    weights = (125 - 10 * (len(children) - 1),) + (14, 6) * ((len(children) - 1) // 2)
    nominal = sum(weight * value for weight, value in zip(weights, values)) // 125
    penalty = (TV * (max(values) - min(values)) + G - 1) // G
    return max(-G, nominal - penalty)


def reports(physical, score, action):
    basis = tuple(physical["basis"](mid) for mid in SETTINGS[action])
    edges = physical["REGISTRY"]
    rho = physical["density"](FIXTURE)
    result = []
    for left, right in product(*basis):
        hits = [i for i in AXES[action]
                if edges[i] == (left[1], right[1]) and abs(score[i]) < CAPS[i]]
        assert len(hits) <= 1
        child = score
        if hits:
            sign_product = left[2] * right[2]
            assert sign_product in (-1, 1)
            child = move(score, hits[0], -sign_product)
        probability = physical["born"](rho, left[0], right[0])
        assert probability >= F(3, 125)
        result.append((child, probability))
    assert len(result) == 25 and sum(probability for _, probability in result) == 1
    return result


PINNED_SOURCES = {
    "flat-product-phase-product-converse.py":
        "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397",
    "flat-product-phase-r127-absolute-policy.cpp":
        "e620016cfafb6259322cd6dd958095ce864a404466b9364889ba45650d2de72c",
}
PREFIX = (2,) * 117 + (1,) * 81 + (2,) * 75
TAIL = (1, 1, 2)
VARIED = (274, 275, 276)
NOMINAL, ANCHOR, TARGET = F(0), F(1691633, 34359738368), F(4923797569, 10**14)
TILTS = (NOMINAL, ANCHOR, TARGET)
M, S = F(6, 125), F(113, 125)
D = (1, -1, 0)
WORDS = tuple(product(range(3), repeat=3))


def source_law(tilt):
    return M + tilt, M - tilt, S


def word_mass(word, tilt):
    law = source_law(tilt)
    return prod(law[letter] for letter in word)


def source_mass(letters, tilt):
    return word_mass(tuple(letter - 1 for letter in letters), tilt)


def word_label(word):
    return "".join(str(letter + 1) for letter in word)


def transfers(size):
    return (None,) + tuple((receiver, donor)
                           for receiver, donor in product(range(size), repeat=2)
                           if receiver != donor)


def signed_row(size, pair):
    if pair is None:
        return (0,) * size
    receiver, donor = pair
    return tuple(int(i == receiver) - int(i == donor) for i in range(size))


def kernels(p, pair):
    if pair is None:
        return p, p, p
    receiver, donor = pair
    first = tuple(F(i == receiver) for i in range(len(p)))
    second = tuple(F(i == donor) for i in range(len(p)))
    third = tuple((125 * mass - 6 * k1 - 6 * k2) / 113
                  for mass, k1, k2 in zip(p, first, second))
    return first, second, third


def nominal_row(physical, score, action):
    children = groups(score, action)
    fine = reports(physical, score, action)
    grouped = Counter()
    for child, mass in fine:
        grouped[child] += mass
    assert set(grouped) == set(children)
    p = tuple(grouped[child] for child in children)
    assert sum(p) == 1 and min(p) >= M
    return children, p, fine


def audit_row(row, pair):
    children, p, fine = row
    conditional = kernels(p, pair)
    assert all(min(kernel) >= 0 and sum(kernel) == 1 for kernel in conditional)
    residual = signed_row(len(p), pair)

    # Lift by the nominal conditional fine-port law within each successor.
    indices = {child: i for i, child in enumerate(children)}
    split = tuple((indices[child], mass / p[indices[child]]) for child, mass in fine)
    nominal_fine = tuple(mass for _, mass in fine)
    for t in TILTS:
        mixed = tuple(sum(weight * mass for weight, mass in zip(source_law(t), column))
                      for column in zip(*conditional))
        assert mixed == tuple(mass + t * delta for mass, delta in zip(p, residual))
        lifted = tuple(mixed[i] * share for i, share in split)
        assert sum(lifted) == 1 and min(lifted) >= 0
        assert sum(abs(x - y) for x, y in zip(lifted, nominal_fine)) / 2 == (
            t if pair is not None else 0
        )


def audit_stay(row, score, letter):
    children, p, fine = row
    assert children[0] == score and fine[0] == (score, F(1, 25))
    if len(children) == 1:
        pair = None
    else:
        pair = (0, 1) if letter == 1 else (1, 0)
    audit_row(row, pair)
    assert kernels(p, pair)[letter - 1][0] == 1
    return fine[0][1] / p[0]


def branch_rows(physical):
    assert len(PREFIX) == 273 and PREFIX[116:127].count(2) == 1
    assert VARIED == tuple(range(len(PREFIX) + 1, HORIZON - len(TAIL) + 1))
    prefix_port = min(audit_stay(nominal_row(physical, ZERO, action), ZERO, letter)
                      for action, letter in product(range(len(SETTINGS)), (1, 2)))
    assert prefix_port == F(1, 25)
    layers = [{ZERO}]
    rows = {}
    for shot in range(VARIED[0], HORIZON + 1):
        next_scores = set()
        for score in sorted(layers[-1]):
            row = nominal_row(physical, score, action_at(HORIZON + 1 - shot, score))
            children, p, _ = row
            if shot in VARIED:
                rows[shot, score] = children, p
                for pair in transfers(len(p)):
                    audit_row(row, pair)
                next_scores.update(children)
            else:
                assert len(children) >= 2
                audit_stay(row, score, TAIL[shot - VARIED[-1] - 1])
                next_scores.add(score)
        layers.append(next_scores)
    counts = [len(layer) for layer in layers]
    assert counts == [1, 3, 11, 27, 27, 27, 27]
    return rows, counts


def contrast_coefficients():
    q = source_law(NOMINAL)
    coeff = {}
    for i, j, k in WORDS:
        word = i, j, k
        coeff[word] = (q[i] * D[j] * D[k] + D[i] * q[j] * D[k]
                       + D[i] * D[j] * q[k] + (TARGET + ANCHOR) * D[i] * D[j] * D[k])
        assert (word_mass(word, TARGET) - (TARGET / ANCHOR) * word_mass(word, ANCHOR)
                + (TARGET / ANCHOR - 1) * word_mass(word, NOMINAL)
                == TARGET * (TARGET - ANCHOR) * coeff[word])
    assert sum(coeff.values()) == 0
    return coeff


def probability_audit(coeff):
    prefix_mass = {t: source_mass(PREFIX, t) for t in TILTS}
    tail_mass = {t: source_mass(TAIL, t) for t in TILTS}
    mass = {t: prefix_mass[t] * tail_mass[t] for t in TILTS}
    for t in TILTS:
        first, second, _ = source_law(t)
        assert prefix_mass[t] == first**81 * second**192
        assert tail_mass[t] == first**2 * second
        assert mass[t] == first**83 * second**193
        assert 0 < mass[t] < F(1, 20)**276 < F(1, 10**350)
        whole_word_masses = {word: source_mass(
            PREFIX + tuple(i + 1 for i in word) + TAIL, t) for word in WORDS}
        assert sum(whole_word_masses.values()) == mass[t]
        assert all(whole_word_masses[word] / mass[t] == word_mass(word, t) for word in WORDS)
    lam = (mass[TARGET] / mass[ANCHOR]) * (TARGET / ANCHOR)
    mu = (mass[TARGET] / mass[NOMINAL]) * (TARGET / ANCHOR - 1)
    assert lam > 0 and mu > 0
    for word in WORDS:
        assert (mass[TARGET] * word_mass(word, TARGET)
                - lam * mass[ANCHOR] * word_mass(word, ANCHOR)
                + mu * mass[NOMINAL] * word_mass(word, NOMINAL)
                == mass[TARGET] * TARGET * (TARGET - ANCHOR) * coeff[word])
    return mass, lam, mu


def support(rows):
    # Incoming qd, dq and dd masses after two steps. The first two have
    # denominator 125. Optimize the final row once per merged score.
    scale = (125 * (TARGET + ANCHOR)).denominator
    cubic_units = int(125 * scale * (TARGET + ANCHOR))
    denominator = 125 * scale * 2 * G
    options = {}
    for key, (children, p) in rows.items():
        units = tuple(int(125 * mass) for mass in p)
        assert tuple(F(value, 125) for value in units) == p
        choices = tuple((pair, signed_row(len(p), pair)) for pair in transfers(len(p)))
        options[key] = children, units, choices
    child_scores, first_p, first_options = options[274, ZERO]
    second_rows = [options[275, score] for score in child_scores]
    last_rows = {}
    for (shot, score), (children, p, choices) in options.items():
        if shot == 276:
            losses = tuple(G - vote(child) for child in children)
            nominal = sum(value * loss for value, loss in zip(p, losses))
            deltas = tuple((pair, sum(x * loss for x, loss in zip(d, losses)))
                           for pair, d in choices)
            last_rows[score] = nominal, deltas

    minimum = maximum = None
    min_table = max_table = None
    count = 0
    for first_pair, first_d in first_options:
        for second_choices in product(*(choices for _, _, choices in second_rows)):
            count += 1
            incoming = defaultdict(lambda: [0, 0, 0])
            common = {(274, ZERO): first_pair}
            for i, (score, row, (pair, d)) in enumerate(
                    zip(child_scores, second_rows, second_choices)):
                common[275, score] = pair
                children, p, _ = row
                for j, child in enumerate(children):
                    terms = incoming[child]
                    terms[0] += first_p[i] * d[j]
                    terms[1] += first_d[i] * p[j]
                    terms[2] += first_d[i] * d[j]
            assert incoming.keys() == last_rows.keys()
            lower_table, upper_table = dict(common), dict(common)
            low = high = 0
            for score in sorted(incoming):
                qd, dq, dd = incoming[score]
                nominal, deltas = last_rows[score]
                q_weight = scale * dd
                d_weight = scale * (qd + dq) + cubic_units * dd
                values = [(q_weight * nominal + d_weight * delta, pair)
                          for pair, delta in deltas]
                lo, lower_table[276, score] = min(values, key=lambda item: item[0])
                hi, upper_table[276, score] = max(values, key=lambda item: item[0])
                low += lo
                high += hi
            if minimum is None or low < minimum:
                minimum, min_table = low, lower_table
            if maximum is None or high > maximum:
                maximum, max_table = high, upper_table
    option_counts = [len(first_options)] + [len(choices) for _, _, choices in second_rows]
    assert option_counts == [7, 7, 21, 21] and count == prod(option_counts) == 21609
    return F(minimum, denominator), F(maximum, denominator), min_table, max_table, count


def table_losses(rows, table):
    @lru_cache(None)
    def forward(score, shot, word):
        if not word:
            # The prescribed tail preserves the score through shot 279.
            assert shot == 277
            return F(G - vote(score), 2 * G)
        children, p = rows[shot, score]
        conditional = kernels(p, table[shot, score])[word[0]]
        return sum(mass * forward(child, shot + 1, word[1:])
                   for child, mass in zip(children, conditional) if mass)

    return {word: forward(ZERO, 274, word) for word in WORDS}


def pairing(coeff, losses):
    return sum(coeff[word] * losses[word] for word in WORDS)


def conditional_loss(losses, t):
    return sum(word_mass(word, t) * losses[word] for word in WORDS)


def witness_audit(coeff, nominal, upper, target_mass):
    a = (18, -6, 113)
    old = {(i, j, k): -a[i] * a[j] * D[k] for i, j, k in WORDS}
    assert sum(old.values()) == 0

    # Coordinate labels use the original source order. All changes have
    # final letter 3, so the R144 coefficient is zero on their support.
    changes = {
        "113": F(113, 256), "123": F(-113, 256),
        "133": F(-52863503, 1099511627776),
        "213": F(-113, 256), "223": F(113, 256),
        "233": F(105727119, 2199023255552), "333": F(-3, 1099511627776),
    }
    delta = {word: changes.get(word_label(word), F(0)) for word in WORDS}
    assert all((x * 2**41).denominator == 1 for x in delta.values())
    assert all(conditional_loss(delta, t) == 0 for t in (NOMINAL, ANCHOR))
    assert pairing(old, delta) == 0
    result = {}
    for label, baseline in (("dyadic", F(1, 2)), ("nominal_matched_rational", nominal)):
        losses = {word: baseline + change for word, change in delta.items()}
        assert all(0 <= value <= 1 for value in losses.values())
        if label == "dyadic":
            assert all((value * 2**41).denominator == 1 for value in losses.values())
        assert conditional_loss(losses, NOMINAL) == conditional_loss(losses, ANCHOR) == baseline
        facet = pairing(old, losses)
        assert facet == 0 and facet >= -1664
        value = pairing(coeff, losses)
        assert value == F(12769, 8000) and value - upper == F(5857, 8000)
        assert conditional_loss(losses, TARGET) - baseline == TARGET * (TARGET - ANCHOR) * value
        result[label] = {"F0": str(baseline), "Fa": str(baseline), "R144_lhs": "0",
                         "contrast": str(value), "excess": str(value - upper)}
    low, high = F(309003355, 2**41), F(2099412534846, 2**41)
    rounded = {word: high if sum(D[i] for i in word) >= 1 else low for word in WORDS}
    rounded_lhs = pairing(coeff, rounded)
    assert rounded_lhs == (high - low) * (3 * S - 2 * (TARGET + ANCHOR)) > upper
    assert 0 < target_mass * TARGET * (TARGET - ANCHOR) * (rounded_lhs - upper) < F(1, 10**350)
    result["increments"] = {word: str(value) for word, value in changes.items()}
    result["R137_rounded"] = {"contrast": str(rounded_lhs), "excess": str(rounded_lhs - upper)}
    return result


def table_data(table):
    return [[shot, list(score), list(pair) if pair is not None else None]
            for (shot, score), pair in sorted(table.items())]


def main():
    if not __debug__:
        raise SystemExit("Run this replay with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path(__file__).resolve().parent,
                        help="directory with the pinned phase replay sources")
    source_dir = parser.parse_args().source_dir
    for name, digest in PINNED_SOURCES.items():
        if sha256((source_dir / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Pinned source mismatch for {name}")
    physical = run_path(str(source_dir / "flat-product-phase-product-converse.py"))
    assert 0 < ANCHOR < TARGET < M
    rows, counts = branch_rows(physical)
    coeff = contrast_coefficients()
    mass, lam, mu = probability_audit(coeff)
    low, high, min_table, max_table, enumerated = support(rows)
    lower_losses = table_losses(rows, min_table)
    upper_losses = table_losses(rows, max_table)
    assert pairing(coeff, lower_losses) == low == F(-191280913260366689113, 209715200000000000000)
    assert pairing(coeff, upper_losses) == high == F(108, 125)
    neutral = table_losses(rows, dict.fromkeys(rows))
    nominal = F(1952101, 3906250)
    assert set(neutral.values()) == {nominal}
    assert conditional_loss(lower_losses, NOMINAL) == conditional_loss(upper_losses, NOMINAL) == nominal
    for losses, endpoint in ((lower_losses, low), (upper_losses, high)):
        values = {t: conditional_loss(losses, t) for t in TILTS}
        assert (mass[TARGET] * values[TARGET] - lam * mass[ANCHOR] * values[ANCHOR]
                + mu * mass[NOMINAL] * values[NOMINAL]
                == mass[TARGET] * TARGET * (TARGET - ANCHOR) * endpoint)
    result = {
        "branch": {
            "fixed_prefix": "2^117 1^81 2^75",
            "fixed_tail": "112",
            "varied_paid_shots": VARIED,
            "score_layer_counts": counts,
            "conditional_fine_prefix_mass_lower": "25^-273",
            "source_prefix_mass": "(6/125+t)^81*(6/125-t)^192",
            "source_tail_mass": "(6/125+t)^2*(6/125-t)",
            "source_event_mass": "(6/125+t)^83*(6/125-t)^193",
            "whole_event_atom": "w(t)*q_t(i)*q_t(j)*q_t(k)",
        },
        "support": {
            "first_two_layer_tables": enumerated,
            "min": str(low),
            "max": str(high),
            "conditional_nominal": str(nominal),
            "coefficients": {word_label(word): str(coeff[word]) for word in WORDS},
            "minimizing_table": table_data(min_table),
            "maximizing_table": table_data(max_table),
            "maximizing_losses": {word_label(word): str(upper_losses[word]) for word in WORDS},
        },
        "whole_event_multipliers": {
            "lambda": "w(r)/w(a)*(r/a)",
            "mu": "w(r)/w(0)*(r/a-1)",
            "upper_rhs": "w(r)*r*(r-a)*108/125",
        },
        "tilts": {"nominal": str(NOMINAL), "anchor": str(ANCHOR), "target": str(TARGET)},
        "witnesses": witness_audit(coeff, nominal, high, mass[TARGET]),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
