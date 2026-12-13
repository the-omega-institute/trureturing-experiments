"""Exact setting-only leakage allowance for the classical Pell record."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
retention = run_path(str(HERE / "ch39-pell-upstream-retention.py"))
model = retention["model"]
I4, ZERO = retention["I"], retention["zero"]
scale, add, tensor, expectation = (retention[name] for name in ("scale", "add", "tensor", "expect"))
LEFT, RIGHT = model.LEFT, model.RIGHT
CONTEXTS, SIGN_PAIRS = retention["contexts"], retention["signs"]
CONTEXT_NAMES = ("ZZ", "ZX", "XZ", "XX")
R = retention["r"]
KAPPA = 1 - R
PROBES = retention["probes"]
positive_semidefinite = retention["positive_semidefinite"]


def check_policy_slacks(posterior):
    # Before the matched sign average, each accept contributes -r I and a
    # binary pair adds its probe projector. An accepted erasure adds zero win.
    actions = ('reject', 'erasure', *SIGN_PAIRS)
    weighted_wins = [
        {action: scale(weight, PROBES[context].get(action, ZERO)) for action in actions}
        for context, weight in zip(CONTEXTS, posterior)
    ]
    bound = KAPPA * max(posterior)
    for policy in product(actions, repeat=len(CONTEXTS)):
        accepted_mass = sum(weight for action, weight in zip(policy, posterior)
                            if action != 'reject')
        win = add(*(effects[action] for effects, action in zip(weighted_wins, policy)))
        slack = add(scale(bound + R * accepted_mass, I4), scale(-1, win))
        assert positive_semidefinite(slack), (posterior, policy)
    return len(actions)**len(CONTEXTS)


def reveal_channel(epsilon):
    """Rows of Pr(L, T) at one history, indexed by what the message reveals."""
    joint = {'blank': ((1 - epsilon) / 4,) * 4}
    for i, name in enumerate(CONTEXT_NAMES):
        joint[name] = tuple(epsilon / 4 if j == i else F(0) for j in range(4))
    return joint


def check_channel(joint, expected_guess):
    assert tuple(map(sum, zip(*joint.values()))) == (F(1, 4),) * 4
    # For each setting, four of the sixteen uniform private labels match.
    matched_joint = {
        message: tuple(sum(mass / 16 for axes, _ in product(CONTEXTS, SIGN_PAIRS)
                           if axes == context)
                       for context, mass in zip(CONTEXTS, row))
        for message, row in joint.items()
    }
    assert sum(map(sum, matched_joint.values())) == F(1, 4)

    guess = F(0)
    keep_by_context = [F(0)] * 4
    posteriors = {}
    for message, row in joint.items():
        mass = sum(row)
        if mass == 0:
            continue
        posterior = tuple(p / mass for p in row)
        matched_row = matched_joint[message]
        assert 4 * sum(matched_row) == mass
        assert tuple(p / sum(matched_row) for p in matched_row) == posterior
        posteriors[message] = posterior

        maximum = max(posterior)
        guess += mass * maximum
        # Pick a maximizer uniformly in a tie. Its measurement is the sharp POVM.
        maximizers = [i for i, p in enumerate(posterior) if p == maximum]
        for i in maximizers:
            keep_by_context[i] += 4 * row[i] / len(maximizers)

    accept = win = F(0)
    for context, keep in zip(CONTEXTS, keep_by_context):
        accepted_pairs = {pair: scale(keep, probe) for pair, probe in PROBES[context].items()}
        accepted = add(*accepted_pairs.values())
        assert accepted == scale(keep, I4)
        for true_pair, probe in PROBES[context].items():
            accept += expectation(accepted, probe) / 16
            win += expectation(accepted_pairs[true_pair], probe) / 16
    assert accept == win == guess == expected_guess
    assert win - R * accept == KAPPA * guess
    return {
        'posterior_by_message': {message: list(map(str, row)) for message, row in posteriors.items()},
        'p_guess': str(guess),
        'matched_acceptance': str(accept),
        'matched_win': str(win),
        'matched_affine_mean': str(win - R * accept),
        'additive_allowance': str(KAPPA * (guess - F(1, 4))),
        'keep_by_context': list(map(str, keep_by_context)),
    }, posteriors


def check_xor_parity_law(posteriors):
    for posterior in posteriors.values():
        for wing, bit in product((0, 1), repeat=2):
            assert sum(p for context, p in zip(CONTEXTS, posterior)
                       if context[wing] == bit) == F(1, 2)

    cells = parity_rows = 0
    for x, y in CONTEXTS:
        leaked_parity = x ^ y
        observable = tensor(LEFT[leaked_parity], RIGHT[0])
        # Measure D_L, accept on a fair coin, and report (R, Rv) for fair R.
        upstream = {
            (s, t): scale(F(1, 4), add(*(probe for pair, probe in PROBES[leaked_parity, 0].items()
                                        if pair[0] * pair[1] == s * t)))
            for s, t in SIGN_PAIRS
        }
        for (s, t), effect in upstream.items():
            assert effect == scale(F(1, 8), add(I4, scale(s * t, observable)))
        assert I4 == add(scale(F(1, 2), I4), *upstream.values())

        for prepared_context, probes in PROBES.items():
            for (s, t), probe in probes.items():
                probabilities = {pair: expectation(effect, probe) for pair, effect in upstream.items()}
                assert sum(probabilities.values()) == F(1, 2)
                for wing, sign in product((0, 1), (-1, 1)):
                    assert sum(p for pair, p in probabilities.items() if pair[wing] == sign) == F(1, 4)
                cells += 1
                if prepared_context == (leaked_parity, 0):
                    assert sum(p for pair, p in probabilities.items() if pair[0] * pair[1] == s * t) == F(1, 2)
                    parity_rows += 1
    return {'preparation_context_cells': cells, 'perfect_selected_parity_rows': parity_rows}


def check_sequential_contrast():
    matches, accepts, wins = 4000, 2000, 1901
    bet = F(4, 25)

    def log_evidence(guess_cap):
        return bet * (wins - R * accepts - KAPPA * guess_cap * matches) - bet**2 * matches / 8

    independent = log_evidence(F(1, 4))
    xor = log_evidence(F(1, 2))
    assert (independent - 18).nonnegative() and independent != 18
    assert xor == F(-716, 25)
    return {'log_e_at_guess_cap_1/4': str(independent), 'log_e_at_guess_cap_1/2': str(xor)}


def main():
    if not __debug__:
        raise RuntimeError("Run the replay with Python assertions enabled.")
    assert all(add(*probes.values()) == I4 for probes in PROBES.values())
    xor_joint = {str(bit): tuple(F(1, 4) if x ^ y == bit else F(0) for x, y in CONTEXTS)
                 for bit in (0, 1)}
    skew = (F(1, 2), F(1, 4), F(1, 8), F(1, 8))
    noisy_joint = {name: tuple(skew[i ^ j] / 4 for j in range(4))
                   for i, name in enumerate(CONTEXT_NAMES)}
    channels = {}
    posteriors = set()
    for name, joint, guess in (
        ('blank', reveal_channel(F(0)), F(1, 4)),
        ('reveal_one_third', reveal_channel(F(1, 3)), F(1, 2)),
        ('full_reveal', reveal_channel(F(1)), F(1)),
        ('xor', xor_joint, F(1, 2)),
        ('asymmetric_noise', noisy_joint, F(1, 2)),
    ):
        channels[name], rows = check_channel(joint, guess)
        posteriors.update(rows.values())
        if name == 'xor':
            xor_checks = check_xor_parity_law(rows)
            assert channels[name]['keep_by_context'] == ['1/2'] * 4
    print(json.dumps({
        'context_order': CONTEXT_NAMES,
        'channels': channels,
        'distinct_posteriors_checked': len(posteriors),
        'positive_semidefinite_slacks': sum(map(check_policy_slacks, sorted(posteriors))),
        'xor_parity_law': xor_checks,
        'sequential_example': check_sequential_contrast(),
    }, indent=2))


if __name__ == '__main__':
    main()
