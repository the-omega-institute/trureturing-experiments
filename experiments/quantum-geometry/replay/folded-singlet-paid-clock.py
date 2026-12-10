"""Replay the deterministic folded test using the paid-attempt clock."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
UNIT, DEN = 10**12, 1000
CAP = 1399
OVERRIDES = {
    103: 1376, 104: 1384, 106: 1372, 108: 1372, 109: 1383,
    111: 1372, 113: 1372, 115: 1372, 117: 1360, 120: 1372, 125: 1365,
}

CAP_1395 = 1395
OVERRIDES_1395 = OVERRIDES | {
    103: 1298, 108: 1331, 111: 1340, 115: 1364,
    124: 1391, 129: 1387, 131: 1389, 133: 1392, 134: 1383, 139: 1389,
}

CAP_1394 = 1394
OVERRIDES_1394 = OVERRIDES_1395 | {118: 1386, 124: 1385, 125: 1369, 136: 1388}

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")


def vertices(q_range, w_range):
    """Derive the score hull from the registered conditional rate bounds."""
    triples = set()
    for q, w in product(q_range, w_range):
        law = tuple(DEN*p for p in (q*w, q*(1-w), 1-q))
        assert all(p.denominator == 1 for p in law)
        triples.add(tuple(map(int, law)))
    return sorted(triples)


def coupled_signal_vertices(score_law):
    """Use the affine lower Born bound and the upper bound p_plus <= q."""
    registered = run_path(str(HERE / "folded-singlet-herald-transport.py"))
    selected = (Q(4, 5), Q(1, 2))
    other = (Q(396, 625), -Q(1413, 2500))
    laws = []
    for u, amplitude in ((Q(5, 4), Q(1, 2)), (Q(2), Q(1))):
        q, floor = 2*u/25, (5*u-1)/75
        sectors = ((amplitude, 1, selected), (1, 1, other))
        assert u == amplitude**2 + 1
        assert score_law(registered, sectors) == (floor, q-floor, 1-q)
        for plus in (floor, q):
            law = tuple(DEN*p for p in (plus, q-plus, 1-q))
            assert all(p.denominator == 1 for p in law)
            laws.append(tuple(map(int, law)))
    return laws


def evaluate(binary, cap, table, late, null, signal):
    rows = [(cap, len(table))]
    rows += [(threshold, late.get(k, 0)) for k, threshold in enumerate(table)]
    for laws in (null, signal):
        rows.append((len(laws),))
        rows.extend(laws)
    payload = '\n'.join(' '.join(map(str, row)) for row in rows) + '\n'
    out = subprocess.check_output([str(binary)], input=payload, text=True)
    return tuple(map(int, out.split()))


def decision(scores, cap, table, late):
    k = a = 0
    for paid, score in enumerate(scores, 1):
        assert paid <= cap
        if score:
            k += 1
            a += score == 1
            if k < len(table) and a >= table[k] - (k in late and paid >= late[k]):
                return True, paid
        if paid == cap:
            return False, paid
    raise ValueError('incomplete score record')


def exact_history_tree(prefix, cap, table, late, laws, maximize):
    """Tiny reference tree over full score histories, using rational weights."""
    # Pad a partial history with zeros. This cannot introduce a crossing.
    positive, _ = decision(prefix + (0,)*(cap-len(prefix)), cap, table, late)
    if positive or len(prefix) == cap:
        return Q(int(positive))
    children = [exact_history_tree(prefix+(score,), cap, table, late, laws, maximize)
                for score in (1, -1, 0)]
    values = [sum(Q(prob, DEN)*child for prob, child in zip(law, children)) for law in laws]
    return (max if maximize else min)(values)


def check_clock(binary, null, signal):
    # Count 2 requires both plus signs before attempt 3, one on or after it.
    # A late zero can never retrospectively trigger a crossing. A minus on
    # the last attempt can trigger a crossing because it is informative.
    cap, table, late = 3, [1, 2, 2], {2: 3}
    assert decision((1, -1, 0), cap, table, late) == (False, 3)
    assert decision((1, 0, -1), cap, table, late) == (True, 3)
    assert decision((1, 1, 0), cap, table, late) == (True, 2)
    assert decision((0, 0, 0), cap, table, late) == (False, 3)
    for cap, table, late in [(3, table, late), (4, [1, 2, 3, 3], {3: 4}), (3, [1], {})]:
        size, power = evaluate(binary, cap, table, late, null, signal)
        exact_size = exact_history_tree((), cap, table, late, null, True)
        exact_power = exact_history_tree((), cap, table, late, signal, False)
        assert 0 <= Q(size, UNIT)-exact_size <= Q(cap, UNIT)
        assert 0 <= exact_power-Q(power, UNIT) <= Q(cap, UNIT)
    print('PASS full-history rational toy trees, inclusive last attempt, minus arrival, zero and tail indexing', flush=True)


def check_policy(binary, cap, table, late, null, signal, expected):
    assert all(0 < k < len(table) and table[k] > 1 and k < t <= cap
               for k, t in late.items())
    size, power = evaluate(binary, cap, table, late, null, signal)
    miss = UNIT-power
    assert (size, miss) == expected
    assert max(size, miss) < UNIT//100
    allowance = (Q(1, 100) - Q(max(size, miss), UNIT)) / (1 - Q(max(size, miss), UNIT))
    print(f'cap={cap}\nconditional_size_upper={size}/{UNIT}\nconditional_power_lower={power}/{UNIT}\nconditional_miss_upper={miss}/{UNIT}', flush=True)
    return allowance


def check_activation_traces(cap, table, late):
    # Both records have k signs and B(k)-1 pluses, with the minuses first.
    for k, paid in late.items():
        plus = table[k] - 1
        prefix = (-1,)*(k-plus) + (1,)*(plus-1)
        for arrival, expected in ((paid-1, (False, cap)), (paid, (True, paid))):
            scores = prefix + (0,)*(arrival-k) + (1,) + (0,)*(cap-arrival)
            assert decision(scores, cap, table, late) == expected, (k, arrival)
    assert decision((1,)*57 + (0,)*(cap-58) + (1,), cap, table, late) == (True, cap)
    for score in (0, -1):
        assert decision((score,)*cap, cap, table, late) == (False, cap)
    print(f'PASS cap={cap} all {len(late)} paired activation traces and three deadline traces', flush=True)


def main():
    inherited = run_path(str(HERE / "folded-singlet-first-passage.py"))
    inherited["check_physical_fixtures"]()
    generated, _ = inherited["optimize"](1403, Q(51, 50))
    table = generated[:477]
    assert len(generated) == 1404 and len(table) == 477 and table[0] == 1
    assert all(generated[k] == k + 1 for k in range(len(table), len(generated)))
    table_bytes = (" ".join(map(str, table)) + "\n").encode()
    assert sha256(table_bytes).hexdigest() == "913357de8ad5bb4f414c8e7cc13b7729bc87c675c17122565ac84839e28172e1"
    cap, late = CAP, OVERRIDES
    print("PASS regenerated exact table and no-crossing suffix", flush=True)
    with tempfile.TemporaryDirectory(prefix="folded-singlet-paid-clock-") as tmp:
        scratch = Path(tmp)
        null = vertices((Q(0), Q(4, 25)), (Q(0), Q(1, 2)))
        signal = vertices((Q(1, 10), Q(4, 25)), (Q(7, 10), Q(1)))
        print('null vertices', null, 'signal vertices', signal, flush=True)
        binary = scratch/'backward'
        command = ['g++', '-std=c++17', '-Wall', '-Wextra', '-Werror', '-O3', str(HERE/'folded-singlet-paid-clock.cpp'), '-o', str(binary)]
        subprocess.run(command, check=True)
        print('PASS compiled paid-clock replay kernel', flush=True)
        check_clock(binary, null, signal)
        allowance = check_policy(binary, cap, table, late, null, signal,
                                 (9992769348, 9994975587))
        assert allowance == Q(5024413, 990005024413)
        # Test an actual delayed threshold in the generated table, with a path
        # that stays below every earlier boundary. Delay all arrivals except
        # the first 102 to time 1376, so the informative arrival at 1376
        # can cross at 67 positives, one below B(103)=68.
        prefix = (-1,)*36 + (1,)*66
        assert all(sum(s == 1 for s in prefix[:k]) < table[k] for k in range(1, 103))
        assert decision(prefix+(0,)*(1375-102)+(1,), cap, table, late) == (True, 1376)
        early = prefix+(0,)*(1374-102)+(1,)+(0,)*(cap-1375)
        assert decision(early, cap, table, late) == (False, cap)
        print('PASS actual k=103 arrival at t=1376 versus t=1375 followed by zeros', flush=True)

        cap, late = CAP_1395, OVERRIDES_1395
        allowance = check_policy(binary, cap, table, late, null, signal,
                                 (9999979441, 9999682792))
        assert allowance == Q(20559, 990000020559)
        print(f'common_calibration_failure_allowance={allowance}', flush=True)
        check_activation_traces(cap, table, late)

        # The checked stationary anchor-edge signal law is (70,30,900)/1000.
        # Put it on the maximizing side to get an upper bound on power.
        edge = [(70, 30, 900)]
        upper, _ = evaluate(binary, cap-1, table, late, edge, edge)
        miss_lower = UNIT-upper
        assert miss_lower == 10063420887 and miss_lower > UNIT//100
        print(f'cap={cap-1} frozen_rule_stationary_miss_lower={miss_lower}/{UNIT}', flush=True)

        coupled_signal = coupled_signal_vertices(inherited["score_law"])
        print('coupled signal vertices', coupled_signal, flush=True)
        cap, late = CAP_1394, OVERRIDES_1394
        allowance = check_policy(binary, cap, table, late, null, coupled_signal,
                                 (9999485100, 9997451045))
        assert allowance == Q(5149, 9900005149)
        print(f'common_calibration_failure_allowance={allowance}', flush=True)
        check_activation_traces(cap, table, late)


if __name__ == "__main__":
    main()
