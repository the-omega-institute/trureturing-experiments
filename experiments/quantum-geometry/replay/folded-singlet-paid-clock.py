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


def vertices(q_range, w_range):
    """Derive the score hull from the registered conditional rate bounds."""
    triples = set()
    for q, w in product(q_range, w_range):
        law = tuple(DEN*p for p in (q*w, q*(1-w), 1-q))
        assert all(p.denominator == 1 for p in law)
        triples.add(tuple(map(int, law)))
    return sorted(triples)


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


def main():
    inherited = run_path(str(HERE / "folded-singlet-first-passage.py"))
    inherited["check_physical_fixtures"]()
    generated, _ = inherited["optimize"](1403, Q(51, 50))
    table = generated[:477]
    assert len(table) == 477 and table[0] == 1
    assert all(generated[k] == k + 1 for k in range(len(table), len(generated)))
    table_bytes = (" ".join(map(str, table)) + "\n").encode()
    assert sha256(table_bytes).hexdigest() == "913357de8ad5bb4f414c8e7cc13b7729bc87c675c17122565ac84839e28172e1"
    cap, late = CAP, OVERRIDES
    assert all(0 < k < len(table) and table[k] > 1 and k <= t <= cap
               for k, t in late.items())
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
        size, power = evaluate(binary, cap, table, late, null, signal)
        miss = UNIT-power
        print(f'cap={cap}\nconditional_size_upper={size}/{UNIT}\nconditional_power_lower={power}/{UNIT}\nconditional_miss_upper={miss}/{UNIT}', flush=True)
        assert (size, miss) == (9992769348, 9994975587)
        assert max(size, miss) < UNIT//100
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

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
