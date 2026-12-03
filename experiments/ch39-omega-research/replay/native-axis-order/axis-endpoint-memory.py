# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Compute endpoint distributions for a single-phase preparation of native three-axis histories."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import runpy

PAIRS = tuple(permutations(range(1, 4), 2))


def moments(switch, last):
    values = [F(1), -F(1, 3), -F(1, 3)]
    for n in range(3, last + 1):
        values.append(-(1 - switch) * (values[n-1] + values[n-2]) - (1 - 2*switch) * values[n-3])
    return values


def endpoint_law(moment):
    return ((1 + 3*moment) / 4, *((1 - moment) / 4 for _ in range(3)))


def verify_exact_state_chain(switch, last):
    # The cumulative quaternion in the quotient by sign has product XOR.
    states = {(a, b, a ^ b): F(1, 6) for a, b in PAIRS}
    expected = moments(switch, last)
    for n in range(2, last + 1):
        mass = Counter()
        onward = Counter()
        for (a, b, end), frequency in states.items():
            mass[end] += frequency
            for c, rate in ((a, 1 - switch), (a ^ b, switch)):
                onward[b, c, end ^ c] += frequency * rate
        assert tuple(mass[g] for g in range(4)) == endpoint_law(expected[n])
        states = onward


def terminal(pair, word, decisions):
    a, b = PAIRS[pair]
    end = a ^ b
    for bit in reversed(range(decisions)):
        c = a ^ b if (word >> bit) & 1 else a
        a, b = b, c
        end ^= c
    return end


def distance(first, second):
    return sum(abs(a - b) for a, b in zip(first, second, strict=True)) / 2


def sample():
    prime = runpy.run_path(str(Path(__file__).with_name("phase-word-horizon.py")))
    count = 384
    depth = 12
    _, bins = prime["seed_bins"](count, depth)
    model = moments(F(1, 4), depth+2)
    print("decisions | counts (identity, i, j, k) | endpoint TV vs preparation | endpoint TV vs uniform four | full word TV vs preparation")
    for k, observed in enumerate(prime["sampled_words"](bins, depth)):
        ends = Counter()
        joint = F(1)
        for (pair, word, switches), occurrences in observed.items():
            ends[terminal(pair, word, k)] += occurrences
            joint -= min(F(occurrences, count), F(3**(k-switches), 6 * 4**k))
        nums = tuple(ends[g] for g in range(4))
        sampled = tuple(F(n, count) for n in nums)
        projected = distance(sampled, endpoint_law(model[k+2]))
        assert projected <= joint
        if k in (0, 2, 4, 6, 8, 12):
            print(k, nums, projected, distance(sampled, (F(1, 4),)*4), joint)
    first = Counter()
    second = Counter()
    for index in bins:
        a, b = PAIRS[index // 4**depth]
        first[a] += 1
        second[a ^ b] += 1
    print("one-step counts", dict(sorted(first.items())), "two-step counts", dict(sorted(second.items())),
          "finite-prefix TV", distance([F(first[g], count) for g in range(4)],
                                       [F(second[g], count) for g in range(4)]))


if __name__ == "__main__":
    for switch in (F(k, 12) for k in range(13)):
        verify_exact_state_chain(switch, 40)
    sample()
