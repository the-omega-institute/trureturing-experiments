"""Readers that decide whether unordered records have entered Robin's domain.

Supports robin-domain-reader.md. Standard library only. Prints PASS <n> checks.
"""

from collections import Counter
from itertools import combinations_with_replacement, product

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


THRESHOLD = 5040
CAP = THRESHOLD + 1
SLOTS = [(min(8 * i + j, 8 * j + i), max(8 * i + j, 8 * j + i))
         for i, j in combinations_with_replacement(range(8), 2)]
ORDERED = [(d, d) for d in range(64)]
NONE, PARTIAL, ALL = 0, 1, 2

check(len(SLOTS) == 36, "36 unordered slots")


def step(state, slot):
    low, high = state
    return min(CAP, 64 * low + slot[0]), min(CAP, 64 * high + slot[1])


def three_valued(state):
    low, high = state
    return NONE if high <= THRESHOLD else ALL if low > THRESHOLD else PARTIAL


def all_in(state):
    return int(state[0] > THRESHOLD)


def automaton(alphabet):
    start = (1, 1)
    states, index, rows = [start], {start: 0}, []
    for state in states:
        row = []
        for slot in alphabet:
            nxt = step(state, slot)
            if nxt not in index:
                index[nxt] = len(states)
                states.append(nxt)
            row.append(index[nxt])
        rows.append(row)
    return states, rows


def moore(rows, labels):
    while True:
        keys = [(old, tuple(labels[j] for j in row)) for old, row in zip(labels, rows)]
        classes = {k: n for n, k in enumerate(dict.fromkeys(keys))}
        new = [classes[k] for k in keys]
        if len(set(new)) == len(set(labels)):
            return new
        labels = new


def included(rows, accept, a, b):
    """Every suffix accepted from state a is accepted from state b."""
    seen, todo = {(a, b)}, [(a, b)]
    while todo:
        x, y = todo.pop()
        if accept[x] and not accept[y]:
            return False
        for nx, ny in zip(rows[x], rows[y]):
            if (nx, ny) not in seen:
                seen.add((nx, ny))
                todo.append((nx, ny))
    return True


# The domain after one, two and three frames.
check(all(64 + d <= THRESHOLD for d in range(64)), "one frame is outside")
check(64**3 > THRESHOLD, "three frames are inside")
check(all((4096 + 64 * a + b > THRESHOLD) == (a > 14 or (a == 14 and b > 48))
          for a, b in product(range(64), repeat=2)), "two-frame criterion")
check({4096 + 64 * a for a in SLOTS[[s for s in range(36) if SLOTS[s] == (14, 49)][0]]}
      == {4992, 7232}, "slot {1,6} then {0,0}")

# Counts of two-frame records.
counts = Counter(three_valued(step(step((1, 1), s), t)) for s in SLOTS for t in SLOTS)
check(counts == {NONE: 108, PARTIAL: 393, ALL: 795}, "108, 393, 795")


def first_class(slot):
    low, high = slot
    if high < 14:
        return "both below"
    if low > 14:
        return "both above"
    if low == 14:
        return "least is 14"
    return "straddle"


check(Counter(map(first_class, SLOTS)) == {"both below": 3, "straddle": 10,
                                           "least is 14": 1, "both above": 22},
      "first-slot classes 3, 10, 1, 22")
check([s for s in SLOTS if 14 in s] == [(14, 49)], "only {1,6} gives digit 14")
check([s for s in SLOTS if s[0] > 48] == [(54, 54), (55, 62), (63, 63)],
      "second slots with least digit above 48")

# Least readers.
for alphabet, name in ((SLOTS, "unordered"), (ORDERED, "ordered")):
    states, rows = automaton(alphabet)
    labels3 = moore(rows, [three_valued(s) for s in states])
    labels1 = moore(rows, [all_in(s) for s in states])
    if name == "unordered":
        check(len(set(labels3)) == 7, "seven states for none/partial/all")
    check(len(set(labels1)) == 5, f"five states for all-in ({name})")
    # The five classes have accepted-suffix languages in a strict chain.
    accept = [all_in(s) for s in states]
    reps = [labels1.index(c) for c in sorted(set(labels1))]
    order = sorted(reps, key=lambda r: sum(included(rows, accept, r, x) for x in reps),
                   reverse=True)
    chain = all(included(rows, accept, order[k], order[k + 1])
                and not included(rows, accept, order[k + 1], order[k])
                for k in range(4))
    check(chain, f"strict chain of accepted-suffix sets ({name})")

# The three-valued reader: the four one-frame classes, the start, the
# partial state one frame from all-in, and the absorbing all-in state.
states, rows = automaton(SLOTS)
labels3 = moore(rows, [three_valued(s) for s in states])
one_frame = {labels3[rows[0][k]] for k in range(36)}
check(len(one_frame) == 4, "four one-frame classes")
check(labels3[0] not in one_frame, "start differs from every one-frame class")

print(f"PASS {checks} checks")
