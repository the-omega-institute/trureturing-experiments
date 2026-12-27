"""Count the memory of frame-by-frame readers for the mod-49 sieve.

Supports mod49-sieve-memory.md. Standard library only. Prints PASS <n> checks.
"""

from itertools import combinations_with_replacement, product

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


THRESHOLD = 5040
CAP = THRESHOLD + 1
UNORDERED = [tuple(sorted({8 * i + j, 8 * j + i}))
             for i, j in combinations_with_replacement(range(8), 2)]
ORDERED = [(d,) for d in range(64)]
DIAGONAL = [(9 * i,) for i in range(8)]


def step(state, digits):
    residues, lower = state
    after = frozenset((64 * r + d) % 49 for r in residues for d in digits)
    return after, min(CAP, 64 * lower + min(digits))


def accept(state, threshold):
    residues, lower = state
    return 0 not in residues and (lower == CAP or not threshold)


def reachable(alphabet):
    start = (frozenset([1]), 1)
    states, index, rows = [start], {start: 0}, []
    for state in states:
        row = []
        for digits in alphabet:
            nxt = step(state, digits)
            if nxt not in index:
                index[nxt] = len(states)
                states.append(nxt)
            row.append(index[nxt])
        rows.append(row)
    return states, rows


def moore(states, rows, labels):
    """Refine by the answers on all suffixes; return the class count per round."""
    sizes = [len(set(labels))]
    while True:
        keys = [(old, tuple(labels[j] for j in row)) for old, row in zip(labels, rows)]
        classes = {k: n for n, k in enumerate(dict.fromkeys(keys))}
        labels = [classes[k] for k in keys]
        sizes.append(len(classes))
        if sizes[-1] == sizes[-2]:
            return sizes, labels


def residue_part(states):
    return {s[0] for s in states}


# Left column: the residue sets alone (no threshold).
states, rows = reachable(UNORDERED)
sets = residue_part(states)
check(len(sets) == 693, "693 reachable residue sets")

# Each set lies in one class mod 7 and, as a set of positions, is an
# arithmetic progression of Z/7 (all of Z/7 for size 7).
shapes = {}
for s in sets:
    classes = {r % 7 for r in s}
    assert len(classes) == 1
    c = classes.pop()
    positions = frozenset(((r - c) // 7) % 7 for r in s)
    shapes.setdefault(c, set()).add(positions)
check(all(len({r % 7 for r in s}) == 1 for s in sets), "every set in one class mod 7")


def progressions(size):
    out = set()
    for start, diff in product(range(7), range(1, 7)):
        out.add(frozenset((start + k * diff) % 7 for k in range(size)))
    return out


all_aps = set().union(*(progressions(n) for n in range(1, 8)))
check(sorted(len(progressions(n)) for n in range(1, 8)) == sorted([7, 21, 21, 21, 21, 7, 1]),
      "progression counts 7,21,21,21,21,7,1")
check(len(all_aps) == 99, "99 progressions in Z/7")
check(all(shapes[c] == all_aps for c in range(7)), "each class realizes exactly the 99 shapes")

# Distinguishability: a residue-set reader with the answer 0 not in A.
set_list = sorted(sets, key=sorted)
set_index = {s: n for n, s in enumerate(set_list)}


def set_rows(alphabet):
    return [[set_index[step((s, 1), d)[0]] for d in alphabet] for s in set_list]


labels = [int(0 not in s) for s in set_list]
sizes, _ = moore(set_list, set_rows(UNORDERED), labels)
check(sizes[-1] == 693, "all 693 sets are pairwise distinguishable")
sizes, _ = moore(set_list, set_rows(DIAGONAL), labels)
check(sizes[-1] == 693, "diagonal suffixes alone separate all 693 sets")

# Ordered digits: the residue is known exactly.
o_states, o_rows = reachable(ORDERED)
check(len(residue_part(o_states)) == 49, "ordered reader has 49 residues")
check(all(len(s) == 1 for s in residue_part(o_states)), "ordered sets are singletons")

# Right column: the conjunction h > 5040 and 49 does not divide h.
for alphabet, n_reach, rounds, bits in ((UNORDERED, 1231, [2, 346, 1034, 1038, 1038], 11),
                                        (ORDERED, 1059, [2, 99, 113, 113], 7)):
    st, rw = reachable(alphabet)
    check(len(st) == n_reach, f"{n_reach} reachable states")
    sizes, _ = moore(st, rw, [int(accept(s, True)) for s in st])
    check(sizes == rounds, f"refinement rounds {rounds}")
    check((sizes[-1] - 1).bit_length() == bits, f"{bits} bits")

# The automaton's answer agrees with all compatible addresses on every
# record of at most three frames.
for length in range(4):
    for record in product(range(len(UNORDERED)), repeat=length):
        addresses = {1}
        state = (frozenset([1]), 1)
        for k in record:
            addresses = {64 * h + d for h in addresses for d in UNORDERED[k]}
            state = step(state, UNORDERED[k])
        truth = all(h > THRESHOLD and h % 49 for h in addresses)
        assert truth == accept(state, True)
        assert state[0] == frozenset(h % 49 for h in addresses)
check(True, "brute force on all records of at most three frames")

# The example of the book: {2,2},{4,5}.
addresses = {64 * (64 + 18) + d for d in (37, 44)}
check(addresses == {5285, 5292}, "example addresses")
check(sorted(h % 49 for h in addresses) == [0, 42] and 5292 == 49 * 108, "example residues")

print(f"PASS {checks} checks")
