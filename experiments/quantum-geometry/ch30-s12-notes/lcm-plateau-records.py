"""Count the two-frame records whose reachable index set depends on a plateau.

Supports lcm-plateau-records.md. Standard library only. Prints PASS <n> checks.
"""

from itertools import combinations_with_replacement, product

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


X, A, B = 4096, 4139, 4152
SLOTS = [(i, j) for i, j in combinations_with_replacement(range(8), 2)]


def extremes(record):
    low = high = 1
    for i, j in record:
        low, high = 64 * low + 8 * i + j, 64 * high + 8 * j + i
    return low, high


def inside(q):
    return A <= q <= B


def reachable_indices(addresses, plateau):
    """Index j=0 left of the plateau, 1 right of it, `plateau` on it."""
    return frozenset(0 if q < A else 1 if q > B else plateau for q in addresses)


def compatible(record):
    out = {1}
    for i, j in record:
        out = {64 * h + d for h in out for d in {8 * i + j, 8 * j + i}}
    return out


# The criterion: the reachable set changes with the plateau index exactly
# when one of the two extremes lies on the plateau.
affected = []
for record in product(SLOTS, repeat=2):
    addresses = compatible(record)
    low, high = extremes(record)
    assert min(addresses) == low and max(addresses) == high
    changes = reachable_indices(addresses, 0) != reachable_indices(addresses, 1)
    assert changes == (inside(low) or inside(high))
    if changes:
        affected.append(record)
check(True, "criterion on all 1296 two-frame records")
check(all(r[0] == (0, 0) for r in affected), "first slot is {0,0}")
check(all(inside(X + b) == (43 <= b <= 56) for b in range(64)), "second digit 43..56")

weight = {s: 1 if s[0] == s[1] else 2 for s in SLOTS}
low_in = [r for r in affected if inside(extremes(r)[0])]
high_in = [r for r in affected if inside(extremes(r)[1])]
both = [r for r in low_in if r in high_in]
check((len(low_in), len(high_in), len(both)) == (5, 11, 3), "5 + 11 - 3")
check(len(affected) == 13, "13 unordered records")
w = [sum(weight[r[0]] * weight[r[1]] for r in group) for group in (low_in, high_in, both)]
check(w == [8, 20, 4], "8 + 20 - 4")
check(sum(weight[r[0]] * weight[r[1]] for r in affected) == 24, "24 of 4096 ordered histories")
check(sum(1 for q in range(X, 2 * X) if inside(q)) == B - A + 1 == 14, "14 ordered addresses")

print(f"PASS {checks} checks")
