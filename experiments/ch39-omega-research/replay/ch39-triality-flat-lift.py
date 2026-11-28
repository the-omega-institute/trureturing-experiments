"""Exact flat lift counts and unit-winding phase readouts on lens sums."""
from collections import Counter
from itertools import combinations, product


def phase(form, field, shift):
    return -sum(sign*(x+s)**2 for sign, x, s in zip(form, field, shift)) % 3


def check_decision(rank, negatives):
    signs = (-1,)*negatives + (1,)*(rank-negatives)
    fields = list(product(range(3), repeat=rank))
    zero = fields[0]
    masks = [
        sum(1 << i for i, x in enumerate(fields) if phase(signs, x, s) == phase(signs, zero, s))
        for s in fields
    ]
    needed = max(1, rank-1)
    if rank == 2 and negatives == 1:
        needed = 2
    full = (1 << len(fields)) - 1
    for n in range(needed + 1):
        possible = False
        for shifts in combinations(masks, n):
            intersection = full
            for mask in shifts:
                intersection &= mask
            if intersection == 1:
                possible = True
                break
        assert possible == (n == needed), (signs, n)
    return needed


def check_lenses():
    # Each character of a lens generator maps its order-three element
    # to the 3-torsion subgroup of C9.
    lifts = Counter(tuple(x % 3 for x in a) for a in product(range(0, 9, 3), repeat=3))
    zero = (0, 0, 0)
    ones = (1, 1, 1)
    assert lifts == {zero: 27}
    assert phase(ones, ones, zero) == phase(ones, zero, zero) == 0
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    fields = list(product(range(3), repeat=3))
    for x in fields:
        linear = [(phase(ones, x, s) - phase(ones, x, zero) - phase(ones, zero, s)) % 3 for s in axes]
        assert tuple(linear) == x  # -2 = 1 mod 3
    for rank in range(1, 5):
        print(rank, [check_decision(rank, n) for n in range(rank+1)])
    print("Triple lens sum: 27 lifts at zero only; all 27 obstructions recovered.")


if __name__ == "__main__":
    check_lenses()
