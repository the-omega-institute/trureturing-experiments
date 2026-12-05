"""Find the first raw octarcon prefixes passing the odd Robin divisibility sieve."""

from collections import defaultdict
from itertools import combinations

BASE = 64
CORNER = 21
MODULUS = 3**13 * 7**7
TERMINALS = (20, 41, 62)


def left_words(length, modulus):
    states = [(1, 0)]
    for _ in range(length):
        children = []
        for residue, mask in states:
            base = BASE * residue
            children.append((base % modulus, 2 * mask))
            children.append(((base + CORNER) % modulus, 2 * mask + 1))
        states = children
    groups = defaultdict(list)
    for residue, mask in states:
        groups[residue].append(mask)
    return groups


def matches(groups, length, terminal, modulus):
    inverse = pow(BASE, -1, modulus)
    pending = [((-terminal * inverse) % modulus, 0, 0)]
    while pending:
        residue, suffix, used = pending.pop()
        if used == length:
            for prefix in groups.get(residue, ()):
                yield (prefix << length) | suffix
        else:
            pending.append((residue * inverse % modulus, suffix, used + 1))
            pending.append(((residue - CORNER) * inverse % modulus,
                            suffix | (1 << used), used + 1))


def raw_address(mask, depth, terminal):
    address = 1
    for position in reversed(range(depth)):
        address *= BASE
        if mask & (1 << position):
            address += CORNER
    return BASE * address + terminal


def first_hits():
    # Match equal residues at the boundary between the two halves.
    found = {}
    for depth in range(36):
        half = depth // 2
        if depth % 2 == 0:
            groups = left_words(half, MODULUS)
        for terminal in TERMINALS:
            if terminal not in found:
                masks = sorted(matches(groups, depth - half, terminal, MODULUS))
                if masks:
                    assert all(raw_address(m, depth, terminal) % MODULUS == 0 for m in masks)
                    found[terminal] = (depth, masks)
    return found


def check_missing_residue():
    """Rule out 4732 at depth 77 by testing sums of seven chosen or omitted terms."""
    modulus = MODULUS // CORNER
    weights = [pow(BASE, i, modulus) for i in range(77)]
    target = 4732
    assert target % 63 == 7
    targets = (target, (sum(weights) - target) % modulus)
    # A valid seven-tuple splits uniquely into its first three and last four.
    # For each triple sum the least possible last index suffices.
    last_index = {}
    for i, j, k in combinations(range(77), 3):
        residue = (weights[i] + weights[j] + weights[k]) % modulus
        last_index[residue] = min(k, last_index.get(residue, 77))
    for i, j, k, h in combinations(range(77), 4):
        suffix = weights[i] + weights[j] + weights[k] + weights[h]
        for total in targets:
            if last_index.get((total - suffix) % modulus, 77) < i:
                raise ValueError("4732 is reachable at depth 77")


if __name__ == "__main__":
    found = first_hits()
    for terminal in TERMINALS:
        depth, masks = found[terminal]
        print(terminal, depth, len(masks), *(hex(mask) for mask in masks))
    assert {d: (depth, len(masks)) for d, (depth, masks) in found.items()} == {
        20: (35, 3), 41: (33, 1), 62: (34, 2),
    }
    check_missing_residue()
    print("depth 77 excludes the subset-sum residue 4732")
