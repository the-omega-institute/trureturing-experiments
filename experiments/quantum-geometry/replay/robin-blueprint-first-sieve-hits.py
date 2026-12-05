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


def check_missing_residue(depth, target, size):
    """Exclude a sum of size chosen terms or the corresponding omitted terms."""
    modulus = MODULUS // CORNER
    weights = [pow(BASE, i, modulus) for i in range(depth)]
    targets = (target, (sum(weights) - target) % modulus)
    # Every ordered tuple splits uniquely after its first three entries.
    # For each triple sum the least possible last index suffices.
    last_index = {}
    for i, j, k in combinations(range(depth), 3):
        residue = (weights[i] + weights[j] + weights[k]) % modulus
        last_index[residue] = min(k, last_index.get(residue, depth))
    for positions in combinations(range(depth), size - 3):
        suffix = sum(weights[i] for i in positions)
        for total in targets:
            if last_index.get((total - suffix) % modulus, depth) < positions[0]:
                raise ValueError(f"{target} is reachable at depth {depth}")



if __name__ == "__main__":
    found = first_hits()
    for terminal in TERMINALS:
        depth, masks = found[terminal]
        print(terminal, depth, len(masks), *(hex(mask) for mask in masks))
    assert {d: (depth, len(masks)) for d, (depth, masks) in found.items()} == {
        20: (35, 3), 41: (33, 1), 62: (34, 2),
    }
    assert 4732 % 63 == 7
    check_missing_residue(77, 4732, 7)
    print("depth 77 excludes the subset-sum residue 4732")
    target = 1353502212
    sizes = [k for k in range(139) if k % 63 == target % 63 and k % 2 == 0]
    assert sizes == [6, 132]
    check_missing_residue(138, target, 6)
    print("depth 138 excludes residue 1353502212 with even corner count")
