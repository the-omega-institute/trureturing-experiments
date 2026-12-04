"""Reconstruct the minimum fixed suffix-trace experiment using integer arithmetic."""
from itertools import combinations, product


def check(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label}: got {actual}, expected {expected}")
    print(f"{label}: {actual}")


def trace_rows():
    # Doubled coordinates put all 24 Hurwitz units on the integer lattice.
    units = [tuple(sign * 2 * (i == axis) for i in range(4))
             for axis in range(4) for sign in (-1, 1)]
    units.extend(product((-1, 1), repeat=4))
    signs = list(product((-1, 1), repeat=3))
    factors = {}
    for unit in units:
        values = []
        for sign in signs:
            numerator = unit[0] - sum(x * s for x, s in zip(unit[1:], sign))
            value, remainder = divmod(numerator, 2)
            if remainder:
                raise ArithmeticError("Half-integral trace factor")
            values.append(value)
        factors[unit] = values
    rows = []
    for left in units:
        if next(x for x in left if x) < 0:
            continue
        for right in units:
            rows.append(tuple(a*b for a in factors[left] for b in factors[right]))
    return rows


def difference_masks(rows):
    masks = set()
    for left, right in combinations(rows, 2):
        masks.add(sum(1 << i for i, (a, b) in enumerate(zip(left, right)) if a != b))
    return masks


def rule_out_seven(masks):
    # XOR shifts of the six sign bits permute the rows. Fix the first suffix at
    # zero. Its remaining six partners can be split into two triples.
    triples = list(combinations(range(1, 64), 3))
    width = (len(triples) + 7) // 8
    containing = [bytearray(width) for _ in range(64)]
    triple_masks = []
    for i, triple in enumerate(triples):
        triple_masks.append(sum(1 << j for j in triple))
        for j in triple:
            containing[j][i // 8] |= 1 << (i % 8)
    containing = [int.from_bytes(bits, "little") for bits in containing]

    constraints = []
    for mask in sorted((v for v in masks if v & 1 == 0), key=int.bit_count):
        # Every partner triple in hits separates this pair of rows.
        hits = 0
        for j in range(1, 64):
            if mask & (1 << j):
                hits |= containing[j]
        constraints.append((mask, hits))

    all_triples = (1 << len(triples)) - 1
    for first in triple_masks:
        partners = all_triples
        for mask, hits in constraints:
            if first & mask == 0:
                partners &= hits
                if not partners:
                    break
        if partners:
            raise ArithmeticError("A design with at most seven settings distinguishes every row")
    return len(triples)


def main():
    rows = trace_rows()
    check("Distinct candidate rows", len(set(rows)), 288)
    design = (5, 12, 19, 30, 32, 42, 49, 63)
    prefixes = [len({tuple(row[i] for i in design[:n]) for row in rows})
                for n in range(1, len(design) + 1)]
    check("Distinct signatures by prefix", prefixes, [7, 27, 73, 111, 161, 240, 270, 288])
    masks = difference_masks(rows)
    check("Distinct row-pair masks", len(masks), 7649)
    check("First triples with no possible partner", rule_out_seven(masks), 39711)


if __name__ == "__main__":
    main()
