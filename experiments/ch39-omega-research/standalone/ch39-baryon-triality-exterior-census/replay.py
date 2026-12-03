"""Count the three-family Standard Model singlets at the saturated dimensions."""

import json
from collections import Counter
from functools import cache
from itertools import permutations, product
from math import factorial, prod


@cache
def partitions(degree, minimum=1):
    if degree == 0:
        return ((),)
    return tuple(
        (size,) + tail
        for size in range(minimum, degree + 1)
        for tail in partitions(degree - size, size)
    )


@cache
def exterior_cycles(degree):
    """Return the signed number of permutations of each cycle type."""
    terms = []
    for cycles in partitions(degree):
        centralizer = prod(
            length**count * factorial(count)
            for length, count in Counter(cycles).items()
        )
        sign = (-1) ** (degree - len(cycles))
        terms.append((cycles, sign * (factorial(degree) // centralizer)))
    return terms


@cache
def color_singlets(cycles):
    """Extract the determinant power from a product of color power sums."""
    weights = Counter({(0, 0, 0): 1})
    for length in cycles:
        updated = Counter()
        for weight, multiplicity in weights.items():
            for color in range(3):
                target = tuple(
                    exponent + length * (axis == color)
                    for axis, exponent in enumerate(weight)
                )
                updated[target] += multiplicity
        weights = updated
    determinant_power, remainder = divmod(sum(cycles), 3)
    if remainder:
        return 0
    total = 0
    for order in permutations(range(3)):
        inversions = sum(a > b for i, a in enumerate(order) for b in order[i + 1:])
        target = tuple(determinant_power + axis - order[axis] for axis in range(3))
        total += (-1)**inversions * weights[target]
    return total


@cache
def doublet_singlets(cycles):
    weights = Counter({0: 1})
    for length in cycles:
        updated = Counter()
        for weight, multiplicity in weights.items():
            updated[weight + length] += multiplicity
            updated[weight - length] += multiplicity
        weights = updated
    return weights[0] - weights[2]


def singlets(occupations, families):
    """The field order is Q†, uᶜ, dᶜ, L†, eᶜ."""
    numerator = 0
    for terms in product(*(exterior_cycles(degree) for degree in occupations)):
        cycles, signed_sizes = zip(*terms)
        q, u, d, lepton_doublet, charged_lepton = cycles
        color = tuple(sorted(q + u + d))
        weak_and_dotted = tuple(sorted(q + lepton_doublet))
        undotted = tuple(sorted(u + d + charged_lepton))
        numerator += (
            prod(signed_sizes)
            * families ** sum(map(len, cycles))
            * color_singlets(color)
            * doublet_singlets(weak_and_dotted)**2
            * doublet_singlets(undotted)
        )
    denominator = prod(map(factorial, occupations))
    count, remainder = divmod(numerator, denominator)
    if remainder or count < 0:
        raise ArithmeticError(f"Invalid singlet multiplicity for {occupations}")
    return count


def saturated_sector(antileptons, families):
    rows = []
    for charged_leptons in range(antileptons + 1):
        lepton_doublets = antileptons - charged_leptons
        # Hypercharge zero gives q + 2u = 6 + antileptons + charged_leptons.
        target = 6 + antileptons + charged_leptons
        for up_antiquarks in range(10):
            quark_doublets = target - 2 * up_antiquarks
            down_antiquarks = 9 - quark_doublets - up_antiquarks
            if min(quark_doublets, down_antiquarks) >= 0:
                occupations = (
                    quark_doublets, up_antiquarks, down_antiquarks,
                    lepton_doublets, charged_leptons,
                )
                rows.append([*occupations, singlets(occupations, families)])
    return {"total": sum(row[-1] for row in rows), "rows": rows}


def main():
    families = 3
    qqql = singlets((3, 0, 0, 1, 0), families)
    # For common shell character r=1 the Q and L exponents are 0 and 2.
    qqql_f_exponent = (3 * 0 + 2) % 3
    result = {
        "families": families,
        "row_fields": ["Q†", "uᶜ", "dᶜ", "L†", "eᶜ", "singlets"],
        "d6_B1_L1_QQQL": {
            "gauge_and_lorentz": qqql,
            "F_exponent": qqql_f_exponent,
            "F_invariant": qqql if qqql_f_exponent == 0 else 0,
        },
        "d15_B-3_L-1": saturated_sector(1, families),
        "d18_B-3_L-3": saturated_sector(3, families),
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
