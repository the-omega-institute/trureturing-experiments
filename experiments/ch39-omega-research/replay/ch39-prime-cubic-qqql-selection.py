"""Exact replay of the order-three magnetic translation and QQQL counts."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json


ORDER = 3
FAMILIES = range(ORDER)
WEIGHTS = ((1, 2), (1, -1), (1, 0), (1, -3), (-1, -2), (-1, 1), (-1, 3))
PAIRINGS = (
    ((0, 1), (2, 3)),
    ((1, 2), (0, 3)),
    ((2, 0), (1, 3)),
)
COLOR_ORDERS = tuple(permutations(range(3)))
LABELS = tuple(product(FAMILIES, repeat=4))


def contraction_numerator(t, q, k):
    """Return 3 times the contraction of q*z + k*lambda with t/3."""
    a, b, c, d = t
    return (-q * b - k * c, q * a, k * a - 3 * q * d, 3 * q * c)


def admits_lift(t, q, k):
    return all(x % ORDER == 0 for x in contraction_numerator(t, q, k))


def epsilon_assignments(pairing):
    for first, second in product(range(2), repeat=2):
        values = [0] * 4
        for (a, b), bit in zip(pairing, (first, second)):
            values[a] = bit
            values[b] = 1 - bit
        yield values, (-1) ** (first + second)


def grassmann_polynomial(labels, weak_pairing, spin_pairing):
    polynomial = Counter()
    for (weak, weak_sign), (spin, spin_sign) in product(
        epsilon_assignments(weak_pairing), epsilon_assignments(spin_pairing)
    ):
        slots = tuple(zip(labels, weak, spin))
        for colors in COLOR_ORDERS:
            # The color sign and the reordering sign of the three Q fields
            # cancel. The L field follows the three color-ordered Q fields.
            monomial = tuple(slots[index] for index in colors) + (slots[3],)
            polynomial[monomial] += weak_sign * spin_sign
    return {key: value for key, value in polynomial.items() if value}


def rank(vectors):
    pivots = {}
    for polynomial in vectors:
        row = {key: Fraction(value) for key, value in polynomial.items()}
        while row:
            key = min(row)
            coefficient = row[key]
            if key not in pivots:
                pivots[key] = {k: v / coefficient for k, v in row.items()}
                break
            for k, v in pivots[key].items():
                updated = row.get(k, 0) - coefficient * v
                if updated:
                    row[k] = updated
                else:
                    row.pop(k, None)
    return len(pivots)


def main():
    # The neutral-lepton B line already requires 3t to be integral.
    translations = tuple(product(FAMILIES, repeat=4))
    flavor_translations = [t for t in translations if admits_lift(t, 1, 0)]
    common_translations = [
        t for t in flavor_translations if all(admits_lift(t, *w) for w in WEIGHTS)
    ]
    assert flavor_translations == [(0, 0, c, d) for c, d in product(FAMILIES, repeat=2)]
    assert common_translations == [(0, 0, 0, d) for d in FAMILIES]
    for q, k in WEIGHTS:
        complementary = (0, -k * q, 1, 0)
        assert admits_lift(complementary, q, k)
        # This lift need only exist on the individual line. Its commutator
        # with the common translation in direction 4 yields a primitive root.
        assert contraction_numerator(complementary, q, k)[3] % 9 == 3 * (q % 3)

    ordered = {}
    for sign in (1, -1):
        neutral = {labels for labels in LABELS if sign * sum(labels) % ORDER == 0}
        stable = {
            labels
            for labels in neutral
            if all(tuple((j + shift) % ORDER for j in labels) in neutral for shift in FAMILIES)
        }
        assert len(neutral) == 27 and not stable
        ordered[str(sign)] = {"clock_invariants": len(neutral), "clock_shift_invariants": len(stable)}

    polynomials = [[], [], []]
    for labels in LABELS:
        for weak, spin in product(PAIRINGS, repeat=2):
            polynomials[sum(labels) % ORDER].append(grassmann_polynomial(labels, weak, spin))
    ranks = [rank(vectors) for vectors in polynomials]
    assert ranks == [19, 19, 19]
    witness = grassmann_polynomial((0, 0, 0, 0), PAIRINGS[0], PAIRINGS[0])
    # Tuple order is Q colors 0,1,2 followed by L. Each slot is (family, weak, spin).
    witness_key = ((0, 0, 0), (0, 1, 1), (0, 0, 0), (0, 1, 1))
    assert len(witness) == 36 and witness[witness_key] == 4

    print(json.dumps({
        "translation_numerators_denominator_3": {
            "B": flavor_translations,
            "common_seven_weights": common_translations,
        },
        "ordered_tensor_invariants_by_charge_sign": ordered,
        "QQQL_grassmann_ranks_by_clock_weight": ranks,
        "conjugate_grassmann_ranks_by_clock_weight": [ranks[(-k) % ORDER] for k in FAMILIES],
        "QQQL_full_heisenberg_invariants_under_uniform_charge": 0,
        "QQQL_conjugate_full_heisenberg_invariants_under_uniform_charge": 0,
        "QQQL_zero_character_same_family_witness": {
            "grassmann_monomial_count": len(witness),
            "coefficient": witness[witness_key],
            "monomial": witness_key,
        },
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
