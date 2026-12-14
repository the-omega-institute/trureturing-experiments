"""Check the two rational zero-retention certificates from R584."""
from collections import Counter
from math import isqrt

DEN = 4489779678692006871766215
NUM = 3649736977037236151068003


def prime_certificate(p, order_of_character):
    bound = isqrt(p)
    assert p > 2 and p % 2 and all(p % d for d in range(3, bound + 1, 2))
    assert NUM % p == 0 and DEN % p != 0
    assert (p - 1) % order_of_character == 0
    exponent = (p - 1) // order_of_character

    ratios = (16, 81)
    forbidden = (p - 1, -9 * pow(19, -1, p) % p, -19 * pow(9, -1, p) % p)
    assert [pow(r, exponent, p) for r in ratios] == [1, 1]
    characters = [pow(r, exponent, p) for r in forbidden]
    assert all(x != 1 for x in characters)
    assert all(x % p for x in (2, 4, 5, 9, 14, 16, 19))
    return {
        "modulus": p, "retention_residue": 0, "prime_trial_division_through": bound,
        "numerator_quotient": NUM // p, "denominator_residue": DEN % p,
        "character_exponent": exponent, "initial_ratio_characters": [1, 1],
        "forbidden_ratios": forbidden, "forbidden_ratio_characters": characters,
    }


def verify(model, coefficients):
    assert coefficients == [DEN, -NUM]
    assert NUM == 2290493 * 139187639 * 11448060889
    gates, seed, reader = model["gates_twice"], model["seed_vector"], model["bell"]
    assert tuple(reader[i][i] for i in range(4)) == (1, -1, -1, 1)
    shapes = Counter()
    monomial_count = 0
    for gate in gates:
        magnitudes = [tuple(x*x for x in row) for row in gate]
        if not all(row == (1, 1, 1, 1) for row in magnitudes):
            assert all(sorted(row) == [0, 0, 0, 4] for row in magnitudes)
            assert sorted(row.index(4) for row in magnitudes) == [0, 1, 2, 3]
            monomial_count += 1
        shape = tuple(sorted(abs(sum(x*w for x, w in zip(row, seed))) for row in gate))
        shapes[shape] += 1
    assert monomial_count == 32
    assert shapes == {(2, 2, 4, 4): 48, (0, 0, 2, 6): 16}
    return {"certificates": [prime_certificate(2290493, 4), prime_certificate(11448060889, 8)]}
