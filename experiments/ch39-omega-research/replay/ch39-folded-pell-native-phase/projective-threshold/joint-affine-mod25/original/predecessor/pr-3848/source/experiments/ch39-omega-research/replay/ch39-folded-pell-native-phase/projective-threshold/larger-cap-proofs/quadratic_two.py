"""Exact replay for one larger-cap Pell quadratic."""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, prod

COEFFICIENTS = (34549756707872232, 14840982594510168, -34894857571472947)
LUCAS = {
    190488818064682284670169: (3, (2, 2, 2, 347, 3761, 18245118647613713)),
    18245118647613713: (3, (2, 2, 2, 2, 31, 4397, 25693, 325607)),
}


@lru_cache(maxsize=None)
def prime(p):
    if p < 10**6:
        return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))
    g, factors = LUCAS[p]
    return (prod(factors) == p - 1 and all(prime(q) for q in set(factors))
            and pow(g, p - 1, p) == 1
            and all(gcd(pow(g, (p - 1) // q, p) - 1, p) == 1 for q in set(factors)))


def polynomial(x):
    a, b, d = COEFFICIENTS
    return (a * x + b) * x + d


def square_orbit(start, p):
    values = set()
    while start not in values:
        values.add(start)
        start = start * start % p
    return values


def zero_certificates(gates, seed, reader):
    def first_shape(gate):
        return tuple(sorted(abs(sum(x * y for x, y in zip(row, seed))) for row in gate))

    assert Counter(map(first_shape, gates)) == {(2, 2, 4, 4): 48, (0, 0, 2, 6): 16}
    for gate in gates:
        dense = all(abs(x) == 1 for row in gate for x in row)
        monomial = (
            all(sorted(map(abs, row)) == [0, 0, 0, 2] for row in gate)
            and all(sorted(map(abs, col)) == [0, 0, 0, 2] for col in zip(*gate))
        )
        assert dense != monomial
    assert sorted(reader[i][i] for i in range(4)) == [-1, -1, 1, 1]

    obstructions = {}
    for p in (351077, 35531):
        assert prime(p) and polynomial(0) % p == 0 and gcd(p, 2 * 9 * 19 * 171 * 196) == 1
        forbidden = (p - 1, -19 * pow(9, -1, p) % p, -9 * pow(19, -1, p) % p)
        data = {"root": 0, "M_at_root": polynomial(0), "M_at_root_over_p": polynomial(0) // p,
                "forbidden_ratios": forbidden}
        if p == 351077:
            exponent = (p - 1) // 4
            start_powers = [pow(r, exponent, p) for r in (16, 81)]
            forbidden_powers = [pow(r, exponent, p) for r in forbidden]
            assert start_powers == [1, 1] and 1 not in forbidden_powers
            data.update(exponent=exponent, start_powers=start_powers, forbidden_powers=forbidden_powers)
        else:
            orbits = [square_orbit(r, p) for r in (16, 81)]
            assert all(orbit.isdisjoint(forbidden) for orbit in orbits)
            data["squaring_orbit_sizes"] = list(map(len, orbits))
        obstructions[p] = data
    return obstructions


def singular_checks():
    a, b, d = COEFFICIENTS
    factors = {2: 5, 3: 4, 5: 1, 7: 1, 31: 1, 9413: 1, 190488818064682284670169: 1}
    discriminant = b * b - 4 * a * d
    assert all(prime(p) for p in factors)
    assert prod(p**exponent for p, exponent in factors.items()) == discriminant
    finite = {}
    for p, exponent in factors.items():
        if a % p == 0:
            assert b % p == 0 and d % p != 0
            continue
        h = -b * pow(2 * a, -1, p) % p
        value = polynomial(h)
        assert exponent == 1 and value % p == (2 * a * h + b) % p == 0
        assert value % (p * p) != 0
        finite[p] = {"root": h, "M_at_root_over_p_mod_p": value // p % p, "lifts_mod_p_squared": 0}
    assert a == 2**3 * 3**2 * 1117**2 * 10453 * 36793
    infinity = {}
    for p in (2, 3, 1117, 10453, 36793):
        assert prime(p) and a % p == 0
        infinity[p] = {"derivative_of_reciprocal_mod_p": b % p, "singular": b % p == 0}
    return {"discriminant": discriminant, "discriminant_factorization": factors,
            "finite_singular_roots": finite, "no_affine_root": [2, 3],
            "homogeneous_infinity_roots": infinity}


def verify(model, coefficients):
    assert tuple(coefficients) == COEFFICIENTS
    return {
        "zero_retention_exclusions": zero_certificates(
            model["gates_twice"], model["seed_vector"], model["bell"]
        ),
        "singular_roots": singular_checks(),
    }
