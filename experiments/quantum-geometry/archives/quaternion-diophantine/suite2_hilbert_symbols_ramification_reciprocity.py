"""Local symbols, independent primitive norm-zero scans and split matrices."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

from sympy import Matrix, eye, expand, factorint, symbols

from certification import Records, ball


ALGEBRAS = {
    (-1, -1): (2, "inf"), (-1, -3): (3, "inf"), (-2, -5): (5, "inf"),
    (2, 3): (2, 3), (2, 5): (2, 5), (3, 7): (2, 7),
    (3, 5): (3, 5), (5, 7): (5, 7), (5, 13): (5, 13),
    (2, 7): (), (3, 13): (), (5, 11): (),
    (2, 11): (2, 11),
}


def val_unit(n, p):
    assert n != 0
    exponent = 0
    while n % p == 0:
        exponent += 1
        n //= p
    return exponent, n


def hilbert(a, b, p):
    if p == "inf":
        return -1 if a < 0 and b < 0 else 1
    m, u = val_unit(a, p)
    n, v = val_unit(b, p)
    if p == 2:
        parity = ((u - 1) * (v - 1) // 4 + m * ((v*v - 1) // 8)
                  + n * ((u*u - 1) // 8))
        return 1 - 2 * (parity % 2)
    minus_one = 1 - 2 * (((p - 1) // 2 * m * n) % 2)
    legendre_u = pow(u, (p - 1) // 2, p)
    legendre_v = pow(v, (p - 1) // 2, p)
    assert legendre_u in (1, p-1) and legendre_v in (1, p-1)
    return minus_one * (1 if legendre_u == 1 or n % 2 == 0 else -1) * (
        1 if legendre_v == 1 or m % 2 == 0 else -1
    )


def local_symbols(a, b):
    places = [*sorted(factorint(abs(2*a*b))), "inf"]
    return {p: hilbert(a, b, p) for p in places}


def norm(a, b, q):
    x0, x1, x2, x3 = q
    return x0*x0 - a*x1*x1 - b*x2*x2 + a*b*x3*x3


def multiply(a, b, q, r):
    w, x, y, z = q
    W, X, Y, Z = r
    return (
        w*W + a*x*X + b*y*Y - a*b*z*Z,
        w*X + x*W + b*(z*Y-y*Z),
        w*Y + y*W + a*(x*Z-z*X),
        w*Z + z*W + x*Y-y*X,
    )


def pair_residues(c, d, modulus, step):
    return Counter((c*x*x + d*y*y) % modulus
                   for x, y in product(range(0, modulus, step), repeat=2))


def zero_count(a, b, modulus, step):
    left = pair_residues(1, -a, modulus, step)
    right = pair_residues(-b, a*b, modulus, step)
    return sum(count * right[-r % modulus] for r, count in left.items())


def verify_split(a, b, c):
    zero = (c, 1, 1, 0)
    assert gcd(*zero) == 1 and norm(a, b, zero) == 0
    unit = eye(2)
    i = Matrix([[0, a], [1, 0]])
    j = Matrix([[c, -a], [1, -c]])
    k = i*j
    assert i*i == a*unit and j*j == b*unit and k == -j*i
    basis_determinant = Matrix.hstack(*(m.reshape(4, 1) for m in (unit, i, j, k))).det()
    assert basis_determinant != 0
    coordinates = symbols("x0:4")
    matrix = sum((x*m for x, m in zip(coordinates, (unit, i, j, k), strict=True)),
                 Matrix.zeros(2))
    trace = expand(matrix.trace())
    determinant = expand(matrix.det())
    assert trace == 2*coordinates[0]
    assert expand(determinant - norm(a, b, coordinates)) == 0
    return {
        "primitive_zero": zero, "I": i.tolist(), "J": j.tolist(), "IJ": k.tolist(),
        "basis_determinant": int(basis_determinant),
        "symbolic_trace": str(trace), "symbolic_determinant": str(determinant),
    }


def unit_examples(a, b):
    one = (1, 0, 0, 0)
    i = (0, 1, 0, 0)
    j = (0, 0, 1, 0)
    k = (0, 0, 0, 1)
    if (a, b) == (-1, -1):
        return [tuple(s*x for x in q) for q in (one, i, j, k) for s in (-1, 1)] + [
            tuple(Fraction(s, 2) for s in signs) for signs in product((-1, 1), repeat=4)
        ]
    # In either quadratic subfield, u^2 = -3. The six roots of unity
    # are ±1, (±1 ± u)/2. For D=3 add the coset i times those six.
    u = j if b == -3 else (0, Fraction(1, 2), 0, Fraction(1, 2))
    assert norm(a, b, u) == 3
    roots = [one, (-1, 0, 0, 0)] + [
        (Fraction(s, 2), *(Fraction(t*x, 2) for x in u[1:]))
        for s, t in product((-1, 1), repeat=2)
    ]
    if b == -3:
        roots += [(a*x1, x0, a*x3, x2) for x0, x1, x2, x3 in roots]
    return roots


def main():
    records = Records("suite2")
    for (a, b), expected in ALGEBRAS.items():
        key = f"algebra/({a},{b})"
        symbols_by_place = local_symbols(a, b)
        delta = tuple(p for p, sign in symbols_by_place.items() if sign == -1)
        reciprocity = prod(symbols_by_place.values())
        assert delta == expected and reciprocity == 1 and len(delta) % 2 == 0
        finite = [p for p in delta if p != "inf"]
        discriminant = prod(finite)
        records.exact(key, {
            "local_symbols": list(symbols_by_place.items()),
            "odd_primes_outside_ab": 1, "ramified_places": delta,
            "hilbert_product": reciprocity, "reduced_discriminant": discriminant,
        })
        for p in finite:
            modulus = 16 if p == 2 else p*p
            all_zeros = zero_count(a, b, modulus, 1)
            nonprimitive = zero_count(a, b, modulus, p)
            assert all_zeros == nonprimitive
            records.exact(f"{key}/primitive/p={p}", {
                "modulus": modulus, "residue_quadruples": modulus**4,
                "all_zeros": all_zeros, "nonprimitive_zeros": nonprimitive,
                "primitive_zeros": all_zeros - nonprimitive,
            })
        if "inf" in delta:
            mass = Fraction(prod(p-1 for p in finite), 12)
            units = unit_examples(a, b)
            unit_set = set(units)
            assert len(unit_set) == len(units) == 2/mass
            assert all(multiply(a, b, q, r) in unit_set for q, r in product(units, repeat=2))
            assert all(norm(a, b, q) == 1 for q in units)
            assert {2: 24, 3: 12, 5: 6}[discriminant] == len(units)
            records.exact(f"{key}/mass", {
                "eichler_mass": mass, "right_ideal_class_number": 1,
                "unit_count": len(units), "unit_count_modulo_sign": len(units)//2,
                "unit_coordinates": units,
            })
            records.interval(f"{key}/eichler_mass", ball(mass))
        if not delta:
            c = {(2, 7): 3, (3, 13): 4, (5, 11): 4}[a, b]
            records.exact(f"{key}/split", verify_split(a, b, c))
    records.write()


if __name__ == "__main__":
    main()
