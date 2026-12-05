from itertools import combinations, product
from math import gcd

import sympy as sp
from flint import arb

from certification import Records, ball, conjugate, dot, hamilton

Q = sp.Rational
IDENTITY = (1, 0, 0, 0)
BASIS = [tuple(int(i == j) for i in range(4)) for j in range(4)]


def primitive(coords):
    divisor = gcd(*coords)
    assert divisor > 0
    return tuple(t//divisor for t in coords)


def lift(u):
    a, x, y, z = u
    s = x*x + y*y + z*z
    return primitive((a*a-s, 2*a*x, 2*a*y, 2*a*z, a*a+s))


def spin_mul(a, b):
    result = primitive((*hamilton(a[:4], b[:4]), a[4]*b[4]))
    assert dot(result[:4], result[:4]) == result[4]**2 and result[4] > 0
    return result


def k_proj(p, q):
    return Q(dot(p, q)**2, dot(p, p)*dot(q, q))


def k_spin(a, b):
    rs = a[4]*b[4]
    return Q(rs+dot(a[:4], b[:4]), 2*rs)


def check_gram(records, name, points, kernel, expected_rank):
    gram = sp.Matrix([[kernel(p, q) for q in points] for p in points])
    minors = [gram[:i, :i].det() for i in range(1, expected_rank+1)]
    determinant = gram.det()
    rank = gram.rank()
    assert all(m > 0 for m in minors) and rank == expected_rank
    assert determinant == (minors[-1] if len(points) == expected_rank else 0)
    for key, value in (("matrix", gram.tolist()), ("minors", minors),
                       ("rank", rank), ("det", determinant)):
        records.exact(f"{name}.{key}", value)
    return gram


def rank_and_orbit(records):
    rays = BASIS + [tuple(x+y for x, y in zip(p, q)) for p, q in combinations(BASIS, 2)]
    rays.append((1, 1, 1, 1))
    assert all(p == primitive(p) and next(x for x in p if x) > 0 for p in rays)
    projectors = [sp.Matrix(p)*sp.Matrix(p).T / dot(p, p) for p in rays]
    pg = check_gram(records, "proj11", rays, k_proj, 10)
    assert all(pg[i,j] == sp.trace(p*q)
               for i, p in enumerate(projectors) for j, q in enumerate(projectors))
    check_gram(records, "proj10", rays[:10], k_proj, 10)
    params = [IDENTITY, *(tuple(x+y for x,y in zip(IDENTITY, u)) for u in BASIS[1:]),
              (3, 1, 1, 1), (1, 1, 1, 1)]
    spinors = [lift(u) for u in params]
    assert spinors == [(*p, 1) for p in BASIS] + [(1, 1, 1, 1, 2), (-1, 1, 1, 1, 2)]
    features = [sp.Matrix([1, *(Q(x,p[4]) for x in p[:4])]) for p in spinors]
    sg = check_gram(records, "spin6", spinors, k_spin, 5)
    assert all(sg[i,j] == features[i].dot(features[j])/2
               for i in range(6) for j in range(6))
    check_gram(records, "spin5", spinors[:5], k_spin, 5)
    for a, b in product(spinors, repeat=2):
        spin_mul(a, b)
        assert k_proj(a[:4], b[:4]) == (2*k_spin(a,b)-1)**2
    for a, b, c in product(spinors, repeat=3):
        spin_mul(spin_mul(a, (*conjugate(b[:4]), b[4])), c)
    records.exact("spin.lift_witnesses", list(zip(params, spinors)))
    records.exact("spin.product_heap_and_kernel_pair_counts", (36, 216, 36))
    point = (*IDENTITY, 1)
    expected = [spinors[4], spinors[5], (-1,0,0,0,1),
                (-1,-1,-1,-1,2), (1,-1,-1,-1,2), point]
    for i, (target, fidelity) in enumerate(zip(expected, map(Q, ("3/4","1/4","0","1/4","3/4","1"))), 1):
        point = spin_mul(point, spinors[4])
        assert point == target and k_spin(point, spinors[0]) == fidelity
        records.exact(f"spin.orbit.{i}", (point, fidelity))


def extension(linear, constant):
    t = sp.Symbol("t")
    modulus = sp.Poly(t*t-linear*t-constant, t, domain=sp.QQ)
    assert modulus.is_irreducible
    return t, lambda p: sp.rem(sp.Poly(p,t,domain=sp.QQ), modulus).as_expr()


def algebraic_rings(records):
    delta, red = extension(0, 2)
    unit = (delta/2, delta/2, 0, 0)
    assert red(dot(unit,unit)) == 1
    # A0,A1 = Z,X and B0,B1 = (Z+X)/sqrt(2),(Z-X)/sqrt(2) on |Phi+>.
    a = [(1,0), (0,1)]
    b = [(delta/2,delta/2), (delta/2,-delta/2)]
    correlations = [red(dot(x,y)) for x,y in product(a,b)]
    chsh = red(sum(correlations[:3])-correlations[3])
    assert chsh == 2*delta and red(chsh**2) == 8
    records.exact("sqrt2.norm_and_CHSH", (1, correlations, chsh, 8))
    value = IDENTITY
    for n in range(1,9):
        value = tuple(map(red, hamilton(value, unit)))
        if n in (2,4,8):
            assert value == {2:(0,1,0,0),4:(-1,0,0,0),8:IDENTITY}[n]
            records.exact(f"sqrt2.rotor_power.{n}", value)
    sqrt2 = arb(2).sqrt()
    assert ball(Q(1414213,10**6)) < sqrt2 < ball(Q(1414214,10**6))
    assert ball(Q(2828427,10**6)) < 2*sqrt2 < ball(Q(2828428,10**6))
    records.exact("sqrt2.isolators", ("(1.414213,1.414214)", "(2.828427,2.828428)"))
    records.interval("sqrt2.delta", sqrt2)
    records.interval("sqrt2.CHSH", 2*sqrt2)

    phi, red = extension(1, 1)
    value = 1
    for n in range(1,21):
        value = red(value*phi)
        norm = red(value*value.subs(phi,1-phi))
        assert value == sp.fibonacci(n-1)+sp.fibonacci(n)*phi and norm == (-1)**n
        records.exact(f"phi.power_norm.{n:02}", (value, norm))
    for name, x, degree, expected in (
        ("pi_over_5", phi/2, 5, -1), ("pi_over_5", phi/2, 10, 1),
        ("pi_over_5", phi/2, 20, 1), ("2pi_over_5", (phi-1)/2, 5, 1),
    ):
        assert red(sp.chebyshevt(degree,x)) == expected
        records.exact(f"phi.chebyshev.{name}.{degree:02}", expected)
    golden = (1+arb(5).sqrt())/2
    for name, value, independent in (
        ("phi", golden, None),
        ("cos_pi_over_5", golden/2, (arb.pi()/5).cos()),
        ("cos_2pi_over_5", (golden-1)/2, (2*arb.pi()/5).cos()),
    ):
        if independent is not None:
            assert value.overlaps(independent)
        records.interval(f"phi.{name}", value)


if __name__ == "__main__":
    records = Records("suite1")
    rank_and_orbit(records)
    algebraic_rings(records)
    records.write()
