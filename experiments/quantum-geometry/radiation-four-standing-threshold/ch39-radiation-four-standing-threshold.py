"""Exact first loss of ellipticity and two mixed rays for four standing modes."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
from fractions import Fraction as Q
from math import prod
def cosine(amplitude,frequency, FourierPolynomial):
    powers=[0]*8
    powers[amplitude]=1
    return FourierPolynomial({tuple(powers+[frequency]):Q(1,2),tuple(powers+[-frequency]):Q(1,2)})

def trace(X, FourierPolynomial):
    u = cosine(0, 1, FourierPolynomial)
    w = cosine(1, 1, FourierPolynomial)
    for mode in range(2, 5):
        u += cosine(2 * (mode - 1), mode, FourierPolynomial)
        w += cosine(2 * (mode - 1) + 1, mode, FourierPolynomial)
    du,ddu=u.d(),u.d().d()
    T1=-X/2*ddu
    p=w-T1
    C1=-Q(2,3)*w.d()
    R2=X*(4*u*ddu+Q(7,2)*du*du)
    B2=Q(1,3)*(p*p-T1*T1)-Q(1,2)*R2-X*Q(1,8)*C1*C1
    T2=-Q(1,2)*B2
    C2=p*du-Q(2,3)*T2.d()
    R3=X*(-4*u*u*ddu-7*u*du*du)
    B3=-Q(2,3)*T1*T2-Q(1,2)*R3-X*Q(1,8)*(2*C1*C2-2*u*C1*C1)
    T3=-Q(1,2)*B3
    C3=-Q(2,3)*T3.d()
    R4=X*(Q(8,3)*u*u*u*ddu+7*u*u*du*du)
    B4=-Q(1,3)*(2*T1*T3+T2*T2)-Q(1,2)*R4
    B4=B4-X*Q(1,8)*(2*C1*C3+C2*C2-4*u*C1*C2+2*u*u*C1*C1)
    B4=B4-X*X*Q(1,768)*C1*C1*C1*C1
    return B3.mean(),B4.mean()

def tables(FourierPolynomial, interpolate):
    samples=[trace(Q(i), FourierPolynomial) for i in range(5)]
    output=[]
    for d in (0,1):
        result={}
        monomials=set().union(*(s[d] for s in samples))
        for m in sorted(monomials):
            c=interpolate([s[d].get(m,Q(0)) for s in samples[:4]])
            assert sum(x*4**i for i,x in enumerate(c))==samples[4][d].get(m,Q(0))
            if any(c):result[m]=c
        output.append(result)
    return output

def evaluate(table, X, direction):
    return sum(sum(c*X**i for i,c in enumerate(row))*
               prod(a**n for a,n in zip(direction,m))
               for m,row in table.items())



PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "three": ("radiation-three-standing-threshold-obstruction", "c41ee8757f3dff6fe377a5d0f889e8456ee3de73d1805123ff141fa9387ad274"),
    "jet": ("marked-radiation-quartic-jet", "b9d29af85a2245c662c3763185a30299c507f0bef191d4ebb9c100fa8d86215c"),
    "single": ("radiation-single-standing-quartic", "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"),
    "critical": ("radiation-three-standing-critical-geometry", "b8fa32882b910738b162d6117015fb958e1ce12abdfbe4317d33d554ef00e2a0"),
}
ODD_TRANSLATION = (-1, -1, 1, 1, -1, -1, 1, 1)
WITNESS = (100, 3, 1, 6, -10, 0, 0, 44)


def check_trace(cubic, quartic, evidence):
    two = evidence["two"]
    for table, previous in zip((cubic, quartic), evidence["three"]["tables"](
            two["FourierPolynomial"], two["interpolate"])):
        assert {m[:6]: row for m, row in table.items() if not any(m[6:])} == previous
        assert all(prod(sign**degree for sign, degree in zip(ODD_TRANSLATION, m)) == 1
                   for m in table)
    for mode in range(1, 5):
        for j, row in enumerate(evidence["single"]["ROWS"]):
            powers = [0] * 8
            powers[2 * (mode - 1)] = 4 - j
            powers[2 * (mode - 1) + 1] = j
            assert quartic[tuple(powers)] == tuple(
                -Q(c, 746496) * mode**(2*i) for i, c in enumerate(row))
    evidence["single"]["check_sturm"]()
    assert 16 * Q(1, 350) < Q(109821495, 10**9)

    jet = evidence["jet"]
    directions = (WITNESS, (1, 2, 3, -1, -2, 1, 2, -2),
                  (3, 2, -4, 1, -1, 3, -2, 1), (-2, 1, 3, 2, -1, -3, 2, 1))
    times = (Q(1), Q(2), Q(3), Q(1, 20))
    for time in times:
        X = time*time
        background = jet["Slice"](1/time, Q(1))
        momentum_scale = background.mass_volume * background.h
        for v in directions:
            shape = jet["cosine"]({n: Q(v[2*(n-1)]) for n in range(1, 5)})
            momentum = jet["cosine"]({n: momentum_scale *
                (Q(v[2*n-1])+X*n*n*Q(v[2*n-2], 2)) for n in range(1, 5)})
            trace_jet = jet["solve_trace_jet"](background, shape, momentum)
            for degree, table in ((3, cubic), (4, quartic)):
                assert -2*trace_jet[degree].mean()/momentum_scale == evaluate(table, X, v)
    assert evaluate(quartic, Q(1, 350), WITNESS) == Q(321934410269251, 400075200000)
    print("independent physical trace reconstructions", len(directions)*len(times))
    print("strict earlier witness", evaluate(quartic, Q(1, 350), WITNESS))


def scaled_polynomial(quartic):
    result = {}
    for m, row in quartic.items():
        for power, coefficient in enumerate(row):
            if coefficient:
                exponent = 4 * power - sum(m[::2])
                assert 0 <= exponent <= 12
                result[(exponent,) + m] = -coefficient
    return result


def root_enclosure(poly, doc, tools):
    interval = tools["Interval"]
    derivative, value = tools["polynomial_derivative"], tools["polynomial_value"]
    restricted = defaultdict(Q)
    for powers, coefficient in poly.items():
        restricted[(powers[0],) + powers[2:]] += coefficient
    equations = [restricted] + [derivative(restricted, i) for i in range(1, 8)]
    jacobian = [[derivative(f, j) for j in range(8)] for f in equations]
    center = list(map(Q, doc["center"]))
    radius = Q(doc["radius"])
    box = [interval(x-radius, x+radius) for x in center]
    inverse = [[Q(v, doc["inverse_denominator"]) for v in row] for row in doc["inverse"]]
    jac = [[value(f, box) for f in row] for row in jacobian]
    residual = [[interval(int(i == j)) - sum(inverse[i][k]*jac[k][j] for k in range(8))
                 for j in range(8)] for i in range(8)]
    contraction = max(sum(v.abs_upper() for v in row) for row in residual)
    at_center = [value(f, list(map(interval, center))) for f in equations]
    displacement = max(sum(inverse[i][k]*at_center[k] for k in range(8)).abs_upper()
                       for i in range(8))
    assert contraction < Q(1, 2) and displacement+contraction*radius < radius
    print("exact root contraction", float(contraction), "displacement", float(displacement))
    return box


def change_coordinates(coefficients, ray, axis_scale, interval):
    """Use the two null lines as the first and last coordinate axes."""
    substitutions = []
    for i, sign in enumerate(ODD_TRANSLATION):
        row = [(0, ray[i]*axis_scale), (7, ray[i]*axis_scale*sign)]
        if 0 < i < 7:
            row.append((i, interval(1)))
        substitutions.append(row)
    # The complementary minor in the first and last original rows is 2*ray[7].
    assert ray[7].low > 0
    out = defaultdict(interval)
    zero = (0,) * 8
    for m, coefficient in coefficients.items():
        row = {zero: coefficient}
        for i, degree in enumerate(m):
            for _ in range(degree):
                next_row = defaultdict(interval)
                for powers, weight in row.items():
                    for j, factor in substitutions[i]:
                        target = list(powers)
                        target[j] += 1
                        next_row[tuple(target)] += weight*factor
                row = next_row
        for powers, weight in row.items():
            out[powers] += weight
    return out


def quadratic_products(exclude_null_squares):
    monomials = []
    for i, j in combinations_with_replacement(range(8), 2):
        if exclude_null_squares and i == j and i in (0, 7):
            continue
        powers = [0] * 8
        powers[i] += 1
        powers[j] += 1
        monomials.append(tuple(powers))
    pairs = defaultdict(list)
    for i, left in enumerate(monomials):
        for j, right in enumerate(monomials):
            pairs[tuple(a+b for a, b in zip(left, right))].append((i, j))
    return monomials, pairs


def gram(coefficients, monomials, pairs, seed, denominator, interval):
    n = len(monomials)
    entries = combinations_with_replacement(range(n), 2)
    assert seed is None or len(seed) == n*(n+1)//2
    matrix = [[interval(0) for _ in range(n)] for _ in range(n)]
    if seed is not None:
        for (i, j), value in zip(entries, seed):
            matrix[i][j] = matrix[j][i] = interval(Q(value, denominator))
    for m, group in pairs.items():
        correction = (coefficients.get(m, interval(0))-
                      sum(matrix[i][j] for i, j in group))/len(group)
        for i, j in group:
            matrix[i][j] += correction
    return matrix


def at_parameter(poly, s):
    coefficients = defaultdict(type(s))
    for key, coefficient in poly.items():
        power, *m = key
        coefficients[tuple(m)] += coefficient*s**power
    return coefficients


def bernstein_controls(poly, upper):
    from math import comb
    controls = [defaultdict(Q) for _ in range(13)]
    for key, coefficient in poly.items():
        power, *m = key
        for k in range(power, 13):
            controls[k][tuple(m)] += coefficient*upper**power*Q(comb(k, power), comb(12, power))
    return controls


def verify_geometry(poly, cubic, root, seed, tools):
    interval, ldl = tools["Interval"], tools["interval_ldl"]
    s, *projective = root
    ray = [interval(1), *projective]
    S = Q(seed["lower_s"])
    scale = Q(seed["axis_scale"])
    assert S == Q(22799, 100000) and S < s.low
    assert Q("0.00270242788") < s.low**4 < s.high**4 < Q("0.00270242789")
    assert all(ray[i].low > 0 for i in (1, 2, 3, 6, 7))
    assert all(ray[i].high < 0 for i in (4, 5))
    monomials, pairs = quadratic_products(False)
    reduced_monomials, reduced_pairs = quadratic_products(True)
    denominator = seed["denominator"]
    assert len(monomials) == 36 and len(reduced_monomials) == 34
    full_pivots = []
    for k, control in enumerate(bernstein_controls(poly, S)):
        shifted = change_coordinates(control, ray, scale, interval)
        matrix = gram(shifted, monomials, pairs, seed["controls"][k], denominator, interval)
        full_pivots.append(ldl(matrix))
    print("minimum global Bernstein pivot", float(min(full_pivots)))

    shifted = change_coordinates(at_parameter(poly, s), ray, scale, interval)
    omitted = set(shifted)-set(reduced_pairs)
    # The root and gradient equations force exactly these coefficients to vanish,
    # at both ray axes. The second ray follows by odd translation symmetry.
    assert len(omitted) == 16
    assert all(m[0] >= 3 or m[7] >= 3 for m in omitted)
    assert all(shifted[m].low <= 0 <= shifted[m].high for m in omitted)
    G = gram(shifted, reduced_monomials, reduced_pairs, seed["critical_gram"],
             denominator, interval)
    print("minimum critical 34-dimensional Gram pivot", float(ldl(G)))

    parameter = interval(S, s.high)
    difference = defaultdict(interval)
    for (degree, *m), coefficient in poly.items():
        if degree:
            difference[tuple(m)] -= coefficient*sum(parameter**k*s**(degree-1-k)
                                                      for k in range(degree))
    difference = change_coordinates(difference, ray, scale, interval)
    D = gram(difference, monomials, pairs, None, denominator, interval)
    axes = [j for j,m in enumerate(monomials) if m[0] == 2 or m[7] == 2]
    rest = [j for j in range(36) if j not in axes]
    a, b = axes
    diagonal_lower = min(D[a][a].low, D[b][b].low)-D[a][b].abs_upper()
    assert diagonal_lower > 0
    determinant = D[a][a]*D[b][b]-D[a][b]*D[a][b]
    assert determinant.low > 0
    inverse = [[D[b][b]/determinant, -D[a][b]/determinant],
               [-D[a][b]/determinant, D[a][a]/determinant]]
    dmax = s.high-S
    schur = []
    for i, k in enumerate(rest):
        row = []
        for j, l in enumerate(rest):
            piece = D[k][l]-sum(D[k][a]*inverse[a_index][b_index]*D[b][l]
                                for a_index, a in enumerate(axes)
                                for b_index, b in enumerate(axes))
            row.append(G[i][j]+dmax*piece)
        schur.append(row)
    print("opening matrix lower bound", float(diagonal_lower))
    print("minimum endpoint Schur pivot", float(ldl(schur)))

    value = tools["polynomial_value"]
    cubic_polynomial = {(i,)+m: coefficient for m, row in cubic.items()
                        for i, coefficient in enumerate(row) if coefficient}
    raw = [v if i % 2 == 0 else s*v for i,v in enumerate(ray)]
    cubic_value = value(cubic_polynomial, [s**4]+raw)
    assert Q("0.00000277618") < cubic_value.low <= cubic_value.high < Q("0.00000277620")
    print("certified first X enclosure", float(s.low**4), float(s.high**4))
    print("certified nonzero cubic on both mixed null rays", float(cubic_value.low))


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for key, (name, _) in PINS.items():
        parser.add_argument("--"+key, type=Path, default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--root-seed", type=Path, default=Path(__file__).with_name("root-seed.json"))
    parser.add_argument("--gram-seed", type=Path, default=Path(__file__).with_name("gram-seed.json"))
    args = parser.parse_args()
    evidence = {}
    for key, (_, digest) in PINS.items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    two = evidence["two"]
    cubic, quartic = tables(two["FourierPolynomial"], two["interpolate"])
    assert len(cubic) == 28 and len(quartic) == 134
    check_trace(cubic, quartic, evidence)
    poly = scaled_polynomial(quartic)
    root = root_enclosure(poly, json.loads(args.root_seed.read_text()), evidence["critical"])
    verify_geometry(poly, cubic, root, json.loads(args.gram_seed.read_text()), evidence["critical"])


if __name__ == "__main__":
    main()
