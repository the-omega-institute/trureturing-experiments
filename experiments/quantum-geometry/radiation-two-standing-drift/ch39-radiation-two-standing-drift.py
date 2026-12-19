"""Exact two-standing-mode radiation coefficients and polynomial drift certificate."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from pathlib import Path
from runpy import run_path


class FourierPolynomial:
    # Keys are four amplitude exponents followed by the signed spatial frequency.
    def __init__(self, terms):
        self.terms = {monomial: Q(value) for monomial, value in terms.items() if value}

    def __add__(self, other):
        result = defaultdict(Q, self.terms)
        for monomial, value in other.terms.items():
            result[monomial] += value
        return FourierPolynomial(result)

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        if not isinstance(other, FourierPolynomial):
            return FourierPolynomial({m: v * other for m, v in self.terms.items()})
        result = defaultdict(Q)
        for (m, v), (n, w) in product(self.terms.items(), other.terms.items()):
            result[tuple(a + b for a, b in zip(m, n))] += v * w
        return FourierPolynomial(result)

    __rmul__ = __mul__

    def d(self):
        # An ordinary spatial derivative additionally contributes i.
        return FourierPolynomial({m: v * m[-1] for m, v in self.terms.items()})

    def mean(self):
        return {m[:-1]: v for m, v in self.terms.items() if m[-1] == 0}


def cosine(amplitude, frequency):
    powers = [0] * 4
    powers[amplitude] = 1
    return FourierPolynomial({
        tuple(powers + [frequency]): Q(1, 2),
        tuple(powers + [-frequency]): Q(1, 2),
    })


def trace_coefficients(X):
    u = cosine(0, 1) + cosine(2, 2)
    w = cosine(1, 1) + cosine(3, 2)
    du, ddu = u.d(), u.d().d()

    T1 = -X / 2 * ddu
    p = w - T1
    C1 = -Q(2, 3) * w.d()
    R2 = X * (4 * u * ddu + Q(7, 2) * du * du)
    B2 = Q(1, 3) * (p * p - T1 * T1) - Q(1,2) * R2
    B2 = B2 - X * Q(1, 8) * C1 * C1
    T2 = -Q(1, 2) * B2

    C2 = p * du - Q(2, 3) * T2.d()
    R3 = X * (-4 * u * u * ddu - 7 * u * du * du)
    B3 = -Q(2, 3) * T1 * T2 - Q(1, 2) * R3
    B3 = B3 - X * Q(1, 8) * (2 * C1 * C2 - 2 * u * C1 * C1)
    T3 = -Q(1, 2) * B3

    C3 = -Q(2, 3) * T3.d()
    R4 = X * (Q(8, 3) * u * u * u * ddu + 7 * u * u * du * du)
    B4 = -Q(1, 3) * (2 * T1 * T3 + T2 * T2) - Q(1, 2) * R4
    B4 = B4 - X * Q(1, 8) * (
        2 * C1 * C3 + C2 * C2 - 4 * u * C1 * C2 + 2 * u * u * C1 * C1)
    B4 = B4 - X * X * Q(1, 768) * C1 * C1 * C1 * C1
    return B3.mean(), B4.mean()


def interpolate(values):
    # Polynomials in X of degree at most three, at X=0,1,2,3.
    v0, v1, v2, v3 = values
    c3 = (v3 - 3*v2 + 3*v1 - v0) / 6
    c2 = (v2 - 2*v1 + v0) / 2 - 3*c3
    c1 = v1 - v0 - c2 - c3
    return v0, c1, c2, c3


def tables():
    points = [trace_coefficients(Q(i)) for i in range(5)]
    result = []
    for degree in (0, 1):
        monomials = set().union(*(sample[degree].keys() for sample in points))
        table = {}
        for monomial in sorted(monomials):
            row = interpolate([sample[degree].get(monomial, Q(0)) for sample in points[:4]])
            assert sum(value * 4**i for i, value in enumerate(row)) == points[4][degree].get(monomial, Q(0))
            if any(row):
                table[monomial] = row
        result.append(table)
    cubic, quartic = result
    assert len(cubic) == 6 and len(quartic) == 19
    pure = (
        (0, -Q(1,16), -Q(307,1536), Q(55,1152)),
        (0, 0, -Q(77,576), -Q(77,3456)),
        (0, Q(29,288), Q(5,1152), Q(5,1728)),
        (0, Q(1,108), Q(1,432), -Q(1,15552)),
        (-Q(1,288), Q(1,2592), -Q(1,5184), -Q(1,46656)),
    )
    for j, row in enumerate(pure):
        assert quartic[(4-j,j,0,0)] == row
        assert quartic[(0,0,4-j,j)] == tuple(value * 4**i for i,value in enumerate(row))
    assert cubic[(2,0,1,0)] == (0,Q(3,8),Q(3,4),0)
    for degree, table in ((3,cubic), (4,quartic)):
        print("degree", degree, "amplitude monomial and coefficients of 1,X,X²,X³")
        for monomial, row in table.items():
            print(monomial, *(str(v) for v in row))
    return {monomial + (i,): value for monomial, row in quartic.items()
            for i, value in enumerate(row) if value}


def drift(table, c):
    result = defaultdict(Q)
    for monomial, value in table.items():
        result[monomial] += (2 * monomial[4] - c) * value
        # Compute the time derivative at fixed normalized curvature quadratures.
        for a, w in ((0, 1), (2, 3)):
            if monomial[a]:
                result[monomial] -= 2 * monomial[a] * value
                powers = list(monomial)
                powers[a] -= 1
                powers[w] += 1
                result[tuple(powers)] -= Q(2, 3) * monomial[a] * value
            if monomial[w]:
                result[monomial] += monomial[w] * value
                powers = list(monomial)
                powers[w] -= 1
                powers[a] += 1
                result[tuple(powers)] += 3 * monomial[w] * value
    return {m: v for m, v in result.items() if v}


def bernstein_chart(table, fixed_axis, X_low, X_high):
    # Set the largest absolute amplitude coordinate to +1 by the global sign
    # symmetry. Affinely map the remaining three coordinates and X to [0,1].
    powers = defaultdict(Q)
    for monomial, value in table.items():
        key = tuple(monomial[i] for i in range(4) if i != fixed_axis)
        powers[key + (monomial[4],)] += value
    intervals = [(Q(-1), Q(1))] * 3 + [(X_low, X_high)]
    return bernstein_box(powers, intervals, (4, 4, 4, 3))


def bernstein_box(powers, intervals, degrees):
    """Convert power coefficients to a tensor Bernstein polynomial on a box."""
    for axis, (low, high) in enumerate(intervals):
        new = defaultdict(Q)
        for monomial, value in powers.items():
            for j in range(monomial[axis] + 1):
                key = list(monomial)
                key[axis] = j
                new[tuple(key)] += (
                    value * comb(monomial[axis], j)
                    * low**(monomial[axis] - j) * (high-low)**j)
        powers = {m: v for m, v in new.items() if v}
    coefficients = dict(powers)
    for axis, degree in enumerate(degrees):
        lines = defaultdict(list)
        for index in product(*(range(j+1) for j in degrees)):
            lines[index[:axis] + index[axis+1:]].append(index)
        new = {}
        for line in lines.values():
            for j, index in enumerate(line):
                new[index] = sum(coefficients.get(line[i], Q(0))
                                 * Q(comb(j,i),comb(degree,i)) for i in range(j+1))
        coefficients = new
    return coefficients


def split(coefficients, axis):
    # Exact midpoint de Casteljau subdivision, separately on each tensor line.
    lines = defaultdict(list)
    for index in coefficients:
        lines[index[:axis] + index[axis+1:]].append(index)
    left, right = {}, {}
    for line in lines.values():
        line.sort(key=lambda index: index[axis])
        values = [coefficients[index] for index in line]
        left_values, right_values = [values[0]], [values[-1]]
        while len(values) > 1:
            values = [(a+b)/2 for a,b in zip(values,values[1:])]
            left_values.append(values[0])
            right_values.append(values[-1])
        for index, a, b in zip(line,left_values,reversed(right_values)):
            left[index] = a
            right[index] = b
    return left, right


def certify(table, low, high, label):
    total_leaves = 0
    for fixed_axis in range(4):
        stack = [(0, bernstein_chart(table, fixed_axis, low, high))]
        leaves, max_depth, lower_bound = 0, 0, None
        while stack:
            depth, coefficients = stack.pop()
            least = min(coefficients.values())
            if least > 0:
                leaves += 1
                max_depth = max(max_depth, depth)
                lower_bound = least if lower_bound is None else min(lower_bound, least)
                continue
            assert max(coefficients.values()) > 0
            assert depth < 40, (label, fixed_axis, depth, least)
            # The narrow X interval needs no subdivisions. Cycle the shape axes.
            left, right = split(coefficients, depth % 3)
            stack.extend(((depth+1,left),(depth+1,right)))
        print(label, "chart", fixed_axis, "leaves", leaves, "max depth", max_depth,
              "certified positive lower bound", float(lower_bound))
        total_leaves += leaves
    return total_leaves



JET_SHA = "b9d29af85a2245c662c3763185a30299c507f0bef191d4ebb9c100fa8d86215c"
SINGLE_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"


def check_independent_sources(quartic, jet_path, single_path):
    """Recover the coefficient table independently with the pinned trace jet."""
    assert sha256(jet_path.read_bytes()).hexdigest() == JET_SHA
    assert sha256(single_path.read_bytes()).hexdigest() == SINGLE_SHA
    jet = run_path(str(jet_path))
    single = run_path(str(single_path))
    # Five directions determine each pure binary quartic. Three directions
    # per block determine the bidegree-(2,2) mixed quartic and the cubic.
    pure = ((1,0), (0,1), (1,1), (1,-1), (1,2))
    mixed = ((1,0), (0,1), (1,1))
    vectors = [v+(0,0) for v in pure] + [(0,0)+v for v in pure]
    vectors += [a+b for a,b in product(mixed, repeat=2)]
    count = 0
    for time in map(Q, (1,2,3,4,5)):
        X = time*time
        background = jet["Slice"](1/time,Q(1))
        momentum_scale = background.mass_volume*background.h
        cubic_at_X, _ = trace_coefficients(X)
        for vector in vectors:
            A1,W1,A2,W2 = map(Q,vector)
            shape = jet["cosine"]({1:A1,2:A2})
            momentum = jet["cosine"]({
                1:momentum_scale*(W1+X*A1/2),
                2:momentum_scale*(W2+2*X*A2),
            })
            trace = jet["solve_trace_jet"](background,shape,momentum)
            actual = tuple(-2*trace[degree].mean()/momentum_scale for degree in (3,4))
            expected = (
                sum(value*prod(vector[i]**m[i] for i in range(4))
                    for m,value in cubic_at_X.items()),
                sum(value*X**m[4]*prod(vector[i]**m[i] for i in range(4))
                    for m,value in quartic.items()),
            )
            assert actual == expected
            count += 1
    # The recurrence proves the quartic coefficients have degree at most
    # three in X. Four distinct X determine these polynomials. The fifth
    # supplies an independent replay check.
    print("Independent pinned Fourier trace checks", count)
    for j,row in enumerate(single["ROWS"]):
        for i,c in enumerate(row):
            assert quartic.get((4-j,j,0,0,i),0) == -Q(c,746496)
            assert quartic.get((0,0,4-j,j,i),0) == -Q(c,746496)*4**i
    single["check_sturm"]()


def scaled_blocks(quartic):
    # For s=X^(1/4), use A_i=a_i/s. Each monomial becomes a polynomial
    # in s after the coefficient X-power is combined with its A-powers.
    result = [defaultdict(Q) for _ in range(3)]
    for m,value in quartic.items():
        block = 0 if m[0]+m[1]==4 else 1 if m[2]+m[3]==4 else 2
        power = 4*m[4]-m[0]-m[2]
        assert power >= 0
        result[block][m[:4]+(power,)] += value
    return result


def accumulate_product(result,left,right,factor):
    for a,c in left.items():
        for b,d in right.items():
            m = tuple(x+y for x,y in zip(a,b))
            result[m] += factor*c*d


def product_chart(poly,left_axis,right_axis):
    # Each block has even degree separately. Its maximal absolute
    # coordinate can be set to +1 using its own sign symmetry.
    chart = defaultdict(Q)
    for m,value in poly.items():
        if value:
            key = tuple(m[a] for a in range(5) if a not in (left_axis,right_axis))
            chart[key] += value
    return chart


def max_adjacent_difference(coefficients, degrees, axis):
    result = Q(0)
    for index,value in coefficients.items():
        if index[axis] < degrees[axis]:
            neighbor = list(index)
            neighbor[axis] += 1
            result = max(result,abs(value-coefficients[tuple(neighbor)]))
    return result


def certify_disjunction(mixed, det, mixed_degrees, det_degrees):
    """Certify M <= 0 or 4 F1 F2 - M^2 > 0 on every accepted subbox."""
    stack = [(mixed,det,0)]
    accepted_mixed, accepted_det, max_depth = 0,0,0
    while stack:
        mixed,det,depth = stack.pop()
        if max(mixed.values()) <= 0:
            accepted_mixed += 1
            max_depth = max(max_depth,depth)
            continue
        if min(det.values()) > 0:
            accepted_det += 1
            max_depth = max(max_depth,depth)
            continue
        assert depth < 80
        mixed_scale = max(abs(value) for value in mixed.values())
        det_scale = max(abs(value) for value in det.values())
        assert mixed_scale > 0 and det_scale > 0
        # Adaptive axis selection only changes the subdivision tree.
        # A leaf is accepted solely by an exact Bernstein sign test.
        def variation(axis):
            return max(max_adjacent_difference(mixed,mixed_degrees,axis)/mixed_scale,
                       max_adjacent_difference(det,det_degrees,axis)/det_scale)
        axis = max(range(3),key=variation)
        ml,mr = split(mixed,axis)
        dl,dr = split(det,axis)
        stack.extend(((ml,dl,depth+1),(mr,dr,depth+1)))
    return accepted_mixed,accepted_det,max_depth


def certify_first_threshold(quartic):
    """Use the single-mode Sturm signs and a global mixed-block disjunction."""
    left,right,mixed = scaled_blocks(quartic)
    det = defaultdict(Q)
    accumulate_product(det,left,right,4)
    accumulate_product(det,mixed,mixed,-1)
    # The four projective products cover all directions of the two
    # nonzero blocks. Their endpoint exceeds the worst upper isolator
    # for X_1/4, so no algebraic-point evaluation is needed.
    smax = Q("0.40705852")
    assert 4*smax**4 > Q("0.109821498")
    intervals = ((Q(-1),Q(1)),(Q(-1),Q(1)),(Q(0),smax))
    mixed_degrees,det_degrees = (2,2,12),(4,4,24)
    expected = ((1,0,0),(63,53,14),(6,7,7),(257,170,17))
    for index,(i,j) in enumerate(product((0,1),(2,3))):
        m = bernstein_box(product_chart(mixed,i,j),intervals,mixed_degrees)
        d = bernstein_box(product_chart(det,i,j),intervals,det_degrees)
        result = certify_disjunction(m,d,mixed_degrees,det_degrees)
        assert result == expected[index], (i,j,result)
        print("First threshold product chart",i,j,"M<=0 leaves, D>0 leaves, max depth",result)
    print("Exact mixed-block certificate on 0 <= s <=",smax)


def main():
    low, high = Q(2745,100000),Q(2746,100000)
    adjacent=Path(__file__).resolve().parent.parent
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--jet",type=Path,
        default=adjacent/"marked-radiation-quartic-jet"/"ch39-marked-radiation-quartic-jet.py")
    parser.add_argument("--single-standing",type=Path,
        default=adjacent/"radiation-single-standing-quartic"/"ch39-radiation-single-standing-quartic.py")
    args=parser.parse_args()
    quartic = tables()
    check_independent_sources(quartic,args.jet,args.single_standing)
    certify_first_threshold(quartic)
    assert certify(drift(quartic,Q(200)),low,high,"drift") == 194
    assert certify({m:-v for m,v in quartic.items()},low,low,"negative lower") == 254
    vector = (Q(0),Q(0),Q(1),Q(13567,10000))
    positive = sum(value*high**m[4]*prod(vector[i]**m[i] for i in range(4))
                   for m,value in quartic.items())
    assert positive == Q(1133500326553166464656420343,911250000000000000000000000000000)
    assert positive > 0
    print("positive upper value", positive)
    print("exact two-mode trace, sign transition, and drift certificates passed")


if __name__ == "__main__":
    main()
