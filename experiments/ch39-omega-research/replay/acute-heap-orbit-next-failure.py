"""Exact comparison of Gram coincidences near the registered native probe."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

import numpy as np
import sympy as sp
from flint import arb, ctx

first_failure = run_path(str(Path(__file__).with_name("acute-heap-orbit-first-failure.py")))
model = first_failure["model"]
gates, native, p, N, encoded, B = (
    first_failure[name] for name in ("gates", "native", "p", "N", "encoded", "B")
)
apply, compose, inverse, dot, det, identity, overlap_forms, overlap_gradient = (
    first_failure[name] for name in
    ("apply", "compose", "inverse", "dot", "det", "identity", "overlap_forms", "overlap_gradient")
)
mul, bar = first_failure["mul"], first_failure["bar"]
cutoff = Fraction(21, 1000)
first_form = tuple(map(int, B.ravel()))
isolated_system = (
    (1, -2, -1, -1, -2, 1, -1, 1, -1, -1, -1, 2, -1, 1, 2, -1),
    (1, -1, 0, -1, -1, -1, 1, 2, 0, 1, 1, 1, -1, 2, 1, -1),
    (1, 0, 0, 0, 0, -3, 0, 0, 0, 0, 1, -2, 0, 0, -2, 1),
)


def primitive_form(matrix):
    entries = tuple(map(int, matrix.ravel()))
    divisor = gcd(*entries)
    if next(entry for entry in entries if entry) < 0:
        divisor = -divisor
    return tuple(entry//divisor for entry in entries)


def squared_gradient(numerator, value):
    tangent = N*numerator-32*value*np.array(p)
    return Fraction(4*sum(int(x)**2 for x in tangent), 32**2*N**3)


def excludes_zero(gap, numerator, radius, operator_bound):
    # The tangent derivative gives the linear term on the unit sphere.
    # The normal component and the quadratic remainder contribute at order r^2.
    d = Fraction(abs(gap), N)
    margin = d-(operator_bound+d)*radius**2
    return margin > 0 and squared_gradient(numerator, gap)*radius**2 < margin**2


def could_be_acute(values, gradients, radius):
    for overlap, derivative in zip(values[:3], gradients[:3]):
        if overlap < 0 and excludes_zero(int(overlap), derivative, radius, 1):
            return False
    return True


def unresolved(radius):
    groups = defaultdict(list)
    for terminal_number, terminal in enumerate(gates):
        end, coded_end = apply(terminal, p), apply(terminal, encoded)
        routes, overlaps, gradients, volumes = [], [], [], []
        middle_states = sorted({compose(inverse(gate), terminal) for gate in gates})
        for v in middle_states:
            y, coded_y = apply(v, p), apply(v, encoded)
            for u in gates:
                if compose(v, inverse(u)) not in native:
                    continue
                x, coded_x = apply(u, p), apply(u, encoded)
                values = (dot(p,x), dot(x,y), dot(y,end), dot(p,y), dot(x,end))
                derivatives = [
                    overlap_gradient(a,b)
                    for a,b in ((identity,u),(u,v),(v,terminal),(identity,v),(u,terminal))
                ]
                if not could_be_acute(values, derivatives, radius):
                    continue
                routes.append((u, v))
                overlaps.append(values)
                gradients.append(derivatives)
                volumes.append(det((encoded, coded_x, coded_y, coded_end)))
        overlaps = np.array(overlaps, dtype=np.int64)
        gradients = np.array(gradients, dtype=np.int64)
        # The encoded probe from the radius replay distinguishes quartic polynomials.
        volume_ids = {volume:i for i,volume in enumerate(set(volumes))}
        types = np.array([volume_ids[volume] for volume in volumes])
        gaps = np.maximum.reduce([np.abs(col[:,None]-col[None,:]) for col in overlaps.T])
        nearby = np.triu((gaps <= int(4*N*radius)) & (types[:,None] != types[None,:]), 1)
        for i,j in zip(*np.where(nearby)):
            if any(excludes_zero(int(value), derivative, radius, 2)
                   for value,derivative in zip(overlaps[i]-overlaps[j], gradients[i]-gradients[j])):
                continue
            differences = overlap_forms(*routes[i],terminal)-overlap_forms(*routes[j],terminal)
            system = tuple(sorted({primitive_form(mat) for mat in differences if mat.any()}))
            assert system
            groups[system].append((terminal_number, routes[i], routes[j]))
    return groups


def combination_excludes(system):
    matrices = np.array(system).reshape(-1, 4, 4)
    for weights in product(range(-2, 3), repeat=len(system)):
        if next((weight for weight in weights if weight), 0) <= 0:
            continue
        combination = np.tensordot(weights, matrices, axes=1)
        mp = combination @ p
        gap = int(dot(p, mp))
        row_bound = int(np.abs(combination).sum(axis=1).max())
        if excludes_zero(gap, 32*mp, cutoff, row_bound):
            return True
    return False


def evaluate(poly, z):
    result = arb(0)
    for coefficient in poly.all_coeffs():
        result = result*z+int(coefficient)
    return result


def verify_isolated_point(pairs):
    x, y, z = sp.symbols("x y z")
    q = sp.Matrix([x, y, z, 1])
    equations = [(q.T*sp.Matrix(4,4,entries)*q)[0] for entries in isolated_system]
    numer_x = sp.Poly(103*z**7-1439*z**6+4063*z**5+11661*z**4-7087*z**3-6937*z**2+265*z+435, z)
    numer_y = sp.Poly(49*z**7-635*z**6+1213*z**5+7909*z**4+807*z**3-8557*z**2+435*z+291, z)
    poly = sp.Poly(z**8-14*z**7+40*z**6+110*z**5-66*z**4-50*z**3-8*z**2+2*z+1, z)
    assert list(sp.groebner(equations,x,y,z)) == [
        296*x+numer_x.as_expr(), 888*y+numer_y.as_expr(), poly.as_expr()
    ]

    ctx.prec = 160
    radius = arb(cutoff.numerator)/cutoff.denominator
    lowest_z = (4/arb(N).sqrt()-radius)/(17/arb(N).sqrt()+radius)
    highest_z = (4/arb(N).sqrt()+radius)/(17/arb(N).sqrt()-radius)
    assert 17/arb(N).sqrt()-radius > 0
    assert lowest_z > arb(1)/5 and highest_z < arb(27)/100
    assert poly.count_roots(sp.Rational(1,5), sp.Rational(27,100)) == 1
    lo = sp.Rational("0.25575248855895696381258906")
    hi = sp.Rational("0.25575248855895696381258908")
    assert poly.eval(lo)*poly.eval(hi) < 0
    mid, half_width = (lo+hi)/2, (hi-lo)/2
    root = arb(arb(int(mid.p))/int(mid.q), arb(int(half_width.p))/int(half_width.q))
    point = (-evaluate(numer_x,root)/296, -evaluate(numer_y,root)/888, root, arb(1))
    norm = dot(point, point)
    distance = (2-2*dot(p,point)/(N*norm).sqrt()).sqrt()
    assert arb("0.02057459136441695454") < distance < arb("0.02057459136441695455") < radius
    assert dot(point, tuple(dot(tuple(map(int,row)),point) for row in B)) < 0

    def path(route, terminal):
        return [point, *(tuple(v/4 for v in mul(mul(a,point),bar(b)))
                         for a,b in (*route,terminal))]

    assert sorted(terminal_number for terminal_number, _, _ in pairs) == [23,29,34,40]
    acute_terminals = []
    for terminal_number, first, second in pairs:
        terminal = gates[terminal_number]
        first_path, second_path = path(first,terminal), path(second,terminal)
        adjacent = [dot(u,v)/norm for route in (first_path,second_path)
                    for u,v in zip(route,route[1:])]
        if not all(0 < overlap < 1 for overlap in adjacent):
            assert any(overlap < 0 or overlap > 1 for overlap in adjacent), adjacent
            print(f"Terminal {terminal_number} has a non-acute pair: {adjacent[:3]}")
            continue
        first_volume = det(first_path)/norm**2
        second_volume = det(second_path)/norm**2
        assert first_volume*second_volume < 0 and abs(first_volume) > arb(243)/1000
        acute_terminals.append(terminal_number)
        print(f"Terminal {terminal_number}: volumes {first_volume}, {second_volume}")
    assert sorted(acute_terminals) == [23,40]
    print(f"Unique closest failure outside the first quadric has chordal distance {distance}.")


if __name__ == "__main__":
    groups = unresolved(cutoff)
    assert len(groups) == 13 and sum(map(len,groups.values())) == 80
    excluded = [system for system in groups if first_form not in system and system != isolated_system]
    assert len(excluded) == 9
    assert all(combination_excludes(system) for system in excluded)
    verify_isolated_point(groups[isolated_system])
