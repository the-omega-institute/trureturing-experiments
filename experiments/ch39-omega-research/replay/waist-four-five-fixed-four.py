"""Construct rational four-edge arms and test their fixed five-edge fibres."""

from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path


def certify_source_curve():
    denominator, radius = 3145, 2784**2
    root = denominator**2
    x, y = Q(3771450), Q(9583254450)
    assert y*y == x*(x-root)*(x-radius)
    orders = []
    for prime in (13, 23):
        assert (root * radius * (root-radius)) % prime
        values = [t*(t-root)*(t-radius) % prime for t in range(prime)]
        order = 1 + sum(1 if value == 0 else 2 * int(pow(value, (prime-1)//2, prime) == 1)
                        for value in values)
        orders.append(order)
    assert orders == [16, 24] and gcd(*orders) == 8
    assert all(order % prime for order in orders for prime in (13, 23))
    slope = (3*x*x - 2*(root+radius)*x + root*radius) / (2*y)
    doubled_x = slope*slope + root + radius - 2*x
    doubled_y = slope*(x-doubled_x) - y
    assert doubled_x not in (0, root, radius)
    translated_x = (doubled_y/(doubled_x-radius))**2 + root - doubled_x
    ell, q, n = (Q(value,78625) for value in (34944,70433,-60192))
    assert (denominator*ell)**2 == translated_x
    assert (denominator*q)**2 == root-translated_x
    assert (denominator*n)**2 == radius-translated_x
    return ell, q, n


def clock_direction(start, end, one_turn, first, mounting, exact):
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    cosine, sine = circle(first)
    final_cos, final_sin = circle(Q(1,3) if first == Q(3,14) else Q(3,14))
    joint = add(scale(cosine,start), scale(sine,one_turn))
    one_arrival = scale(1/final_sin, add(scale(final_cos,end), scale(-1,joint)))
    middle_cos, middle_sin = circle(Q(1,21))
    last_cos, last_sin = circle(Q(11,24))
    three_arrival = scale(1/last_sin, add(scale(last_cos,end), scale(-1,(middle_cos,middle_sin,0))))
    return add(scale(dot(start,end),end),
               scale(-mounting, add(scale(dot(three_arrival,start), cross(end,one_arrival)),
                                    scale(dot(cross(end,three_arrival),start), one_arrival))))


def four_arm(start, end, incoming, projections, exact):
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    ell, q, n = projections
    ca, sa = circle(Q(35,86))
    direction = cross(start,incoming)
    first = add(scale(ca,start), scale(sa,direction))
    tangent = add(scale(-sa,start), scale(ca,direction))
    m = dot(tangent,end)
    assert abs(m) == Q(1463,3145) and q*q == m*m+n*n
    projection = add(tangent, scale(-m,end))
    terminal = scale(1/(1-m*m), add(scale(n,projection), scale(-ell,cross(end,projection))))
    assert dot(terminal,terminal) == 1 and dot(terminal,end) == 0
    orientation = 1 if m > 0 else -1
    cosine, sine = orientation*m/q, -orientation*n/q
    last = add(scale(cosine,end), scale(-sine,terminal))
    arrival = add(scale(sine,end), scale(cosine,terminal))
    middle = cross(tangent,arrival)
    if dot(first,middle) < 0:
        middle = scale(-1,middle)
    points = start, first, middle, last, end
    edges = tuple(dot(left,right) for left,right in zip(points,points[1:]))
    assert all(dot(point,point) == 1 for point in points)
    assert all(0 < cosine < 1 for cosine in edges)
    assert dot(incoming,first) == 0
    assert all(dot(left,right) == dot(left,middle)*dot(middle,right)
               for left,middle,right in zip(points,points[1:],points[2:]))
    return points, edges


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    exact = run_path(str(here/"waist-independent-return.py"))
    geometry = run_path(str(here/"waist-four-four-direct-scan.py"))["geometry"]
    five = run_path(str(here/"waist-three-five-fixed-scan.py"))
    remove = run_path(str(here/"waist-four-three-elimination.py"))["remove_nonzero_factors"]
    descent = run_path(str(here/"waist-reflected-jacobi-descent.py"))
    classes, _ = descent["selmer_classes"](1463, 3145)
    assert len(classes) == 8 and (1, -1) in classes
    projections = certify_source_curve()
    for order, mounting in product((Q(3,14), Q(1,3)), (-1,1)):
        start, end, (three, one) = geometry(order,mounting,exact["core"])
        points, edges = four_arm(start,end,three,projections,exact["core"])
        clock = clock_direction(start,end,one,order,mounting,exact["core"])
        assert min(exact["dot"](clock,point) for point in points) > Q(9,50)
        terminal = exact["transport"](points,one)
        square = 1-exact["dot"](one,terminal)**2
        assert square > 0 and (isqrt(square.numerator)**2 != square.numerator
                               or isqrt(square.denominator)**2 != square.denominator)
        ring, coefficients = five["model"](start,end,one,terminal,edges,exact)
        for target_signs in product((1, -1), repeat=4):
            target_phase = five["exact_angle"](edges,target_signs)
            five["affine"](ring,coefficients,target_phase,remove,certify_parity=True)
            five["projective"](ring,coefficients,target_phase)
        print(f"{order}, {mounting:+d}: rational four-edge arm verified, "
              "all 256 specialized systems exclude odd-degree five-edge matches", flush=True)
    assert len(five["CERTIFIED_EVEN_FACTORS"]) == 533
