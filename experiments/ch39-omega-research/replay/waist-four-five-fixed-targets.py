"""Exclude a five-edge match to three rational four-edge target arms."""

from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpz


def four_edge_target(start, end, incoming, opposite, half_angle, exact):
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    difference = add(start, scale(-1, end))
    terminal = add(opposite, scale(-2*dot(opposite, difference)
                                   /dot(difference, difference), difference))
    direction = cross(start, incoming)
    c, s = circle(half_angle)
    first = add(scale(c, start), scale(s, direction))
    first_arrival = add(scale(-s, start), scale(c, direction))
    m, n = dot(first_arrival, end), dot(first_arrival, terminal)
    square = m*m+n*n
    q = Q(isqrt(square.numerator), isqrt(square.denominator))
    assert q > 0 and q*q == square and m
    sign = 1 if m > 0 else -1
    last = scale(sign/q, add(scale(m, end), scale(n, terminal)))
    last_departure = scale(sign/q, add(scale(-n, end), scale(m, terminal)))
    middle = cross(first_arrival, last_departure)
    if dot(first, middle) < 0:
        middle = scale(-1, middle)
    path = (start, first, middle, last, end)
    cosines = tuple(dot(x, y) for x, y in zip(path, path[1:]))
    assert all(0 < cosine < 1 for cosine in cosines)
    assert all(dot(x, x) == 1 for x in path)
    for x, y, z in zip(path, path[1:], path[2:]):
        assert dot(x, z) == dot(x, y)*dot(y, z)
    return path, cosines


def verify_nontorsion(start, end, incoming, terminal, half_angle, counts, exact):
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    cosine, sine = circle(half_angle)
    departure = cross(start, incoming)
    first = add(scale(cosine, start), scale(sine, departure))
    tangent = add(scale(-sine, start), scale(cosine, departure))
    normal = cross(end, terminal)
    delta = abs(dot(incoming, normal))
    a, b = delta.numerator, delta.denominator
    ell, k = dot(tangent, normal), dot(first, normal)
    square = 1-ell*ell
    q = Q(isqrt(square.numerator), isqrt(square.denominator))
    assert k*k+ell*ell == 1-delta*delta and q*q == square
    radius = b*b-a*a
    x, y = (b*ell)**2, b**3*ell*q*k
    assert y != 0 and y*y == x*(x-b*b)*(x-radius)
    for prime, count in counts.items():
        assert (a*b*radius) % prime
        assert 1 + sum(
            (v*v-u*(u-b*b)*(u-radius)) % prime == 0
            for u in range(prime) for v in range(prime)
        ) == count
    assert gcd(*counts.values()) == 8
    slope = (3*x*x-2*(b*b+radius)*x+b*b*radius)/(2*y)
    assert slope*slope+b*b+radius-2*x not in (0, b*b, radius)


def approximate_arm(start, end, incoming, terminal, seed, multiple, signs, clock, exact):
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )

    def rational(value):
        return fmpq(value.numerator, value.denominator)

    def square_root(value):
        root = fmpq(fmpz(value.numerator).sqrt(), fmpz(value.denominator).sqrt())
        assert root*root == value
        return root

    departure = cross(start, incoming)
    normal = cross(end, terminal)
    initial, transverse = map(rational, (dot(start, normal), dot(departure, normal)))
    delta = abs(dot(incoming, normal))
    a, b = delta.numerator, delta.denominator
    radius = b*b-a*a
    co, si = map(rational, circle(seed))
    ell, k = -si*initial+co*transverse, co*initial+si*transverse
    q = square_root(1-ell*ell)
    point = (b*ell)**2, b**3*ell*q*k

    def plus(left, right):
        if left is None:
            return right
        x, y = left
        u, v = right
        if x == u:
            assert y == v and y
            slope = (3*x*x-2*(b*b+radius)*x+b*b*radius)/(2*y)
        else:
            slope = (v-y)/(u-x)
        nx = slope*slope+b*b+radius-x-u
        return nx, slope*(x-nx)-y

    total = None
    pending = multiple
    while pending:
        if pending % 2:
            total = plus(total, point)
        pending //= 2
        if pending:
            point = plus(point, point)
    x = total[0]
    ell = signs[0]*square_root(x)/b
    k = signs[1]*square_root(radius-x)/b
    q = square_root(b*b-x)/b
    r = fmpq(radius, b*b)
    si, co = (transverse*k-initial*ell)/r, (initial*k+transverse*ell)/r
    assert si*si+co*co == 1

    a0, d0, w0, p0 = [tuple(map(rational, v)) for v in (start, end, departure, terminal)]
    first = add(scale(co, a0), scale(si, w0))
    tangent = add(scale(-si, a0), scale(co, w0))
    m, n = dot(tangent, d0), dot(tangent, p0)
    assert m != 0 and m*m+n*n == q*q
    sign = 1 if m > 0 else -1
    last = scale(sign/q, add(scale(m, d0), scale(n, p0)))
    last_tangent = scale(sign/q, add(scale(-n, d0), scale(m, p0)))
    middle = cross(tangent, last_tangent)
    if arb(dot(first, middle)) < 0:
        middle = scale(-1, middle)
    points = [tuple(map(arb, v)) for v in (a0, first, middle, last, d0)]
    edge_cosines = [dot(x, y) for x, y in zip(points, points[1:])]
    assert all(0 < value < 1 for value in edge_cosines)
    assert min(dot(tuple(arb(rational(value)) for value in clock), v) for v in points) > arb(1)/10

    scalar, vector = arb(1), (arb(0), arb(0), arb(0))
    for x, y in zip(points, points[1:]):
        c, axis = 1+dot(x, y), cross(x, y)
        scalar, vector = (
            c*scalar-dot(axis, vector),
            add(add(scale(c, vector), scale(scalar, axis)), cross(axis, vector)),
        )
    cayley = arb(-121)/315
    direct_scalar = 1+dot(points[0], points[-1])
    axis = cross(points[0], points[-1])
    turn = scale(cayley, points[-1])
    reference = add(add(axis, scale(direct_scalar, turn)), cross(turn, axis))
    assert scalar*(direct_scalar-dot(turn, axis))+dot(vector, reference) > 0
    reset = arb(1)
    for c in edge_cosines:
        reset *= c
    return reset, sum(c.acos() for c in edge_cosines)


if __name__ == "__main__":
    here = Path(__file__).parent
    source = run_path(str(here / "waist-independent-return.py"))
    geometry = run_path(str(here / "waist-four-four-direct-scan.py"))["geometry"]
    model = run_path(str(here / "waist-three-five-fixed-scan.py"))
    remove = run_path(str(here / "waist-four-three-elimination.py"))["remove_nonzero_factors"]
    exact = source["core"]
    a, d, incoming = geometry(Q(1, 3), -1, exact)
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    cp, sp = circle(Q(1, 3))
    cq, sq = circle(Q(3, 14))
    cb, sb = circle(Q(1, 21))
    cg, sg = circle(Q(11, 24))
    joint = add(scale(cp, a), scale(sp, incoming[1]))
    arrival_one = scale(1/sq, add(scale(cq, d), scale(-1, joint)))
    arrival_three = scale(1/sg, add(scale(cg, d), scale(-1, (cb, sb, 0))))
    clock = add(scale(dot(a, d), d),
                add(scale(dot(arrival_three, a), cross(d, arrival_one)),
                    scale(dot(cross(d, arrival_three), a), arrival_one)))
    for arm, half_angle in ((0, Q(-45, 112)), (0, Q(-119, 220)), (1, Q(-69, 85))):
        other = incoming[1-arm]
        path, edges = four_edge_target(a, d, incoming[arm], other, half_angle, source["core"])
        assert all(dot(clock, point) > Q(7, 50) for point in path)
        directed_transport = source["transport"](path, other)
        if half_angle in (Q(-45, 112), Q(-69, 85)):
            terminal = source["transport"](path, incoming[arm])
            counts = {13: 16, 19: 24} if arm == 0 else {13: 8, 19: 24}
            verify_nontorsion(a, d, incoming[arm], terminal, half_angle, counts, exact)
            axis, alignment = cross(a,d), dot(a,d)
            line = incoming[arm]
            direct = add(add(scale(alignment, line), cross(axis, line)),
                         scale(dot(axis, line)/(1+alignment), axis))
            assert dot(terminal, cross(d, direct))/(1+dot(terminal, direct)) == Q(-121, 315)
        ring, coefficients = model["model"](a, d, other, directed_transport, edges, source)
        model["affine"](ring, coefficients, model["exact_angle"](edges), remove, allow_zero=True)
        print(f"arm {arm}, first half-angle {half_angle}: "
              "all 16 resultants have no rational roots with 0 < |t| < 1.")
    ctx.prec = 160
    direction = add(a, scale(-1, d))
    terminals = [add(u, scale(-2*dot(direction, u)/dot(direction, direction), direction))
                 for u in reversed(incoming)]
    approximants = [
        approximate_arm(a, d, u, terminal, seed, multiple, signs, clock, exact)
        for u, terminal, seed, multiple, signs in zip(
            incoming, terminals, (Q(-45, 112), Q(-69, 85)), (85, 481),
            ((1, -1), (1, 1)), strict=True
        )
    ]
    reset_difference, angle_difference = [abs(x-y) for x, y in zip(*approximants)]
    assert reset_difference < arb(1)/2400 and angle_difference < arb(1)/500
    print("Exact rational approximation residuals:", reset_difference, angle_difference)
