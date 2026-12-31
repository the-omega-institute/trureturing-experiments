"""Exact controls for the native profile transfer and two-axis convex distances."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt


SIGNS = tuple(product((1, -1), repeat=3))
POSITIVE_SIGNS = tuple(s for s in SIGNS if s[0]*s[1]*s[2] == 1)


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e - b*f - c*g - d*h,
            a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f,
            a*h + b*g - c*f + d*e)


def conjugate(q):
    return (q[0], *(-x for x in q[1:]))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def circle_direction(sigma, a, b):
    z = (a, *(b*s for s in sigma))
    v = multiply(multiply(conjugate(z), (0, -sigma[0], 0, 0)), z)
    return tuple(Q(x, a*a+3*b*b) for x in v[1:])


def grid_launches(sigma, direction, m):
    j = sigma[1]*direction[1]
    k = -sigma[2]*direction[2]
    a, b = k+j, k-j
    if a == b == 0:
        return ((Q(1), circle_direction(sigma, 1, 0)),)
    real_chart = abs(a) >= abs(b)
    t = b/a if real_chart else a/b
    assert -1 <= t <= 1
    lower = (m*t).numerator // (m*t).denominator
    fraction = m*t - lower
    launches = []
    for weight, k in ((1-fraction, lower), (fraction, lower+1)):
        if weight == 0:
            continue
        divisor = gcd(k, m)
        pair = (m//divisor, k//divisor)
        if not real_chart:
            pair = pair[::-1]
        assert gcd(*pair) == 1 and max(map(abs, pair)) <= m
        launches.append((weight, circle_direction(sigma, *pair)))
    return tuple(launches)


def verify_transfer():
    counts = {(left, right): 0 for left, right in product(SIGNS, repeat=2)}
    grid_checks = 0
    for state in product(range(-3, 4), repeat=4):
        norm = dot(state, state)
        if not 0 < norm <= 9:
            continue
        h = 1 + isqrt(norm-1)
        for left, right in counts:
            image = multiply(multiply((1, *left), state), conjugate((1, *right)))
            relative = multiply(conjugate(state), image)
            c, *w = (Q(x, 4*norm) for x in relative)
            if not 0 < c < 1:
                continue
            assert dot(w, w) == 1-c*c and dot(w, right) == c-1
            assert c >= Q(1, 2*h*h)
            # Square the dot-product test p · p0 >= 1-c² with its signs resolved.
            residual = 9*(1+c)*(1-c*c)**2 - (5+7*c)
            assert residual <= 0 or residual**2 <= 16*(1-c)*(1+2*c)
            counts[left, right] += 1

            radicand = (1-c)*(1+2*c)
            numerator = isqrt(radicand.numerator)
            denominator = isqrt(radicand.denominator)
            root = Q(numerator, denominator)
            if root*root != radicand:
                continue
            ideal = tuple(-Q(s, 3)+(v+(1-c)*Q(s, 3))/root
                          for s, v in zip(right, w, strict=True))
            assert dot(ideal, ideal) == 1 and dot(ideal, right) == -1
            sigma = right
            if right[0]*right[1]*right[2] == -1:
                sigma = tuple(-s for s in right)
                ideal = tuple(-x for x in ideal)
            mixture = grid_launches(sigma, ideal, 6*h)
            error = []
            for i, j in product(range(3), repeat=2):
                moment = sum(weight*v[i]*v[j] for weight, v in mixture)
                source = 2*(1+c)*int(i == j) - 2*w[i]*w[j]/(1-c)
                error.append(source - 2*(int(i == j) - moment))
            assert sum(x*x for x in error) <= (9*c)**2
            assert error[0]+error[4]+error[8] == 4*c
            grid_checks += 1
    assert all(counts.values())
    print(f"Projection: {sum(counts.values()):,} exact adjacent controls over "
          f"all 64 factor pairs; {grid_checks:,} exact grid transfers.")


def turn(o, p, q):
    return (p[0]-o[0])*(q[1]-o[1]) - (p[1]-o[1])*(q[0]-o[0])


def convex_hull(points):
    ordered = sorted(set(points))
    if len(ordered) < 2:
        return ordered
    halves = []
    for chain in (ordered, reversed(ordered)):
        half = []
        for p in chain:
            while len(half) >= 2 and turn(half[-2], half[-1], p) <= 0:
                half.pop()
            half.append(p)
        halves.extend(half[:-1])
    return halves


def distance_to_target(vertices):
    target = (1, 1)
    edges = list(zip(vertices, vertices[1:]+vertices[:1], strict=True))
    if len(vertices) > 2 and all(turn(p, q, target) >= 0 for p, q in edges):
        return Q(0)
    best = Q(2)
    for p, q in edges:
        start = [x-1 for x in p]
        delta = [y-x for x, y in zip(p, q, strict=True)]
        candidates = [Q(0), Q(1)]
        for k in ((1, 0), (0, 1), (1, 1), (1, -1)):
            rate = dot(delta, k)
            if rate:
                t = -dot(start, k)/rate
                if 0 <= t <= 1:
                    candidates.append(t)
        best = min(best, *(max(abs(a+t*b) for a, b in zip(start, delta, strict=True))
                           for t in candidates))
    return best


def verify_convex_comparison():
    axis_a = (1, 0, 0)
    axis_b = (0, Q(3, 5), Q(4, 5))
    values = []
    for m in (1, 2, 3, 4, 6, 7):
        points = []
        for sigma, a, b in product(POSITIVE_SIGNS, range(-m, m+1), range(-m, m+1)):
            if gcd(a, b) != 1:
                continue
            w = circle_direction(sigma, a, b)
            points.append((2*(1-dot(w, axis_a)**2), 2*(1-dot(w, axis_b)**2)))
        value = distance_to_target(convex_hull(points))
        if m == 6:
            # The supporting line separates the unit target by one unit.
            assert all(1849*x + 1850*y >= 3700 for x, y in points)
            start = (Q(0), Q(2))
            end = (Q(21312, 11881), Q(61538, 297025))
            assert start in points and end in points
            balanced = Q(3700, 3699)
            weight = balanced / end[0]
            assert 0 < weight < 1
            assert (1-weight)*start[1] + weight*end[1] == balanced
            assert value == Q(1, 3699)
        assert 0 <= value <= (values[-1] if values else 1)
        values.append(value)
        print(f"Cutoff {m}: exact two-axis convex distance {value}.")
    assert all(x > 0 for x in values[:-1]) and values[-1] == 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization so checks are enabled.")
    verify_transfer()
    verify_convex_comparison()
