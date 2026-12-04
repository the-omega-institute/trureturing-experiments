"""Certify the two changes of least probable cell in one octant frame.

Run with Python and python-flint 0.9.0. All comparisons use Arb real balls.
The Bloch radius is fixed while the input direction ranges over the sphere.
"""

from itertools import permutations

from flint import arb, ctx


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def norm(a):
    return arb(dot(a, a)).sqrt()


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def children(vertices):
    a, b, c = vertices
    ab, bc, ca = add(a, b), add(b, c), add(c, a)
    return (a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)


def effect(vertices):
    a, b, c = vertices
    if dot(a, cross(b, c)) < 0:
        b, c = c, b
    la, lb, lc = map(norm, (a, b, c))
    denominator = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb
    area = 2 * arb.atan2(arb(dot(a, cross(b, c))), denominator)
    moment = [arb(0) for _ in range(3)]
    for x, y in ((a, b), (b, c), (c, a)):
        normal = cross(x, y)
        length = norm(normal)
        scale = arb.atan2(length, arb(dot(x, y))) / (2 * length)
        moment = [u + scale * v for u, v in zip(moment, normal)]
    return area, moment


def polynomials(cell, octant):
    area, moment = cell
    total, vector = octant
    numerator = [area * area, -2 * area * total, total * total]
    denominator = [dot(moment, moment), -2 * dot(moment, vector), dot(vector, vector)]
    return numerator, denominator


def comparison(left, right):
    n1, d1 = left
    n2, d2 = right
    # Degree four cancels since the leading coefficients depend only on the octant.
    return [
        sum(n1[i] * d2[j] - n2[i] * d1[j]
            for i in range(3) for j in range(3) if i + j == degree)
        for degree in range(4)
    ]


def evaluate(polynomial, x):
    result = polynomial[-1]
    for coefficient in reversed(polynomial[:-1]):
        result = result * x + coefficient
    return result


def orbit(word):
    return {''.join(permutation[int(i)] for i in word)
            for permutation in permutations('012')}


def minimum(cell, octant, radius):
    area, moment = cell
    total, vector = octant
    if radius == 0:
        return area / total
    z = radius * radius
    a = total * total - z * dot(vector, vector)
    b = area * total - z * dot(moment, vector)
    c = area * area - z * dot(moment, moment)
    return c / (b + (b * b - a * c).sqrt())


def certify():
    ctx.prec = 160
    root = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    octant = effect(root)
    level = {'': root}
    for _ in range(3):
        level = {word + str(i): child for word, cell in level.items()
                 for i, child in enumerate(children(cell))}
    cells = {word: effect(cell) for word, cell in level.items()}
    triples, returns = orbit('012'), orbit('010')
    assert len(cells) == 64 and len(triples) == len(returns) == 6

    for radius, winner in [(arb(0), '012'), (arb(99) / 100, '010'), (arb(1), '012')]:
        probabilities = {w: minimum(c, octant, radius) for w, c in cells.items()}
        best = probabilities[winner]
        assert all(best < p for w, p in probabilities.items() if w not in orbit(winner))
        print(f"radius {radius.str(4)}: {winner}, probability {best.str(14)}")

    polys = {w: polynomials(c, octant) for w, c in cells.items()}
    other = [(comparison(polys[w], polys['012']), comparison(polys[w], polys['010']))
             for w in sorted(cells.keys() - triples - returns)]
    switch = comparison(polys['012'], polys['010'])
    derivative = [i * switch[i] for i in (1, 2, 3)]
    scale = 10**6
    assert minimum(cells['012'], octant, arb(1)) > arb(49) / scale
    assert minimum(cells['012'], octant, arb(0)) < arb(7669) / scale
    roots = []
    for k in range(49, 7669):
        left, right = arb(k) / scale, arb(k + 1) / scale
        box = left.union(right)
        assert all(evaluate(a, box) > 0 or evaluate(b, box) > 0 for a, b in other)
        if not evaluate(switch, box).contains(0):
            continue
        assert not evaluate(derivative, box).contains(0)
        assert not evaluate(switch, left).contains(0) and not evaluate(switch, right).contains(0)
        if (evaluate(switch, left) > 0) == (evaluate(switch, right) > 0):
            continue
        for _ in range(45):
            midpoint = (left + right) / 2
            mid_value = evaluate(switch, midpoint)
            assert not mid_value.contains(0)
            if (evaluate(switch, left) > 0) == (mid_value > 0):
                left = midpoint
            else:
                right = midpoint
        mass = left.union(right)
        area, moment = cells['012']
        total, vector = octant
        radius = (area - mass * total) / norm(tuple(x - mass * y for x, y in zip(moment, vector)))
        roots.append(radius)
        print(f"switch: probability {mass.str(14)}, radius {radius.str(14)}")
    assert len(roots) == 2 and 0 < roots[1] < roots[0] < 1


if __name__ == '__main__':
    certify()
