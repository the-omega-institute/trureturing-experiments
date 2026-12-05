"""Certify one acute positive-clock member of the 431-excluded progression."""

import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
SEED = (874225, 98960400)
TORSION = (1395025, -468728400)
EXPONENT = 124 - 2 * 428400
SECTOR = (1, 1, -1)


def add_points(left, right, quadratic, linear, *, doubling=False):
    if left is None:
        return right
    x, y = left
    u, v = right
    slope = (3*x*x + 2*quadratic*x + linear)/(2*y) if doubling else (v-y)/(u-x)
    assert slope.is_finite()
    new_x = slope*slope - quadratic - x - u
    return new_x, slope*(x-new_x)-y


def distinguished_half(model):
    scalar = -EXPONENT
    point = (arb(SEED[0]), arb(-SEED[1]))
    result = None
    quadratic, linear, _ = model['CURVE']
    while scalar:
        if scalar & 1:
            result = add_points(result, point, quadratic, linear)
        scalar >>= 1
        if scalar:
            point = add_points(point, point, quadratic, linear, doubling=True)
    return add_points(result, tuple(map(arb, TORSION)), quadratic, linear)


def positive_mark(model, half):
    quadratic, linear, _ = model['CURVE']
    X, Y = add_points(half, half, quadratic, linear, doubling=True)
    x, y = add_points((X, Y), tuple(map(arb, SEED)), quadratic, linear)
    assert 0 < x < model['C'] and (y < 0 or y > 0)
    slope = (y+SEED[1])/(x-SEED[0])
    a_abs, b = x.sqrt(), (model['B']-x).sqrt()
    compatible = []
    for a in (-a_abs, a_abs):
        c = y/(a*b)
        u1, u2, u3 = (slope*a-b*c)/935, (slope*b+a*c)/420, (slope*c+a*b)/252
        symmetric = u1*u2 + u2*u3 + u3*u1
        if (X+symmetric).overlaps(half[0]) and (-Y-(u1+u2+u3)*symmetric).overlaps(half[1]):
            compatible.append((a, b, c))
    # The half lies in the identity component, whose inverse marking has b > 0.
    # Excluding the other mark by disjoint intervals selects the exact inverse.
    mark, = compatible
    return tuple(coordinate/1025 for coordinate in mark)


def enclose(value):
    exact = Fraction(value)
    return arb(exact.numerator)/exact.denominator


def verify_real_conditions(model):
    ell, radius, k = positive_mark(model, distinguished_half(model))
    h, w = arb(748)/1025, arb(615)/1025
    cosine = (h*k+w*ell)/(h*h+w*w)
    sine = (w*k-h*ell)/(h*h+w*w)
    first_control = sine/(1+cosine)
    source = model['SCREEN']
    core = source['EXACT']['core']
    start, end, (incoming, one_turn) = source['GEOMETRY'](model['ORDER'], model['MOUNTING'], core)
    # The fixed unit clock of the short-first positive mounting.
    clock = (Fraction(131873357, 157887925), Fraction(-14843928, 31577585), Fraction(203844, 714425))
    assert source['DOT'](clock, clock) == 1
    start, end, incoming, one_turn, clock = (tuple(map(enclose, v)) for v in (start, end, incoming, one_turn, clock))
    edges, _, _ = source['target_geometry'](start, end, one_turn, incoming, cosine, sine, radius, lambda a, b: a/b)
    assert arb('0.92181') < first_control < arb('0.92182')
    assert arb('0.73450') < radius < arb('0.73451')
    cosine_bounds = [('0.08123', '0.08124'), ('0.89488', '0.89489'), ('0.73450', '0.73451')]
    for (edge_cosine, _), (lower, upper) in zip(edges, cosine_bounds, strict=True):
        assert arb(lower) < edge_cosine < arb(upper)
    assert all(sign*edge_sine > 0 for sign, (_, edge_sine) in zip(SECTOR, edges, strict=True))

    add, scale, dot, cross = (source[key] for key in ('ADD', 'SCALE', 'DOT', 'CROSS'))
    first = add(scale(cosine, start), scale(sine, cross(start, one_turn)))
    second = scale(1/radius, add(scale(dot(end, first), first), scale(dot(end, one_turn), one_turn)))
    vertices = (start, first, second, end)
    overlaps = [dot(clock, vertex) for vertex in vertices]
    normal_products = [dot(clock, cross(left, right)) for left, right in zip(vertices, vertices[1:])]
    assert all(arb('0.22') < overlap < 1 for overlap in overlaps)
    assert all(sign*product > arb('0.34') for sign, product in zip((1, -1, -1), normal_products, strict=True))
    print('t and r', first_control.str(16), radius.str(16))
    print('edge cosines', [edge_cosine.str(16) for edge_cosine, _ in edges])
    print('clock overlaps', [overlap.str(16) for overlap in overlaps])
    print('clock normal products', [product.str(16) for product in normal_products])


def verify_local_classes(model):
    assert len(model['modular_points'](431)) == 408
    data = json.loads((ROOT/'waist-three-five-mordell-constraints.json').read_text())[str(SECTOR)]
    assert data['old_modulus'] == 428400 and EXPONENT % data['old_modulus'] == 124
    rows = data['projected_constraints']
    assert len(rows) == 20
    assert all(EXPONENT % row['period'] in row['allowed'][3] for row in rows)

    for prime, order, expected in ((71, 18, (46, 18)), (431, 102, (420, 82))):
        points = model['multiples'](model['reduce_point'](SEED, prime), prime)
        assert len(points) == order
        half = model['reduced_add'](points[EXPONENT % order], model['reduce_point'](TORSION, prime), model['CURVE'], prime)
        assert half == expected
        markings = model['exact_marked_halves'](prime, Fraction(748, 1025), Fraction(3, 5), SEED, (935, 420, 252))
        label, = [label for label, point in markings.items() if point == half]
        result = model['SCREEN']['screen'](model['ORDER'], model['MOUNTING'], 1, prime,
                                          target_class=label, target_signs=SECTOR)
        assert result == {label: prime == 71}
        print(f'Modulo {prime}, half {half}, marking {label}, matching word exists {result[label]}')


if __name__ == '__main__':
    ctx.prec = 384
    model = run_path(str(ROOT/'waist-three-five-two-prime-mordell.py'))
    print('Distinguished half exponent', EXPONENT, 'torsion label 3')
    verify_real_conditions(model)
    verify_local_classes(model)
