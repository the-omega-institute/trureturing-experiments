"""Generate exact-node brackets and certify the uniform-60 loss by integer polygon arithmetic."""

from collections import Counter
from fractions import Fraction
from functools import cmp_to_key
from hashlib import sha256
import json
from math import inf, isqrt, nextafter
from pathlib import Path
import runpy
import sys

SCALE = 1 << 75
DECIMAL_SCALE = 10**12

def directed(token, upper):
    value = float.fromhex(token) if '0x' in token else float(token)
    numerator, denominator = value.as_integer_ratio()
    return -((-numerator * SCALE) // denominator) if upper else numerator * SCALE // denominator

def generate_charges(fixture, work):
    expected = 'f7b80370a36a0f70441d3e5e3873a598f9f1ac700f4b949622a8826bc23b2184'
    if sha256(fixture.read_bytes()).hexdigest() != expected:
        raise ValueError(f'Unexpected phase-inversion checker bytes at {fixture}')
    namespace = runpy.run_path(str(fixture))
    pi = namespace['pi_bounds']()
    with (work / 'charges.txt').open('w') as boxes, (work / 'midpoints.txt').open('w') as centers:
        for index in range(60):
            lo, hi = namespace['inverse_bracket'](7+Fraction(index, 60), pi)
            print(nextafter(float(lo), -inf), nextafter(float(hi), inf), file=boxes)
            print(float((lo+hi)/2), file=centers)


def rectangle(tokens):
    bounds = [directed(token, i % 2) for i, token in enumerate(tokens)]
    assert len(bounds) == 4 and bounds[0] <= bounds[1] and bounds[2] <= bounds[3]
    return tuple(bounds)

def read_boxes(path, multiplicities):
    data = {}
    for line in path.read_text().splitlines():
        h, s, mult, *tokens = line.split()
        key = int(h), int(s)
        assert key not in data and multiplicities[key] == int(mult)
        data[key] = rectangle(tokens)
    assert data.keys() == multiplicities.keys()
    return data

def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))

def overlap(a, b):
    l, r, d, u = max(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), min(a[3], b[3])
    assert l <= r and d <= u
    return l, r, d, u

def corners(box):
    l, r, d, u = box
    return [(l, d), (l, u), (r, d), (r, u)]

def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]

def subtract(a, b):
    return a[0] - b[0], a[1] - b[1]

def hull(vertices):
    points = sorted(set(vertices))
    if len(points) <= 1:
        return points

    def chain(ordered_points):
        result = []
        for p in ordered_points:
            while len(result) >= 2 and cross(subtract(result[-1], result[-2]), subtract(p, result[-1])) <= 0:
                result.pop()
            result.append(p)
        return result[:-1]

    return chain(points) + chain(reversed(points))

def angle_order(a, b):
    def half(v):
        return int(v[1] < 0 or (v[1] == 0 and v[0] < 0))

    z = cross(a, b)
    return half(a) - half(b) or (z < 0) - (z > 0)

def norm2(point):
    x, y = point
    return x*x + y*y

def polygon_maximum(polygons):
    start = (0, 0)
    edges = []
    for vertices in polygons:
        polygon = hull(vertices)
        start = add(start, min(polygon, key=lambda p: (p[1], p[0])))
        if len(polygon) > 1:
            edges.extend(subtract(b, a) for a, b in zip(polygon, polygon[1:] + polygon[:1], strict=True))
    point = best = start
    for edge in sorted(edges, key=cmp_to_key(angle_order)):
        point = add(point, edge)
        if norm2(point) > norm2(best):
            best = point
    assert point == start
    return best, len(edges)

def format_bound(squared_integer, upper):
    n = isqrt(squared_integer * DECIMAL_SCALE**2) // SCALE + upper
    return f'{n // DECIMAL_SCALE}.{n % DECIMAL_SCALE:012d}'

def blocks(boxes, multiplicities, target):
    groups = {(1, -1): (-target[1], -target[0], -target[3], -target[2]), (2, -1): (0,)*4}
    for (h, s), values in boxes.items():
        block = tuple(value * multiplicities[h, s] for value in values)
        if h <= 2:
            groups[h, -1] = add(groups[h, -1], block)
        else:
            groups[h, s] = block
    return groups

def midpoint(box):
    l, r, d, u = box
    return (l + r) // 2, (d + u) // 2

def certificate(groups):
    best, _ = polygon_maximum(([midpoint(box), (0, 0)] for box in groups.values()))
    outer, edges = polygon_maximum((corners(box) + [(0, 0)] for box in groups.values()))

    # A positive minimum projection chooses a feasible support for every box.
    def witness(direction):
        selected = [
            key for key, box in groups.items()
            if min(sum(x*y for x, y in zip(direction, p, strict=True)) for p in corners(box)) > 0
        ]
        enclosing = (0,)*4
        for key in selected:
            enclosing = add(enclosing, groups[key])
        l, r, d, u = enclosing
        lower2 = norm2((max(l, -r, 0), max(d, -u, 0)))
        return (lower2, enclosing, selected)

    lower2, box, membership = max((witness(best), witness(outer)), key=lambda row: row[0])
    return {
        'loss': [format_bound(lower2, False), format_bound(norm2(outer), True)],
        'midpoint_norm': [format_bound(norm2(best), False), format_bound(norm2(best), True)],
        'midpoint_vertex': best,
        'outer_vertex': outer,
        'outer_edges': edges,
        'witness_rectangle': box,
        'witness_lower_squared_numerator': lower2,
        'outer_squared_numerator': norm2(outer),
        'witness_high_pairs': sum(h >= 3 for h, _ in membership),
        'witness_bottom_rows': [h for h, _ in membership if h <= 2],
    }, membership

def read_frozen(work, multiplicities):
    result = {}
    for file, bottom in [('frozen-low.tsv', True), ('frozen-high.tsv', False)]:
        with (work / file).open() as rows:
            for line in rows:
                h, s, mult, x, y = line.split()
                key = int(h), int(s)
                if (key[0] <= 2) != bottom:
                    continue
                assert key not in result and multiplicities[key] == int(mult)
                x, y = directed(x, False), directed(y, False)
                result[key] = (x, x, y, y)
    assert result.keys() == multiplicities.keys()
    return result


def check_arb_alignment(work, target_tokens):
    def endpoints(ball):
        center, radius = map(Fraction, ball)
        assert radius > 0
        return center - radius, center + radius

    meta = json.loads((work / 'arb-inputs.json').read_text())
    charges = (work / 'charges.txt').read_text().splitlines()
    assert len(charges) == len(meta['nodes']) == 60
    for j, (index, charge, _, _) in enumerate(meta['nodes']):
        lo, hi = map(lambda token: Fraction(float(token)), charges[j].split())
        a, b = endpoints(charge)
        assert index == j and lo <= a <= b <= hi
    target = [Fraction(float(token)) for token in target_tokens]
    for k, ball in enumerate(meta['target']):
        a, b = endpoints(ball)
        assert target[2*k] <= a <= b <= target[2*k+1]
    return sum(count for _, _, _, count in meta['nodes'])


def frozen_certificate(work, multiplicities, target, groups, boxes):
    frozen = read_frozen(work, multiplicities)
    for key, (x, _, y, _) in frozen.items():
        lo, hi, bottom, top = boxes[key]
        assert lo <= x <= hi and bottom <= y <= top
    x, y = midpoint(target)
    point_groups = blocks(frozen, multiplicities, (x, x, y, y))
    best, _ = polygon_maximum(([midpoint(b), (0, 0)] for b in point_groups.values()))
    residual = (
        tuple(edge - center for edge, center in zip(box, point_groups[key], strict=True))
        for key, box in groups.items()
    )
    outer, _ = polygon_maximum(corners(box) + [(0, 0)] for box in residual)
    return {
        'frozen_loss': [format_bound(norm2(best), False), format_bound(norm2(best), True)],
        'frozen_loss_squared_numerator': str(norm2(best)),
        'uniform_membership_complex_residual_upper': format_bound(norm2(outer), True),
        'residual_squared_upper_numerator': str(norm2(outer)),
    }


def verify(work):
    counts = Counter(x*x + y*y for x in range(-64, 65) for y in range(-64, 65))
    multiplicities = {(h, s): 2*counts[s] for h in range(1, 65)
                      for s in sorted(counts) if h*h + s <= 4096}
    shell = [(h, s, m) for (h, s), m in multiplicities.items() if h*h + s == 4096]
    assert shell == [(64, 0, 2)]
    census = [sum(m for (h, _), m in multiplicities.items() if min(h, 3) == row) for row in (1, 2, 3)]
    assert len(multiplicities) == 51767 and census == [25698, 25682, 1033684]

    directed_boxes = read_boxes(work / 'directed.tsv', multiplicities)
    arb_boxes = read_boxes(work / 'arb.tsv', multiplicities)
    combined = {k: overlap(box, arb_boxes[k]) for k, box in directed_boxes.items()}
    target_tokens = (work / 'target.txt').read_text().split()
    arb_steps = check_arb_alignment(work, target_tokens)
    target = rectangle(target_tokens)
    inclusive = blocks(combined, multiplicities, target)
    strict = inclusive.copy()
    del strict[64, 0]

    bounds = {}
    for cap, groups in [(4095, strict), (4096, inclusive)]:
        cert, members = certificate(groups)
        assert (64, 0) not in members
        bounds[cap] = {
            'loss': cert['loss'],
            'squared_lower_numerator': str(cert['witness_lower_squared_numerator']),
            'squared_upper_numerator': str(cert['outer_squared_numerator']),
            'witness_bottom_rows': cert['witness_bottom_rows'],
            'witness_high_pairs': cert['witness_high_pairs'],
        }

    frozen = frozen_certificate(work, multiplicities, target, inclusive, combined)
    digits = 12
    scale = 10**digits
    exact_minus_frozen = [
        int(Fraction(bounds[4096]['loss'][0])*scale) - int(Fraction(frozen['frozen_loss'][1])*scale),
        int(Fraction(bounds[4096]['loss'][1])*scale) - int(Fraction(frozen['frozen_loss'][0])*scale),
    ]
    frozen['loss_minus_frozen'] = [
        f'{"-" if n < 0 else ""}{abs(n)//scale}.{abs(n)%scale:0{digits}d}'
        for n in exact_minus_frozen
    ]
    report = {
        'squared_denominator': str(SCALE**2),
        'signed_mode_counts_inclusive': census,
        'mode_pairs_inclusive': len(multiplicities),
        'mode_boxes_strictly_tightened': sum(box != directed_boxes[k] for k, box in combined.items()),
        'arb_steps_audited': arb_steps,
        'caps': bounds,
        'frozen_reference': frozen,
    }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    action, *args = sys.argv[1:]
    if action == 'charges':
        generate_charges(*map(Path, args))
    elif action == 'verify':
        verify(*map(Path, args))
    else:
        raise SystemExit(f'Unknown action {action}')
