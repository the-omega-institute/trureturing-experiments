"""Screen a varying rational three-edge target against signed five-edge replies."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
EXACT = run_path(str(HERE / "waist-independent-return.py"))
GEOMETRY = run_path(str(HERE / "waist-four-four-direct-scan.py"))["geometry"]
ADD, SCALE, DOT, CROSS = (EXACT[key] for key in ("add", "scale", "dot", "cross"))
SIGNS = (-1, 1)


def rotate(vector, axis, cosine, sine):
    return ADD(ADD(SCALE(cosine, vector), SCALE(sine, CROSS(axis, vector))),
               SCALE((1 - cosine) * DOT(axis, vector), axis))


def target_geometry(start, end, incoming, reply, cosine, sine, last_cosine, divide):
    direction = CROSS(start, incoming)
    first = ADD(SCALE(cosine, start), SCALE(sine, direction))
    tangent = ADD(SCALE(-sine, start), SCALE(cosine, direction))
    x, normal, last_sine = [DOT(end, axis) for axis in (first, incoming, tangent)]
    second = SCALE(divide(1, last_cosine), ADD(SCALE(x, first), SCALE(normal, incoming)))
    edges = ((cosine, sine), (divide(x, last_cosine), divide(normal, last_cosine)),
             (last_cosine, last_sine))
    axes = (SCALE(-1, incoming), CROSS(first, incoming), CROSS(second, tangent))
    for (edge_cosine, edge_sine), axis in zip(edges, axes, strict=True):
        reply = rotate(reply, axis, edge_cosine, edge_sine)
    return edges, axes, reply


def verify_target_rotations():
    fixed = run_path(str(HERE / "waist-three-five-fixed-scan.py"))
    for order, mounting, angle, sign, last_cosine in fixed["CASES"]:
        start, end, (three, one) = GEOMETRY(order, mounting, EXACT["core"])
        for incoming, reply, control, radius in (
            (three, one, Q(35, 86), Q(2784, 3145)),
            (one, three, sign * angle, last_cosine),
        ):
            path, cosines = EXACT["return_path"](start, end, incoming, abs(control),
                                                  1 if control > 0 else -1, radius)
            cosine, sine = EXACT["cosine_sine"](control)
            edges, axes, transported = target_geometry(
                start, end, incoming, reply, cosine, sine, radius, lambda a, b: a / b
            )
            assert cosines == tuple(c for c, _ in edges)
            assert tuple(SCALE(s, axis) for (_, s), axis in zip(edges, axes, strict=True)) == tuple(
                CROSS(left, right) for left, right in zip(path[:-1], path[1:], strict=True)
            )
            assert transported == EXACT["transport"](path, reply)


def reply_edge_data(incoming, transported, first, last, c, q, n, n2, e1, e2):
    ca, sa, y, tangent = first
    cd, sd, w, normal = last
    z1, z2 = SCALE(e1, n), SCALE(e2, n2)
    edges = ((ca, sa), (DOT(y, z1), DOT(incoming, z1)), (-e1*e2*c, q),
             (DOT(z2, w), -DOT(z2, transported)), (cd, sd))
    axes = (SCALE(-1, incoming), tangent, SCALE(e1*e2, CROSS(n, tangent)),
            normal, SCALE(-1, transported))
    return edges, axes


def verify_reply_axes():
    """Check the signed modular formulas on the first rational five-edge witness."""
    start, end, (incoming, other) = GEOMETRY(Q(1, 3), -1, EXACT["core"])
    difference = ADD(start, SCALE(-1, end))
    transported = ADD(other, SCALE(-2*DOT(difference, other)/DOT(difference, difference), difference))
    departure = CROSS(start, incoming)
    arrival = CROSS(end, transported)
    ca, sa = EXACT["cosine_sine"](Q(2, 7))
    cd, sd = EXACT["cosine_sine"](Q(-15, 17))
    y = ADD(SCALE(ca, start), SCALE(sa, departure))
    tangent = ADD(SCALE(-sa, start), SCALE(ca, departure))
    w = ADD(SCALE(cd, end), SCALE(-sd, arrival))
    normal = ADD(SCALE(sd, end), SCALE(cd, arrival))
    c, q = Q(68679, 179129), Q(165440, 179129)
    assert DOT(tangent, normal) == c and c*c + q*q == 1
    n = SCALE(1/q, ADD(normal, SCALE(-c, tangent)))
    n2 = ADD(SCALE(q, tangent), SCALE(-c, n))
    e1, e2 = (1 if value > 0 else -1 for value in (DOT(y, n), DOT(w, n2)))
    first, last = (ca, sa, y, tangent), (cd, sd, w, normal)
    path = (start, y, SCALE(e1, n), SCALE(e2, n2), w, end)
    edges, axes = reply_edge_data(incoming, transported, first, last, c, q, n, n2, e1, e2)
    for (cosine, sine), axis, left, right in zip(edges, axes, path[:-1], path[1:], strict=True):
        assert 0 < cosine < 1 and cosine == DOT(left, right)
        assert DOT(axis, axis) == 1 and CROSS(left, right) == SCALE(sine, axis)
        assert cosine*cosine + sine*sine == 1


def screen(order, mounting, target_line, prime, *, target_class=None, target_signs=None):
    assert prime % 4 == 3
    start, end, directions = GEOMETRY(order, mounting, EXACT["core"])
    a, d, target, incoming = [
        tuple(value.numerator * pow(value.denominator, -1, prime) % prime for value in vector)
        for vector in (start, end, directions[target_line], directions[1 - target_line])
    ]
    circle = [((1 - t*t) * pow(1 + t*t, -1, prime) % prime,
               2*t * pow(1 + t*t, -1, prime) % prime) for t in range(prime)]
    circle.append((-1, 0))
    roots = {}
    for q in range(prime):
        roots.setdefault(q*q % prime, []).append(q)

    def mod(vector):
        return tuple(value % prime for value in vector)

    def divide(numerator, denominator):
        return numerator * pow(denominator, -1, prime) % prime

    def complex_mul(left, right):
        x, y = left
        u, v = right
        return (x*u - y*v) % prime, (x*v + y*u) % prime

    def phase(edges):
        result = (1, 0)
        for edge in edges:
            result = complex_mul(result, edge)
        return result

    def quaternion_mul(left, right):
        x, *u = left
        y, *v = right
        return x*y - DOT(u, v), *ADD(ADD(SCALE(x, v), SCALE(y, u)), CROSS(u, v))

    def joint(edges, axes):
        real, imaginary = (1, 0, 0, 0), (0, 0, 0, 0)
        for (c, s), axis in zip(edges, axes, strict=True):
            re = (1 + c, *SCALE(s, axis))
            im = (-s, *SCALE(c - 1, axis))
            real, imaginary = (
                mod(ADD(quaternion_mul(re, real), SCALE(-1, quaternion_mul(im, imaginary)))),
                mod(ADD(quaternion_mul(re, imaginary), quaternion_mul(im, real))),
            )
        return (*real, *imaginary)

    def signed_edges(stored_edges, stored_axes, signs):
        return (tuple((c, sign*s) for (c, s), sign in zip(stored_edges, signs, strict=True)),
                tuple(SCALE(sign, axis) for axis, sign in zip(stored_axes, signs, strict=True)))

    first_direction = CROSS(a, incoming)
    first_controls = [
        (cosine, sine, mod(ADD(SCALE(cosine, a), SCALE(sine, first_direction))),
         mod(ADD(SCALE(-sine, a), SCALE(cosine, first_direction)))) for cosine, sine in circle
    ]

    def has_reply(transported, target_reset, target_readings):
        last_direction = CROSS(d, transported)
        last_controls = [
            (cosine, sine, mod(ADD(SCALE(cosine, d), SCALE(-sine, last_direction))),
             mod(ADD(SCALE(sine, d), SCALE(cosine, last_direction)))) for cosine, sine in circle
        ]
        for (ca, sa, y, tangent), (cd, sd, w, normal) in product(first_controls, last_controls):
            c = DOT(tangent, normal) % prime
            for q in roots.get((1 - c*c) % prime, ()):
                if q:
                    first_normals = [mod(SCALE(divide(1, q), ADD(normal, SCALE(-c, tangent))))]
                else:
                    assert mod(normal) == mod(SCALE(c, tangent))
                    first_normals = [mod(ADD(SCALE(m, y), SCALE(n, incoming))) for m, n in circle]
                for n in first_normals:
                    n2 = mod(ADD(SCALE(q, tangent), SCALE(-c, n)))
                    if (-ca*cd*c*DOT(y, n)*DOT(w, n2) - target_reset) % prime:
                        continue
                    for e1, e2 in product(SIGNS, repeat=2):
                        raw_edges, raw_axes = reply_edge_data(
                            incoming, transported, (ca, sa, y, tangent), (cd, sd, w, normal),
                            c, q, n, n2, e1, e2
                        )
                        for h1, h2, h4, h5 in product(SIGNS, repeat=4):
                            edges, axes = signed_edges(raw_edges, raw_axes, (h1, h2, 1, h4, h5))
                            compatible = target_readings.get(phase(edges))
                            if compatible and joint(edges, axes) in compatible:
                                return True
        return False

    results = {}
    signs_to_check = tuple(product(SIGNS, repeat=3)) if target_signs is None else (target_signs,)
    direction = CROSS(a, target)
    nu = DOT(d, target) % prime
    for index, (cosine, sine) in enumerate(circle):
        if target_class is not None and index != target_class[0]:
            continue
        first = ADD(SCALE(cosine, a), SCALE(sine, direction))
        x = DOT(d, first) % prime
        for radius in roots.get((x*x + nu*nu) % prime, ()):
            if not radius or (target_class is not None and radius != target_class[1]):
                continue
            edges, axes, transported = target_geometry(a, d, target, incoming, cosine, sine,
                                                        radius, divide)
            readings = {}
            for signs in signs_to_check:
                oriented_edges, oriented_axes = signed_edges(edges, axes, signs)
                readings.setdefault(phase(oriented_edges), set()).add(
                    mod(SCALE(4, joint(oriented_edges, oriented_axes))))
            results[index, radius] = has_reply(mod(transported), prod(c for c, _ in edges) % prime,
                                               readings)
    return results


def verify_rational_witness(order, mounting, prime, seed_t, seed_r, expected):
    start, end, (three, one) = GEOMETRY(order, mounting, EXACT["core"])
    h, w = DOT(start, end), DOT(CROSS(start, one), end)
    nu = abs(DOT(one, end))
    base = nu.denominator
    root, radius = base**2, base**2 - nu.numerator**2
    assert base == 1025
    first_cosine, first_sine = EXACT["cosine_sine"](seed_t)
    first_ell = -first_sine*h + first_cosine*w
    first_k = first_cosine*h + first_sine*w
    seed = root*first_ell**2, base**3*first_ell*seed_r*first_k
    x, y = seed
    assert y*y == x*(x-root)*(x-radius)

    def add_points(left, right):
        x, y = left
        u, v = right
        if x == u:
            slope = (3*x*x - 2*(root+radius)*x + root*radius)/(2*y)
        else:
            slope = (y-v)/(x-u)
        new_x = slope*slope + root + radius - x - u
        return new_x, slope*(x-new_x)-y

    def square_root(value):
        answer = Q(isqrt(value.numerator), isqrt(value.denominator))
        assert answer > 0 and answer*answer == value
        return answer

    def target_from_point(point):
        x, y = point
        ell = (1 if y > 0 else -1) * square_root(x/root)
        k = square_root((radius-x)/root)
        last = square_root((root-x)/root)
        assert y == base**3 * ell * last * k
        cosine = (h*k + w*ell)/(h*h+w*w)
        sine = (w*k - h*ell)/(h*h+w*w)
        return sine/(1+cosine), last

    triple = add_points(add_points(seed, seed), seed)
    if mounting > 0:
        t, last_cosine = target_from_point(seed)
        assert (t, last_cosine) == (seed_t, seed_r)
        target_from_point(triple)
    elif order == Q(3, 14):
        t, last_cosine = target_from_point(add_points(triple, (Q(root), Q(0))))
    else:
        assert seed == (Q(47219290000, 7912969), Q(-1501511907738150000, 22259181797))
        independent = Q(18132250, 529), Q(-1902199950750, 12167)
        x, y = independent
        assert y*y == x*(x-root)*(x-radius)
        seven = add_points(add_points(triple, triple), seed)
        qx, qy = add_points(independent, independent)
        t, last_cosine = target_from_point(add_points(seven, (qx, -qy)))

    path, cosines = EXACT["return_path"](start, end, one, abs(t), 1 if t > 0 else -1, last_cosine)
    assert all(0 < value < 1 for value in cosines)
    four_arm = run_path(str(HERE / "waist-four-five-fixed-four.py"))
    clock = four_arm["clock_direction"](start, end, one, order, mounting, EXACT["core"])
    assert DOT(clock, clock) == 1
    overlaps = [DOT(clock, point) for point in path]
    assert all(0 < value < 1 for value in overlaps)
    assert all(DOT(clock, CROSS(left, right)) for left, right in zip(path, path[1:]))

    def residue(value):
        return value.numerator * pow(value.denominator, -1, prime) % prime

    first_residue = prime if t.denominator % prime == 0 else residue(t)
    assert (first_residue, residue(last_cosine)) == expected
    print(f"{order}, {mounting:+d}, mod {prime}: acute positive-clock witness at {expected}")


if __name__ == "__main__":
    verify_target_rotations()
    verify_reply_axes()
    for order, mounting, prime, rectangles in (
        (Q(3, 14), -1, 31, (((0, 31), (7, 24)),)),
        (Q(3, 14), 1, 19, (((0, 19), (3, 16)), ((5, 15), (2, 17)))),
        (Q(1, 3), -1, 31, (((0, 31), (13, 18)),)),
        (Q(1, 3), -1, 71, (((57, 66), (14, 57)),)),
        (Q(1, 3), 1, 19, (((0, 19), (4, 15)), ((2, 9, 11, 12), (7, 12)))),
    ):
        observations = screen(order, mounting, 1, prime)
        excluded = {coordinates for coordinates, survives in observations.items() if not survives}
        predicted = {pair for controls, radii in rectangles for pair in product(controls, radii)}
        assert predicted == excluded
        print(order, mounting, prime, len(observations), sorted(excluded), flush=True)
    for case in (
        (Q(3, 14), -1, 31, Q(-615, 748), Q(4, 5), (0, 24)),
        (Q(3, 14), 1, 19, Q(-8, 25), Q(84, 205), (5, 17)),
        (Q(1, 3), -1, 71, Q(-40, 187), Q(2805, 2813), (66, 57)),
        (Q(1, 3), 1, 19, Q(40, 187), Q(2805, 2813), (12, 12)),
    ):
        verify_rational_witness(*case)
    for mounting, prime, expected in ((-1, 83, (6, 48)), (1, 19, (12, 12))):
        target = Q(40*mounting, 187), Q(2805, 2813)
        residue = tuple(value.numerator * pow(value.denominator, -1, prime) % prime
                        for value in target)
        assert residue == expected
        assert screen(Q(1, 3), mounting, 1, prime, target_class=residue) == {residue: False}
        print(f"1/3, {mounting:+d}, mod {prime}: certified real branch has empty rational reply class {residue}")
