#!/usr/bin/env python3
"""Reproduce exact global covering radii for the §30.6 p=5 alphabet.

To replay, run
    python3 rotor-transition-certificate.py > rotor-transition-results.json
Uses Python integers and rational numbers, with no third-party packages.

For a positive support h(n) = max(p·n), p a numerator over D, the polar
radius along a unit vector n is 1/h(n). Thus the largest polar norm gives
the smallest support and the largest empty spherical cap. Rearrangement
reduces the polar to y >= z >= 0 (FILL) or x >= y >= z >= 0 (six poles).
The squared norm is strictly convex, so all maximizers are vertices.

The depth-one FILL pyramid implies -5/(3D) <= x <= 1/D and
|y|, |z| <= 2/D in the polar. The six-pole octahedron gives |v_i| <= 1/D.
Consequently the starting box |v_i| <= 3/D cannot truncate the chamber.
Each cut keeps the in-plane or inside vertices, intersects the crossing
edges, clips the old face polygons, and adds the planar convex hull of
the cut boundary. These are exactly the facets of the intersection.
The chamber stays full dimensional because a sufficiently small positive
multiple of (3,2,1) strictly satisfies its walls and endpoint inequalities.
"""
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd, isqrt

E1 = (1, 0, 0)
ANTIPODE = (-1, 0, 0)
POLES = {tuple(sign if i == k else 0 for i in range(3))
         for k in range(3) for sign in (-1, 1)}
MANUSCRIPT = "b46b99278b4ee4bc78b3a349c43877416c92f924"
LAB_BLOB = "aa4855cc35e185e7bf7ed88353ee3af6eb8f2d4f"
PRIOR_REPLAY = "b7eee45a33f788e4093409d91137481e945873e6"
PRIOR_REPLAY_BLOB = "49378b7a62c24581bd9793d315f4aa8f40f6ab39"


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    x, y, z = a[:3]
    u, v, w = b[:3]
    return (y*w-z*v, z*u-x*w, x*v-y*u)


def grow(points):
    # q p q-bar for q=(1, ±2 e_i); all output numerators are over 5D.
    result = set()
    for x, y, z in points:
        result.add((5*x, 5*y, 5*z))  # Words shorter than the new depth.
        for s in (-4, 4):
            result.add((5*x, -3*y-s*z, s*y-3*z))
            result.add((-3*x+s*z, 5*y, -s*x-3*z))
            result.add((-3*x-s*y, s*x-3*y, 5*z))
    return result


def representative(p, six):
    if six:
        return tuple(sorted(map(abs, p), reverse=True))
    x, y, z = p
    return (x, *sorted((abs(y), abs(z)), reverse=True))


def orbit(n, six):
    if six:
        return {tuple(s*x for s, x in zip(sign, perm))
                for perm in set(permutations(n))
                for sign in product((-1, 1), repeat=3)}
    x, y, z = n
    return {(x, s*a, t*b) for a, b in ((y, z), (z, y))
            for s, t in product((-1, 1), repeat=2)}


def homogeneous(coords):
    factor = gcd(*coords)
    return tuple(x // factor for x in coords)


def section_hull(points, row):
    # Drop a coordinate whose coefficient is nonzero. The projection
    # is injective on the cut plane. Keep only corners of its 2D hull.
    drop = next(i for i in range(3) if row[i])
    i, j = [k for k in range(3) if k != drop]
    ordered = sorted(points, key=lambda v: (Fraction(v[i], v[3]), Fraction(v[j], v[3])))

    def turn(a, b, c):
        ax, ay, aw = a[i], a[j], a[3]
        bx, by, bw = b[i], b[j], b[3]
        cx, cy, cw = c[i], c[j], c[3]
        return ax*(by*cw-bw*cy) - ay*(bx*cw-bw*cx) + aw*(bx*cy-by*cx)

    def chain(sequence):
        hull = []
        for point in sequence:
            while len(hull) >= 2 and turn(hull[-2], hull[-1], point) <= 0:
                hull.pop()
            hull.append(point)
        return hull

    return chain(ordered)[:-1] + chain(reversed(ordered))[:-1]


def box(d):
    faces = {}
    for k in range(3):
        i, j = (k+1) % 3, (k+2) % 3
        for sign in (-1, 1):
            row = tuple(sign*d if axis == k else 0 for axis in range(3)) + (3,)
            face = []
            for a, b in ((-3, -3), (3, -3), (3, 3), (-3, 3)):
                point = [0, 0, 0, d]
                point[k], point[i], point[j] = sign*3, a, b
                face.append(homogeneous(point))
            faces[row] = face
    return faces


def clip(d, rows):
    faces = box(d)
    vertices = {v for face in faces.values() for v in face}
    for row in rows:
        a, b, c, r = row
        side = {v: a*v[0]+b*v[1]+c*v[2]-r*v[3] for v in vertices}
        if max(side.values()) <= 0:
            continue
        assert min(side.values()) < 0
        boundary = {v for v, value in side.items() if value == 0}
        surviving = {}
        for plane, face in faces.items():
            if all(side[v] >= 0 for v in face):
                continue
            if all(side[v] <= 0 for v in face):
                surviving[plane] = face
                continue
            cut_face = []
            previous = face[-1]
            for current in face:
                s, t = side[previous], side[current]
                if s*t < 0:
                    # Positive homogeneous weights; evaluate row at the
                    # intersection to get |t|*s + |s|*t = 0.
                    middle = homogeneous([abs(t)*x+abs(s)*y
                                          for x, y in zip(previous, current)])
                    cut_face.append(middle)
                    boundary.add(middle)
                if t <= 0:
                    cut_face.append(current)
                previous = current
            assert len(cut_face) >= 3
            surviving[plane] = cut_face
        cap = section_hull(boundary, row)
        assert len(cap) >= 3
        surviving[row] = cap
        faces = surviving
        vertices = {v for face in faces.values() for v in face}
    return faces, vertices


def validate_mesh(faces, vertices, rows):
    # Verify the actual output satisfies every input half-space, and
    # that the face incidence certifies every reported vertex is extreme.
    assert set(faces) <= set(rows)
    incident = defaultdict(list)
    edges = Counter()
    for row, face in faces.items():
        assert len(face) == len(set(face)) >= 3
        for p, q in zip(face, face[1:] + face[:1]):
            assert p[3] > 0 and dot(row, p) == row[3]*p[3]
            incident[p].append(row)
            edges[tuple(sorted((p, q)))] += 1
    assert set(incident) == vertices
    assert set(edges.values()) == {2}
    assert len(vertices)-len(edges)+len(faces) == 2
    for planes in incident.values():
        assert any(dot(a, cross(b, c)) for a, b, c in combinations(planes, 3))
    for a, b, c, r in rows:
        assert all(a*x+b*y+c*z <= r*w for x, y, z, w in vertices)


def exhaustive_vertices(rows):
    """Independent complete check for small chambers via active triples."""
    vertices = set()
    for a, b, c in combinations(rows, 3):
        bc = cross(b, c)
        det = dot(a, bc)
        if not det:
            continue
        ca, ab = cross(c, a), cross(a, b)
        n = [a[3]*x + b[3]*y + c[3]*z for x, y, z in zip(bc, ca, ab)]
        if det < 0:
            n, det = [-x for x in n], -det
        if all(dot(row, n) <= row[3]*det for row in rows):
            vertices.add(homogeneous((*n, det)))
    return vertices


def support(n, points):
    value = max(dot(n, p) for p in points)
    return value, sorted(p for p in points if dot(n, p) == value)


def describe(n, points, d, six):
    norm2 = dot(n, n)
    value, contacts = support(n, points)
    normals = sorted(orbit(n, six))
    return {
        "chamber_normal": n,
        "norm_squared": norm2,
        "support_numerator": value,
        "cos_squared": str(Fraction(value**2, d**2*norm2)),
        "unit_directions": {"numerators": normals, "denominator_squared": norm2},
        "direction_multiplicity": len(normals),
        "nearest_count_per_direction": len(contacts),
        "nearest_numerators_for_chamber_normal": contacts,
    }


def solve(points, depth, six):
    d = 5**depth
    reps = {representative(p, six) for p in points}
    assert sum(len(orbit(p, six)) for p in reps) == len(points)
    walls = [(0, -1, 1, 0), (0, 0, -1, 0)]
    if six:
        assert {tuple(d*x for x in p) for p in POLES} <= points
        walls += [(-1, 1, 0, 0)]
    else:
        pyramid = {(5, 0, 0), (-3, 4, 0), (-3, -4, 0), (-3, 0, 4), (-3, 0, -4)}
        assert {tuple((d//5)*x for x in p) for p in pyramid} <= points
    order = sorted(reps, key=lambda p: (-gcd(*p, d), p))
    rows = walls + [(*p, 1) for p in order]
    faces, vertices = clip(d, rows)
    validate_mesh(faces, vertices, rows)
    if depth <= 4:
        assert vertices == exhaustive_vertices(rows)
    scores = {v: Fraction(dot(v, v), v[3]**2) for v in vertices}
    optimum = max(scores.values())
    winners = []
    for v, score in sorted(scores.items()):
        if score == optimum:
            factor = gcd(*v[:3])
            n = tuple(x//factor for x in v[:3])
            result = describe(n, points, d, six)
            assert result["support_numerator"]*factor == v[3]
            winners.append(result)
    result = {
        "points": len(points),
        "chamber_representatives": len(reps),
        "chamber_vertices": len(vertices),
        "chamber_vertices_sha256": sha256(json.dumps(sorted(vertices)).encode()).hexdigest(),
        "all_vertices_cross_checked_by_triples": depth <= 4,
        "max_polar_norm_squared": str(optimum),
        "covering_cos_squared": str(1/(d*d*optimum)),
        "maximizing_orbits": winners,
        "farthest_direction_count": sum(row["direction_multiplicity"] for row in winners),
    }
    if not six:
        anti = describe(ANTIPODE, points, d, six)
        result["antipode"] = anti
        assert Fraction(anti["cos_squared"]) >= Fraction(result["covering_cos_squared"])
        result["antipode_globally_farthest"] = anti["cos_squared"] == result["covering_cos_squared"]
        result["antipode_cos_squared_minus_covering_cos_squared"] = str(
            Fraction(anti["cos_squared"]) - Fraction(result["covering_cos_squared"])
        )
    return result


def apply_word(word):
    """Replay the lab's integer quaternion conjugation in chronological order."""
    def multiply(a, b):
        u, v = a[1:], b[1:]
        return (a[0]*b[0] - dot(u, v),
                *(a[0]*y+b[0]*x+z for x, y, z in zip(u, v, cross(u, v))))

    p = (0, *E1)
    for letter in word.split():
        axis, sign = "xyz".index(letter[0]), (2 if letter[1] == "+" else -2)
        q = tuple(sign if i == axis else 0 for i in range(3))
        p = multiply(multiply((1, *q), p), (1, *(-x for x in q)))
    assert p[0] == 0
    return p[1:]


def depth_six_witness(result):
    """Small independent certificate that the depth-six antipode is beaten."""
    # The turn formula preserves a == D mod 8 and b == c == 0 mod 4.
    # This orthogonal frame has squared row norm 9. Thus W == 7 mod 8,
    # and 9D²-W² = Y²+Z² for W,Y,Z the three frame dot products.
    d = 5**6
    n = (-1, 2, 2)
    frame = (n, (2, -1, 2), (2, 2, -1))
    assert all(dot(a, a) == 9 for a in frame)
    assert all(dot(a, b) == 0 for a, b in combinations(frame, 2))
    # Cauchy-Schwarz bounds W by 3D. The candidate deficits 3D-W
    # below 100 are precisely 4,12,...,92. Rule each out by an odd
    # valuation at a prime equal to 3 mod 4.
    excluded = []
    primes = (19, 919, 7, 7, 3, 11, 11, 347, 31, 7, 7, 23)
    for deficit, prime in zip(range(4, 100, 8), primes):
        assert prime % 4 == 3 and all(prime % k for k in range(2, isqrt(prime)+1))
        w = 3*d-deficit
        residual = (3*d)**2-w**2
        valuation = 0
        while residual % prime == 0:
            residual //= prime
            valuation += 1
        assert valuation % 2 == 1
        excluded.append([deficit, prime, valuation])

    cap_word = "x- y+ x+ y+ y+ y+"
    anti_word = "z- x- z+ z+ x+ z-"
    cap_point, anti_point = apply_word(cap_word), apply_word(anti_word)
    assert dot(n, cap_point) == 3*d-100
    assert -anti_point[0] == 15607 and 3*d-100 < 3*15607
    orbit_result, = result["maximizing_orbits"]
    assert orbit_result["chamber_normal"] == n
    assert cap_point in orbit_result["nearest_numerators_for_chamber_normal"]
    assert anti_point in result["antipode"]["nearest_numerators_for_chamber_normal"]
    return {
        "integer_orthogonal_frame": frame,
        "excluded_deficit_prime_valuation_triples": excluded,
        "witnesses": [
            {"direction": n, "chronological_word": cap_word, "endpoint_numerator": cap_point},
            {"direction": ANTIPODE, "chronological_word": anti_word, "endpoint_numerator": anti_point},
        ],
    }


def main():
    fill, six = {E1}, POLES
    layers = {}
    for depth in range(7):
        d = 5**depth
        assert len(fill) == d and len(six) == 6*d
        assert all(dot(p, p) == d*d for p in six)
        assert fill == {p for p in six if tuple(x % 4 for x in p) == E1}
        out = {"denominator": d, "six_pole": solve(six, depth, True)}
        if depth:
            out["fill"] = solve(fill, depth, False)
        layers[depth] = out
        if depth != 6:
            fill, six = grow(fill), grow(six)
    first = next((depth for depth in range(3, 7)
                  if not layers[depth]["fill"]["antipode_globally_farthest"]), None)
    print(json.dumps({
        "fixed_sources": {
            "manuscript_commit": MANUSCRIPT,
            "lab_main_js_blob": LAB_BLOB,
            "prior_replay_commit": PRIOR_REPLAY,
            "prior_replay_python_blob": PRIOR_REPLAY_BLOB,
        },
        "first_fill_depth_after_2_where_antipode_is_not_globally_farthest": first,
        "last_depth_certified": 6,
        "depth_six_direct_witness": depth_six_witness(layers[6]["fill"]),
        "layers": layers,
    }, indent=2))


if __name__ == "__main__":
    main()
