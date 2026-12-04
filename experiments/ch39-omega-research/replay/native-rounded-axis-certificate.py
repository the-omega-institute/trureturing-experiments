#!/usr/bin/env python3
"""Reconstruct the two rounded m=2 gyroscope transports modulo 1009."""

from itertools import combinations


PRIME = 1009
ENDPOINTS = (
    ((16, 8, 8, 4), (18, -6, -2, -6), (6, 6, 2, -18), (8, 16, -8, -4)),
    ((16, 8, 8, 4), (10, 2, 10, -14), (14, -2, -10, -10), (8, 16, -8, -4)),
)


def inverse(value):
    return pow(value, -1, PRIME)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True)) % PRIME


def add(*vectors):
    return tuple(sum(parts) % PRIME for parts in zip(*vectors, strict=True))


def scale(factor, vector):
    return tuple(factor * entry % PRIME for entry in vector)


def cross(left, right):
    a, b, c = left
    x, y, z = right
    return (b * z - c * y) % PRIME, (c * x - a * z) % PRIME, (a * y - b * x) % PRIME


def transpose(matrix):
    return tuple(zip(*matrix, strict=True))


def product(left, right):
    columns = transpose(right)
    return tuple(tuple(dot(row, column) for column in columns) for row in left)


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def rotation(quaternion):
    w, x, y, z = quaternion
    numerator = (
        (w*w + x*x - y*y - z*z, 2*(x*y - w*z), 2*(x*z + w*y)),
        (2*(x*y + w*z), w*w + y*y - x*x - z*z, 2*(y*z - w*x)),
        (2*(x*z - w*y), 2*(y*z + w*x), w*w + z*z - x*x - y*y),
    )
    normalizer = inverse(dot(quaternion, quaternion))
    return tuple(scale(normalizer, row) for row in numerator)


def skew_axis(matrix):
    return (
        (matrix[2][1] - matrix[1][2]) % PRIME,
        (matrix[0][2] - matrix[2][0]) % PRIME,
        (matrix[1][0] - matrix[0][1]) % PRIME,
    )


def corner(previous, point, following, sine, cosine, root):
    # The edge overlaps are 1/2 and 11/25. These are their positive sines
    # with the indicated specializations of sqrt(3) and sqrt(14).
    edge_sines = {
        inverse(2): 149 * inverse(2) % PRIME,
        11 * inverse(25) % PRIME: 6 * 425 * inverse(25) % PRIME,
    }
    incoming_overlap = dot(previous, point)
    outgoing_overlap = dot(point, following)
    incoming = scale(
        inverse(edge_sines[incoming_overlap]),
        add(scale(incoming_overlap, point), scale(-1, previous)),
    )
    outgoing = scale(
        inverse(edge_sines[outgoing_overlap]),
        add(following, scale(-outgoing_overlap, point)),
    )
    assert dot(incoming, incoming) == dot(outgoing, outgoing) == 1
    assert dot(incoming, outgoing) == dot(incoming, point) == dot(outgoing, point) == 0

    start = add(scale(cosine, point), scale(-sine, incoming))
    end = add(scale(cosine, point), scale(sine, outgoing))
    start_tangent = add(scale(sine, point), scale(cosine, incoming))
    end_tangent = add(scale(-sine, point), scale(cosine, outgoing))
    transported_tangent = add(scale(-sine**2, end_tangent), scale(cosine * root, incoming))
    transported_outgoing = add(scale(cosine * root, end_tangent), scale(sine**2, incoming))

    # Extend the tangent transport by mapping the radial vector start to end
    # and fixing the normal to the great two-sphere.
    def fillet(vector):
        return add(
            vector,
            scale(dot(start, vector), add(end, scale(-1, start))),
            scale(dot(start_tangent, vector), add(transported_tangent, scale(-1, start_tangent))),
            scale(dot(outgoing, vector), add(transported_outgoing, scale(-1, outgoing))),
        )

    return start, end, fillet


def geodesic(start, end, vector):
    assert dot(start, vector) == 0
    coefficient = -dot(vector, end) * inverse(1 + dot(start, end))
    return add(vector, scale(coefficient, add(start, end)))


def loop_rotation(endpoints, sine, cosine, root):
    vertices = tuple(scale(inverse(20), vertex) for vertex in endpoints)
    assert all(dot(vertex, vertex) == 1 for vertex in vertices)
    base = vertices[0]
    w, x, y, z = base
    frame = tuple(scale(1, vector) for vector in ((-x, w, z, -y), (-y, -z, w, x), (-z, y, -x, w)))
    corners = tuple(
        corner(vertices[i - 1], vertex, vertices[(i + 1) % 4], sine, cosine, root)
        for i, vertex in enumerate(vertices)
    )
    cut_base = corners[0][0]
    columns = []
    for basis_vector in frame:
        vector = geodesic(base, cut_base, basis_vector)
        for i, (_, end, fillet) in enumerate(corners):
            next_start = corners[(i + 1) % 4][0]
            vector = geodesic(end, next_start, fillet(vector))
        vector = geodesic(cut_base, base, vector)
        columns.append(tuple(dot(axis, vector) for axis in frame))
    result = transpose(columns)
    assert product(transpose(result), result) == identity(3)
    assert dot(result[0], cross(result[1], result[2])) == 1
    return result


def rounded_relative_lifts():
    denominator = 2251879892501
    sine = 3676533700 * inverse(denominator) % PRIME
    cosine = 2251876891251 * inverse(denominator) % PRIME
    assert (sine, cosine) == (168, 188)
    assert (sine**2 + cosine**2) % PRIME == 1
    assert 149**2 % PRIME == 3
    assert 425**2 % PRIME == 14
    assert 229**2 % PRIME == (1 + sine**2) % PRIME
    for endpoints, quaternion in zip(
        ENDPOINTS, ((43, -13, -19, 11), (43, -25, -1, 5)), strict=True
    ):
        assert loop_rotation(endpoints, 0, 1, 1) == rotation(quaternion)

    g, h = (loop_rotation(endpoints, sine, cosine, 229) for endpoints in ENDPOINTS)
    assert g == ((911, 125, 260), (149, 98, 987), (22, 260, 23))
    assert h == ((352, 189, 118), (231, 380, 2), (943, 320, 300))
    d = product(transpose(g), h)
    e = product(product(transpose(g), d), g)
    axes = tuple(
        map(skew_axis, (d, e, product(d, transpose(e)), product(d, e), product(e, d)))
    )
    assert axes == (
        (599, 215, 304),
        (201, 428, 598),
        (322, 154, 900),
        (648, 942, 586),
        (843, 689, 467),
    )
    assert all(any(cross(first, second)) for first, second in combinations(axes, 2))
    u, v = axes[:2]
    assert dot(u, v) == 701
    w = cross(v, tuple(dot(row, v) for row in d))
    z = cross(u, tuple(dot(row, u) for row in e))
    assert dot(u, cross(w, z)) == 488

    normalized = []
    for matrix in (d, e):
        scalar = (1 + sum(matrix[j][j] for j in range(3))) % PRIME
        projective = (scalar, *skew_axis(matrix))
        assert scalar == 471 and dot(projective, projective) == 875
        unit = scale(485, projective)
        assert dot(unit, unit) == 1 and rotation(unit) == matrix
        normalized.append(unit)
    assert normalized == [(401, 932, 348, 126), (401, 621, 735, 447)]

    return normalized, dot(u, v), dot(u, cross(w, z))


def main():
    normalized, axis_dot, contraction = rounded_relative_lifts()
    print(f"Five pairwise nonparallel skew axes modulo {PRIME}")
    print(f"Axis dot product {axis_dot} and contraction triple product {contraction}")
    print(f"Normalized relative lifts {normalized}")


if __name__ == "__main__":
    main()
