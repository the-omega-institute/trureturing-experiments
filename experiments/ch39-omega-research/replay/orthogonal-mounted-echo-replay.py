"""Replay the equal-time shape and its rational normal transport."""

from fractions import Fraction

import mpmath as mp
import sympy as sp


mp.mp.dps = 55
axes = [mp.eye(4)[:, i] for i in range(4)]
edge_start, e1, e2, e3 = axes


def dot(a, b):
    return (a.T * b)[0]


def unit(v):
    return v / mp.sqrt(dot(v, v))


def actual_length(start, end, latitude_axis):
    cosine = dot(start, end)
    angle = mp.acos(cosine)
    direction = (end - cosine * start) / mp.sin(angle)
    height = dot(start, latitude_axis)
    derivative = dot(direction, latitude_axis)

    def speed(s):
        h = height * mp.cos(s) + derivative * mp.sin(s)
        dh = -height * mp.sin(s) + derivative * mp.cos(s)
        meridian = mp.sqrt(2 * (1 - h*h))
        angular_scale = (meridian - 1) / (mp.sqrt(2) * meridian)
        return mp.sqrt(angular_scale**2 + (mp.mpf("0.5") - angular_scale**2) * dh**2 / (1 - h*h))

    return mp.quad(speed, [0, angle])


def mounting(t, shape, pair_angles=None):
    c, s = mp.cos(t), mp.sin(t)
    cc, ss = mp.cos(shape * t), mp.sin(shape * t)
    n0 = c * edge_start - s * e1
    n2 = c * edge_start + s * e2
    n3 = cc * n2 + ss * e3
    latitude_axis = unit(ss * e1 + s * e3)
    cosine = dot(n0, n3)
    if pair_angles is None:
        angle_sum = (2 + shape) * t
        angle_gap = mp.acos(2 * cosine - mp.cos(angle_sum))
        pair_angles = (angle_sum - angle_gap) / 2, (angle_sum + angle_gap) / 2
    a, b = pair_angles
    chord = unit(n3 - cosine * n0)
    height = dot(latitude_axis, n0)
    meridian_direction = latitude_axis - height * n0
    inner = dot(chord, meridian_direction)
    gram = mp.matrix([[1, inner], [inner, dot(meridian_direction, meridian_direction)]])
    weights = mp.lu_solve(gram, mp.matrix([
        mp.cos(b) * mp.sin(a) / mp.sqrt(1 - cosine**2), height * mp.tan(a),
    ]))
    in_plane = weights[0] * chord + weights[1] * meridian_direction
    rows = mp.matrix([[x[i] for i in range(4)] for x in (n0, chord, meridian_direction)])
    perpendicular = unit(mp.matrix([
        (-1)**i * mp.det(mp.matrix([[rows[j, k] for k in range(4) if k != i] for j in range(3)]))
        for i in range(4)
    ]))
    direction = in_plane + mp.sqrt(1 - dot(in_plane, in_plane)) * perpendicular
    apex = mp.cos(a) * n0 + mp.sin(a) * direction
    triple = [n0, edge_start, n2, n3]
    pair = [n0, apex, n3]
    residual = sum(actual_length(x, y, latitude_axis) for x, y in zip(triple, triple[1:]))
    residual -= sum(actual_length(x, y, latitude_axis) for x, y in zip(pair, pair[1:]))
    return residual, triple, pair, latitude_axis


def registered_frame(latitude_axis):
    basis = [latitude_axis]
    for axis in axes:
        vector = axis - sum((dot(axis, e) * e for e in basis), mp.matrix(4, 1))
        if dot(vector, vector) > mp.mpf("1e-40"):
            basis.append(unit(vector))
    frame = mp.matrix([[v[i] for v in basis] for i in range(4)])
    if mp.det(frame) < 0:
        frame[:, 3] = -frame[:, 3]
    return frame


def rational_near(value, denominator):
    return Fraction(int(mp.nint(denominator * value)), denominator)


def rational_normal(normal, denominator, meridian=None):
    h = -mp.sqrt(2) * normal[0]
    width = mp.sqrt(2 - h*h)
    if meridian is None:
        y = (width - h) / 2
        x = (width + h) / 2
        meridian = rational_near(x / (1 + y), denominator)
    x = 2 * meridian / (1 + meridian**2)
    y = (1 - meridian**2) / (1 + meridian**2)
    direction = unit(normal[1:])
    pole = 1 if direction[2] >= 0 else -1
    a, b = [rational_near(direction[j] / (1 + pole * direction[2]), denominator) for j in range(2)]
    d = 1 + a*a + b*b
    v = (2*a/d, 2*b/d, pole * (1-a*a-b*b)/d)
    cleared = sp.Matrix([y - x, *((x+y)*coordinate for coordinate in v)])
    assert cleared.dot(cleared) == 2
    return cleared, meridian


def quaternion_product(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return sp.Matrix([
        a*w - b*x - c*y - d*z,
        a*x + b*w + c*z - d*y,
        a*y - b*z + c*w + d*x,
        a*z + b*y - c*x + d*w,
    ])


def quaternion_conjugate(q):
    return sp.Matrix([q[0], *(-coordinate for coordinate in q[1:])])


def exact_transport(vertices):
    result = sp.eye(4)
    coordinate_basis = [result[:, i] for i in range(4)]
    for n, p in zip(vertices, vertices[1:]):
        b = (p*n.T - n*p.T) / 2
        c = n.dot(p) / 2
        rotation = sp.eye(4) + b + b*b/(1+c)
        scalar_two = 2 * coordinate_basis[0]
        left_numerator = scalar_two + quaternion_product(p, quaternion_conjugate(n))
        right_numerator = scalar_two + quaternion_product(quaternion_conjugate(n), p)
        denominator = 4 * (2 + n.dot(p))
        assert denominator > 0
        assert left_numerator.dot(left_numerator) == right_numerator.dot(right_numerator) == denominator
        bilateral = sp.Matrix.hstack(*(
            quaternion_product(quaternion_product(left_numerator, e), right_numerator) / denominator
            for e in coordinate_basis
        ))
        assert bilateral == rotation
        result = rotation * result
    return result


def convert(matrix):
    return mp.matrix([[mp.mpf(str(x.p)) / mp.mpf(str(x.q)) for x in row] for row in matrix.tolist()])


def oriented_chord_signal(action, n0, n3):
    q = unit(n3 - dot(n0, n3) * n0)
    frame = [n0, q]
    for axis in axes:
        v = axis - sum((dot(axis, e)*e for e in frame), mp.matrix(4, 1))
        if dot(v, v) > mp.mpf("1e-40"):
            frame.append(unit(v))
    _, _, e, f = frame
    if mp.det(mp.matrix([[v[i] for v in (n0, e, f, q)] for i in range(4)])) < 0:
        f = -f
    return (dot(f, action*e) - dot(e, action*f))/2


if __name__ == "__main__":
    for t in (mp.mpf("0.01"), mp.mpf("0.002")):
        shape = mp.findroot(lambda z: mounting(t, z)[0], (mp.mpf("4.5"), mp.mpf("5.5")))
        residual, triple, pair, latitude_axis = mounting(t, shape)
        assert abs(residual) < mp.mpf("1e-45")
        frame = registered_frame(latitude_axis)
        denominator = int(mp.ceil(t**(-2)))
        n0, register = rational_normal(frame.T * triple[0], denominator)
        n3, _ = rational_normal(frame.T * triple[-1], denominator, (1-register)/(1+register))
        assert n0[0] == -n3[0]
        n1, n2 = [rational_normal(frame.T * vertex, denominator)[0] for vertex in triple[1:-1]]
        apex, _ = rational_normal(frame.T * pair[1], denominator)
        midpoint = n0 + n3
        mirror = 2 * midpoint * midpoint.T / midpoint.dot(midpoint) - sp.eye(4)
        pair_forward = exact_transport([n0, apex, n3, n0])
        pair_swapped = exact_transport([n0, mirror*apex, n3, n0])
        assert pair_swapped == pair_forward.T
        relative = exact_transport([n0, n1, n2, n3, n0]) * pair_swapped
        assert relative*n0 == n0 and relative.T*relative == sp.eye(4)
        k = int(mp.floor(mp.mpf("0.1") / t**2))
        signal = oriented_chord_signal(convert(relative)**k, unit(convert(n0)), unit(convert(n3)))
        assert abs(signal) > mp.mpf("0.02")
        print(f"t={t} shape={mp.nstr(shape, 16)} real residual={mp.nstr(residual, 4)} "
              f"rational echoes={k} signed response={mp.nstr(signal, 12)}")
