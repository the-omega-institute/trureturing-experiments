"""Certify real six-edge replies to long-first one-turn waist targets."""

from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, arb_series, ctx


SOURCE = run_path(str(Path(__file__).with_name("waist-three-six-all-clock-sectors.py")))
BALL, COORDINATES = SOURCE["ball"], SOURCE["clock_coordinates"]
BOXES = (
    (4, -1, ("0.10126972350585817", "-0.04940805435573997", "0.34945508088173116")),
    (4, 1, ("0.06875673597781673", "-0.04437852248834234", "-0.010092172827213086")),
    (6, -1, ("-0.06892696229759554", "-0.04337447765958302", "0.3549826998177099")),
    (6, 1, ("-0.039267122021735656", "0.01279887984838357", "0.05164212005502811")),
)


def circle(t):
    square = t*t
    return (1-square)/(1+square), 2*t/(1+square)


def equations(a, b, c, sign, data):
    frames, reset, length, (ka, kw, ku), (kd, kp, kh) = data
    ca, sa = circle(a)
    cb, sb = circle(b)
    cc, sc = circle(c)
    y = [ca*x+sa*w for x, w, _ in frames]
    d, p, n = [-sc*value-cc*frame[2] for value, frame in zip(y, frames)]
    ell, m = -cb*p-sb*d, cb*d-sb*p
    q = (m*m+n*n).sqrt()
    v_d, v_p = [cc*value-sc*frame[2] for value, frame in zip(y[:2], frames[:2])]
    third = sign*(cb*v_p+sb*v_d)/q
    fifth = sign*m/q
    cosines = ca, cc, third, ell, fifth, cb
    ky, kwlast = ca*ka+sa*kw, cb*kd-sb*kp
    kf = sign*(m*kwlast+n*kh)/q
    kz = ell*kf+sign*q*(cb*kp+sb*kd)
    clocks = ky, cc*ky-sc*ku, kz, kf, kwlast
    return (prod(cosines)-reset, sum(value.acos() for value in cosines)-length), cosines, clocks


def spin_sign(index, a, b, c, sign):
    model, target, _, incoming, transported, terminal, _ = SOURCE["target_geometry"](index)
    add, scale, dot, cross = (model[name] for name in ("add", "scale", "dot", "cross"))
    start, end, incoming, transported, terminal = (
        tuple(map(BALL, vector))
        for vector in (target[0], target[-1], incoming, transported, terminal)
    )
    ca, sa = circle(a)
    cb, sb = circle(b)
    cc, sc = circle(c)
    y = add(scale(ca, start), scale(sa, cross(start, incoming)))
    v = add(scale(cc, y), scale(-sc, incoming))
    u = add(scale(-sc, y), scale(-cc, incoming))
    w = add(scale(cb, end), scale(-sb, transported))
    ell_axis = cross(w, terminal)
    ell, m, n = (dot(u, axis) for axis in (ell_axis, w, terminal))
    q = (m*m+n*n).sqrt()
    fourth = add(scale(sign*m/q, w), scale(sign*n/q, terminal))
    third = add(scale(ell, fourth), scale(-sign*q, ell_axis))
    reply = start, y, v, third, fourth, w, end

    def rotor(points):
        scalar, vector = 1, (0, 0, 0)
        for left, right in zip(points, points[1:]):
            edge_scalar, axis = 1+dot(left, right), cross(left, right)
            scalar, vector = (edge_scalar*scalar-dot(axis, vector),
                              add(add(scale(edge_scalar, vector), scale(scalar, axis)),
                                  cross(axis, vector)))
        return scalar, vector

    target_scalar, target_vector = rotor(tuple(tuple(map(BALL, vertex)) for vertex in target))
    reply_scalar, reply_vector = rotor(reply)
    overlap = target_scalar*reply_scalar+dot(target_vector, reply_vector)
    assert not overlap.contains(0)
    return 1 if overlap > 0 else -1


def certify(index, sign, center_values):
    data, _ = COORDINATES(index)
    a, b, c = (BALL(Q(value)) for value in center_values)
    radius = BALL(Q(1, 10**10))
    x, y = (point+arb(0, radius) for point in (a, b))
    _, cosines, clocks = equations(x, y, c, sign, data)
    assert all(0 < cosine < 1 for cosine in cosines)
    assert all(clock > BALL(Q(7, 10)) for clock in clocks)
    center = equations(a, b, c, sign, data)[0]
    jacobian_columns = []
    for da, db in ((1, 0), (0, 1)):
        row = equations(arb_series([x, da], prec=2), arb_series([y, db], prec=2),
                        c, sign, data)[0]
        jacobian_columns.append(tuple(value[1] for value in row))
    (j00, j10), (j01, j11) = jacobian_columns
    jacobian = ((j00, j01), (j10, j11))
    det = j00.mid()*j11.mid()-j01.mid()*j10.mid()
    inverse = tuple(tuple((value.mid()/det).mid() for value in row)
                    for row in ((j11, -j01), (-j10, j00)))
    assert not (inverse[0][0]*inverse[1][1]-inverse[0][1]*inverse[1][0]).contains(0)
    for i in (0, 1):
        residual = sum(inverse[i][k]*center[k] for k in (0, 1))
        derivative = [int(i == j)-sum(inverse[i][k]*jacobian[k][j] for k in (0, 1))
                      for j in (0, 1)]
        norm = sum(abs(entry) for entry in derivative)
        assert norm < BALL(Q(1, 2))
        assert abs(residual)+radius*norm < radius
    relative_spin = spin_sign(index, x, y, c, sign)
    assert relative_spin == 1
    print(f"Target {index}, sign {sign}: strict acute real solution, invertible "
          f"two-variable Jacobian, relative Spin sign {relative_spin:+}.")


if __name__ == "__main__":
    ctx.prec = 128
    for index, sign, center in BOXES:
        certify(index, sign, center)
