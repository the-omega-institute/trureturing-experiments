"""Exact symbolic checks for the positive cyclic two-positivity cutoff."""

import json
from pathlib import Path
from runpy import run_path

from sympy import I, Matrix, Rational as R, cancel, diag, expand, eye, simplify
from sympy import S, sqrt, symbols, zeros
from sympy import kronecker_product as kron

# Reuse the normalized Choi construction from the receipt-pinned R404 replay.
PREDECESSOR = Path(__file__).with_name("ch39-native-reference-qutrit.py")
prior = run_path(str(PREDECESSOR))
G, P, LEFT = (prior[key] for key in ("G", "P", "LEFT"))
choi, endpoint, vec, dyad = (prior[key] for key in ("choi", "endpoint", "vec", "dyad"))
exact, linear_matrix, isotropic_action = (
    prior[key] for key in ("exact", "linear_matrix", "isotropic_action")
)


def majorant_action(operator):
    upper, lower = operator[:1, 1:], operator[1:, :1]
    a, d = operator[0, 0], operator[1:, 1:].trace()
    return Matrix.vstack(
        Matrix.hstack(Matrix([-(3 * a + d) / 2]), upper),
        Matrix.hstack(lower, (d - a) * eye(3) / 2),
    )


def verify_shifted_compression(w, majorant):
    x, t = symbols("x t", real=True)
    r, s = sqrt(t), sqrt(1 - t)
    f = Matrix([r, s, 0, 0])
    g = Matrix([s, -r, 0, 0])
    e = eye(4)
    # Coordinates are (-X_0, X_1, Y_2, Y_0, X_2, X_3, Y_1, Y_3).
    positions = ((-e[:, 0], f), (e[:, 1], f), (e[:, 2], e[:, 2]),
                 (e[:, 0], e[:, 2]), (e[:, 2], f), (e[:, 3], f),
                 (e[:, 1], e[:, 2]), (e[:, 3], e[:, 2]))
    support = Matrix.hstack(*(vec(u * v.T) for u, v in positions))
    assert (support.T * support).applyfunc(expand) == eye(8)
    q = Matrix([
        [1 - 5*t/2, r*s/2, r/2],
        [r*s/2, (1+t)/2, s/2],
        [r/2, s/2, R(1, 2)],
    ])
    assert (support.T * majorant * support - diag(q, 1, t, t, 0, 0)).applyfunc(
        expand) == zeros(8)
    m = x * eye(3) - q
    det = expand(m.det())
    square = (R(3, 2) - x) * (t - R(1, 4))**2
    quotient = t/4 + x/8 - R(3, 32)
    assert expand(det - square - quotient * (8*x*x - 10*x + 1)) == 0
    assert expand(m[:2, :2].det() - ((x-1)*(x-R(1, 2)) + t*(2*x-1-t))) == 0

    char = majorant.charpoly(x)
    assert expand(char.as_expr() - (char.gen**2 - 3)*(char.gen - 1)**6*char.gen**8) == 0
    constraint = kron(Matrix.hstack(g, e[:, 3]).T, eye(4))
    assert (constraint * constraint.T).applyfunc(expand) == eye(8)
    assert (constraint * support).applyfunc(expand) == zeros(8)

    # Check the inverse comparison on the two spectral projections being changed.
    anti_cross = linear_matrix(lambda a: Matrix.vstack(
        Matrix.hstack(zeros(1), (a[:1, 1:] - a[1:, :1].T)/2),
        Matrix.hstack((a[1:, :1] - a[:1, 1:].T)/2, zeros(3)),
    ))
    skew = linear_matrix(lambda a: diag(0, (a[1:, 1:] - a[1:, 1:].T)/2))
    for projection in (anti_cross, skew):
        assert projection.H == projection
        assert projection**2 == projection
    assert majorant - w == anti_cross + skew
    resolvent_gap = anti_cross/(x*(x-1)) + skew/(x*(x+1))
    shifted = x * eye(16)
    assert ((shifted-w)*resolvent_gap*(shifted-majorant)
            - (majorant-w)).applyfunc(cancel) == zeros(16)

    inverse = (shifted - majorant).inv()
    compressed_inverse = (constraint * inverse * constraint.T).applyfunc(cancel)
    numerator = x*x*(x-1)*(x-t)**2*det
    denominator = (x*x-3)*(x-1)**6*x**8
    assert cancel(compressed_inverse.det(method="domain-ge") - numerator/denominator) == 0
    return square.subs(x, (5 + sqrt(17))/8)


def verify_witnesses(singlet_frame, w, w_cyclic):
    x = (5 + sqrt(17))/8
    t2 = (5 - sqrt(17))/4
    assert simplify(t2 * 4 * x) == 1
    assert (t2 > R(7, 32)) == S.true
    a = x - R(1, 2)
    witness = Matrix([
        [-a/2, I*sqrt(3)*a/2, 0, 0],
        [I*sqrt(3)*a/2, 3*a/2, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 0],
    ])
    f = Matrix([R(1, 2), I*sqrt(3)/2, 0, 0])
    g = Matrix([sqrt(3)/2, -I/2, 0, 0])
    kernel = Matrix.hstack(g, eye(4)[:, 3])
    assert exact(witness * kernel) == zeros(4, 2)
    assert witness.rank() == 2 and witness != witness.H
    vector = vec(witness)
    remainder = (x*eye(16) - w) * vector
    assert exact(kron(Matrix.hstack(f, eye(4)[:, 2]).T, eye(4)) * remainder) == zeros(8, 1)
    norm_squared = simplify((vector.H * vector)[0])
    assert simplify(norm_squared - (4*a*a + 1)) == 0
    assert simplify((vector.H * w * vector)[0] / norm_squared) == x

    # A small Gaussian-rational control in the calibrated cyclic frame.
    alpha = R(41, 187)
    frame = G * singlet_frame
    column = frame * Matrix([1, -7*I/4, 0, 0]) * sqrt(2)
    real_column = frame[:, 2] * sqrt(2)
    inputs = (exact(frame * Matrix([1, 7*I/4, 0, 0]) * sqrt(2)), exact(real_column))
    tests = (exact(-R(4, 25) * column), exact(real_column/2))
    assert all(simplify(z.as_real_imag()[part]).is_Rational
               for side in (inputs, tests) for v in side for z in v for part in (0, 1))
    a_rat = sum((dyad(y, x) for x, y in zip(inputs, tests)), zeros(4))
    assert a_rat.rank() == 2 and a_rat != a_rat.H
    v_rat = vec(a_rat)
    slope_rat = simplify((v_rat.H*w_cyclic*v_rat)[0] / (v_rat.H*v_rat)[0])
    unit_choi = simplify((1-4*alpha*slope_rat)/16)
    direct = simplify(sum(
        (tests[j].H * endpoint(alpha*P, dyad(inputs[j], inputs[k])) * tests[k])[0]
        for j in range(2) for k in range(2)
    ))
    assert direct == simplify(4*(v_rat.H*v_rat)[0]*unit_choi)
    assert slope_rat == R(15337, 13450) and unit_choi == -R(59, 20121200)
    normalization = simplify(sum((z.H*z)[0] for z in inputs) *
                               sum((z.H*z)[0] for z in tests))
    return {
        "sharp_slope": x, "two_positive_cutoff": t2,
        "floor_at_7_over_32": simplify((1-4*R(7,32)*x)/16),
        "boundary_frobenius_norm_squared": norm_squared,
        "rational_fixture_t": alpha, "rational_fixture_slope": slope_rat,
        "rational_fixture_unit_choi_floor_on_witness": unit_choi,
        "rational_fixture_physical_raw": direct,
        "rational_fixture_physical_normalized": simplify(direct/normalization),
    }


if __name__ == "__main__":
    singlet = Matrix([0, 1, -1, 0])/sqrt(2)
    frame = Matrix.hstack(singlet, *(op*singlet for op in LEFT[1:]))
    coordinate_change = kron(frame.conjugate(), frame)
    w = exact(coordinate_change.H * (-4*(choi(eye(3))-eye(16)/16)) * coordinate_change)
    assert w == linear_matrix(isotropic_action)
    w_cyclic = -4*(choi(P)-eye(16)/16)
    frame_change = kron(G.conjugate(), G) * coordinate_change
    assert exact(frame_change * w * frame_change.H) == w_cyclic
    checks = verify_witnesses(frame, w, w_cyclic)
    checks["determinant_factor_at_sharp_slope"] = verify_shifted_compression(
        w, linear_matrix(majorant_action))
    print(json.dumps({key: str(value) for key, value in checks.items()}, indent=2, sort_keys=True))
