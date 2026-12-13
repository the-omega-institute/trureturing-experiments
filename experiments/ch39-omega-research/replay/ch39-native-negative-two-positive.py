"""Exact replay for the negative isotropic two-positivity threshold."""

import json
from pathlib import Path
from runpy import run_path

import sympy as sp

def zero(matrix, simplify=sp.simplify):
    assert all(simplify(value) == 0 for value in matrix)


def quadratic_form(matrix, vector):
    return (vector.H * matrix * vector)[0]


def characteristic_polynomial(matrix, variable):
    polynomial = matrix.charpoly()
    return polynomial.as_expr().subs(polynomial.gen, variable)


def verify_majorant(positive, signed):
    R = sp.Rational
    vec, unvec = signed["vec"], signed["unvec"]
    basis = sp.eye(16)
    units = sp.eye(4)
    x, tau = sp.symbols("x tau", real=True)
    singlet = (units[:, 1] - units[:, 2]) / sp.sqrt(2)
    frame = sp.Matrix.hstack(singlet, *(op * singlet for op in signed["left"]))
    frame_change = sp.kronecker_product(frame.conjugate(), frame)
    w_physical = -4 * (signed["choi"](1) - basis / 16)
    w = (frame_change.H * w_physical * frame_change).applyfunc(sp.simplify)
    assert w == -positive["linear_matrix"](positive["isotropic_action"])
    positive_control = positive["linear_matrix"](positive["majorant_action"])
    assert positive_control != -w

    def matrix_for(action):
        return sp.Matrix.hstack(*(vec(action(unvec(column))) for column in basis.columnspace()))

    def cross_projection(a):
        col = (a[1:, :1] + a[:1, 1:].T) / 2
        return sp.zeros(1).row_join(col.T).col_join(col.row_join(sp.zeros(3)))

    def action(a):
        d = a[1:, 1:]
        tr_d = sp.trace(d)
        singlet_part = sp.Matrix([[(3 * a[0, 0] + tr_d) / 2]])
        triplet_part = (a[0, 0] - tr_d) * sp.eye(3) / 2 + (d - d.T) / 2
        return sp.diag(singlet_part, triplet_part) - cross_projection(a)

    cross = matrix_for(cross_projection)
    assert cross.H == cross and cross**2 == cross
    assert w == matrix_for(action) and w * cross == -cross
    w0 = w + cross
    det_h = (x*x - 3) * (x-1)**3 * (x+1)**3 * x**8
    det_h0 = (x*x - 3) * (x-1)**3 * x**11
    assert sp.expand(characteristic_polynomial(w, x) - det_h) == 0
    assert sp.expand(characteristic_polynomial(w0, x) - det_h0) == 0

    # The signed R405 resolvent on general input, including complex transpose.
    delta = x*x - 3
    a0, h = (x + R(3, 2))/delta, 1/(2*delta)
    p, q = (1/(x+1) + 1/x)/2, (1/(x+1) - 1/x)/2
    r, j_skew = (1/x + 1/(x-1))/2, (1/x - 1/(x-1))/2
    j = (x - R(3, 2))/(3*delta) - 1/(3*x)

    def resolvent(a):
        d = a[1:, 1:]
        tr_d = sp.trace(d)
        upper = sp.Matrix([[a0*a[0, 0] + h*tr_d]])
        row = p*a[:1, 1:] + q*a[1:, :1].T
        col = p*a[1:, :1] + q*a[:1, 1:].T
        lower = r*d + j_skew*d.T + (h*a[0, 0] + j*tr_d)*sp.eye(3)
        return upper.row_join(row).col_join(col.row_join(lower))

    inverse = matrix_for(resolvent)
    gap = cross / (x * (x+1))
    zero((x*basis-w)*inverse-basis, sp.cancel)
    zero((x*basis-w0)*(inverse+gap)-basis, sp.cancel)

    slope = (3+sp.sqrt(13))/4
    q_tau = sp.Matrix([[3*tau/2, sp.sqrt(tau*(2-tau))/2],
                       [sp.sqrt(tau*(2-tau))/2, 0]])
    determinant = (x*sp.eye(2)-q_tau).det()
    assert sp.expand(determinant - (x*x-R(3, 2)*x-R(1, 4))
                     - (1-tau)*(3*x/2+(1-tau)/4)) == 0
    assert sp.simplify(slope*slope-3*slope/2-R(1, 4)) == 0
    assert (slope-1).is_positive and (sp.sqrt(3)-slope).is_positive

    # Verify the plane-wise skew estimate by a polynomial identity on two
    # arbitrary rank-one triplet components, with formal conjugate variables.
    beta = sp.symbols("beta", real=True)
    d1 = sp.Matrix(3, 3, sp.symbols("d0:9"))
    d2 = sp.Matrix(3, 3, sp.symbols("e0:9"))
    skew1, skew2 = (d1-d1.T)/2, (d2-d2.T)/2
    norm2 = lambda a: sp.trace(a.H*a)
    assert sp.expand((1+beta**2)*(norm2(skew1)+norm2(skew2))
                     - norm2(beta*skew1+skew2) - norm2(skew1-beta*skew2)) == 0
    v1 = sp.Matrix(sp.symbols("u1:4"))
    v2 = sp.Matrix(sp.symbols("v1:4"))
    dyad = v1*v2.H
    assert sp.expand(2*norm2((dyad-dyad.T)/2) - norm2(v1)*norm2(v2)
                     + norm2(v1.T*v2)) == 0
    return w_physical, w, w0, frame, slope, x, inverse, inverse+gap


def verify_attainment(signed, controls):
    w_physical, w, w0, frame, slope, x, inverse, inverse0 = controls
    R, vec, proj = sp.Rational, signed["vec"], signed["projector"]
    singlet = sp.eye(4)[:, 0]
    triplet = sp.Matrix([0, 1, sp.I, 0]) / sp.sqrt(2)
    real_triplet = sp.eye(4)[:, 3]
    assert (triplet.T * triplet)[0] == 0
    assert frame * triplet == -sp.eye(4)[:, 0]
    kernel = sp.Matrix.hstack(triplet.conjugate(), real_triplet)
    a = 2*slope*proj(singlet) + proj(triplet)
    z = sp.Matrix.hstack(-(slope-1)*kernel[:, 0], -(slope-R(1, 2))*kernel[:, 1])
    constraint = sp.kronecker_product(kernel.T, sp.eye(4))
    assert a.rank() == 2 and a.H == a
    zero(a*kernel)
    zero((slope*sp.eye(16)-w)*vec(a)-vec(z*kernel.H))
    z_vector = z[:, 0].col_join(z[:, 1])
    zero((constraint*inverse.subs(x, slope)*constraint.H)*z_vector)
    zero((constraint*inverse0.subs(x, slope)*constraint.H)*z_vector)

    support = sp.Matrix.hstack(singlet, triplet)
    support_basis = sp.kronecker_product(support.conjugate(), sp.eye(4))
    skew_and_trace = (x-R(1, 2))*(x*x-3*x/2-R(1, 4))
    for operator, cross_factor in (
        (w, x**2*(x+R(1, 2))**2*(x+1)),
        (w0, x**5),
    ):
        compressed = (support_basis.H*operator*support_basis).applyfunc(sp.simplify)
        char = characteristic_polynomial(compressed, x)
        assert sp.expand(char - cross_factor*skew_and_trace) == 0
    norm_squared = sp.simplify(quadratic_form(sp.eye(16), vec(a)))
    assert sp.simplify(norm_squared - 4*slope**2-1) == 0
    cutoff = (sp.sqrt(13)-3)/4
    assert sp.simplify(4*slope*cutoff) == 1
    physical = (frame*a*frame.H).applyfunc(sp.simplify)
    assert physical == 2*slope*proj(frame[:, 0])+proj(sp.eye(4)[:, 0])
    assert sp.simplify(quadratic_form(w_physical, vec(physical))/norm_squared-slope) == 0
    assert sp.simplify(quadratic_form(signed["choi"](cutoff), vec(physical))) == 0

    d, c, rho = R(24, 25), R(7, 25), R(72, 125)
    scale = R(5, 32)
    three_positive_cutoff = (2-sp.sqrt(2))/4
    assert (three_positive_cutoff-1/(4*sp.sqrt(3))).is_positive
    assert (cutoff-three_positive_cutoff).is_positive
    assert (scale-cutoff).is_positive and (R(1, 6)-scale).is_positive
    for t in (cutoff, scale, R(1, 6)):
        assert (rho**2-t).is_positive and (d**4/4-t).is_positive
        assert (d**4-2*sp.sqrt(2-c*c)*t).is_positive
    columns = [sp.sqrt(3)*frame[:, 0]/2, sp.eye(4)[:, 0]/2]
    witness = signed["fixture"](scale, columns, columns, 2, w_physical)
    assert witness["slope"] == "33/20" and witness["unit_choi"] == "-1/512"
    assert witness["physical"] == "-5/1024"
    ordinary_floor = signed["direct"](scale, [frame[:, 0]], [frame[:, 0]])
    assert ordinary_floor == (1-6*scale)/4 == R(1, 64)
    return {
        "sharp_slope": str(slope),
        "two_positive_cutoff": str(cutoff),
        "boundary_rank": a.rank(),
        "boundary_norm_squared": str(norm_squared),
        "boundary_choi_value": "0",
        "boundary_triplet_in_computational_frame": "|00> up to phase",
        "boundary_resolvent_lift": "checked for both signed and majorant resolvents",
        "maximizing_plane_overlap": "1",
        "negative_fixture": witness,
        "ordinary_floor_at_fixture": str(ordinary_floor),
    }


def main():
    assert sp.__version__ == "1.14.0"
    folder = Path(__file__).resolve().parent
    positive = run_path(str(folder / "ch39-native-cyclic-two-positive.py"))
    signed = run_path(str(folder / "ch39-native-negative-three-positive.py"))
    controls = verify_majorant(positive, signed)
    result = verify_attainment(signed, controls)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
