"""Exact signed double-cross replay. All comparisons use rational or algebraic arithmetic."""
import json

import sympy as sp

I, R = sp.I, sp.Rational
Kron = sp.kronecker_product
Id = sp.eye(4)
sigma = (
    sp.Matrix([[0, 1], [1, 0]]),
    sp.Matrix([[0, -I], [I, 0]]),
    sp.diag(1, -1),
)
left = [Kron(s, sp.eye(2)) for s in sigma]
right = [Kron(sp.eye(2), s) for s in sigma]
unit = [Id[:, j] for j in range(4)]


def vec(a):
    return sp.Matrix([a[o, r] for r in range(4) for o in range(4)])


def unvec(a):
    return sp.Matrix(4, 4, lambda o, r: a[4*r+o])


def vanish(a):
    return all(sp.simplify(entry) == 0 for entry in a)


def projector(v):
    return v * v.H


def channel(a, alpha):
    """The calibrated Lambda_{-alpha I}, applied directly via commutators."""
    out = sp.trace(a) * Id / 4
    for lmat, rmat in zip(left, right, strict=True):
        b = rmat * a - a * rmat
        out += alpha * (lmat * b - b * lmat) / 4
    return out


def choi(alpha):
    blocks = [[channel(x * y.H, alpha) / 4 for y in unit] for x in unit]
    return sp.Matrix.vstack(*(sp.Matrix.hstack(*row) for row in blocks))


def direct(alpha, xs, ys):
    return sp.expand(sum(
        (yi.H * channel(xi * xj.H, alpha) * yj)[0]
        for xi, yi in zip(xs, ys, strict=True)
        for xj, yj in zip(xs, ys, strict=True)
    ))


def fixture(alpha, xs, ys, rank, w):
    for columns in (xs, ys):
        assert sum((v.H * v)[0] for v in columns) == 1
        assert sp.Matrix.hstack(*columns).rank() == rank
    a = sum((y * x.H for x, y in zip(xs, ys, strict=True)), sp.zeros(4))
    v = vec(a)
    assert a.rank() == rank
    norm = (v.H * v)[0]
    rayleigh = (v.H * w * v)[0] / norm
    exp = sp.simplify(direct(alpha, xs, ys))
    assert exp == (4 * v.H * choi(alpha) * v)[0]
    assert exp == norm * (1 - 4 * alpha * rayleigh) / 4 < 0
    return {"scale": str(alpha), "rank": rank, "slope": str(rayleigh),
            "physical": str(exp), "unit_choi": str(exp / (4 * norm))}


def main():
    x = sp.Symbol("x", real=True)
    star = 1 + sp.sqrt(2) / 2
    t3 = (2 - sp.sqrt(2)) / 4
    assert sp.simplify(4 * star * t3) == 1
    svec = (unit[1] - unit[2]) / sp.sqrt(2)
    tvec = (unit[1] + unit[2]) / sp.sqrt(2)
    basis = sp.Matrix.hstack(svec, *(lmat * svec for lmat in left))
    assert vanish(basis.H * basis - Id)
    W = -4 * (choi(1) - sp.eye(16) / 16)
    C = Kron(basis.conjugate(), basis)
    W_st = (C.H * W * C).applyfunc(sp.simplify)
    poly = W.charpoly()
    assert sp.expand(poly.as_expr().subs(poly.gen, x) - x**8 * (x-1)**3 * (x+1)**3 * (x*x-3)) == 0

    delta = x*x - 3
    a0, h = (x + R(3, 2))/delta, 1/(2*delta)
    p, q = (1/(x+1) + 1/x)/2, (1/(x+1) - 1/x)/2
    r, s = (1/x + 1/(x-1))/2, (1/x - 1/(x-1))/2
    j = (x - R(3, 2))/(3*delta) - 1/(3*x)

    def resolvent(a):
        trace = sp.trace(a[1:, 1:])
        upper = sp.Matrix([[a0*a[0, 0] + h*trace]])
        row = p*a[:1, 1:] + q*a[1:, :1].T
        col = p*a[1:, :1] + q*a[:1, 1:].T
        lower = r*a[1:, 1:] + s*a[1:, 1:].T + (h*a[0, 0] + j*trace)*sp.eye(3)
        return upper.row_join(row).col_join(col.row_join(lower))

    inverse = sp.Matrix.hstack(*(vec(resolvent(unvec(e))) for e in sp.eye(16).columnspace()))
    assert all(sp.cancel(v) == 0 for v in (x*sp.eye(16)-W_st)*inverse-sp.eye(16))
    assert sp.factor(r+j) == (x+1)*(2*x*x-4*x+1)/(2*x*(x-1)*(x*x-3))
    assert sp.simplify((r+j).subs(x, star)) == 0

    u = sp.Symbol("u", real=True)
    w = sp.Matrix(sp.symbols("w0:3"))
    wb = sp.Matrix(sp.symbols("wb0:3"))
    v = sp.Matrix([u, *w])
    vh = sp.Matrix([[u, *wb]])
    ell = (wb.T*w)[0]
    # The triplet block here is written before using u^2 + ell = 1.
    B = sp.Matrix([[a0*u*u+p*ell]]).row_join(u*(h*wb.T+q*w.T)).col_join(
        (u*(h*w+q*wb)).row_join((p*u*u+r*ell)*sp.eye(3)+s*wb*w.T+j*w*wb.T)
    )
    actual = sp.Matrix.hstack(*(resolvent(e*vh)*v for e in unit))
    assert all(sp.cancel(value) == 0 for value in actual-B)

    boundary = (3+2*sp.sqrt(2))*projector(svec) + sp.sqrt(2)*projector(unit[3]) + projector(tvec)
    assert boundary.rank() == 3 and boundary*unit[0] == sp.zeros(4, 1)
    assert sp.simplify((vec(boundary).H*(star*sp.eye(16)-W)*vec(boundary))[0]) == 0
    assert sp.simplify((vec(boundary).H*choi(t3)*vec(boundary))[0]) == 0

    alpha_cp = R(7, 48)
    cp_test = (37*projector(svec) + 5*(Id-projector(svec)))/38
    fails_four = fixture(alpha_cp, [v/2 for v in unit], [cp_test[:, j] for j in range(4)], 4, W)
    assert (4*alpha_cp*sp.sqrt(3)-1).is_positive
    assert (1-4*alpha_cp*star).is_positive
    assert fails_four["physical"] == "-3/5776"

    alpha_two = R(47, 320)
    xs = [(28*(unit[1]-unit[2]))/47, 21*unit[3]/47, (10*(unit[1]+unit[2]))/47]
    fails_three = fixture(alpha_two, xs, xs, 3, W)
    ub_two = R(5, 6) + sp.sqrt(3)/2
    assert (1-4*alpha_two*ub_two).is_positive
    assert (4*alpha_two*star-1).is_positive
    assert fails_three["physical"] == "-4791/195187240"

    floors = {}
    for alpha in (alpha_cp, alpha_two):
        all_state_floor = (1-6*alpha)/4
        assert direct(alpha, [svec], [svec]) == all_state_floor
        floors[str(alpha)] = str(all_state_floor)
    c, d, rho = R(7,25), R(24,25), R(72,125)
    for alpha in (alpha_cp, t3, alpha_two):
        assert (rho**2-alpha).is_positive
        assert (d**4-2*sp.sqrt(2-c*c)*alpha).is_positive
        assert (d**4/4-alpha).is_positive

    print(json.dumps({"sympy": sp.__version__, "slope": str(star), "t3": str(t3),
                      "boundary_rank": boundary.rank(), "fails_four": fails_four,
                      "fails_three": fails_three, "unassisted_floors": floors},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
