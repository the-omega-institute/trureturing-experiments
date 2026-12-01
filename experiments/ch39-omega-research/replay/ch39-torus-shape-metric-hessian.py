"""Exact local curvature and area-Hessian replay (Python 3 + SymPy)."""

from itertools import product
import json

from sympy import Matrix, MatrixBase, Rational, eye, expand, hessian, symbols, zeros

EPS = symbols("epsilon")
DIMS = range(4)
BASE = range(2)
TORUS = range(2, 4)


def jet(expr):
    """Keep the second Taylor jet in epsilon, with exact coefficients."""
    expr = expand(expr)
    return sum(expr.coeff(EPS, order) * EPS**order for order in range(3))


def coefficient(matrix, order):
    return matrix.applyfunc(lambda expr: expand(expr).coeff(EPS, order))


def verify(actual, expected):
    if isinstance(actual, MatrixBase):
        difference = (actual - expected).applyfunc(expand)
        assert difference == zeros(*actual.shape), difference
    else:
        difference = expand(actual - expected)
        assert difference == 0, difference


def coordinate_curvature(g, inverse, dg, ddg, dinverse):
    lower = {
        (a, b, c): (dg[b][a, c] + dg[c][a, b] - dg[a][b, c]) / 2
        for a, b, c in product(DIMS, repeat=3)
    }
    gamma = {
        (a, b, c): jet(sum(inverse[a, e] * lower[e, b, c] for e in DIMS))
        for a, b, c in product(DIMS, repeat=3)
    }
    dgamma = {
        (z, a, b, c): jet(sum(
            dinverse[z][a, e] * lower[e, b, c]
            + inverse[a, e] * (ddg[z, b][e, c] + ddg[z, c][e, b] - ddg[z, e][b, c]) / 2
            for e in DIMS
        ))
        for z, a, b, c in product(DIMS, repeat=4)
    }
    curvature = {
        (a, b, c, d): jet(dgamma[c, a, d, b] - dgamma[d, a, c, b] + sum(
            gamma[a, c, e] * gamma[e, d, b] - gamma[a, d, e] * gamma[e, c, b]
            for e in DIMS
        ))
        for a, b, c, d in product(DIMS, repeat=4)
    }
    ricci = Matrix(4, 4, lambda b, d: sum(curvature[a, b, a, d] for a in DIMS))
    scalar = jet((inverse * ricci).trace())
    mixed = {
        (i, a, j, b): jet(sum(g[i, e] * curvature[e, a, j, b] for e in DIMS))
        for i, a, j, b in product(BASE, TORUS, BASE, TORUS)
    }
    return gamma, ricci, scalar, mixed


def shape_witness():
    u, kappa = symbols("u kappa", positive=True)
    s, t = symbols("s t", real=True)
    x, y = symbols("x y")
    p, q, f0, fx, fy, fxx, fxy, fyy = symbols("p q f f_x f_y f_xx f_xy f_yy")
    point = {x: 0, y: 1}
    polarizations = Matrix([[p, q], [q, -p]])
    f = f0 + fx*x + fy*(y-1) + fxx*x*x/2 + fxy*x*(y-1) + fyy*(y-1)**2/2
    shape = EPS * f * polarizations
    gram = eye(2) + shape + shape**2 / 2
    gram_inverse = eye(2) - shape + shape**2 / 2
    base_scale = u / (4*y**2)
    metric = Matrix.diag(base_scale * eye(2), gram)
    g = metric.subs(point)
    inverse = Matrix.diag(eye(2) / base_scale, gram_inverse).subs(point)
    verify(jet(gram.det()), 1)
    verify((g * inverse).applyfunc(jet), eye(4))

    def at_point(matrix, *directions):
        if any(direction in TORUS for direction in directions):
            return zeros(4)
        xy = (x, y)
        return matrix.diff(*(xy[direction] for direction in directions)).subs(point)

    dg = [at_point(metric, i) for i in DIMS]
    ddg = {(i, j): at_point(metric, i, j) for i, j in product(DIMS, repeat=2)}
    dinverse = [(-inverse * derivative * inverse).applyfunc(jet) for derivative in dg]
    gamma, ricci, scalar, mixed = coordinate_curvature(g, inverse, dg, ddg, dinverse)

    h = coefficient(g, 1)
    inverse_background = coefficient(inverse, 0)
    verify((inverse_background * h).trace(), 0)
    for nu in DIMS:
        divergence = sum(
            inverse_background[mu, mu] * (
                coefficient(dg[mu], 1)[mu, nu]
                - sum(gamma[e, mu, mu].subs(EPS, 0) * h[e, nu]
                      + gamma[e, mu, nu].subs(EPS, 0) * h[mu, e] for e in DIMS)
            )
            for mu in DIMS
        )
        verify(divergence, 0)

    grad_sq = 4*(fx**2 + fy**2)/u
    laplacian = -4*(fxx + fyy)/u
    verify(coefficient(ricci, 0), Matrix.diag(-eye(2), zeros(2)))
    verify(coefficient(ricci, 1), Matrix.diag(zeros(2), laplacian * polarizations / 2))
    verify(scalar, -8/u - EPS**2 * (polarizations**2).trace() * grad_sq / 4)
    covariant_hess = Matrix([[fxx - fy, fxy + fx], [fxy + fx, fyy + fy]])
    for (i, a, j, b), component in mixed.items():
        verify(component.coeff(EPS, 1), -covariant_hess[i, j] * polarizations[a-2, b-2] / 2)

    J = Matrix([[0, 1], [-1, 0]])
    F_field = Matrix.diag(s * base_scale * J, t * J)
    F = F_field.subs(point)
    flux_density = (base_scale.subs(point) * inverse * F * inverse).applyfunc(jet)
    verify(coefficient(flux_density, 1), zeros(4))
    verify(coefficient(flux_density, 2), zeros(4))
    density_derivatives = []
    for i in DIMS:
        dvolume = base_scale.diff(y).subs(point) if i == 1 else 0
        density_derivatives.append((dvolume * inverse * F * inverse
            + base_scale.subs(point) * (dinverse[i] * F * inverse
            + inverse * at_point(F_field, i) * inverse + inverse * F * dinverse[i])
        ).applyfunc(jet))
    for nu in DIMS:
        verify(sum(density_derivatives[mu][mu, nu] for mu in DIMS), 0)

    field_squared = jet((F.T * inverse * F * inverse).trace())
    verify(field_squared, 2*(s*s + t*t))
    stress = (F * inverse * F.T - g * field_squared / 4).applyfunc(jet)
    verify(stress, (Matrix.diag((s*s-t*t)*eye(2), (t*t-s*s)*eye(2)) * g / 2).applyfunc(jet))

    cosmological = -2/u
    einstein = (ricci - g * scalar / 2 + cosmological * g - kappa * stress).applyfunc(jet)
    def impose_saddle(matrix):
        return matrix.applyfunc(lambda expr: expand(expr.subs(t**2, s**2 + 4/(kappa*u))))

    verify(impose_saddle(coefficient(einstein, 0)), zeros(4))
    verify(impose_saddle(coefficient(einstein, 1)), Matrix.diag(zeros(2), laplacian * polarizations / 2))

    # Divide the action density by dV and multiply by e^2.
    # The checked determinant guarantees dV itself is independent of epsilon.
    density = jet(-(scalar - 2*cosmological) / (2*kappa) + field_squared / 4)
    verify(density.coeff(EPS, 1), 0)
    verify(density.coeff(EPS, 2), (polarizations**2).trace() * grad_sq / (8*kappa))


def area_witness():
    u, v, kappa = symbols("u v kappa", positive=True)
    M, n, Lambda, s, t = symbols("M n Lambda s t")
    action = (4*v + Lambda*u*v)/kappa + (M**2*v/u + n**2*u/v)/2
    stationary = {M: s*u, n: t*v, Lambda: kappa*(s*s-t*t)/2}
    saddle = stationary | {Lambda: -2/u}
    for variable in (u, v):
        first = expand(action.diff(variable).subs(saddle, simultaneous=True))
        verify(expand(first.subs(t**2, s**2 + 4/(kappa*u))), 0)
    matrix = hessian(action, (u, v)).subs(stationary, simultaneous=True).applyfunc(expand)
    verify(matrix, Matrix([[v*s*s/u, -t*t], [-t*t, u*t*t/v]]))
    verify(matrix.det(), t*t*(s*s-t*t))
    verify((Matrix([[u, v]]) * matrix * Matrix([u, v]))[0], u*v*(s*s-t*t))

    for flux in (-1, 1):
        point = {u: 1, v: Rational(1, 5), M: -3*flux, n: flux, Lambda: -2, kappa: Rational(1, 4)}
        rational = hessian(action, (u, v)).subs(point)
        verify(rational, Matrix([[Rational(9, 5), -25], [-25, 125]]))
        verify(rational.det(), -400)
        verify(rational.det(), (2*Lambda*(n/v)**2/kappa).subs(point))
        scale = Matrix([1, Rational(1, 5)])
        relative = Matrix([1, -Rational(1, 5)])
        scale_value = (scale.T * rational * scale)[0]
        relative_value = (relative.T * rational * relative)[0]
        verify(scale_value, -Rational(16, 5))
        verify(relative_value, Rational(84, 5))
    return {
        "area_hessian": [[str(value) for value in row] for row in rational.tolist()],
        "determinant": str(rational.det()),
        "common_scale_second_derivative": str(scale_value),
        "opposite_scale_second_derivative": str(relative_value),
        "unit_flux_signs_checked": [-1, 1],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are enabled.")
    shape_witness()
    print(json.dumps({
        "coordinate_curvature_and_linear_coupling": "verified",
        "action_epsilon_squared_coefficient_per_volume": "tr(H^2) |df|^2/(8 kappa e^2)",
        **area_witness(),
    }, sort_keys=True))
