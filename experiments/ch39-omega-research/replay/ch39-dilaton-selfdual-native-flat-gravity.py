#!/usr/bin/env python3
"""Exact local tensor checks for the flat and conformal four-torus proofs."""

from functools import cache
from itertools import combinations, product

from sympy import Function, Matrix, Rational, exp, eye, simplify, symbols, trace, zeros


def equal(actual, expected):
    if isinstance(actual, Matrix):
        if actual.shape != expected.shape:
            raise AssertionError((actual.shape, expected.shape))
        for entry in actual - expected:
            equal(entry, 0)
    elif simplify(actual - expected) != 0:
        raise AssertionError((actual, expected))


def tracefree(tensor):
    return tensor - trace(tensor) * eye(4) / 4


def check_selfduality():
    x, y, z = symbols("x y z", real=True)
    f = Matrix([[0, x, y, z], [-x, 0, z, -y],
                [-y, -z, 0, x], [-z, y, -x, 0]])
    norm = 2 * (x**2 + y**2 + z**2)
    equal(trace(f * f.T) / 2, norm)
    equal(f * f.T, norm * eye(4) / 2)
    a = Matrix(symbols("a:4", real=True))
    wedge = Matrix([a[i]*f[j, k] - a[j]*f[i, k] + a[k]*f[i, j]
                    for i, j, k in combinations(range(4), 3)])
    equal(wedge.dot(wedge), a.dot(a) * norm / 2)
    print("Selfdual form: zero internal stress and injective wedge at every nonzero F.")


def check_field_equations():
    kappa, norm, coupling = symbols("kappa norm g8_squared", positive=True)
    phi, K, volume = symbols("phi K volume", real=True)
    Z, V = Function("Z")(phi), Function("V")(phi)
    grad = Matrix(symbols("p:4", real=True))
    s = grad.dot(grad)
    rho = Z * norm / coupling
    # Mixed-index stress from the kinetic and potential terms of the action.
    outer_stress = -rho - s/2 - V
    inner_stress = grad * grad.T - (s/2 + V) * eye(4)
    stress_trace = 4*outer_stress + trace(inner_stress)
    equal(outer_stress - stress_trace/6, (V-rho)/3)
    equal(inner_stress - stress_trace*eye(4)/6,
          grad * grad.T + (V+2*rho)*eye(4)/3)
    potential = -2*rho
    curvature = -kappa*rho/3
    equal((-6*K + kappa*V).subs({K: curvature, V: potential}), 0)
    equal((-3*K + kappa*(V+rho)).subs({K: curvature, V: potential}), 0)
    derivative = symbols("phi_derivative", real=True)
    action = -derivative**2/2 - V - rho
    equal(action.diff(phi), -V.diff(phi) - norm*Z.diff(phi)/coupling)
    equal(action.diff(derivative), -derivative)
    k = symbols("k", positive=True)
    g4_inverse_squared = volume * Z / coupling
    mean_density = 8 * symbols("pi_squared", positive=True) * k / volume
    equal(Z * mean_density / coupling, g4_inverse_squared * mean_density / volume)
    print("8D stress traces and constant solution: V=-2*rho, K=-kappa*rho/3.")


def check_curvature():
    # Derive Ricci from the coordinate Christoffel symbols. Use flat external
    # coordinates for the warp contribution, then add intrinsic external Ricci.
    y = symbols("y:4")
    A, B = Function("A")(*y), Function("B")(*y)
    eta = (-1, 1, 1, 1)
    metric = tuple(s * exp(2*A) for s in eta) + (exp(2*B),) * 4
    dims = range(8)

    @cache
    def derivative(expr, index):
        return expr.diff(y[index-4]) if index >= 4 else 0

    @cache
    def gamma(i, j, k):
        return simplify(((derivative(metric[i], j) if i == k else 0)
                         + (derivative(metric[i], k) if i == j else 0)
                         - (derivative(metric[j], i) if j == k else 0))
                        / (2*metric[i]))

    def ricci(j, k):
        terms = [derivative(gamma(i, j, k), i) - derivative(gamma(i, j, i), k)
                 for i in dims]
        terms += [gamma(i, i, l)*gamma(l, j, k) - gamma(i, k, l)*gamma(l, j, i)
                  for i, l in product(dims, repeat=2)]
        return simplify(sum(terms))

    grad_a = Matrix([A.diff(t) for t in y])
    grad_b = Matrix([B.diff(t) for t in y])
    hess_a = grad_a.jacobian(y)
    hess_b = grad_b.jacobian(y)
    lap_a, lap_b = trace(hess_a), trace(hess_b)
    aa, ab, bb = grad_a.dot(grad_a), grad_a.dot(grad_b), grad_b.dot(grad_b)
    grad_a2, grad_b2 = grad_a * grad_a.T, grad_b * grad_b.T
    hess_h_a = hess_a - grad_a*grad_b.T - grad_b*grad_a.T + ab*eye(4)
    ric_h = -2*(hess_b-grad_b2) - (lap_b+2*bb)*eye(4)
    ric_inner = ric_h - 4*(hess_h_a+grad_a2)
    external_warp = -exp(-2*B)*(lap_a+2*ab+4*aa)
    ric = Matrix(8, 8, ricci)
    equal(ric[:4, :4], Matrix.diag(*(external_warp*g for g in metric[:4])))
    equal(ric[:4, 4:], zeros(4))
    equal(ric[4:, :4], zeros(4))
    equal(ric[4:, 4:], ric_inner)

    kappa, Kbar, rho = symbols("kappa Kbar rho", real=True)
    grad_phi = Matrix(symbols("p:4", real=True))
    external = 3*Kbar*exp(-2*A) + external_warp
    # Subtract four times the external equation from the traced inner equation.
    difference = exp(-2*B)*trace(ric[4:, 4:]) - 4*external
    residual = difference - kappa*(exp(-2*B)*grad_phi.dot(grad_phi)+4*rho)
    equal(exp(2*B)*residual,
          -6*(lap_b+bb) - kappa*grad_phi.dot(grad_phi) + 12*aa
          - 12*Kbar*exp(2*B-2*A) - 4*kappa*rho*exp(2*B))
    ell = symbols("ell", real=True)
    equal((kappa*grad_phi.dot(grad_phi)-12*aa).subs(
          dict(zip(grad_a, -ell*grad_phi/4))),
          (kappa-Rational(3, 4)*ell**2)*grad_phi.dot(grad_phi))
    phi = Function("phi")(*y)
    dphi = Matrix([phi.diff(t) for t in y])
    measure = exp(4*A + 4*B)
    divergence = sum((measure * exp(-2*B)*phi.diff(t)).diff(t) for t in y)
    equal(divergence / measure, exp(-2*B)*(
          trace(dphi.jacobian(y)) + (4*grad_a+2*grad_b).dot(dphi)))
    print("Christoffel contraction: all warped Ricci blocks and conformal trace identity.")


def check_reparametrization():
    y = symbols("y:4")
    A, phi = Function("A")(*y), Function("phi")(*y)
    grad_a = Matrix([A.diff(t) for t in y])
    grad_phi = Matrix([phi.diff(t) for t in y])
    lam, kappa = symbols("lambda kappa", nonzero=True)
    hess_a = grad_a.jacobian(y)
    grad_a2 = grad_a * grad_a.T
    internal = hess_a + grad_a2 + kappa*grad_phi*grad_phi.T/4
    c = 1 + 4*kappa/lam**2
    w = exp(c*A)
    equal(Matrix([w.diff(t) for t in y]).jacobian(y) / (c*w),
          internal.subs(dict(zip(grad_phi, -4*grad_a/lam))))

    z = symbols("z", real=True)
    coupling = Function("Z")(z)
    ell = coupling.diff(z)/coupling
    a = -Function("logZ")(z)/4
    equal((1 + kappa/(4*a.diff(z)**2)).subs(
          Function("logZ")(z).diff(z), ell), 1 + 4*kappa/ell**2)
    f = Function("f")
    transform = f(A)
    hess_transform = Matrix([transform.diff(t) for t in y]).jacobian(y)
    first = f(z).diff(z).subs(z, A)
    second = f(z).diff(z, 2).subs(z, A)
    coefficient = symbols("b", positive=True)
    equal(tracefree(hess_transform).subs(second, coefficient*first) / first,
          tracefree(hess_a + coefficient*grad_a2))
    # Each flat Fourier Hessian has rank at most one, including in a noncubic metric.
    xi = Matrix(symbols("xi:4", real=True))
    inverse_gram = eye(4) + Matrix.ones(4)
    mixed_hess = (xi * xi.T) * inverse_gram
    ell2 = trace(mixed_hess)
    mixed_tf = mixed_hess - ell2*eye(4)/4
    equal(trace(mixed_tf*mixed_tf), Rational(3, 4)*ell2**2)
    print("Exponential and regular monotone reparametrizations; native Fourier tf factor 3/4.")


if __name__ == "__main__":
    check_selfduality()
    check_field_equations()
    check_curvature()
    check_reparametrization()
