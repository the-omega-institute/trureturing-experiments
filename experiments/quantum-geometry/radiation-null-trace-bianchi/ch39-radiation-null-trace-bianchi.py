#!/usr/bin/env python3
"""Exact smooth component and surface-counterterm replay in affine coordinates."""

import argparse
from fractions import Fraction as Q
import hashlib
from itertools import product
from pathlib import Path


INDICES = range(4)  # phi, xi, y, z
XI = 1


def zero_matrix():
    return [[Q(0) for _ in INDICES] for _ in INDICES]


def multiply(left, right):
    return [[sum(left[i][k]*right[k][j] for k in INDICES)
             for j in INDICES] for i in INDICES]


def verify_sources(directory):
    pins = {
        "radiation-positive-area-null-extension/README.md":
            "a64e5efef961f80eac3d6a97e393045985652d279e78af84d15252c0e979ecdd",
        "radiation-null-curvature-density/README.md":
            "ab002495363da7357d8715e942851fa9eb0f7391099b35c7136f6603f2c297a7",
    }
    for name, expected in pins.items():
        path = directory / name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, path


def metric_jets(nu, ac, x, a, ap, app):
    F = ac*x/a
    Fp = ac/a-ac*x*ap/a**2
    Fpp = -2*ac*ap/a**2-ac*x*app/a**2+2*ac*x*ap**2/a**3
    g, dg, ddg, inverse = (zero_matrix() for _ in range(4))
    g[0][0] = F
    g[0][1] = g[1][0] = -1/(2*nu)
    inverse[0][1] = inverse[1][0] = -2*nu
    inverse[1][1] = -4*nu**2*F
    dg[0][0], ddg[0][0] = Fp, Fpp
    for j in (2, 3):
        g[j][j], inverse[j][j] = a*a, 1/(a*a)
        dg[j][j], ddg[j][j] = 2*a*ap, 2*(ap*ap+a*app)
    assert multiply(g, inverse) == [[Q(i == j) for j in INDICES] for i in INDICES]
    return g, dg, ddg, inverse, F, Fp


def ricci_tensor(g, dg, ddg, inverse):
    inverse_prime = multiply(multiply(inverse, dg), inverse)
    inverse_prime = [[-value for value in row] for row in inverse_prime]

    def christoffel(i, j, k, derivative=False):
        def derivative_row(matrix, l):
            return ((matrix[l][k] if j == XI else 0)
                    + (matrix[l][j] if k == XI else 0)
                    - (matrix[j][k] if l == XI else 0))

        answer = sum((inverse_prime[i][l] if derivative else inverse[i][l])
                     * derivative_row(dg, l) for l in INDICES)/2
        if derivative:
            answer += sum(inverse[i][l]*derivative_row(ddg, l) for l in INDICES)/2
        return answer

    G = [[[christoffel(i,j,k) for k in INDICES]
          for j in INDICES] for i in INDICES]
    Gp = [[[christoffel(i,j,k, derivative=True) for k in INDICES]
           for j in INDICES] for i in INDICES]
    ricci = zero_matrix()
    for j, k in product(INDICES, repeat=2):
        derivative = Gp[XI][j][k]
        if k == XI:
            derivative -= sum(Gp[i][j][i] for i in INDICES)
        quadratic = sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i]
                        for i, l in product(INDICES, repeat=2))
        ricci[j][k] = derivative+quadratic
    return ricci


def full_density(nu, ac, x, a, ap, app):
    g, dg, ddg, inverse, F, Fp = metric_jets(nu, ac, x, a, ap, app)
    ricci = ricci_tensor(g, dg, ddg, inverse)
    scalar = sum(inverse[i][j]*ricci[i][j] for i, j in product(INDICES, repeat=2))
    density_factor = a*a/(2*nu)
    assert density_factor*scalar == 2*nu*ac*(2*ap+3*x*app)
    density = [[density_factor*(ricci[i][j]-g[i][j]*scalar/2)
                for j in INDICES] for i in INDICES]
    expected = zero_matrix()
    expected[1][1] = -a*app/nu
    expected[0][1] = expected[1][0] = ac*(ap+2*x*app)
    expected[0][0] = -2*nu*F*expected[0][1]
    expected[2][2] = expected[3][3] = -nu*ac*x*a*a*app
    assert density == expected
    mixed = multiply(inverse, density)
    raised = multiply(mixed, inverse)
    rhs = sum(dg[i][j]*raised[i][j] for i, j in product(INDICES, repeat=2))/2
    assert mixed[XI][XI] == -2*nu*ac*ap
    assert rhs == -2*nu*ac*app
    assert rhs == 2*nu**2*Fp*density[1][1]+2*ap/a**3*density[2][2]
    trace = sum(mixed[i][i] for i in INDICES)
    assert trace == -density_factor*scalar


def surface_rows(nu, ac, a, ap, surface):
    _, dg, _, inverse, _, Fp = metric_jets(nu, ac, Q(0), a, ap, Q(0))
    mixed = multiply(inverse, surface)
    raised = multiply(mixed, inverse)
    derivative_delta = mixed[XI]
    assert derivative_delta == [-2*nu*surface[0][j] for j in INDICES]
    rhs_delta = sum(dg[i][j]*raised[i][j] for i, j in product(INDICES, repeat=2))/2
    trace = sum(mixed[i][i] for i in INDICES)
    if not any(surface[0]):
        assert rhs_delta == (2*nu**2*Fp*surface[1][1]
                             + ap/a**3*(surface[2][2]+surface[3][3]))
        assert trace == (surface[2][2]+surface[3][3])/a**2
    return derivative_delta, rhs_delta, trace


def check_surface(nu, ac, a, ap):
    # Every symmetric surface component is tested separately.
    for i, j in product(INDICES, repeat=2):
        surface = zero_matrix()
        surface[i][j] = surface[j][i] = Q(1)
        surface_rows(nu, ac, a, ap, surface)
    for null, tangential in product((Q(-3), Q(0), Q(2)), repeat=2):
        surface = zero_matrix()
        surface[1][1] = null
        surface[2][2] = surface[3][3] = tangential
        differentiated, rhs, trace = surface_rows(nu, ac, a, ap, surface)
        assert not any(differentiated)
        if trace == 0:
            assert (rhs == 0) == (null == 0)
        assert (trace == rhs == 0) == (null == tangential == 0)
    # Subtract a positive pure-null density. Its trace and differentiated
    # delta vanish, but the remaining divergence defect has positive sign.
    for counterterm in (Q(1, 3), Q(7)):
        surface = zero_matrix()
        surface[1][1] = -counterterm
        differentiated, rhs, trace = surface_rows(nu, ac, a, ap, surface)
        assert not any(differentiated) and trace == 0
        assert -rhs == 2*nu**2*ac/a*counterterm > 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    verify_sources(args.sources)
    count = 0
    for nu, ac, a, x, ap, app in product(
        (Q(1, 3), Q(2)), (Q(2), Q(5, 2)), (Q(1, 2), Q(3)),
        (Q(-1), Q(0), Q(3, 2)), (Q(-2), Q(0), Q(1, 3)),
        (Q(-3, 2), Q(0), Q(2)),
    ):
        full_density(nu, ac, x, a, ap, app)
        count += 1
    surface_count = 0
    for nu, ac, a, ap in product((Q(1, 3), Q(2)), (Q(2), Q(5, 2)),
                                 (Q(1, 2), Q(3)), (Q(-2), Q(0), Q(1, 3))):
        check_surface(nu, ac, a, ap)
        surface_count += 1
    print(f"Pinned sources and full coordinate Ricci contraction passed ({count} jets).")
    print(f"Contracted Bianchi and trace-free surface obstruction passed ({surface_count} jets).")


if __name__ == "__main__":
    main()
