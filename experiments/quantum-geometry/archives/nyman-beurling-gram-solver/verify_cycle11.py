#!/usr/bin/env python3
"""Cycle 11 finite certificates. Requires python-flint 0.9.0, NumPy, SciPy."""

import argparse
import json
import os
import sys
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path
from time import monotonic

# Pin common BLAS implementations to one thread for reproducible proposals/iterates.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import flint
from flint import acb, arb, arb_mat, ctx, fmpq
import numpy as np
from scipy import linalg

SIZES = (8, 16, 32, 64, 128, 256, 512)
CUTOFFS = (10, 25, 50, 100, 200, 400)
BENCHMARKS = ((16, 50), (32, 100), (64, 200), (128, 400), (128, 1600))
DIAGONALS = (4, 8, 16, 32, 64, 128, 256, 512)
START = monotonic()


def log(message):
    print(f"[{monotonic() - START:7.2f}s] {message}", flush=True)


def matrix(n, m, entry):
    return arb_mat(n, m, [entry(i, j) for i in range(n) for j in range(m)])


def eye(n):
    return matrix(n, n, lambda i, j: int(i == j))


def col(values):
    return arb_mat([[x] for x in values])


def section(a, rows, cols):
    return arb_mat([[a[i, j] for j in cols] for i in rows])


def leading(a, n):
    return section(a, range(n), range(n))


def float_matrix(a):
    return np.fromiter((float(x) for x in a.entries()), float).reshape(a.nrows(), a.ncols())


def exact_float_matrix(a):
    n, m = a.shape
    return arb_mat(n, m, [arb(float(x)) for x in a.flat])


def sum_balls(values):
    return sum(values, arb(0))


def frob(a):
    lower = sum_balls(x.abs_lower()**2 for x in a.entries()).sqrt()
    upper = sum_balls(x.abs_upper()**2 for x in a.entries()).sqrt()
    return lower.union(upper)


def inf_bound(a):
    return max(sum_balls(abs(a[i, j]).abs_upper() for j in range(a.ncols())).upper()
               for i in range(a.nrows()))


def norm_bound(a):
    return (inf_bound(a) * inf_bound(a.transpose())).sqrt().upper()


def around(radius):
    return arb(0, radius.abs_upper())


def positive(ball):
    return arb(0).max(ball)


def small_error(a, scale=1):
    assert a.contains(arb_mat(a.nrows(), a.ncols()))
    error = frob(a)
    assert error < scale * arb(2)**(-ctx.prec + 50), error
    return error


def intersect(a, b):
    assert a.overlaps(b), (a, b)
    return a.intersection(b)


def analytic_polar(v):
    """Arb enclosure of Q=V(V^T V)^(-1/2) by a first-order series.

    With E=V^T V-I and e >= ||E||_2 < 1, |binomial(-1/2,k)| <= 1.
    The omitted series gives ||Q-V(I-E/2)||_2 <= sqrt(1+e)*e^2/(1-e).
    """
    v = exact_float_matrix(v)
    identity = eye(v.ncols())
    e_matrix = v.transpose() * v - identity
    e = inf_bound(e_matrix)
    assert e < arb(1) / 2
    defect = ((1 + e).sqrt() * e**2 / (1 - e)).upper()
    return v * (identity - e_matrix / 2), defect


def sorted_eigenballs(a, proposal=None):
    """Sorted eigenvalue balls by an exact orthogonal polar basis and Weyl."""
    n = a.nrows()
    if proposal is None:
        _, proposal = linalg.eigh(float_matrix(a), driver="evd")
    q, defect = analytic_polar(proposal)
    h = q.transpose() * a * q
    centers = [h[i, i].mid() for i in range(n)]
    remainder = inf_bound(h - matrix(n, n, lambda i, j: centers[i] if i == j else 0))
    # Both h and A are symmetric in exact arithmetic. The interval row sums
    # bound the norm of the exact symmetric matrices even with asymmetric radii.
    correction = defect * (2 + defect) * inf_bound(a)
    radius = (remainder + correction).upper()
    return [x + around(radius) for x in sorted(centers)]


def spectrum(a):
    values = sorted_eigenballs(a)
    assert values[0] > 0, values[0]
    return {"values": values, "min": values[0], "max": values[-1],
            "condition": values[-1] / values[0]}


def singular_values(a):
    """All ordered singular values, by both Gram and two-sided SVD residuals."""
    m, n = a.nrows(), a.ncols()
    assert m <= n
    u, _, vt = linalg.svd(float_matrix(a), full_matrices=True, lapack_driver="gesvd")
    gram = sorted_eigenballs(a * a.transpose(), u)
    left, delta_left = analytic_polar(u)
    right, delta_right = analytic_polar(vt.T)
    h = left.transpose() * a * right
    diagonal = [h[i, i].mid() for i in range(m)]
    error = norm_bound(h - matrix(m, n, lambda i, j: diagonal[i] if i == j else 0))
    correction = (delta_left + delta_right + delta_left * delta_right) * norm_bound(a)
    radius = (error + correction).upper()
    svd = [positive(abs(x) + around(radius)) for x in sorted(diagonal, key=abs)]
    def sqrt_nonnegative(ball):
        assert ball.upper() >= 0
        return max(arb(0), ball.lower()).sqrt().union(ball.upper().sqrt())

    return [intersect(sqrt_nonnegative(x), y) for x, y in zip(gram, svd)]


def rank(values, threshold):
    assert all(x < threshold or x > threshold for x in values), (threshold, values)
    return sum(x > threshold for x in values)


def low_box(bottom, top):
    """Recursively cover the rectangle by a shared dyadic partition."""
    stack = [(arb(1) / 2, arb(3) / 4, arb(bottom), arb(top))]
    width_x, width_y = arb(1) / 128, arb(3) / 512
    lower = arb(3) / 16
    leaves, visits = 0, 0
    while stack:
        x0, x1, y0, y1 = stack.pop()
        x, y = (x0 + x1) / 2, (y0 + y1) / 2
        visits += 1
        if y1 - y0 > width_y:
            stack.extend([(x0, x1, y0, y), (x0, x1, y, y1)])
        elif x1 - x0 > width_x:
            stack.extend([(x0, x, y0, y1), (x, x1, y0, y1)])
        else:
            rectangle = acb(x + around((x1 - x0) / 2), y + around((y1 - y0) / 2))
            assert rectangle.zeta().abs_lower() > lower, rectangle
            leaves += 1
    return {"lower_bound": lower, "leaves": leaves, "evaluations": leaves, "tree_nodes": visits}


@lru_cache(maxsize=None)
def cotangents(q):
    return [(arb(j) / q).cot_pi() for j in range(1, (q + 1) // 2)]


@lru_cache(maxsize=None)
def vasyunin(p, q):
    return sum_balls((2 * (p * j % q) - q) * cot
                     for j, cot in enumerate(cotangents(q), 1)) / q


@lru_cache(maxsize=None)
def gram_constant():
    return (2 * arb.pi()).log() - arb.const_euler()


@lru_cache(maxsize=None)
def gram_entry(a, b):
    if a > b:
        return gram_entry(b, a)
    d = gcd(a, b)
    if d > 1:
        return gram_entry(a // d, b // d) / d
    return (gram_constant() * (a + b) + (a - b) * (arb(b) / a).log()
            - arb.pi() * (vasyunin(a % b, b) + vasyunin(b % a, a))) / (2 * a * b)


def congruence(a, transform):
    return (transform * a) * transform.transpose()


def quad_form(a, x):
    return (x.transpose() * (a * x))[0, 0]


def laplace(g, a, roots, kt):
    n = a.nrows()
    k = matrix(n, n, lambda i, j: roots[min(i, j)] / roots[max(i, j)])
    rho = [arb(0)] + [roots[i - 1] / roots[i] for i in range(1, n)]
    lam = [arb(1) / (i + 1) for i in range(n)]
    inv_root_lam = [1 / x.sqrt() for x in lam]
    transform = matrix(n, n, lambda i, j: inv_root_lam[i] if i == j else
                       -rho[i] * inv_root_lam[i] if i == j + 1 else arb(0))
    inverse = transform.transpose() * transform
    # Reverse differences whiten Ktilde using lambda_j=1/(j(j+1)), lambda_N=1/N.
    weights = [i * (i + 1) if i < n else n for i in range(1, n + 1)]
    kt_inverse = matrix(n, n, lambda i, j: (
        weights[i] + (weights[i - 1] if i else 0) if i == j
        else -weights[min(i, j)] if abs(i - j) == 1 else 0))
    # The exact K Cholesky entries are 1/sqrt(i+1) for 0 <= j <= i.
    lower = matrix(n, n, lambda i, j: 1 / roots[i] if j <= i else arb(0))
    x = col([arb(0)] * (n - 2) + [-roots[-2], roots[-1]])
    mass = quad_form(k, x)
    ell = (arb(n) / (n - 1)).log() + arb.pi() * (vasyunin(1, n - 1) - vasyunin(1, n))
    energy = quad_form(a, x)
    assert mass.contains(1) and energy.overlaps(ell)
    log_n = arb(n).log()
    euler = 1 / (2 * arb(4).exp() * (1 + 2 / log_n) * (1 + log_n / 2)**4 * n)
    spec = spectrum(congruence(a, transform))
    inverse_norm_bound = arb(0).union(inf_bound(inverse))
    assert inverse_norm_bound < 4 * n
    assert euler < spec["min"] and ell < spec["max"], (n, ell, spec["max"])
    return k, inverse, transform, {
        "G": spectrum(g), "A": spectrum(a), "Laplace": spec,
        "K_inverse_error": small_error(k * inverse - eye(n)),
        "Ktilde_inverse_error": small_error(kt * kt_inverse - eye(n)),
        "K_cholesky_error": small_error(lower * lower.transpose() - k),
        "K_inverse_norm_bound": inverse_norm_bound, "diff_mass": mass,
        "diff_energy": energy, "L": ell, "Euler": euler,
    }


def square(x):
    return (x * x).nonnegative_part()


def zero_vectors(a, k, gamma):
    n = a.nrows()
    answer = {}
    for name, left, start in (("full", 1, arb(0)),
                              ("sqrt", isqrt(n - 1) + 1, arb(1) / 2),
                              ("source_3_4", isqrt(isqrt(n**3 - 1)) + 1, arb(3) / 4)):
        scale = arb(n).log()
        x = col([arb(0) if i < left or i == n else
                 square(((arb(i).log() / scale - start) / (1 - start)).sin_pi())
                 * (gamma * arb(i).log()).cos() / i for i in range(1, n + 1)])
        answer[name] = {"start": left, "quotient": quad_form(a, x) / quad_form(k, x)}
    return answer


def mobius(n):
    values = [0, 1] + [0] * (n - 1)
    for d in range(1, n + 1):
        for j in range(2 * d, n + 1, d):
            values[j] -= values[d]
    return values


def mertens_check(n, mu, kt, m, spec):
    delta = [fmpq(0)] + [fmpq(mu[a]) for a in range(1, n)]
    delta.append(-n * sum(delta[a] / a for a in range(1, n)))
    assert sum(delta[a] / a for a in range(1, n + 1)) == 0
    cumulative = [sum(delta[1:j+1]) for j in range(1, n + 1)]
    jumps = [sum(delta[a] for a in range(1, j + 1) if j % a == 0)
             for j in range(1, n)]
    assert jumps == [1] + [0] * (n - 2)
    beta = sum(sum(jumps[:j])**2 / (j * (j + 1)) for j in range(1, n))
    assert beta == fmpq(n - 1, n)
    lower = sum(cumulative[j - 1]**2 / (j * (j + 1)) for j in range(1, n)) / beta
    correction = cumulative[-1]**2 / (n * beta)
    exact = lower + correction
    c = col(arb(x) for x in delta[1:])
    mass = quad_form(m, c)
    quotient = quad_form(kt, c) / arb(beta)
    assert mass.contains(arb(beta)) and quotient.contains(arb(exact))
    assert correction >= 0 and arb(exact) < spec["max"]
    checks = 0
    if n <= 64:
        for coefficients in ([fmpq((-1)**a * (a + 2), a + 1) for a in range(1, n + 1)],
                             [fmpq((a * a + 3 * a + 1) % 11 - 5) for a in range(1, n + 1)],
                             delta[1:]):
            alpha = sum(c / a for a, c in enumerate(coefficients, 1))
            g = [0] + [j * alpha - sum(c * (j // a) for a, c in enumerate(coefficients, 1))
                       for j in range(1, n + 1)]
            for j in range(1, n + 1):
                assert sum(coefficients[:j]) == alpha - sum(mu[k] * g[j // k]
                                                             for k in range(1, j + 1))
                checks += 1
    return {"identity_checks": checks, "mass": arb(beta), "mass_direct": mass,
            "lower": arb(lower), "quotient": arb(exact), "quotient_direct": quotient,
            "correction": arb(correction)}


def spatial(g, kt, ell, mu):
    n = g.nrows()
    d = [arb(1) / a for a in range(1, n + 1)]
    q = [arb(1) / (a * (a + 1)) for a in range(1, n + 1)]
    logs = [(arb(a + 1) / a).log() for a in range(1, n + 1)]
    mean = [log / weight for log, weight in zip(logs, q)]
    variance = [1 - log * avg for log, avg in zip(logs, mean)]
    assert all(v > 0 for v in variance)
    beta = 1 + sum_balls(variance[:-1])
    weights = [beta] + q[:-1]
    sqrt_weights = [x.sqrt() for x in weights]
    u = matrix(n, n, lambda i, j: d[j] if i == 0 else i // (j + 1) - mean[i - 1] * d[j])
    factor = matrix(n, n, lambda i, j: sqrt_weights[i] * u[i, j])
    m = factor.transpose() * factor
    update = col(q[-1].sqrt() * (n // (j + 1) - mean[-1] * d[j]) for j in range(n))
    plus = m + update * update.transpose()
    div = [list(range(k, n + 1, k)) for k in range(1, n + 1)]

    def inverse_factor(y):
        alpha = y[0] / sqrt_weights[0]
        cumulative = [arb(0)] + [y[i] / sqrt_weights[i] + mean[i - 1] * alpha
                                 for i in range(1, n)]
        jumps = [arb(0)] + [cumulative[i] - cumulative[i - 1] for i in range(1, n)]
        c = [arb(0)] * n
        for k in range(1, n):
            if mu[k]:
                for a in div[k - 1]:
                    if a < n:
                        c[a - 1] += mu[k] * jumps[a // k]
        c[-1] = n * (alpha - sum_balls(x * y for x, y in zip(d, c)))
        return c

    def adjoint_factor(r):
        alpha = n * r[-1]
        centered = [r[i] - alpha * d[i] for i in range(n - 1)]
        jumps = [arb(0)] * (n - 1)
        for k in range(1, n):
            if mu[k]:
                for a in div[k - 1]:
                    if a < n:
                        jumps[a // k - 1] += mu[k] * centered[a - 1]
        cumulative = [jumps[i] - jumps[i + 1] for i in range(n - 2)] + [jumps[-1]]
        return [(alpha + sum_balls(x * y for x, y in zip(mean, cumulative))) / sqrt_weights[0]
                ] + [x / w for x, w in zip(cumulative, sqrt_weights[1:])]

    def m_solve(r):
        return inverse_factor(adjoint_factor(r))

    v = col(m_solve(update.entries()))
    denom = 1 + (update.transpose() * v)[0, 0]

    def plus_solve(r):
        return col(m_solve(r)) - v * ((v.transpose() * col(r))[0, 0] / denom)

    # Test the inverse routines on every basis vector, then compare against
    # independent general dense Arb inverses. Each individual apply is sparse.
    inverse_t = arb_mat([adjoint_factor([arb(int(i == j)) for i in range(n)])
                         for j in range(n)]).transpose()
    probe = [arb((-1)**i * (i % 7 + 1)) / (i + 1) for i in range(n)]
    m_dense, plus_dense = m.inv(), plus.inv()
    adjoint_error = small_error(inverse_t * factor.transpose() - eye(n))
    inverse_transpose = inverse_t.transpose()
    inverse_dense_formula = inverse_transpose * inverse_t
    inverse_diff = small_error(m_dense - inverse_dense_formula, norm_bound(m_dense))
    plus_inverse_diff = small_error(plus_dense - (inverse_dense_formula - v * v.transpose() / denom),
                                    norm_bound(plus_dense))
    m_apply_error = small_error(col(m_solve(probe)) - m_dense * col(probe), norm_bound(m_dense))
    plus_apply_error = small_error(plus_solve(probe) - plus_dense * col(probe), norm_bound(plus_dense))

    # In whitened coordinates the M+ denominator is I+zz^T. Its inverse
    # square root is I-zz^T/[sqrt(1+s)(1+sqrt(1+s))], s=z^Tz.
    z = inverse_t * update
    root = (1 + (z.transpose() * z)[0, 0]).sqrt()
    inverse_plus_t = inverse_t - z * (z.transpose() * inverse_t) / (root * (1 + root))
    sm = spectrum(congruence(g, inverse_t))
    sp = spectrum(congruence(g, inverse_plus_t))
    sk = spectrum(congruence(kt, inverse_t))
    assert sm["min"] > sp["min"] > 1, (n, sm["min"], sp["min"])
    m_test, plus_test = n * ell / (n - 1), (n + 1) * ell / n
    assert m_test < sm["max"] and plus_test < sp["max"]
    data = {"M": sm, "Mplus": sp, "Ktilde_M": sk, "M_test": m_test, "Mplus_test": plus_test,
            "inverse_M_error": inverse_diff, "inverse_Mplus_error": plus_inverse_diff,
            "apply_M_error": m_apply_error, "apply_Mplus_error": plus_apply_error,
            "factor_inverse_error": adjoint_error,
            "factor_error": small_error(m - u.transpose() *
                                        matrix(n, n, lambda i, j: weights[i] * u[i, j])),
            "rank_one_error": small_error(plus - m - update * update.transpose()),
            "mertens": mertens_check(n, mu, kt, m, sk)}
    if n <= 16:
        def integrate(i, j):
            a, b = i + 1, j + 1
            return d[i] * d[j] + sum_balls(
                d[i] * d[j] - (d[i] * (k // b) + d[j] * (k // a)) * logs[k - 1]
                + (k // a) * (k // b) * q[k - 1] for k in range(1, n))
        direct = matrix(n, n, integrate)
        data["direct_integration_error"] = small_error(m - direct)
        # Completing the square on [N,N+1] leaves this extra slope term.
        extended = direct + matrix(n, n, lambda i, j: d[i] * d[j]
                - (d[i] * (n // (j + 1)) + d[j] * (n // (i + 1))) * logs[-1]
                + (n // (i + 1)) * (n // (j + 1)) * q[-1])
        data["extension_error"] = small_error(extended - plus - matrix(
            n, n, lambda i, j: variance[-1] * d[i] * d[j]))
    return inverse_plus_t, m_solve, plus_solve, data


def quadrature(n, stops, panels_per_unit, order):
    """Arb nodes, positive weights, zeta, phases, and Gram products.

    A(t) uses |zeta(1/2+it)|^2 cos(t log(b/a)) divided by pi(1/4+t^2)
    on the positive half-axis, with the symmetric negative half included.
    Each increasing cutoff reuses all earlier weights and products.
    """
    rule = [arb.legendre_p_root(order, k, weight=True) for k in range(order)]
    h = arb(1) / panels_per_unit
    nodes = [(1 + x) * h / 2 for x, _ in rule]
    weights = [w * h / (2 * arb.pi()) for _, w in rule]
    logs = [arb(k).log() for k in range(1, n + 1)]
    acc = arb_mat(n, n)
    first = 0
    for stop in stops:
        last = stop * panels_per_unit
        for lo in range(first, last, max(1, 512 // order)):
            phases = []
            for j in range(lo, min(last, lo + max(1, 512 // order))):
                for offset, weight in zip(nodes, weights):
                    t = j * h + offset
                    zeta = acb(arb(1) / 2, t).zeta()
                    w = weight * (square(zeta.real) + square(zeta.imag)) / (arb(1) / 4 + t*t)
                    assert w > 0
                    phases.append((t, w.sqrt()))
            entries = []
            for t, root in phases:
                cosines, sines = [], []
                for value in logs:
                    s, c = (t * value).sin_cos()
                    sines.append(root * s)
                    cosines.append(root * c)
                entries.extend(cosines)
                entries.extend(sines)
            feature = arb_mat(2 * len(phases), n, entries)
            acc = acc + feature.transpose() * feature
        log(f"Gauss–Legendre H=1/{panels_per_unit}, p={order}, N<={n}, T={stop}")
        yield stop, acc
        first = last


def ellipse_error(n, t, p):
    """Absolute error for H=1/2, rho=4 on [0,T].

    |Im z| <= 15/32 implies Re(1/2 +/- iz) >= 1/32 and
    |1 - (1/2 +/- iz)| >= 1/32. The Euler-summation identity
    zeta(s)/s = 1/(s-1) - integral_1^infty frac(x) x^(-s-1) dx
    gives |zeta(s)/s| <= 64. The product of the two s factors is
    1/4+z^2, so the analytic integrand modulus is at most
    M=4096*N^(15/32)/pi. A Chebyshev coefficient has modulus at most
    2*M*rho^-k. Gauss and the integral both have total mass H,
    and are exact through degree 2p-1. Sum the geometric remainder.
    """
    rho = arb(4)
    max_modulus = 4096 * arb(n)**(arb(15) / 32) / arb.pi()
    return 4 * t * max_modulus * rho**(-2 * p) / (1 - 1 / rho)


def chebyshev_bounds(spec):
    # Outward-rounded dyadic endpoints with a fixed mantissa length. The
    # small grid also makes the float64 iteration reproducible across runs.
    bounds = []
    # Decimal ball roundtrips can increase an Arb radius by a few ulps of
    # its 30-bit magnitude. Keep a guard when writing both solver endpoints.
    low, high = spec["min"], spec["max"]
    guarded_low = (low.lower() - low.rad() / 16).lower()
    guarded_high = (high.upper() + high.rad() / 16).upper()
    for x, rounding in ((guarded_low, arb.floor), (guarded_high, arb.ceil)):
        mantissa, exponent = x.man_exp()
        step = arb(2)**(int(exponent) + abs(int(mantissa)).bit_length() - 40)
        bounds.append(float(rounding(x / step) * step))
    assert arb(bounds[0]) <= spec["min"].lower() and arb(bounds[1]) >= spec["max"].upper()
    assert bounds[0] > 0
    return bounds


def float_actions(n, mu, roots, scaled):
    from scipy.sparse import csr_matrix

    row, column, data = [], [], []
    for k in range(1, n):
        if mu[k]:
            for a in range(k, n, k):
                row.append(a - 1)
                column.append(a // k - 1)
                data.append(mu[k])
    mob = csr_matrix((data, (row, column)), shape=(n - 1, n - 1))
    mob_t = mob.T.tocsr()
    j = np.arange(1, n + 1, dtype=np.float64)
    d = 1 / j
    q = 1 / (j * (j + 1))
    logs = np.log1p(d)
    mean = logs / q
    beta = 1 + np.sum(1 - (mean * logs)[:-1])
    rho = roots[:-1] / roots[1:]
    u = np.sqrt(q[-1]) * (np.floor_divide(n, j) - mean[-1] * d)

    def lap(r):
        if not scaled:
            r = roots * r
        y = r.copy()
        y[1:] = (r[1:] - rho * r[:-1]) * j[1:]
        y[:-1] -= rho * y[1:]
        return y if scaled else roots * y

    def spatial_m(r):
        alpha = n * r[-1]
        jumps = mob_t @ (r[:-1] - alpha * d[:-1])
        cum = jumps - np.r_[jumps[1:], 0.]
        slope = (alpha + mean[:-1] @ cum) / beta
        cumulative = cum / q[:-1] + mean[:-1] * slope
        c = mob @ np.diff(cumulative, prepend=0)
        return np.r_[c, n * (slope - d[:-1] @ c)]

    correction = spatial_m(u)
    denom = 1 + u @ correction

    def spatial(r):
        if scaled:
            r = r / roots
        y = spatial_m(r) - correction * ((correction @ r) / denom)
        return y / roots if scaled else y

    return lap, spatial


def solver_runs(system, rhs, g, exact_solution, roots, mu, spec, lap_spec, n, scaled):
    """Stop at the first recomputed binary64 residual also certified by Arb."""
    a, b = float_matrix(system), float_matrix(rhs)[:, 0]
    b_norm = float(linalg.norm(b)) if not scaled else 1.0
    b_norm_arb = frob(rhs) if not scaled else arb(1)
    tolerance = arb("1e-10")
    lap, spatial = float_actions(n, mu, np.array([float(x) for x in roots]), scaled)
    root_mat = col(roots)
    spec_window = chebyshev_bounds(spec)
    lap_window = chebyshev_bounds(lap_spec)

    def accept(x, step, residual):
        if linalg.norm(residual) / b_norm > 1e-10:
            return None
        iterate = exact_float_matrix(x.reshape(n, 1))
        check = frob(rhs - system * iterate) / b_norm_arb
        if not check < tolerance:
            return None
        c = col(root_mat[i, 0] * iterate[i, 0] for i in range(n)) if scaled else iterate
        err = c - exact_solution
        energy = quad_form(g, err)
        assert energy > 0
        return {"iterations": step, "residual": check, "excess": energy}

    def cg(apply):
        x = np.zeros(n)
        r = b.copy()
        z = apply(r)
        direction = z.copy()
        rz = r @ z
        for step in range(1, 100001):
            image = a @ direction
            curvature = direction @ image
            assert curvature > 0, (n, step, curvature)
            alpha = rz / curvature
            x += alpha * direction
            residual = b - a @ x
            result = accept(x, step, residual)
            if result is not None:
                return result
            r -= alpha * image
            z = apply(r)
            new_rz = r @ z
            assert new_rz > 0, (n, step, new_rz)
            direction = z + (new_rz / rz) * direction
            rz = new_rz
        raise RuntimeError(f"CG cap at N={n}")

    def cheb(apply, window):
        lower, upper = window
        center, radius = (upper + lower) / 2, (upper - lower) / 2
        ratio = radius / center
        delta = apply(b) / center
        x = delta.copy()
        for step in range(1, 100001):
            residual = b - a @ x
            result = accept(x, step, residual)
            if result is not None:
                return result
            inverse = 1 / (center - radius * ratio / 2)
            next_ratio = radius * inverse / 2
            delta = inverse * apply(residual) + (ratio * next_ratio) * delta
            x += delta
            ratio = next_ratio
        raise RuntimeError(f"Chebyshev cap at N={n}")

    def identity(x):
        return x

    return {"CG": cg(identity), "Cheb": cheb(identity, spec_window),
            "Lap_Cheb": cheb(lap, lap_window), "Lap_PCG": cg(lap), "Mplus_PCG": cg(spatial),
            "lap_endpoints": list(map(arb, lap_window)), "measured_endpoints": list(map(arb, spec_window))}


def block_ranges(n):
    return {"separated": (range(n // 4), range(3 * n // 4, n)),
            "adjacent": (range(n // 2), range(n // 2, n))}


def thresholds():
    return [arb(1) / 10**k for k in range(2, 6)]


def cutoff_block(full, truncated, full_values, tolerance):
    """Compare rank at the same absolute scale for each block."""
    tail_values = singular_values(full - truncated)
    truncated_values = singular_values(truncated)
    tau = thresholds()
    full_ranks = [rank(full_values, t) for t in tau]
    truncated_ranks = [rank(truncated_values, t) for t in tau]
    tail_ranks = [rank(tail_values, t) for t in tau]
    truncated_half = [rank(truncated_values, t / 2) for t in tau]
    tail_half = [rank(tail_values, t / 2) for t in tau]
    weyl_lower = [max(0, a - b) for a, b in zip(full_ranks, truncated_half)]
    assert all(x <= y for x, y in zip(weyl_lower, tail_half))
    assert max(x.rad() for x in truncated.entries()) < tolerance
    return {"truncated": truncated_values, "tail": tail_values, "full_rank": full_ranks,
            "truncated_rank": truncated_ranks, "tail_rank": tail_ranks,
            "truncated_half_rank": truncated_half, "tail_half_rank": tail_half,
            "weyl_lower": weyl_lower}


def diag_integral(k):
    """Use u=4y and integrate the exact step product over period translates."""
    j = k - 1
    period = 4 * k * j
    breaks = sorted(set().union(*(range(0, period + 1, d) for d in (j, k, 4*j, 4*k))))
    integral = arb(0)
    for left, right in zip(breaks, breaks[1:]):
        h_u = j * (left // j) - k * (left // k)
        h_quarter = j * (left // (4*j)) - k * (left // (4*k))
        if h_u * h_quarter:
            # Sum 1/(left+lP)-1/(right+lP) for l >= 0.
            integral += h_u * h_quarter * (
                (arb(right) / period).digamma() - (arb(left) / period).digamma())
    return 2 * integral / period


def diagonal_certificate(k):
    j = k - 1
    direct = 2 * ((k + j) * gram_entry(1, 4) -
                  k * j * (gram_entry(j, 4*k) + gram_entry(k, 4*j)))
    integral = diag_integral(k)
    assert direct.overlaps(integral)
    remainder = integral - arb(k).log() / 2
    constant = (1 + arb.const_euler() - (8 * arb.pi()).log()) / 2
    correction = remainder - constant
    assert remainder > -8
    # Explicit uniform-in-this-grid reading of the proposed 1/k correction.
    assert abs(k * correction - 1) < arb(3) / 50
    return {"matrix": direct, "integral": integral, "offset": remainder,
            "cusp_constant": constant, "correction": correction, "k_times_correction": k * correction}


def stable_ceil(ball):
    result = ball.ceil().unique_fmpz()
    assert result is not None, ball
    return int(result)


def obstruction(n, av, gv, full_sep):
    m = n // 16
    indices = list(range(3 * m + 1, 4 * m + 1))
    # B_mult = A[k,4l]. Multiply by sqrt(k) and sqrt(l), then difference.
    # The same X is 2 times the forward differences of kl*G[k,4l].
    a_block = matrix(m, m, lambda i, j: arb(indices[i] * indices[j]).sqrt()
                     * av[indices[i] - 1, 4 * indices[j] - 1])
    g_block = matrix(m, m, lambda i, j: 4 * indices[i] * indices[j]
                     * gv[indices[i] - 1, 4 * indices[j] - 1])
    diff = matrix(m-1, m, lambda i, j: int(j == i + 1) - int(j == i))
    x = congruence(a_block, diff)
    assert small_error(congruence(g_block, diff) - 2*x) < arb(2)**(-ctx.prec + 50)
    for i, k in enumerate(indices[1:]):
        j = k - 1
        expected = 2 * ((k + j) * gram_entry(1, 4) -
                        k*j*(gram_entry(j, 4*k) + gram_entry(k, 4*j)))
        assert x[i, i].overlaps(expected)
    trace = x.trace()
    norm = singular_values(x)[-1]
    rows = {}
    gi = section(gv, *block_ranges(n)["separated"])
    raw = singular_values(gi)
    for name, values, tau, cap in (
        ("A_log", full_sep, arb(n).log() / (8*n), arb(n) * (arb(n).log() / (8*n))),
        ("A_linear", full_sep, arb(1) / (10*n), arb(1) / 10),
        ("G_log", raw, arb(n).log() / (4*n*n), arb(n).log() / 8),
        ("G_linear", raw, arb(1) / (5*n*n), arb(1) / 10),
    ):
        bound = (trace - (m - 1) * cap) / norm
        lower = stable_ceil(bound)
        actual = rank(values, tau)
        assert lower <= actual
        rows[name] = {"tau": tau, "continuous_lower": bound, "ceil": lower, "rank": actual}
    return {"m": m, "trace": trace, "norm": norm, "ranks": rows,
            "raw_values": raw, "scaled_values": full_sep}


def encode(value):
    if isinstance(value, arb):
        assert value.is_finite(), value
        # Keep the exact binary midpoint and radius. A printed decimal
        # radius may be substantially wider even at a high digit count.
        mid, mid_exp = value.mid().man_exp()
        rad, rad_exp = value.rad().man_exp()
        return f"dyadic:{mid},{mid_exp}:{rad},{rad_exp}"
    if isinstance(value, dict):
        return {str(k): encode(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(x) for x in value]
    assert type(value) is int, type(value)
    return value


def run(prec):
    ctx.prec = prec
    assert flint.__version__ == "0.9.0"
    log(f"python-flint {flint.__version__} | NumPy {np.__version__} | SciPy {sys.modules['scipy'].__version__}")
    log(f"Python {sys.executable} | {prec}-bit Arb")
    full_box, half_box = low_box(-3, 3), low_box(0, 3)
    c_box_lb = arb(3) / 16
    assert full_box["lower_bound"] == c_box_lb == half_box["lower_bound"]
    zero = acb.zeta_zero(1)
    assert zero.real == arb(1) / 2 and zero.zeta().contains(0)
    results = {"box": {"full": full_box, "half": half_box, "c_box_lb": c_box_lb},
               "gamma1": zero.imag, "sizes": {}, "surrogates": {}, "blocks": {}, "diagonal": {}}
    log("Low-height rectangles and first zeta zero certified")
    n_max = SIZES[-1]
    roots_all = [arb(j).sqrt() for j in range(1, n_max + 1)]
    g = matrix(n_max, n_max, lambda i, j: gram_entry(i + 1, j + 1))
    a = matrix(n_max, n_max, lambda i, j: roots_all[i] * roots_all[j] * g[i, j])
    mu = mobius(n_max)
    systems, offdiag = {}, {}
    for n in SIZES:
        gv, av = leading(g, n), leading(a, n)
        kt = matrix(n, n, lambda i, j: arb(1) / (max(i, j) + 1))
        roots = roots_all[:n]
        k, _, lap_factor, p1 = laplace(gv, av, roots, kt)
        if n >= 32:
            p1["zero_vectors"] = zero_vectors(av, k, zero.imag)
            assert all(x["quotient"] > p1["Laplace"]["min"] for x in p1["zero_vectors"].values())
        mplus_factor, _, _, p3 = spatial(gv, kt, p1["L"], mu)
        rhs = col((arb(j).log() + 1 - arb.const_euler()) / j for j in range(1, n + 1))
        optimum = gv.solve(rhs)
        d_n_sq = 1 - (rhs.transpose() * optimum)[0, 0]
        assert d_n_sq > 0
        lap_exact = p1["Laplace"]  # G with denominator D^-1/2 K D^-1/2
        solution_data = solver_runs(gv, rhs, gv, optimum, roots, mu, p1["G"], lap_exact, n, False)
        results["sizes"][n] = {"laplace": p1, "spatial": p3, "exact_solvers": solution_data,
                               "d_N_squared": d_n_sq}
        if n >= 32:
            blocks = {key: section(av, *ranges) for key, ranges in block_ranges(n).items()}
            full_values = {key: singular_values(block) for key, block in blocks.items()
                           if n <= 256 or key == "separated"}
            results["sizes"][n]["obstruction"] = obstruction(n, av, gv, full_values["separated"])
            if n <= 256:
                offdiag[n] = (blocks, full_values)
                results["blocks"][n] = {"full": full_values, "cutoffs": {}}
        if any(n == target for target, _ in BENCHMARKS):
            systems[n] = (gv, av, roots, rhs, optimum, lap_factor, mplus_factor)
        log(f"Exact Gram and preconditioners certified at N={n}")
    for k in DIAGONALS:
        results["diagonal"][k] = diagonal_certificate(k)
    log("Independent periodic-integral cusp diagonals certified")

    benchmark_refs = {50: ("0.03405", "0.08888"), 100: ("0.01710", "0.07073"),
                      200: ("0.009661", "0.04753"), 400: ("0.004814", "0.03400"),
                      1600: ("0.006411", None)}
    by_stop = {t: n for n, t in BENCHMARKS}
    for t, a_hat_all in quadrature(128, by_stop, 8, 8):
        n = by_stop[t]
        gv, av, roots, rhs, optimum, lap_factor, mplus_factor = systems[n]
        a_hat = leading(a_hat_all, n)
        plain = spectrum(a_hat)
        lap_spec = spectrum(congruence(a_hat, lap_factor))
        to_unscale = matrix(n, n, lambda i, j: 1 / roots[i] if i == j else arb(0))
        unscaled = congruence(a_hat, to_unscale)
        spatial_spec = spectrum(congruence(unscaled, mplus_factor))
        differences = sorted_eigenballs(av - a_hat)
        error = abs(differences[0]).max(abs(differences[-1]))
        for value, ref in zip((plain["min"], error), benchmark_refs[t]):
            if ref is not None:
                nearest = arb(ref)
                places = len(ref.split(".")[1])
                assert abs(value - nearest) < arb(1) / (2 * 10**places), (t, value, ref)
        if t == 1600:
            # Cycle 6 also quotes the relative norm error in the original G coordinates.
            unscaled_defect = sorted_eigenballs(gv - unscaled)
            relative_error = abs(unscaled_defect[0]).max(abs(unscaled_defect[-1])) / (
                results["sizes"][n]["laplace"]["G"]["max"])
            assert abs(relative_error - arb("0.00053419")) < arb("5e-9")
        else:
            relative_error = None
        solved = solver_runs(a_hat, col(rhs[j, 0] * roots[j] for j in range(n)), gv,
                             optimum, roots, mu, plain, lap_spec, n, True)
        entry = {"n": n, "plain": plain, "laplace": lap_spec, "spatial": spatial_spec,
                 "scaled_error": error, "solvers": solved}
        if relative_error is not None:
            entry["unscaled_relative_error"] = relative_error
        results["surrogates"][t] = entry
        log(f"Surrogate spectrum and five iterates certified at N={n}, T={t}")

    order = 41
    limit = arb("1e-40")
    q_error = ellipse_error(256, 400, order)
    q_finer = ellipse_error(64, 400, order + 6)
    assert q_error < limit and q_finer < limit
    results["quadrature"] = {"order": order, "check_order": order + 6, "panels": 800,
                             "entry_error_bound": q_error, "check_error_bound": q_finer}
    for t, grid in quadrature(256, CUTOFFS, 2, order):
        for n, (blocks, full_values) in offdiag.items():
            data = {}
            padding = around(ellipse_error(n, t, order))
            for key, ranges in block_ranges(n).items():
                approx = section(grid, *ranges)
                truncated = matrix(approx.nrows(), approx.ncols(), lambda i, j: approx[i, j] + padding)
                data[key] = cutoff_block(blocks[key], truncated, full_values[key], limit)
            results["blocks"][n]["cutoffs"][t] = data
    _, check_grid = next(quadrature(64, [400], 2, order + 6))
    primary = leading(grid, 64)
    check_difference = max(x.abs_upper() for x in (primary - check_grid).entries())
    combined = ellipse_error(64, 400, order) + q_finer
    assert check_difference < combined, (check_difference, combined)
    results["quadrature"]["difference"] = arb(0).union(check_difference)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prec", required=True, type=int, choices=(256, 320))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    path = args.out or Path(__file__).with_name(f"out_{args.prec}.json")
    result = run(args.prec)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps({"precision": args.prec, "results": encode(result)}, indent=2) + "\n")
    tmp.replace(path)
    log(f"All four pillars passed. Results written to {path.name}.")


if __name__ == "__main__":
    main()
