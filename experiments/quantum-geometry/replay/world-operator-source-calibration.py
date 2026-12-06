"""Replay the reciprocal CZ calibration and the finite fixed-source error bound."""
from itertools import product
from math import pi, sin, sqrt

import cvxpy as cp
import numpy as np
from scipy.optimize import brentq


Z_BASIS = np.eye(2)
X_BASIS = np.array([[1, 1], [1, -1]]) / sqrt(2)
CZ = np.diag([1, 1, 1, -1])
XX = np.kron(X_BASIS, X_BASIS)
BALANCED = XX[:, 0]


def projector(state):
    return np.outer(state, state.conj())


def partial_transpose(rho):
    return rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def truth_table(first, second):
    # Input-output order for an unnormalized Choi matrix.
    inputs = (np.kron(left, right) for left, right in product(first, second))
    return sum(np.kron(projector(v).T, projector(CZ @ v)) for v in inputs) / 4


def score(operators, first, second):
    successes = []
    for left, right in product(first, second):
        v = np.kron(left, right)
        target = CZ @ v
        successes.append(sum(abs(np.vdot(target, k @ v))**2 for k in operators))
    return np.mean(successes)


def check_sharp_threshold():
    a = 1/sqrt(2)
    c = brentq(lambda x: 1+(1+a)/x-1/(2*sqrt(1-x*x)), .9, .9999)
    e = sqrt(1-c*c)
    threshold = ((a+c)**2+(1+c)**2+(0.5+e)**2)/4
    ops = [np.diag([a, c, c, 1])]
    for j in (1, 2):
        k = np.zeros((4, 4))
        k[j, 0], k[0, j] = .5, e
        ops.append(k)
    ops = [CZ @ XX @ k @ XX.T for k in ops]
    assert np.allclose(sum(k.conj().T @ k for k in ops), np.eye(4))
    out = sum(projector(k @ BALANCED) for k in ops)
    assert abs(np.linalg.eigvalsh(partial_transpose(out))[0]) < 1e-10
    values = [score(ops, X_BASIS, Z_BASIS), score(ops, Z_BASIS, X_BASIS)]
    assert np.allclose(values, [threshold/2]*2)

    indices = np.arange(4)
    flip1, flip2 = (np.eye(4)[indices ^ j] for j in (1, 2))
    weights = np.array([1+2*e, 1+1/(2*e), 1+1/(2*e), 2+2*c])
    mu = 2+2*c/a-weights[0]
    dual = [np.diag(weights+[mu, 0, 0, 0])-2*np.eye(4)-flip1-flip2,
            np.diag(weights)-np.eye(4)-flip1, np.diag(weights)-np.eye(4)-flip2,
            np.diag(weights)]
    assert all(np.min(np.linalg.eigvalsh(d)) >= -1e-10 for d in dual)
    assert abs((sum(weights)+mu/2)/8-threshold) < 1e-10

    choi = cp.Variable((16, 16), hermitian=True)
    # All components of |++> are 1/2 in the path basis.
    balanced_out = sum(choi[i:i+4, j:j+4] for i, j in product(range(0, 16, 4), repeat=2))/4
    tests = truth_table(X_BASIS, Z_BASIS) + truth_table(Z_BASIS, X_BASIS)
    problem = cp.Problem(cp.Maximize(cp.real(cp.trace(tests @ choi))),
                         [choi >> 0, cp.partial_trace(choi, [4, 4], 1) == np.eye(4),
                          cp.partial_transpose(balanced_out, [2, 2], 1) >> 0])
    problem.solve(solver="SCS", eps=2e-8, max_iters=30000)
    assert problem.status == cp.OPTIMAL
    assert abs(problem.value-threshold) < 2e-6
    # Measuring Alice in the path basis realizes the separable random-sign boundary.
    measured = [CZ @ np.kron(projector(v), np.eye(2)) for v in Z_BASIS]
    assert np.allclose([score(measured, X_BASIS, Z_BASIS), score(measured, Z_BASIS, X_BASIS)],
                       [.5, 1.])
    print(f"fixed-input separable limit {threshold:.10f}, unrestricted Choi SDP {problem.value:.10f}")

    # Homogeneous normalization includes all nonzero CP success maps up to rescaling.
    lossy = cp.Problem(cp.Maximize(cp.real(cp.trace(tests @ choi))),
                       [choi >> 0, cp.trace(choi) == 4,
                        cp.partial_transpose(balanced_out, [2, 2], 1) >> 0])
    lossy.solve(solver="SCS", eps=2e-8, max_iters=30000)
    x = (1+sqrt(33))/4
    t = 1+x-1/(1+x)
    f = 2/(x+t)
    boundary = [np.diag([f, 1, 1, 2/x])]
    for j in (1, 2):
        k = np.zeros((4, 4))
        k[j, 0], k[0, j] = f/sqrt(2), f/(sqrt(2)*(1+x))
        boundary.append(k)
    norm = max(np.linalg.eigvalsh(sum(k.T @ k for k in boundary)))
    boundary = [CZ @ XX @ k @ XX.T / sqrt(norm) for k in boundary]
    mean_success = sum(np.trace(k.T @ k) for k in boundary)/4
    weighted = (score(boundary, X_BASIS, Z_BASIS)+score(boundary, Z_BASIS, X_BASIS))/mean_success
    raw_output = sum(projector(k @ BALANCED) for k in boundary)
    assert np.trace(raw_output) > 0
    assert abs(min(np.linalg.eigvalsh(partial_transpose(raw_output)))) < 1e-10
    assert lossy.status == cp.OPTIMAL
    assert abs(lossy.value-(2+x)/2) < 2e-6 and abs(weighted-(2+x)/2) < 1e-10
    print(f"common-herald separable limit {weighted:.10f}, unrestricted Choi SDP {lossy.value:.10f}")


def check_fixed_source():
    for phase, q in product((0., .4, pi/2, pi), (0., .4j, .8, 1.)):
        u = np.diag([1, 1, 1, np.exp(1j*phase)])
        marked = np.kron(projector(X_BASIS[0]), np.array([[1, q], [np.conj(q), 1]])/2)
        out = u @ marked @ u.conj().T
        r = abs(q)
        negative = (sqrt((1-r)**2+4*r*sin(phase/2)**2)-(1-r))/4
        assert abs(np.linalg.eigvalsh(partial_transpose(out))[0]+negative) < 1e-10

    # Localized-source basis score .999 in each basis and Ramsey length at least .80.
    delta = 2*sqrt(2)*sqrt(1-sqrt(2*.999-1))
    margin = (.80-2*delta)/2-delta
    assert margin > .22
    print(f"fixed-source CZ example: trace-distance bound {delta:.7f}, witness margin {margin:.7f}")


if __name__ == "__main__":
    check_sharp_threshold()
    check_fixed_source()
