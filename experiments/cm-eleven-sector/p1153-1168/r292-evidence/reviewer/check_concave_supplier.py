"""Independent exact checks for the two-action concave supplier argument.

Pure Fraction arithmetic; no native CM products, floating point or executables.
The random finite cases support, and do not replace, the stated proof.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import random

B = Path(__file__).parent
checks = 0


def check(condition):
    global checks
    assert condition
    checks += 1


def mv(a, x):
    return [sum((aij*xj for aij, xj in zip(row, x)), F()) for row in a]


def mm(a, b):
    return [[sum((a[i][k]*b[k][j] for k in range(len(a))), F())
             for j in range(len(a))] for i in range(len(a))]


def scale(s, a):
    return [[s*x for x in row] for row in a]


def tent(v, knot):
    m, q = min(v), max(v)
    return [min((x-m)/(knot-m), (q-x)/(q-knot)) for x in v]


def supplier(b, c, m, q, knot):
    return [min((ci-m*bi)/(knot-m), (q*bi-ci)/(q-knot))
            for bi, ci in zip(b, c)]


def profile_cases():
    rng = random.Random(292)
    row_cases = moment_extremizers = 0
    for n in range(3, 9):
        for trial in range(100):
            v = sorted(F(x) for x in rng.sample(range(1, 80), n))
            m, q = min(v), max(v)
            # Include attained knots, unattained knots and zero rows.
            knot = v[rng.randrange(1, n-1)] if trial % 2 else (m+q)/2
            a = [[F(rng.randrange(0, 10)) for _ in range(n)] for _ in range(n)]
            a = [[a[min(i, j)][max(i, j)] for j in range(n)] for i in range(n)]
            if trial % 10 == 0:
                a[0] = [F() for _ in range(n)]
                for row in a:
                    row[0] = F()
            b, c = mv(a, [F(1)]*n), mv(a, v)
            t = tent(v, knot)
            h = supplier(b, c, m, q, knot)
            e, f = [x-m for x in v], [q-x for x in v]
            s, gamma = F(rng.randrange(1, 20), rng.randrange(1, 20)), F(rng.randrange(0, 20), 7)
            w = [s*ei+fi+gamma*ti for ei, fi, ti in zip(e, f, t)]
            bound = [s*(ci-m*bi)+(q*bi-ci)+gamma*hi
                     for bi, ci, hi in zip(b, c, h)]
            mt, mw = mv(a, t), mv(a, w)
            for i in range(n):
                check(m*b[i] <= c[i] <= q*b[i])
                check(mt[i] <= h[i])
                check(w[i] > 0)
                check(mw[i] <= bound[i])
                row_cases += 1
                if knot in v:
                    # Construct a row attaining the h bound, keeping b and c.
                    r = [F() for _ in v]
                    if b[i] != 0:
                        mu = c[i]/b[i]
                        lo, hi = (m, knot) if mu <= knot else (knot, q)
                        r[v.index(lo)] = b[i]*(hi-mu)/(hi-lo)
                        r[v.index(hi)] = b[i]*(mu-lo)/(hi-lo)
                    check(sum(r, F()) == b[i])
                    check(sum((ri*vi for ri, vi in zip(r, v)), F()) == c[i])
                    check(sum((ri*ti for ri, ti in zip(r, t)), F()) == h[i])
                    check(min(r) >= 0)
                    moment_extremizers += 1
    return dict(symmetric_matrix_cases=600, rows=row_cases,
                rowwise_moment_extremizers=moment_extremizers)


def hermitian_example(qscale):
    v = list(map(F, [1, 2, 3, 4]))
    j = [list(map(F, row)) for row in
         [[1, 2, 0, 0], [2, 4, 0, 0], [0, 0, 4, 2], [0, 0, 2, 1]]]
    check(mm(j, j) == scale(F(5), j))
    qmat = scale(qscale, j)
    rmat = mm(qmat, qmat)
    mmat = scale(F(2), mm(rmat, rmat))
    coefficient = 250*qscale**4
    check(mmat == scale(coefficient, j))
    check(qmat == [list(row) for row in zip(*qmat)])
    check(min(x for row in mmat for x in row) >= 0)
    check(mmat == [[mmat[3-i][3-k] for k in range(4)] for i in range(4)])
    t = tent(v, F(5, 2))
    check(t == [F(), F(2, 3), F(2, 3), F()])
    b, c = mv(mmat, [F(1)]*4), mv(mmat, v)
    h = supplier(b, c, F(1), F(4), F(5, 2))
    check(h == mv(mmat, t))
    w = [1+F(3, 2)*ti for ti in t]
    check(w == list(map(F, [1, 2, 2, 1])))
    check(mv(mmat, w) == [5*coefficient*wi for wi in w])
    residual = [64*wi-2*mi for wi, mi in zip(w, mv(mmat, w))]
    check(min(residual) >= 0)
    check(max(b) == 6*coefficient)
    check(max(b) > 32)
    # Original s-positive affine parameterization: w=(3,s+2,2s+1,3s).
    aa, nn = 32-4*coefficient, 14*coefficient-64
    check(nn > aa > 0)
    lower, upper = nn/aa, aa/nn
    check(lower > upper > 0)
    # Row2: aa*s-nn>=0; row3: -nn*s+aa>=0. Positive elimination.
    check(nn*(-nn)+aa*aa < 0)
    if qscale == F(2, 5):
        check(rmat == scale(F(4, 5), j))
        check(coefficient == F(32, 5))
        check(lower == 4 and upper == F(1, 4))
        check(residual == [F()]*4)
    else:
        check(rmat == scale(F(1521, 2000), j))
        check(coefficient == F(2313441, 400000))
        check(5*coefficient == F(2313441, 80000) < 32)
        check(max(b) == F(6940323, 200000))
        check(lower == F(3394087, 1773118))
        check(upper == F(1773118, 3394087))
        check(min(residual) > 0)
    return dict(q_scale=str(qscale), Q_norm=str(5*qscale),
                R_scale=str(5*qscale*qscale), M_scale=str(coefficient),
                M_Perron=str(5*coefficient), maximum_row_sum=str(max(b)),
                affine_lower=str(lower), affine_upper=str(upper),
                gate_residual=list(map(str, residual)),
                moment_bound_exact_for_these_rows=True)


cases = profile_cases()
weak = hermitian_example(F(2, 5))
strict = hermitian_example(F(39, 100))

# An unsupported knot can strictly overestimate the finite-support optimum.
v = list(map(F, [1, 3]))
knot = F(2)
t = tent(v, knot)
check(t == [F(), F()])
check(supplier([F(1)], [F(2)], F(1), F(3), knot) == [F(1)])
check(sum((F(1, 2)*x for x in t), F()) == 0)

result = dict(status='pass', assertions=checks, **cases,
              weak_hermitian_example=weak, strict_hermitian_example=strict,
              unsupported_knot_counterexample=True,
              source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              Lean_verified=False, native_CM_kernels=0,
              independent_full_native_replay=False)
(B/'exact_review.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
