"""原十三格磁单线上一次单边相位修改的完整指数与有限秩惯性检验。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
magnetic = run_path(str(ROOT / "ch39-reducible-weak-index-holonomy.py"))
N = 13
M = N*N
DIRECTIONS = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
              (0, 0, 0, 1), (-1, -1, -1, -1)]


def norm_inf(matrix):
    return max(sum(abs(matrix[i, j]) for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))


def checked_inverse(h):
    approx = np.linalg.inv(np.array(h.tolist(), dtype=complex))
    x = acb_mat(approx.tolist())
    ident = magnetic["source"]["eye"](h.nrows())
    residual = norm_inf(ident - h*x)
    assert residual < arb("1e-8")
    error = (norm_inf(x)*residual/(1-residual)).upper()
    print("代表磁块逆的最大逐元误差", error.str(9), flush=True)
    return x, error


def green(x, error, roots, d):
    u, a, v, b = d
    out = acb_mat(4, 4)
    # 离散傅里叶逆变换：行端置零，列端为 d，动量扇区平移回代表块。
    for p, q in product(range(N), repeat=2):
        weight = roots[(-p*a-q*b) % N]
        i0 = N*p+q
        i1 = N*((p+u) % N)+(q+v) % N
        for i, j in product(range(4), repeat=2):
            out[i, j] += weight*x[i*M+i0, j*M+i1]
    out = out/M
    pad = arb(0, error)
    return acb_mat([[out[i, j]+acb(pad, pad) for j in range(4)] for i in range(4)])


def two_sites(diagonal, side):
    adj = magnetic["source"]["adj"]
    top = [a+b for a, b in zip(diagonal.tolist(), side.tolist())]
    bottom = [a+b for a, b in zip(adj(side).tolist(), diagonal.tolist())]
    return acb_mat(top+bottom)


def perturbation(a, phase):
    hop = a*(phase - 1)
    return two_sites(acb_mat(4, 4), hop)


def coefficients(g, a):
    roots = [acb(0, 2*arb.pi()*j/9).exp() for j in range(9)]
    ident = magnetic["source"]["eye"](8)
    samples = [(ident+g*perturbation(a, z)).det() for z in roots]
    assert all(z.imag.contains(0) for z in samples)
    return [sum(samples[j].real*roots[(-j*k) % 9] for j in range(9))/9 for k in range(5)]


def polynomial(coeff, t, derivative=False):
    val = arb(0) if derivative else coeff[0].real
    for k in range(1, 5):
        rate = 2*arb.pi()*k
        term = coeff[k]*acb(0, rate*t).exp()
        val += -2*rate*term.imag if derivative else 2*term.real
    return val


def certify_sign(coeff, lo, hi, sign, derivative=False, depth=0):
    lo, hi = arb(lo), arb(hi)
    if sign*polynomial(coeff, lo.union(hi), derivative) > 0:
        return
    assert depth < 30
    mid = ((lo+hi)/2).mid()
    certify_sign(coeff, lo, mid, sign, derivative, depth+1)
    certify_sign(coeff, mid, hi, sign, derivative, depth+1)


def verify():
    ctx.prec = 160
    h = magnetic["magnetic_kernel"]()
    assert magnetic["inertia"](h) == (341, 335)
    x, error = checked_inverse(h)
    roots = [acb(0, 2*arb.pi()*k/N).exp() for k in range(N)]
    g0 = green(x, error, roots, (0, 0, 0, 0))
    _, hops = magnetic["source"]["transport"](None)
    for j, (d, raw) in enumerate(zip(DIRECTIONS, hops)):
        a = acb_mat([[raw[2*u, 2*v] for v in range(4)] for u in range(4)])
        g = two_sites(g0, green(x, error, roots, d))
        coeff = coefficients(g, a)
        if j < 4:
            certify_sign(coeff, 0, 1, 1)
            continue
        for lo, hi, sign in ((0, ".32", 1), (".35", ".46", -1), (".49", 1, 1)):
            certify_sign(coeff, lo, hi, sign)
        for lo, hi, sign in ((".32", ".35", -1), (".46", ".49", 1)):
            certify_sign(coeff, lo, hi, sign, derivative=True)
        for lo, hi, sign in ((".33367", ".33369", -1), (".47215", ".47218", 1)):
            assert sign*polynomial(coeff, arb(lo)) < 0 < sign*polynomial(coeff, arb(hi))
        v = perturbation(a, roots[5])
        schur = v.inv()+g
        eig = schur.eig(multiple=True)
        assert len(eig) == 8 and all(z.imag.contains(0) for z in eig)
        positives = sum(z.real > 0 for z in eig)
        negatives = sum(z.real < 0 for z in eig)
        assert (positives, negatives) == (3, 5)
        print("第五步相位 ω^5 的八阶惯性正、负数", positives, negatives)
        print("完整周期磁线与另一直线保持自由的双重态指数", 507 + positives-4)


if __name__ == "__main__":
    verify()
