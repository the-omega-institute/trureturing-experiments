#!/usr/bin/env python3
"""near1.py -- c 接近 1 时核对定理（m=3、4，numpy 双精度，带先验误差界）。

方法同 exactland.py：在读数树的第 M 层放上下界，往回递推；这里每一层是稠密数组。
误差：所有中间量都是正数，只有加、乘、除，相对误差逐步相加。记 d=2^-53，
  v_j=u_j q^-k 3d；U: (m+2)d；R_j=v_j(qU+eps v_j): (m+9)d；D: (2m+8)d；P_j: (3m+18)d；一步递推再加 m d。
所以每层的相对误差不超过 (4m+20)d，M 层之后不超过 1.01 (4m+20) M d；最后的上下界按它放宽。
下溢只影响小于 1e-300 的贡献，不计。
末行 RESULT: as stated / RESULT: FAILED。用法：python3 near1.py [3 4]
"""
import sys
import time
from fractions import Fraction as Fr
import numpy as np

FAILS = []


def bounds(c, w, M):
    """每个槽落点概率的 (下界, 上界)。c、w 是有理数。"""
    m = len(w)
    qf = Fr(c) ** 2
    q, e = float(qf), float(1 - qf)
    n1, d1 = qf.denominator, qf.numerator
    a, b, pw = 1, 1, []
    for k in range(M + 1):
        pw.append(a / b if b < 2 ** 1000 else float(Fr(a, b)))      # q^-k，正确舍入
        a *= n1
        b *= d1
    pw = np.array(pw)
    u = [float(Fr(x)) for x in w]
    lam = 1.01 * (4 * m + 20) * M * 2.0 ** -53

    # 第 M 层
    n = M + 1
    V = np.zeros((2 * m,) + (n,) * (m - 1))
    idx = np.arange(n)

    def weights(k1, t):
        """固定 k_1，其余各槽的权重数组（m-2 个自由下标，最后一个槽由总数定）"""
        nn = t + 1
        i = idx[:nn]
        if m == 3:
            k3 = np.maximum(t - k1 - i, 0)
            return [np.full(nn, u[0] * pw[k1]), u[1] * pw[i], u[2] * pw[k3]]
        k4 = np.maximum(t - k1 - i[:, None] - i[None, :], 0)
        return [np.full((nn, nn), u[0] * pw[k1]), np.repeat((u[1] * pw[i])[:, None], nn, 1), np.repeat((u[2] * pw[i])[None, :], nn, 0), u[3] * pw[k4]]

    for k1 in range(n):
        v = weights(k1, M)
        big = np.maximum.reduce(v)
        # 其余各槽之和逐项相加，不用 S-big，免得相减抵消
        rest = np.zeros_like(big)
        lead = np.zeros(big.shape, dtype=int)
        done = np.zeros(big.shape, dtype=bool)
        for j in range(m):
            is_l = (v[j] == big) & ~done
            done |= is_l
            lead[is_l] = j
        for j in range(m):
            rest += np.where(lead == j, 0.0, v[j])
        d = np.minimum(rest / (big * e) * (1 + 1e-12), 1.0)
        for j in range(m):
            lo = np.where(lead == j, 1 - d, 0.0) * (1 - 1e-12)
            hi = np.where(lead == j, 1.0, np.minimum(v[j] / (big * e) * (1 + 1e-12), 1.0))
            V[2 * j][k1], V[2 * j + 1][k1] = lo, hi
    for t in range(M - 1, -1, -1):
        nn = t + 1
        for k1 in range(nn):
            v = weights(k1, t)
            S = sum(v)
            R = [x * (q * S + e * x) for x in v]
            D = sum(R)
            P = [r / D for r in R]
            if m == 3:
                new = P[0] * V[:, k1 + 1, :nn] + P[1] * V[:, k1, 1:nn + 1] + P[2] * V[:, k1, :nn]
                V[:, k1, :nn] = new
            else:
                new = P[0] * V[:, k1 + 1, :nn, :nn] + P[1] * V[:, k1, 1:nn + 1, :nn] + P[2] * V[:, k1, :nn, 1:nn + 1] + P[3] * V[:, k1, :nn, :nn]
                V[:, k1, :nn, :nn] = new
    r = V.reshape(2 * m, -1)[:, 0]
    lo, hi = [float(r[2 * j]) * (1 - lam) for j in range(m)], [float(r[2 * j + 1]) * (1 + lam) for j in range(m)]
    for g in range(m):                                  # 用总和为 1 收紧
        hi[g] = min(hi[g], 1 - (sum(lo) - lo[g]) + 1e-15)
    return lo, hi


def show(c, w, M, note=''):
    t0 = time.time()
    w = [Fr(x) for x in w]
    s = sum(w)
    w = [x / s for x in w]
    lo, hi = bounds(c, w, M)
    m = len(w)
    ok = True
    worst = 9e99
    for i in range(m):
        for k in range(m):
            if w[i] > w[k]:
                good = Fr(lo[i]) * w[k] > Fr(hi[k]) * w[i]
                ok &= good
                worst = min(worst, float(Fr(lo[i]) * w[k] / (Fr(hi[k]) * w[i])))
            elif i < k and w[i] == w[k]:
                ok &= lo[i] <= hi[k] and lo[k] <= hi[i]
    print('  %s c=%-6s w=(%s) M=%d：%s；(pi_i/pi_k)/(w_i/w_k) 的下界最小 %.6g%s；%.0fs'
          % ('[ok]' if ok else '[FAILED]', float(Fr(c)), ', '.join('%.4f' % float(x) for x in w), M,
             ' '.join('[%.7f,%.7f]' % z for z in zip(lo, hi)), worst, note, time.time() - t0), flush=True)
    if not ok:
        FAILS.append((c, w))


if __name__ == '__main__':
    t = time.time()
    want = sys.argv[1:] or ['3', '4']
    F = Fr
    if '3' in want:
        print('三个槽')
        show(F(9, 10), (5, 3, 2), 260, '（书页的蒙特卡罗：0.869, 0.118, 0.012）')
        show(F(97, 100), (5, 3, 2), 700, '（书页的蒙特卡罗：0.982, 0.018, 6e-5）')
        for c, M in ((F(4, 5), 160), (F(9, 10), 260), (F(19, 20), 480), (F(97, 100), 700), (F(99, 100), 1300)):
            for w in ((F(34), F(33), F(33)), (F(36), F(34), F(30)), (F(40), F(39), F(21)), (F(101), F(100), F(99))):
                if c > F(98, 100) and w[0] not in (36, 40):
                    continue
                show(c, w, M)
    if '4' in want:
        print('四个槽')
        for c, M in ((F(4, 5), 90), (F(9, 10), 150)):
            for w in ((F(30), F(27), F(23), F(20)), (F(26), F(25), F(25), F(24)), (F(2), F(1), F(3), F(30))):
                show(c, w, M)
        show(F(19, 20), (F(30), F(27), F(23), F(20)), 215)
    print('用时 %.0f 秒' % (time.time() - t))
    print('RESULT: FAILED' if FAILS else 'RESULT: as stated')
