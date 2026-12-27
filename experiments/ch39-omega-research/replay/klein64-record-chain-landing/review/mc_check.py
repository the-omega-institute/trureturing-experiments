#!/usr/bin/env python3
"""mc_check.py -- 蒙特卡罗对照：直接按书页的定义走，不用 u、q 的记号。

状态是单位向量 psi。一拍：对每个列标 j 算向量 v_j = psi_j (c psi + (1-c) psi_j e_j)，
以 |v_j|^2 / sum 的概率读到 j，新状态是 v_j/|v_j|。
最大的 psi_j^2 超过 1-1e-10 时停下，记下它是哪个槽；由引理 3 的界，停早了带来的偏差不超过 1e-10/(1-c^2)。
对照对象：exactland.py（整数、有向舍入）或 near1.py（双精度加误差界）给出的严格上下界。
末行 RESULT: as stated / RESULT: FAILED（判据：每个频率与区间相差不超过 4.5 个标准误）。
用法：python3 mc_check.py
"""
import math
import time
from fractions import Fraction as Fr
import numpy as np
from exactland import Tree, landing_all, fl, first_read
import near1

FAILS = []
STOP = 1e-10


def simulate(c, w, N, seed, block, literal=True):
    """返回 (落点计数, 第一次读出的计数, 总拍数)。literal=True 时把 m 个向量 v_j 真的算出来。"""
    rng = np.random.default_rng(seed)
    m = len(w)
    psi0 = np.sqrt(np.array([float(x) for x in w]))
    psi0 /= math.sqrt(float((psi0 ** 2).sum()))
    land, first, beats = np.zeros(m, dtype=np.int64), np.zeros(m, dtype=np.int64), 0
    left = N
    while left:
        n = min(block, left)
        left -= n
        psi = np.tile(psi0, (n, 1))
        t = 0
        while len(psi):
            k = len(psi)
            if literal:
                v = c * psi[:, :, None] * psi[:, None, :]                   # v[:, j, :] = c psi_j psi
                d = np.arange(m)
                v[:, d, d] += (1 - c) * psi * psi                            # + (1-c) psi_j^2 e_j
                nrm = np.einsum('ijk,ijk->ij', v, v)
            else:                                                            # 很多槽时只算范数
                w2 = psi * psi
                nrm = w2 * (c * c * (1 - w2) + w2)
            cum = np.cumsum(nrm, axis=1)
            x = rng.random(k) * cum[:, -1]
            j = np.minimum((cum <= x[:, None]).sum(axis=1), m - 1)
            r = np.arange(k)
            if literal:
                new = v[r, j]
            else:
                new = c * psi
                new[r, j] = psi[r, j]
            new = new / np.sqrt((new * new).sum(axis=1))[:, None]
            if t == 0:
                first += np.bincount(j, minlength=m)
            beats += k
            t += 1
            w2 = new * new
            done = w2.max(axis=1) >= 1 - STOP
            if done.any():
                land += np.bincount(w2[done].argmax(axis=1), minlength=m)
                new = new[~done]
            psi = new
    return land, first, beats


def compare(title, N, land, bounds, first, p, group=None):
    """bounds: 每组落点概率的 (下, 上)；group: 每个槽属于哪一组"""
    g = group or list(range(len(land)))
    G = max(g) + 1
    L = [int(sum(land[i] for i in range(len(land)) if g[i] == h)) for h in range(G)]
    F = [int(sum(first[i] for i in range(len(first)) if g[i] == h)) for h in range(G)]
    ok = sum(L) == N
    print('  ' + title)
    for h in range(G):
        lo, hi = bounds[h]
        f = L[h] / N
        mid = (lo + hi) / 2
        se = math.sqrt(max(mid * (1 - mid), 1 / N) / N)
        dist = max(lo - f, f - hi, 0.0)
        z = (f - mid) / se
        f1, q1 = F[h] / N, float(p[h])
        s1 = math.sqrt(max(q1 * (1 - q1), 1 / N) / N)
        ok &= dist <= 4.5 * se and abs(f1 - q1) <= 4.5 * s1
        print('     组 %d：落点频率 %.7f，标准误 %.1e，严格区间 [%.7f, %.7f]，偏 %+.2f 个标准误；第一次读出 %.6f 对 %.6f，偏 %+.2f'
              % (h + 1, f, se, lo, hi, z, f1, q1, (f1 - q1) / s1))
    a, b = L[0], L[1]
    lo, hi = bounds[0][0] / bounds[1][1], bounds[0][1] / bounds[1][0]
    rel = math.sqrt(1 / a + 1 / b)
    z = (a / b - (lo + hi) / 2) / (a / b * rel)
    ok &= abs(z) < 4.5
    print('     pi_1/pi_2：频率之比 %.5f ± %.5f，严格区间 [%.6f, %.6f]，偏 %+.2f 个标准误' % (a / b, a / b * rel, lo, hi, z))
    print('  %s' % ('[ok]' if ok else '[FAILED]'), flush=True)
    if not ok:
        FAILS.append(title)
    return a / b, rel * a / b


def caseB(q, u):
    U = sum(u)
    u = [Fr(x) / U for x in u]
    e = 1 - q
    T = q + e * (u[0] + u[1])
    D = q + e * sum(x * x for x in u)
    return any(2 * T * (q + e * x) < q * D for x in u[2:])


if __name__ == '__main__':
    t0 = time.time()
    # 1. 情形 B：四个槽，一个很重的对手
    c, w, N = Fr(3, 10), (3, 2, 2, 40), 20_000_000
    q = c * c
    assert caseB(q, w)
    lo, hi, _ = landing_all(q, [(x, 1) for x in w], 22)
    s, f, b = simulate(float(c), w, N, 198001, 250_000)
    r, e = compare('四个槽，c=0.3，w∝(3,2,2,40)，初态在情形 B；N=%d，共 %d 拍，%.0fs' % (N, b, time.time() - t0), N, s,
                   [(fl(x), fl(y)) for x, y in zip(lo, hi)], f, first_read(q, [(x, 1) for x in w]))
    print('     定理要求 pi_1/pi_2 >= 1.5：频率之比超出 %.0f 个标准误' % ((r - 1.5) / e))
    # 2. 五个槽，c=0.4，重对手，情形 B
    t1 = time.time()
    c, w, N = Fr(2, 5), (6, 5, 1, 2, 60), 14_000_000
    q = c * c
    assert caseB(q, w)
    lo, hi, _ = landing_all(q, [(x, 1) for x in w], 20)
    s, f, b = simulate(float(c), w, N, 198002, 200_000)
    r, e = compare('五个槽，c=0.4，w∝(6,5,1,2,60)，初态在情形 B；N=%d，共 %d 拍，%.0fs' % (N, b, time.time() - t1), N, s,
                   [(fl(x), fl(y)) for x, y in zip(lo, hi)], f, first_read(q, [(x, 1) for x in w]))
    print('     定理要求 pi_1/pi_2 >= 1.2：频率之比超出 %.1f 个标准误' % ((r - 1.2) / e))
    # 3. 三个槽，c=0.95
    t1 = time.time()
    c, w, N = Fr(19, 20), (36, 34, 30), 2_000_000
    q = c * c
    lo, hi = near1.bounds(c, [Fr(x, 100) for x in w], 480)
    s, f, b = simulate(float(c), w, N, 198003, 250_000)
    r, e = compare('三个槽，c=0.95，w=(0.36,0.34,0.30)；N=%d，共 %d 拍，%.0fs' % (N, b, time.time() - t1), N, s,
                   list(zip(lo, hi)), f, first_read(q, [(x, 1) for x in w]))
    print('     定理要求 pi_1/pi_2 >= %.4f：频率之比超出 %.0f 个标准误' % (36 / 34, (r - 36 / 34) / e))
    # 4. 一百零二个槽（7.6 反例的那一组）：检查“相同的槽合并成一类”的算法
    t1 = time.time()
    c, N = Fr(1, 10), 3_000_000
    q = c * c
    cl = [(Fr(11, 10), 1), (Fr(1), 1), (Fr(3, 20), 100)]
    w = [Fr(11, 10), Fr(1)] + [Fr(3, 20)] * 100
    T = Tree(q, cl, 14)
    a, bb = T.landing(0), T.landing(1)
    p = first_read(q, cl)
    s, f, b = simulate(float(c), w, N, 198004, 50_000, literal=False)
    bd = [(fl(a[0]), fl(a[1])), (fl(bb[0]), fl(bb[1]))]
    bd.append((1 - bd[0][1] - bd[1][1] - 1e-15, 1 - bd[0][0] - bd[1][0] + 1e-15))
    compare('一百零二个槽，c=0.1，u=(1.1, 1, 0.15×100)，最后一组是全部轻的槽；N=%d，共 %d 拍，%.0fs' % (N, b, time.time() - t1), N, s,
            bd, f, [p[0], p[1], 1 - p[0] - p[1]], group=[0, 1] + [2] * 100)
    print('用时 %.0f 秒' % (time.time() - t0))
    print('RESULT: FAILED' if FAILS else 'RESULT: as stated')
