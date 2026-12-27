#!/usr/bin/env python3
"""first_read_check.py -- 7.6 不成立之后，一条可以替代它的说法。

F 是第一次读到的槽，J 是落点，p_j=P(F=j)。u_1>=u_2 时考察
    (R')  P(F=2, J=1) >= (u_1/u_2) P(F=1, J=2)。
由它得到：按权重从大到小排，pi_1+...+pi_k >= p_1+...+p_k（>= w_1+...+w_k）。
c^2>=1/2（或只有两个槽）时有证明（复核意见第 6 节），用到三件事，这里各核对一遍：
  P：一条路径的概率 = 只依赖各槽读数的因子 × prod_t U(t)/D(t)（精确有理数，随机路径）；
  H：D H = Delta (2T-D)（U=1，H=D/U），对任意槽数同时成立的符号恒等式，用 s=sum' u_k、t=sum' u_k^2；
  E：把路径里的 1 与 2 对调：先读 2 的那条概率不小于先读 1 的那条（精确有理数，随机的首次回到打平的路径）。
  N：(R') 与前 k 大之和的严格上下界；c^2<1/2 时 (R') 没有证明，只有这里的数值。
末行 RESULT: as stated / RESULT: FAILED。
"""
import math
import random
import time
from fractions import Fraction as Fr
import sympy as sp
from exactland import Tree, landing_all, first_read

BAD = []


def check(ok, msg):
    print('  %s %s' % ('[ok]' if ok else '[FAILED]', msg), flush=True)
    if not ok:
        BAD.append(msg)


def UD(q, u):
    U = sum(u)
    return U, q * U * U + (1 - q) * sum(x * x for x in u)


def path_prob(q, u, word):
    """逐步相乘的概率、prod U/D、终点"""
    u, p, h = list(u), Fr(1), Fr(1)
    for j in word:
        U, D = UD(q, u)
        p *= u[j] * (q * U + (1 - q) * u[j]) / D
        h *= U / D
        u[j] = u[j] / q
    return p, h, u


def stageP(rng, n):
    bad = 0
    for _ in range(n):
        m = rng.randint(2, 6)
        q = Fr(rng.randint(1, 39), 40)
        u = [Fr(rng.randint(1, 300), rng.randint(1, 60)) for _ in range(m)]
        w = [rng.randrange(m) for _ in range(rng.randint(1, 9))]
        p, h, z = path_prob(q, u, w)
        const = q ** len(w) * sum(z) / sum(u)
        for j in range(m):
            for i in range(w.count(j)):
                const *= u[j] / q ** i
        bad += p != const * h
    check(bad == 0, 'P：%d 条随机路径，概率等于“只依赖读数的因子 × prod U/D”，精确相等' % n)


def stageH():
    q, a, b, s, t = sp.symbols('q a b s t', positive=True)
    e = 1 - q
    U = a + b + s
    D = q * U ** 2 + e * (a * a + b * b + t)
    H = D / U
    DH = a * sp.diff(H, a) - b * sp.diff(H, b)
    T = q * U + e * (a + b)
    check(sp.simplify(DH - (a - b) * (2 * T * U - D) / U ** 2) == 0, 'H：D H = Delta (2 T U - D)/U^2，对任意槽数同时成立（U=1 时就是 Delta(2T-D)）')
    check(sp.expand((2 * T * U - D) - ((2 * q - 1) * U ** 2 + e * (U ** 2 - (a * a + b * b + t)) + 2 * e * U * (a + b))) == 0,
          'H：2TU-D = (2q-1)U^2 + eps(U^2-sum u^2) + 2 eps U(u_1+u_2)，所以 c^2>=1/2 时为正')


def stageE(rng, n):
    bad = low = nb = 0
    for i in range(n):
        m = rng.randint(2, 6)
        q = Fr(rng.randint(20, 39), 40) if i % 2 == 0 or m == 2 else Fr(rng.randint(1, 19), 40)
        if m == 2 and i % 2:
            q = Fr(rng.randint(1, 39), 40)
        u = [Fr(rng.randint(1, 300), rng.randint(1, 60)) for _ in range(m)]
        if u[0] < u[1]:
            u[0], u[1] = u[1], u[0]
        # 从先读槽 1 的首次回归路径出发（内部 N>=1）
        word, N = [0], 1
        while N:
            j = rng.randrange(m)
            if len(word) > 14:
                j = 1
            word.append(j)
            N += (j == 0) - (j == 1)
        flip = [1 - j if j < 2 else j for j in word]
        pp, pn = path_prob(q, u, word)[0], path_prob(q, u, flip)[0]
        if q >= Fr(1, 2) or m == 2:
            nb += 1
            bad += pn < pp
        else:
            low += pn < pp
    check(bad == 0, 'E：c^2>=1/2 或两个槽的 %d 条路径，先读 2 的概率都不小于对调后先读 1 的；c^2<1/2 时逐条比较会失败（%d 条里 %d 条）' % (nb, n - nb, low))


def pair(q, u, i, k, M, cl=None):
    """(P(F=k,J=i) , P(F=i,J=k)) 的上下界"""
    cl = cl or [(x, 1) for x in u]
    T = Tree(q, cl, M)
    mv, _ = T.moves(T.root)
    A, B = T.landing(i, keep=True)[1], T.landing(k, keep=True)[1]
    c = {g: (ch, num) for g, _, ch, num in mv}
    lo = [c[k][1] * A[c[k][0]][0], c[i][1] * B[c[i][0]][0]]
    hi = [c[k][1] * A[c[k][0]][1], c[i][1] * B[c[i][0]][1]]
    return lo, hi


def stageN(rng, budget):
    for name, qs, ms, lev in (('c^2>=1/2', (Fr(1, 2), Fr(9, 16), Fr(16, 25), Fr(3, 4)), (2, 3), {2: 150, 3: 62}),
                              ('c^2>=1/2，四个槽', (Fr(1, 2), Fr(9, 16)), (4,), {4: 30}),
                              ('c^2<1/2', tuple(Fr(k * k, 400) for k in range(2, 14)), (3, 4, 5), {3: 30, 4: 19, 5: 14})):
        t0 = time.time()
        n = vio = cert = pre = prebad = 0
        emin = 9e9
        while time.time() - t0 < budget:
            q, m = rng.choice(qs), rng.choice(ms)
            u = [Fr(rng.randint(10, 300), 100) * rng.choice((1, 1, 1, Fr(1, 10), 10)) for _ in range(m)]
            if rng.random() < .4:
                u[1] = u[0] * Fr(100, 100 + rng.choice((1, 5, 20)))
            u.sort(reverse=True)
            i, k = sorted(rng.sample(range(m), 2))
            if u[i] == u[k]:
                continue
            lo, hi = pair(q, u, i, k, lev[m])
            n += 1
            r = u[i] / u[k]
            if hi[0] * r.denominator < lo[1] * r.numerator:
                vio += 1
                print('    反例？', q, [str(x) for x in u], i, k)
            elif lo[0] * r.denominator >= hi[1] * r.numerator:
                cert += 1
            if lo[1] and lo[0] and hi[1] < lo[1] * Fr(1001, 1000) and hi[0] < lo[0] * Fr(1001, 1000):
                emin = min(emin, math.log(lo[0] / hi[1]) / math.log(float(r)))
            if n % 3 == 0:                                  # 前 k 大之和与第一次读出的前 k 大之和
                cl = [(x, 1) for x in u]
                L, Hh, _ = landing_all(q, cl, lev[m])
                p = first_read(q, cl)
                for j in range(1, m):
                    pre += 1
                    up = min(sum(Hh[:j]), (1 << 320) - sum(L[j:]))
                    prebad += Fr(up, 1 << 320) < sum(p[:j])
        check(vio == 0 and prebad == 0, 'N（%s）：%d 对，(R\') 没有违反，%d 对由上下界确认；ln(左/右的概率)/ln(u_1/u_2) 最小约 %.2f；前 k 大之和 %d 次没有违反；%.0fs'
              % (name, n, cert, emin, pre, time.time() - t0))


def stageN2(rng, budget):
    """很多相同的轻对手（7.6 就是在这里失败的），有时再加一个重的"""
    t0 = time.time()
    n = vio = cert = 0
    emin = 9e9
    while time.time() - t0 < budget:
        q = Fr(1, rng.choice((4, 8, 15, 30, 90, 100, 1000, 10 ** 5)))
        r = 1 + Fr(rng.choice((1, 5, 20, 100, 400)), 100)
        cl = [(r, 1), (Fr(1), 1), (Fr(rng.choice((1, 3, 11, 15, 20, 50, 100, 300)), 100), rng.choice((5, 20, 60, 100, 300, 3000)))]
        if rng.random() < .4:
            cl.append((Fr(rng.choice((1, 3, 10, 100))), 1))
        lo, hi = pair(q, None, 0, 1, 14 if q > Fr(1, 50) else 10, cl)
        n += 1
        vio += hi[0] * r.denominator < lo[1] * r.numerator
        cert += lo[0] * r.denominator >= hi[1] * r.numerator
        if lo[1] and lo[0] and hi[1] < lo[1] * Fr(1001, 1000) and hi[0] < lo[0] * Fr(1001, 1000):
            emin = min(emin, math.log(lo[0] / hi[1]) / math.log(float(r)))
    check(vio == 0, 'N（很多槽，7 到 3003 个）：%d 组，(R\') 没有违反，%d 组由上下界确认；ln(左/右的概率)/ln(u_1/u_2) 最小约 %.2f；%.0fs' % (n, cert, emin, time.time() - t0))


def stageN3():
    """局部搜索（约 500 点，随机起点）把指数压到最低时停下的五组，在这里重算"""
    t0 = time.time()
    r, ok, out = Fr(101, 100), True, []
    for q, x, N, y, x2, N2 in (('0.02455', '10.4446', 279, '6.4667', '0.3707', 1), ('0.05689', '9.2868', 31, '3.6568', '0.7995', 3),
                               ('0.03938', '6.2718', 147, '72.279', '0.2622', 1), ('0.04125', '1.8766', 232, '124.3884', '0.9852', 2),
                               ('0.00961', '4.5817', 1269, '6.458', '0.4027', 1)):
        lo, hi = pair(Fr(q), None, 0, 1, 15, [(r, 1), (Fr(1), 1), (Fr(x), N), (Fr(y), 1), (Fr(x2), N2)])
        ok &= lo[0] * r.denominator > hi[1] * r.numerator
        out.append('%.3f' % (math.log(lo[0] / hi[1]) / math.log(float(r))))
    check(ok, 'N（搜索压到最低的五组，33 到 1273 个对手）：(R\') 仍由上下界确认；指数依次 %s；%.0fs' % (' '.join(out), time.time() - t0))


if __name__ == '__main__':
    t0 = time.time()
    rng = random.Random(1980)
    stageP(rng, 4000)
    stageH()
    stageE(rng, 6000)
    stageN(rng, 100)
    stageN2(rng, 100)
    stageN3()
    print('用时 %.0f 秒' % (time.time() - t0))
    print('RESULT: FAILED' if BAD else 'RESULT: as stated')
