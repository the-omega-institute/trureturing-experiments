#!/usr/bin/env python3
"""theorem_check.py -- 用严格上下界（整数、有向取整）直接核对定理与推论，独立于 recheck.py。

阶段 1：m=2..7，权重与 c 都是有理数，每一对槽都查：
        w_i > w_k 时要求  pi_i 的下界 * w_k > pi_k 的上界 * w_i （严格不等式被上下界确认）；
        查不出的计入“未定”，违反（上界也不够）计入“违反”。
        同时查推论的前 k 大之和、7.4 的显式下界（右边用书页的封闭式）。
        一半以上的样本专门放在情形 B 生效的区域（m>=4，c^2<1/2，有重的对手）。
阶段 2：槽数很大（几十到一亿个相同的对手）、c 很小：定理最紧的角落。
阶段 3：固定 w_1/w_2，在 c 与其余权重上做局部搜索，尽量压低 (pi_1/pi_2)/(w_1/w_2)。
末行 RESULT: as stated / RESULT: FAILED。用法：python3 theorem_check.py [1 2 3]
"""
import sys
import time
import random
from fractions import Fraction as Fr
from decimal import Decimal, getcontext
from exactland import Tree, ONE, fl, landing_all

getcontext().prec = 50
FAILS = []


def say(ok, msg):
    print(('  [ok] ' if ok else '  [FAILED] ') + msg, flush=True)
    if not ok:
        FAILS.append(msg)


def closed2(q, r):
    """书页第 3 条：两个槽、w_1/w_2=r 时落进槽 2 的概率（50 位十进制，截断误差可忽略）"""
    c = (Decimal(q.numerator) / q.denominator).sqrt()
    r = Decimal(r.numerator) / r.denominator

    def h(x):
        s, k = Decimal(0), 0
        while True:
            t = c ** ((k + 1) * (k + 2)) / x ** k / ((x + c ** (2 * k)) * (x + c ** (2 * k + 2)))
            s += t
            k += 1
            if k > 3 and t < Decimal(10) ** -45 * s:
                return s
    a = h(r)
    return a / (a + h(1 / r) / r)


def caseB(q, w, i, k):
    """说明 6.2 的情形 B：对某个别的槽 j，2 T Q_j < q D（w 已归一）"""
    e = 1 - q
    D = q + e * sum(x * x for x in w)
    T = q + e * (w[i] + w[k])
    return any(2 * T * (q + e * w[j]) < q * D for j in range(len(w)) if j not in (i, k))


LEV = {2: 60, 3: 36, 4: 23, 5: 16, 6: 12, 7: 10}
CMAX = {2: 16, 3: 14, 4: 12, 5: 10, 6: 8, 7: 6}         # c = 整数/20 的上限


def sample(rng, m, fam):
    n = lambda a, b: Fr(rng.randint(a, b), 100)
    if fam == 0:                                        # 两个轻的槽加一两个重的对手，其余随意
        u = [n(50, 300), n(50, 300)] + [Fr(rng.choice((5, 20, 50, 200, 1000)))]
        u += [n(1, 400) if rng.random() < .7 else Fr(rng.choice((10, 100))) for _ in range(m - 3)]
        u = u[:m]
    elif fam == 1:                                      # 接近打平
        u = [1 + Fr(rng.randint(-50, 50), 1000) for _ in range(m)]
    elif fam == 2:                                      # 一个重、其余接近打平
        u = [1 + Fr(rng.randint(-100, 100), 1000) for _ in range(m - 1)] + [Fr(rng.choice((3, 10, 30, 100)))]
    else:                                               # 大小相差悬殊
        u = [n(1, 100) * Fr(10) ** rng.randint(-2, 1) for _ in range(m)]
    rng.shuffle(u)
    return u


def stage1():
    print('阶段 1：定理、推论、7.4（严格上下界）')
    rng = random.Random(198)
    for m, reps in ((2, 60), (3, 120), (4, 200), (5, 90), (6, 40), (7, 20)):
        t0 = time.time()
        npair = nB = cert = und = vio = eq = deep = 0
        rmin = 9e9
        pre = 9e9
        g74 = 9e9
        cw = 0.0
        for it in range(reps):
            fam = (0, 0, 2, 1, 3)[it % 5]
            cc = Fr(rng.randint(1, CMAX[m]), 20)
            q = cc * cc
            u = sample(rng, m, fam)
            U = sum(u)
            w = [x / U for x in u]
            M = LEV[m]
            while True:                                 # 有一对没分出来就加深截断再算
                lo, hi, T = landing_all(q, [(x, 1) for x in u], M)
                if M >= LEV[m] + 14 or all(lo[i] * w[k] > hi[k] * w[i] for i in range(m) for k in range(m) if w[i] > w[k]):
                    break
                M += 7
                deep += 1
            for i in range(m):
                for k in range(m):
                    if w[i] > w[k]:
                        npair += 1
                        nB += caseB(q, w, i, k)
                        L, H = lo[i] * w[k], hi[k] * w[i]
                        if L > H:
                            cert += 1
                        elif hi[i] * w[k] < lo[k] * w[i]:
                            vio += 1
                        else:
                            und += 1
                        if lo[k]:
                            rmin = min(rmin, float(Fr(lo[i]) * w[k] / (hi[k] * w[i])))
                    elif i < k and w[i] == w[k]:
                        eq += 1
                        if hi[i] < lo[k] or hi[k] < lo[i]:
                            vio += 1
            od = sorted(range(m), key=lambda j: -w[j])
            sl = sw = 0
            for j in od[:-1]:
                sl += lo[j]
                sw += w[j]
                if sum(hi[x] for x in od[:od.index(j) + 1]) < sw * ONE:
                    vio += 1
                pre = min(pre, float(Fr(sl, ONE) - sw))
            i = od[0]
            if w[i] < 1:
                low = 1 - closed2(q, w[i] / (1 - w[i]))
                d = Decimal(hi[i]) / ONE - low
                if d < -Decimal(10) ** -40:
                    vio += 1
                g74 = min(g74, float(d))
            cw = max(cw, max(fl(h - l) for l, h in zip(lo, hi)))
        say(vio == 0, 'm=%d：%d 组，权重不等的 %d 对（其中情形 B %d 对），严格不等式由上下界确认 %d 对，未定 %d，违反 %d；相等的 %d 对'
            % (m, reps, npair, nB, cert, und, vio, eq))
        print('         (pi_i/pi_k)/(w_i/w_k) 的下界最小 %.6f；前 k 大之和减权重之和的下界最小 %.2e；7.4 的差最小 %.1e；上下界之差最大 %.1e；加深重算 %d 次；%.0fs'
              % (rmin, pre, g74, cw, deep, time.time() - t0), flush=True)


def stage2():
    print('阶段 2：很多相同的对手（槽 1、槽 2 与 N 个权重为 x 的槽），严格上下界')
    bad = 0
    rows = [(Fr(1, 100), 2, 1, Fr(1), 10**2, 14), (Fr(1, 100), 2, 1, Fr(1), 10**3, 16),
            (Fr(1, 10**3), 2, 1, Fr(1), 10**4, 12), (Fr(1, 10**4), 2, 1, Fr(1), 10**5, 10),
            (Fr(1, 10**4), 2, 1, Fr(1), 10**6, 12), (Fr(1, 10**6), 2, 1, Fr(1), 3 * 10**7, 9),
            (Fr(1, 10**8), 2, 1, Fr(1), 10**10, 8), (Fr(1, 10**10), 2, 1, Fr(1), 3 * 10**12, 8),
            (Fr(1, 10**10), Fr(11, 10), 1, Fr(1), 3 * 10**12, 8), (Fr(1, 100), 2, 1, Fr(1, 10), 10**4, 26),
            (Fr(1, 100), Fr(101, 100), 1, Fr(3, 20), 100, 14), (Fr(1, 20), Fr(3, 2), 1, Fr(1, 2), 50, 18),
            (Fr(1, 10), Fr(3, 2), 1, Fr(3, 2), 40, 20), (Fr(1, 4), 2, 1, Fr(1), 20, 24)]
    for q, a, b, x, N, M in rows:
        T = Tree(q, [(a, 1), (b, 1), (x, N)], M)
        p, r = T.landing(0), T.landing(1)
        L, H = Fr(p[0], r[1]) * Fr(b) / Fr(a), Fr(p[1], r[0]) * Fr(b) / Fr(a) if r[0] else None
        ok = L > 1
        bad += not ok
        print('    q=%-14s u=(%s,%s)  N=%-14d x=%-5s M=%-2d  (pi_1/pi_2)/(w_1/w_2) 在 [%.8f, %s]  %s'
              % (q, a, b, N, x, M, float(L), '%.8f' % float(H) if H else '-', '严格大于 1' if ok else '没有确认'), flush=True)
    say(bad == 0, '十四组都严格大于 1；N 与 1/q 一起增大时比值趋于 1，说明定理的界对任意槽数不能再改进')


def stage3(budget=430):
    print('阶段 3：固定 w_1/w_2，压低 (pi_1/pi_2)/(w_1/w_2)（局部搜索；报告的数是严格下界）')
    rng = random.Random(11660)
    M = {3: 22, 4: 15, 5: 11}
    vio = 0
    for m in (3, 4, 5):
        for r in (Fr(21, 20), Fr(3, 2), Fr(3)):
            t0 = time.time()
            best = None
            n = 0
            while time.time() - t0 < budget / 9:
                if best is None or rng.random() < .12:
                    cur = [Fr(rng.randint(1, 60), 100)] + [Fr(rng.randint(1, 100), 100) * Fr(10) ** rng.randint(-2, 1) for _ in range(m - 2)]
                else:
                    f = rng.choice((Fr(1, 4), Fr(1, 20), Fr(1, 100)))
                    cur = [max(Fr(1, 1000), min(Fr(64, 100), Fr(round(1000 * y * (1 + f * rng.randint(-10, 10) / 10)), 1000))) if i == 0 else
                           max(Fr(1, 10**5), Fr(round(10**5 * y * (1 + f * rng.randint(-10, 10) / 10)), 10**5)) for i, y in enumerate(best[1])]
                T = Tree(cur[0], [(r, 1), (1, 1)] + [(x, 1) for x in cur[1:]], M[m])
                p, s = T.landing(0), T.landing(1)
                n += 1
                if not s[0]:
                    continue
                L, H = Fr(p[0], s[1]) / r, Fr(p[1], s[0]) / r
                vio += H <= 1
                if best is None or L < best[0]:
                    if H < L * Fr(101, 100):
                        best = (L, cur, H)
            print('    m=%d w_1/w_2=%-5s 试 %5d 点，最小值在 [%.6f, %.6f]，q=%.4f，其余权重 %s' %
                  (m, r, n, float(best[0]), float(best[2]), float(best[1][0]), [float('%.5g' % float(x)) for x in best[1][1:]]), flush=True)
    say(vio == 0, '没有找到反例')


if __name__ == '__main__':
    want = sys.argv[1:] or ['1', '2', '3']
    t = time.time()
    for s in want:
        globals()['stage' + s]()
    print('用时 %.0f 秒' % (time.time() - t))
    print('RESULT: FAILED' if FAILS else 'RESULT: as stated')
