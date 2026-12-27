#!/usr/bin/env python3
"""minm_search.py -- 说明 7.6 的加强最少在多少个槽时失败（搜索，不保证最小）。

槽 1、槽 2 接近打平（u_1/u_2=1+d），其余是轻的对手。每个判断都用 exactland.py 的严格上下界。
  一：N 个相同的轻对手，对 (q, x) 的网格求使差额变负的最小 N；
  二：两种重量的轻对手，固定总数 N=59 与 58，局部搜索把“差额/d”压到最低，看能不能变负。
末行 RESULT: as stated（一的最小值是 N=60，二没有找到负的）/ RESULT: FAILED。
"""
import math
import random
import time
from fractions import Fraction as Fr
from exactland import Tree, first_read


def excess(q, cl, M):
    T = Tree(q, cl, M)
    a, b, p = T.landing(0), T.landing(1), first_read(q, cl)
    return Fr(a[0], b[1]) * p[1] / p[0] - 1, Fr(a[1], b[0]) * p[1] / p[0] - 1


def least(q, d, x, M=12, top=130):
    """使差额为负的最小 N（对 N 二分）；top 处不为负就返回 None"""
    def neg(N):
        lo, hi = excess(q, [(1 + d, 1), (Fr(1), 1), (x, N)], M)
        assert lo > 0 or hi < 0
        return hi < 0
    if not neg(top):
        return None
    a, b = 2, top
    while b - a > 1:
        c = (a + b) // 2
        if neg(c):
            b = c
        else:
            a = c
    return b


if __name__ == '__main__':
    t0 = time.time()
    ok = True
    print('一、相同的轻对手')
    for d in (Fr(1, 1000), Fr(1, 100), Fr(1, 10), Fr(1, 2)):
        best = None
        for qi in (50, 60, 75, 90, 110, 130, 160, 200):
            for xi in (8, 9, 10, 11, 12, 13, 14, 15):
                r = least(Fr(1, qi), d, Fr(xi, 100))
                if r and (best is None or r < best[0]):
                    best = (r, qi, xi)
        ok &= best[0] >= 60
        print('    u_1/u_2=1+%s：64 组 (q, x) 里最小 N=%d（m=%d），在 q=1/%d、x=%d/100；%.0fs' % (d, best[0], best[0] + 2, best[1], best[2], time.time() - t0), flush=True)
    print('二、两种重量的轻对手')
    rng = random.Random(7)
    d = Fr(1, 1000)

    def F(x):
        return Fr(max(1, round(x * 10000)), 10000)

    def val(p, N, M):
        n1 = max(1, min(N - 1, round(p[3] * N)))
        q = Fr(1, max(5, round(p[0])))
        cl = [(1 + d, 1), (Fr(1), 1), (F(p[1]), n1), (F(p[2]), N - n1)]
        lo, hi = excess(q, cl, M)
        return lo / d / q ** 2, hi / d / q ** 2, cl
    for N in (59, 58):
        best, n, t1 = None, 0, time.time()
        for s in ((90, .11, .11, .5), (90, .08, .15, .5), (90, .11, .3, .95), (120, .12, .05, .8), (60, .1, .2, .7)):
            p, step = list(s), .2
            v = float(val(p, N, 11)[1])
            while step > .015 and time.time() - t1 < 110:
                r = [p[0] * math.exp(rng.gauss(0, step)), p[1] * math.exp(rng.gauss(0, step)), p[2] * math.exp(rng.gauss(0, step)), min(.98, max(.02, p[3] + rng.gauss(0, step)))]
                w = float(val(r, N, 11)[1])
                n += 1
                if w < v:
                    p, v = r, w
                else:
                    step *= .95
            if best is None or v < best[0]:
                best = (v, p)
        lo, hi, cl = val(best[1], N, 15)
        ok &= lo > 0
        print('    N=%d（m=%d）：试 %d 点，差额/(d q^2) 最低 %.4f（严格下界），q=1/%d，对手 %s；%.0fs'
              % (N, N + 2, n, float(lo), round(best[1][0]), [(str(a), b) for a, b in cl[2:]], time.time() - t0), flush=True)
    print('用时 %.0f 秒' % (time.time() - t0))
    print('RESULT: as stated' if ok else 'RESULT: FAILED')
