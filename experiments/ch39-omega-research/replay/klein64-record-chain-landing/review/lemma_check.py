#!/usr/bin/env python3
"""lemma_check.py -- 逐条核对说明里的引理与公式（严格上下界或精确有理数），独立于 recheck.py。

  L2  引理 2：e(x,n_x) >= e(y,n_y)，含取等的边界条件；另测“把 1/q 放松到 1”时是否会失败（说明条件有没有用）
  L3  引理 3：槽 1 被读到至少一次的概率（截断处只用“以后一直读同一个槽”的界，不用引理 3 自己）
  L5  引理 5：在读数树的每个结点上算协方差 C(u,n)；情形 B 时与 Delta Sigma a_1/D 比；(11)；a_1 >= a_j
  E   (E)：近（x_1/x_2<=1/q）与远两段，含很重的对手
  S   (2)、(3)：右边的求和与直接算的落点概率比
  D6  (6)：有限步的导数公式，精确有理数；左边用对偶数自动求导，右边按路径展开
  D7  (7)：e 沿路径的差商（外推）与协方差之和比
  M   7.2：自己的权重变大，落点概率不变小
末行 RESULT: as stated / RESULT: FAILED。用法：python3 lemma_check.py [L2 L3 L5 E S D6 D7 M]
"""
import sys
import time
import random
from fractions import Fraction as Fr
from exactland import Tree, ONE, fl

FAILS = []


def say(ok, msg):
    print(('  [ok] ' if ok else '  [FAILED] ') + msg, flush=True)
    if not ok:
        FAILS.append(msg)


def e_bounds(q, u, n, M):
    """e(u,n) 的上下界（单位 2^-F）"""
    if n < 0:
        return 0, 0
    return Tree(q, [(x, 1) for x in u], M).landing(0, n0=n, pair=(0, 1))


LEV = {2: 50, 3: 34, 4: 21, 5: 15, 6: 12}
QS = {2: 13, 3: 13, 4: 12, 5: 10, 6: 8}


def rq(rng, m):
    """q=c^2，c=整数/20；偶尔取很小的 q"""
    if rng.random() < .15:
        return Fr(1, rng.choice((200, 1000, 10**4)))
    c = Fr(rng.randint(2, QS[m]), 20)
    return c * c


def rw(rng, heavy=.4):
    t = rng.random()
    if t < heavy:
        return Fr(rng.choice((5, 20, 50, 300, 2000))) * Fr(rng.randint(80, 120), 100)
    if t < .85:
        return Fr(rng.randint(5, 300), 100)
    return Fr(rng.randint(1, 50), 1000)


def stage_L2():
    print('引理 2')
    rng = random.Random(2)
    t0 = time.time()
    bad = n = cert = 0
    worst = 9e9
    for m, reps in ((2, 60), (3, 200), (4, 260), (5, 120), (6, 40)):
        for it in range(reps):
            q = rq(rng, m)
            y = [Fr(rng.randint(20, 200), 100)] + [rw(rng) for _ in range(m - 1)]
            x = [y[0] / q * (1 if it % 2 else Fr(rng.randint(100, 300), 100))]
            x += [t * (1 if rng.random() < .55 else Fr(rng.randint(1, 100), 100)) for t in y[1:]]
            ny = rng.choice((0, 0, 0, 1, 2))
            nx = ny + rng.choice((0, 0, 0, 1))
            a, b = e_bounds(q, x, nx, LEV[m]), e_bounds(q, y, ny, LEV[m])
            n += 1
            bad += a[1] < b[0]
            cert += a[0] >= b[1]
            if b[1]:
                worst = min(worst, float(Fr(a[1], b[1])))
    say(bad == 0, '%d 组：违反 %d，由上下界确认 %d；比值最小约 %.4f；%.0fs' % (n, bad, cert, worst, time.time() - t0))
    # 条件 1/q 有没有用：只要求 x_1 >= y_1、x_j <= y_j 时会不会失败
    t0 = time.time()
    hit = None
    n = 0
    while time.time() - t0 < 40:
        m = 3
        q = rq(rng, m)
        y = [Fr(1), Fr(rng.randint(20, 400), 100), Fr(rng.randint(20, 400), 100)]
        j = rng.choice((1, 2))
        x = list(y)
        x[j] *= Fr(rng.randint(5, 95), 100)
        nn = rng.choice((0, 50))
        a, b = e_bounds(q, x, nn, 34), e_bounds(q, y, nn, 34)
        n += 1
        if a[1] < b[0] and (hit is None or Fr(a[1], b[0]) < hit[0]):
            hit = (Fr(a[1], b[0]), q, x, y, nn, fl(a[1]), fl(b[0]))
    if hit:
        print('    对照：条件放松成 x_1>=y_1 时不成立，例 q=%s x=%s y=%s n=%d：e(x)<=%.6f < %.6f<=e(y)'
              % (hit[1], [str(t) for t in hit[2]], [str(t) for t in hit[3]], hit[4], hit[5], hit[6]))
    else:
        print('    对照：条件放松成 x_1>=y_1 时，试 %d 组没有遇到失败' % n)


def ever_read(q, u, M):
    """槽 1 至少被读到一次的概率的上下界；截断处只用 1-d 的界"""
    T = Tree(q, [(x, 1) for x in u], M)
    cur = {}
    for st in T.levels[M]:
        if st[0]:
            continue
        gr = T.groups(st)
        S = sum(x[3] for x in gr)
        mv, den = T.moves(st)
        p1 = sum(x[3] for x in mv if x[0] == 0)
        lg, _, _, lv = max(gr, key=lambda x: x[3])
        d = ONE if lg == 0 else min(ONE, -(-(S - lv) * T.b * ONE // ((T.b - T.a) * lv)))
        cur[st] = (p1 * ONE // den, d)
    for t in range(M - 1, -1, -1):
        new = {}
        for st in T.levels[t]:
            if st[0]:
                continue
            mv, den = T.moves(st)
            lo = hi = 0
            for g, _, ch, num in mv:
                x = (ONE, ONE) if g == 0 else cur[ch]
                lo += num * x[0]
                hi += num * x[1]
            new[st] = (lo // den, -(-hi // den))
        cur = new
    return cur[T.root]


def stage_L3():
    print('引理 3')
    rng = random.Random(3)
    t0 = time.time()
    bad = n = 0
    worst = 9e9
    for m, reps in ((2, 60), (3, 200), (4, 200), (5, 80), (6, 30)):
        for it in range(reps):
            q = rq(rng, m)
            u = [Fr(rng.randint(1, 100), 100)] + [rw(rng) for _ in range(m - 1)]
            big = max(u[1:])
            if it % 4 == 0:
                u[1] = u[0]                              # 边界条件 u_j = u_1
                u[2:] = [min(x, u[0]) for x in u[2:]]
            elif big < u[0]:
                u[0] = big * Fr(rng.randint(1, 100), 100)
            lo, hi = ever_read(q, u, LEV[m])
            bnd = u[0] / ((1 - q) * max(u[1:]))
            n += 1
            bad += Fr(lo, ONE) > bnd
            worst = min(worst, float(bnd / Fr(hi, ONE)))
    say(bad == 0, '%d 组：违反 %d；界/概率 最小 %.4f；%.0fs' % (n, bad, worst, time.time() - t0))


def cov(T, st, ch):
    """返回 (sum_j co_j a_j 的下界与上界, D, 归一化用的量)。co_j = G_j D - R_j Gamma，C = sum co_j a_j / D^2。"""
    a, b = T.a, T.b
    e = b - a
    v = [T.u[g] * T.pw[len(st[g]) and st[g][0]] for g in range(len(st))]
    U = sum(v)
    Q = [a * U + e * x for x in v]                       # 乘了 b
    R = [x * y for x, y in zip(v, Q)]
    D = sum(R)
    G = [v[0] * (Q[0] + b * v[0] - a * v[1]), v[1] * (a * v[0] - b * v[1] - Q[1])] + [v[j] * a * (v[0] - v[1]) for j in range(2, len(v))]
    Gm = sum(G)
    co = [g * D - r * Gm for g, r in zip(G, R)]
    lo = sum(c * (x[0] if c > 0 else x[1]) for c, x in zip(co, ch))
    hi = sum(c * (x[1] if c > 0 else x[0]) for c, x in zip(co, ch))
    return lo, hi, v, U, Q, D


def stage_L5():
    print('引理 5（读数树的每个结点）')
    rng = random.Random(5)
    for m, reps in ((2, 20), (3, 40), (4, 90), (5, 45), (6, 12)):
        t0 = time.time()
        cnt = dict(A=0, B=0)
        vio = certA = certB = v11 = n11 = p11 = vmon = 0
        rB = r11 = 9e9
        for it in range(reps):
            q = rq(rng, m)
            r = Fr(rng.randint(100, 100 + int(300 * rng.random() ** 2)), 100) if it % 3 else Fr(1)
            u = [r, Fr(1)] + [rw(rng, .5) for _ in range(m - 2)]
            M = LEV[m] - 1
            T = Tree(q, [(x, 1) for x in u], M)
            n0 = rng.choice((0, 0, 1, 3))
            val = T.landing(0, n0=n0, pair=(0, 1), keep=True)
            # 只查前 2/3 的层：更深的层里截断的界太松
            for t in range(0, max(1, 2 * M // 3)):
                for st in T.levels[t]:
                    n = n0 + sum(st[0]) - sum(st[1])
                    if n < 0:
                        continue
                    if T.u[0] * T.pw[sum(st[0])] < T.u[1] * T.pw[sum(st[1])]:
                        continue
                    ch = [val[t + 1][st[:g] + ((sum(st[g]) + 1,),) + st[g + 1:]] for g in range(m)]
                    lo, hi, v, U, Q, D = cov(T, st, ch)
                    vmon += any(ch[0][1] < x[0] for x in ch[1:])
                    vio += hi < 0                        # C >= 0，两种情形都查
                    De, Si = v[0] - v[1], v[0] + v[1]
                    a, b = T.a, T.b
                    TT = a * U + (b - a) * Si            # b*T
                    isB = any(2 * TT * Q[j] < a * D for j in range(2, m)) if m > 2 else False   # 两边都带因子 b^2
                    if isB:
                        cnt['B'] += 1
                        vio += m <= 3 or 2 * a >= b      # 说明：m<=3 或 q>=1/2 时没有情形 B
                        need = De * Si * D * b           # C D^2 >= Delta Sigma D a_1 （D 带因子 b）
                        vio += hi < need * ch[0][0]
                        certB += lo >= need * ch[0][1]
                        if De and ch[0][0] * 100 >= ch[0][1] * 99:
                            rB = min(rB, float(Fr(hi, need * ch[0][1])))
                        for j in range(2, m):
                            if v[j] * b >= a * v[0]:     # u_j >= q u_1
                                n11 += 1
                                # a_j <= q D/(eps u_j U) a_1；D 带因子 b
                                L, H = ch[j][0] * (b - a) * v[j] * U * b, a * D * ch[0][1]
                                v11 += L > H
                                if ch[j][0] and ch[j][0] * 100 >= ch[j][1] * 99 and ch[0][0] * 100 >= ch[0][1] * 99:
                                    p11 += 1         # 只在上下界相差不到 1% 的结点上报告比值
                                    r11 = min(r11, float(Fr(a * D * ch[0][0], ch[j][1] * (b - a) * v[j] * U * b)))
                    else:
                        cnt['A'] += 1
                        certA += lo >= 0
        say(vio == 0 and v11 == 0 and vmon == 0 and (m < 4 or cnt['B'] > 100),
            'm=%d：情形 A 结点 %d（C>=0 确认 %d），情形 B 结点 %d（C>=Delta Sigma a_1/D 确认 %d，比值最小约 %s）；(11) %d 次（其中上下界相差不到 1%% 的 %d 次，界/a_j 最小 %s）；违反 %d+%d+%d；%.0fs'
            % (m, cnt['A'], certA, cnt['B'], certB, '%.3f' % rB if rB < 9e8 else '-', n11, p11, '%.2f' % r11 if r11 < 9e8 else '-', vio, v11, vmon, time.time() - t0))


def stage_E():
    print('(E)')
    rng = random.Random(6)
    for kind in ('近', '远'):
        t0 = time.time()
        n = bad = cert = tie = deep = 0
        worst = 9e9
        for m, reps in ((2, 40), (3, 90), (4, 150), (5, 80), (6, 30)):
            for it in range(reps):
                q = rq(rng, m)
                x2 = Fr(1)
                if kind == '近':
                    k = rng.randint(0, 4)
                    x1 = (Fr(1), 1 + (1 / q - 1) * Fr(rng.randint(1, 100), 1000), 1 + (1 / q - 1) * Fr(rng.randint(1, 1000), 1000), Fr(101, 100), 1 / q)[k]
                    x1 = min(x1, 1 / q)
                else:
                    x1 = 1 / q * Fr(rng.randint(100, 300), 100)
                r = [rw(rng, .5) for _ in range(m - 2)]
                M = LEV[m]
                while True:                              # 没分出大小就加深截断
                    a, b = e_bounds(q, [x1 / q, x2] + r, 0, M), e_bounds(q, [x2 / q, x1] + r, 0, M)
                    if x1 == x2 or a[0] >= b[1] or a[1] < b[0] or M >= LEV[m] + 16:
                        break
                    M += 8
                    deep += 1
                n += 1
                bad += a[1] < b[0]
                cert += a[0] >= b[1]
                tie += x1 == x2
                if b[0] and x1 != x2:
                    worst = min(worst, float(Fr(a[1], b[0])))
        say(bad == 0, '%s：%d 组，违反 %d；x_1=x_2 的 %d 组两边相等；其余 %d 组里由上下界确认 %d 组（加深截断 %d 次）；比值最小约 %.6f；%.0fs' % (kind, n, bad, tie, n - tie, cert, deep, worst, time.time() - t0))


def stage_S():
    print('(2)、(3)：按最后一次打平分解')
    rng = random.Random(7)
    t0 = time.time()
    bad = n = fine = 0
    w = 0.0
    for m, reps in ((2, 6), (3, 12), (4, 12), (5, 6)):
        for it in range(reps):
            q = rq(rng, m)
            u = [Fr(rng.randint(100, 300), 100), Fr(1)] + [rw(rng, .15) for _ in range(m - 2)]
            T = Tree(q, [(x, 1) for x in u], LEV[m])
            for i, k in ((0, 1), (1, 0)):
                pi = T.landing(i, keep=True)
                E = T.landing(i, n0=-1, pair=(i, k), keep=True)      # n=N_i-N_k-1：读到 i 之后重新计数恰是 e(.,0)
                # 截断处剩下的和 = P(落进 i，且以后还会打平)；i 已经领先时，还要打平就得再读到 k
                cur = {st: (0, min(pi[T.M][st][1], T.frontier(st, k)[1] if sum(st[i]) > sum(st[k]) else ONE)) for st in T.levels[T.M]}
                for t in range(T.M - 1, -1, -1):
                    new = {}
                    for st in T.levels[t]:
                        mv, den = T.moves(st)
                        lo = hi = 0
                        for g, c, ch, num in mv:
                            x = cur[ch]
                            lo += num * x[0]
                            hi += num * x[1]
                            if g == i and sum(st[i]) == sum(st[k]):
                                lo += num * E[t + 1][ch][0]
                                hi += num * E[t + 1][ch][1]
                        new[st] = (lo // den, -(-hi // den))
                    cur = new
                s, p = cur[T.root], pi[0][T.root]
                n += 1
                bad += s[1] < p[0] or p[1] < s[0]
                x = fl(max(s[1], p[1]) - min(s[0], p[0])) / fl(p[1])
                if x < 1e-5:
                    fine += 1
                    w = max(w, x)
    say(bad == 0 and fine > n // 2, '%d 次：两边的区间都相交；其中 %d 次两个区间的并的相对宽度小于 1e-5（这些里最大 %.1e）；%.0fs' % (n, fine, w, time.time() - t0))


class Dual:
    """a + b eps，eps^2=0：精确的自动求导"""
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.a * o.a, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.a / o.a, (self.b * o.a - self.a * o.b) / (o.a * o.a))


def stage_D6():
    print('(6)：有限步的导数公式（精确有理数）')
    rng = random.Random(8)
    t0 = time.time()
    bad = n = neg = 0
    for m in (2, 3, 4):
        for it in range(8):
            q = Fr(rng.randint(1, 9), 10) if it % 2 else Fr(1, rng.randint(3, 50))
            u = tuple(Fr(rng.randint(1, 60), 10) for _ in range(m))
            for n0 in (0, 1):
                M = {2: 7, 3: 5, 4: 4}[m]

                def f(v, k, nn):
                    """f_nn^k(v)，按定义递推；v 的分量可以是对偶数"""
                    if nn < 0:
                        return 0
                    U = sum(v[1:], v[0])
                    if k == 0:
                        return v[0] / U
                    R = [x * (q * U + (1 - q) * x) for x in v]
                    D = sum(R[1:], R[0])
                    s = 0
                    for j in range(m):
                        w = v[:j] + (v[j] * (1 / q),) + v[j + 1:]
                        s = R[j] / D * f(w, k - 1, nn + (1 if j == 0 else -1 if j == 1 else 0)) + s
                    return s
                left = f((Dual(u[0], u[0]), Dual(u[1], -u[1])) + tuple(Dual(x) for x in u[2:]), M, n0).b

                def right(v, k, nn):
                    """按路径展开：C^{k-1}(v,nn) + E[...]，末项 D w_1；g_j 用 (5)"""
                    if nn < 0:
                        return Fr(0)
                    U = sum(v)
                    if k == 0:
                        w1, w2 = v[0] / U, v[1] / U
                        return w1 * (1 - w1) + w1 * w2
                    Q = [q * U + (1 - q) * x for x in v]
                    R = [x * y for x, y in zip(v, Q)]
                    D = sum(R)
                    g = [1 + (v[0] - q * v[1]) / Q[0], -1 + (q * v[0] - v[1]) / Q[1]] + [q * (v[0] - v[1]) / Q[j] for j in range(2, m)]
                    gb = sum(a * b for a, b in zip(R, g)) / D
                    s = Fr(0)
                    for j in range(m):
                        w = v[:j] + (v[j] / q,) + v[j + 1:]
                        nj = nn + (1 if j == 0 else -1 if j == 1 else 0)
                        s += R[j] / D * ((g[j] - gb) * f(w, k - 1, nj) + right(w, k - 1, nj))
                    return s
                r = right(u, M, n0)
                n += 1
                bad += left != r
                neg += left < 0
    say(bad == 0, '%d 组：两边逐组相等（精确）；%.0fs' % (n, time.time() - t0))


def covsum(q, u, M):
    """E[sum_t 1_{G_t} C(u(t),n(t))]，n=0；浮点求值，数据来自严格上下界的中点"""
    m = len(u)
    T = Tree(q, [(x, 1) for x in u], M)
    val = T.landing(0, n0=0, pair=(0, 1), keep=True)
    alive = {T.root: Fr(1)}
    tot = 0.0
    alive = {T.root: 1.0}
    for t in range(M):
        nxt = {}
        for st, ms in alive.items():
            ch = [val[t + 1][st[:g] + ((sum(st[g]) + 1,),) + st[g + 1:]] for g in range(m)]
            lo, hi, v, U, Q, D = cov(T, st, ch)
            tot += ms * float(Fr(lo + hi, 2 * D * D * ONE)) if D else 0
            mv, den = T.moves(st)
            for g, c, c2, num in mv:
                if sum(c2[0]) >= sum(c2[1]):
                    nxt[c2] = nxt.get(c2, 0.0) + ms * float(Fr(num, den))
        alive = nxt
    return tot


def stage_D7():
    print('(7)：e 沿路径的导数与协方差之和（末项趋于零，所以应当相等）')
    rng = random.Random(9)
    t0 = time.time()
    bad = n = 0
    w = 0.0
    neg = 0
    for m, reps, M in ((2, 5, 60), (3, 8, 34), (4, 8, 20)):
        for it in range(reps):
            c = Fr(rng.randint(3, 10 if m < 4 else 8), 20)
            q = c * c
            u = [Fr(rng.randint(100, 200), 100), Fr(1)] + [rw(rng, .4) for _ in range(m - 2)]
            import math

            def G(th):
                x = e_bounds(q, [u[0] * th, u[1] / th] + u[2:], 0, M)
                return Fr(x[0] + x[1], 2 * ONE)
            d = []
            for et in (Fr(1, 100), Fr(1, 200)):
                th = 1 + et
                d.append((float(G(th) - G(1 / th)) / (2 * math.log(float(th))), math.log(float(th))))
            (d1, h1), (d2, h2) = d
            der = (h1 * h1 * d2 - h2 * h2 * d1) / (h1 * h1 - h2 * h2)
            s = covsum(q, u, M)
            n += 1
            err = abs(s - der) / max(abs(der), 1e-12)
            w = max(w, err)
            bad += err > 1e-6
            neg += s < 0
            if it < 2:
                print('    m=%d q=%s u=%s：差商 %.10f，协方差之和 %.10f' % (m, q, [str(x) for x in u], der, s))
    say(bad == 0 and neg == 0, '%d 组：相对差最大 %.1e；导数全部非负；%.0fs' % (n, w, time.time() - t0))


def stage_M():
    print('7.2：自己的权重变大，落点概率不变小')
    rng = random.Random(10)
    t0 = time.time()
    bad = n = cert = 0
    for m, reps in ((2, 30), (3, 80), (4, 100), (5, 50), (6, 20)):
        for it in range(reps):
            q = rq(rng, m)
            r = [rw(rng, .4) for _ in range(m - 1)]
            x = Fr(rng.randint(5, 300), 100)
            f = 1 + Fr(rng.choice((1, 10, 50, 200)), 100)
            a = Tree(q, [(y, 1) for y in [x] + r], LEV[m]).landing(0)
            b = Tree(q, [(y, 1) for y in [x * f] + r], LEV[m]).landing(0)
            n += 1
            bad += b[1] < a[0]
            cert += b[0] > a[1]
    say(bad == 0, '%d 组：违反 %d，由上下界确认严格增大 %d；%.0fs' % (n, bad, cert, time.time() - t0))


if __name__ == '__main__':
    want = sys.argv[1:] or ['L2', 'L3', 'L5', 'E', 'S', 'D6', 'D7', 'M']
    t = time.time()
    for s in want:
        globals()['stage_' + s]()
    print('用时 %.0f 秒' % (time.time() - t))
    print('RESULT: FAILED' if FAILS else 'RESULT: as stated')
