#!/usr/bin/env python3
"""exactland.py -- 记录链落点概率的严格上下界（只用整数运算，有向取整）。

自己写的，不用 recheck.py 的代码；方法也不同：
  recheck.py 从初态起把概率质量往前推，停在某个槽远远领先的地方；
  这里在“读数树”（各槽被读次数的格点）上取固定的层数 M，从第 M 层往回递推
      f(k) = sum_j P_j(k) f(k+e_j)，
  概率用 2^-F 的整数倍表示，下界向下取整，上界向上取整，P_j 是精确有理数。
  权重相同的槽合并成一类，状态是每一类里各槽次数的分拆，所以槽数可以很大。

第 M 层用两条界（证明写在复核意见第 2.4 节，不用说明里的连续时间）：
  (i)  v 是最大的槽 l 的权重时，P(以后每次都读到 l) >= 1 - d，d = sum_{k!=l} v_k / ((1-q) v_l)。
       因为连读 n 次 l 之后 1-P_l <= sum_{k!=l} R_k/R_l <= q^n sum_{k!=l} v_k/v_l。
  (ii) 槽 i 的权重 v_i <= v_l 时，P(槽 i 以后还会被读到) <= v_i/((1-q) v_l)。
       因为第一次读到 i 之前，P(下一次读到 i) <= (v_i/v_l(t)) P(下一次读到 l)，
       而 l 每读一次 v_l(t) 乘以 1/q；对时间求和得 sum_n q^n v_i/v_l。
"""
from fractions import Fraction as Fr
from math import lcm

F = 320                     # 定点位数
ONE = 1 << F


def _up(part, c):
    """分拆 part（降序）里把一个等于 c 的部分加一；c=0 表示新添一个 1"""
    if c == 0:
        return part + (1,)
    i = part.index(c)       # 最左边的一个 c：加一后仍降序
    return part[:i] + (c + 1,) + part[i + 1:]


class Tree:
    """classes: [(权重, 重数), ...]；q 是有理数；M 是层数。"""

    def __init__(self, q, classes, M):
        q = Fr(q)
        self.q, self.M = q, M
        self.a, self.b = q.numerator, q.denominator
        us = [Fr(u) for u, _ in classes]
        self.mult = [n for _, n in classes]
        L = lcm(*[u.denominator for u in us])
        self.u = [int(u * L) for u in us]
        self.pw = [self.a ** (M - k) * self.b ** k for k in range(M + 1)]
        root = tuple(() for _ in classes)
        self.levels = [{root: None}]
        self.root = root
        for t in range(M):
            nxt = {}
            for st in self.levels[-1]:
                for g, part in enumerate(st):
                    seen = set(part)
                    if len(part) < self.mult[g]:
                        seen.add(0)
                    for c in seen:
                        nxt[st[:g] + (_up(part, c),) + st[g + 1:]] = None
            self.levels.append(nxt)

    def size(self):
        return sum(len(x) for x in self.levels)

    # ---- 一个状态的读出表
    def groups(self, st):
        """[(类, 次数, 有几个, 权重整数)]，权重都带同一个公因子"""
        out = []
        for g, part in enumerate(st):
            z = self.mult[g] - len(part)
            if z and self.u[g]:
                out.append((g, 0, z, self.u[g] * self.pw[0]))
            i = 0
            while i < len(part):
                j = i
                while j < len(part) and part[j] == part[i]:
                    j += 1
                if self.u[g]:
                    out.append((g, part[i], j - i, self.u[g] * self.pw[part[i]]))
                i = j
        return out

    def moves(self, st):
        """[(类, 次数, 子状态, 分子)]，分母。分子之和 = 分母，读到该组（任何一个）的概率 = 分子/分母"""
        gr = self.groups(st)
        S = sum(n * v for _, _, n, v in gr)
        a, e = self.a, self.b - self.a
        mv = [(g, c, st[:g] + (_up(st[g], c),) + st[g + 1:], n * v * (a * S + e * v)) for g, c, n, v in gr]
        return mv, sum(x[3] for x in mv)

    def frontier(self, st, target):
        """第 M 层：落进 target 这一类的概率的 (下界, 上界)，单位 2^-F"""
        gr = self.groups(st)
        S = sum(n * v for _, _, n, v in gr)
        lg, lc, _, lv = max(gr, key=lambda x: (x[3], x[0] == target))
        den = (self.b - self.a) * lv                       # (1-q) v_l * b
        if lg == target:
            lo = ONE - (-(-(S - lv) * self.b * ONE // den))   # 1 - 上取整(d)
            return (lo if lo > 0 else 0), ONE
        vi = sum(n * v for g, _, n, v in gr if g == target)
        hi = -(-vi * self.b * ONE // den)
        return 0, (hi if hi < ONE else ONE)

    def landing(self, target, n0=None, pair=None, keep=False):
        """每一层每个状态的 (下界, 上界)。

        n0=None：落进 target 类的概率。
        n0=整数，pair=(甲类, 乙类)（重数都是 1）：e(u,n0) = P(落进甲，且对每个 t，n0+N_甲-N_乙>=0)。
        keep=True 返回全部层，否则只返回根的一对。"""
        if n0 is not None:
            assert target == pair[0] and self.mult[pair[0]] == self.mult[pair[1]] == 1
        cnt = (lambda st: n0 + sum(st[pair[0]]) - sum(st[pair[1]])) if n0 is not None else (lambda st: 0)
        cur = {}
        for st in self.levels[self.M]:
            cur[st] = (0, 0) if cnt(st) < 0 else self.frontier(st, target)
        allv = [None] * (self.M + 1)
        allv[self.M] = cur
        for t in range(self.M - 1, -1, -1):
            new = {}
            for st in self.levels[t]:
                if cnt(st) < 0:
                    new[st] = (0, 0)
                    continue
                mv, den = self.moves(st)
                lo = hi = 0
                for _, _, ch, num in mv:
                    x = cur[ch]
                    lo += num * x[0]
                    hi += num * x[1]
                new[st] = (lo // den, -(-hi // den))
            cur = new
            allv[t] = cur
        return allv if keep else cur[self.root]


def fl(x):
    """2^-F 的整数倍 -> float（只用于打印）"""
    return float(Fr(x, ONE))


def landing_all(q, classes, M):
    """每一类的落点概率 (下界, 上界)，整数，单位 2^-F；一次递推同时算所有类，最后用总和为 1 收紧"""
    T = Tree(q, classes, M)
    G = range(len(classes))
    cur = {st: tuple(T.frontier(st, g) for g in G) for st in T.levels[M]}
    for t in range(M - 1, -1, -1):
        new = {}
        for st in T.levels[t]:
            mv, den = T.moves(st)
            ch = [(num, cur[c2]) for _, _, c2, num in mv]
            new[st] = tuple((sum(n * x[g][0] for n, x in ch) // den, -(-sum(n * x[g][1] for n, x in ch) // den)) for g in G)
        cur = new
    b = cur[T.root]
    lo, hi = [x[0] for x in b], [x[1] for x in b]
    for g in G:
        hi[g] = min(hi[g], ONE - sum(lo) + lo[g])
        lo[g] = max(lo[g], ONE - sum(hi) + hi[g])
    return lo, hi, T


def first_read(q, classes):
    """第一次读到各类的概率（精确分数）"""
    q = Fr(q)
    us = [Fr(u) for u, _ in classes]
    U = sum(u * n for u, (_, n) in zip(us, classes))
    R = [n * u * (q * U + (1 - q) * u) for u, (_, n) in zip(us, classes)]
    D = sum(R)
    return [r / D for r in R]


if __name__ == '__main__':
    # 自检：两个槽时与书页第 3 条的封闭式比较（级数截断的余项用几何级数控制，精度远高于这里打印的）
    import math
    ok = True
    print('自检：两个槽，与书页的封闭式 pi_2(r) 比较')
    from decimal import Decimal, getcontext
    getcontext().prec = 60

    def closed(c, r):
        c, r = Decimal(c.numerator) / c.denominator, Decimal(r.numerator) / r.denominator

        def h(x):
            s, k = Decimal(0), 0
            while True:
                t = c ** ((k + 1) * (k + 2)) / x ** k / ((x + c ** (2 * k)) * (x + c ** (2 * k + 2)))
                s += t
                k += 1
                if k > 3 and t < Decimal(10) ** -58:
                    return s
        a = h(r)
        return a / (a + h(1 / r) / r)

    for c in (Fr(1, 10), Fr(3, 10), Fr(1, 2), Fr(7, 10), Fr(17, 20)):
        for r in (Fr(1), Fr(3, 2), Fr(2), Fr(5), Fr(30)):
            M = {Fr(1, 10): 30, Fr(3, 10): 60, Fr(1, 2): 90, Fr(7, 10): 160, Fr(17, 20): 260}[c]
            T = Tree(c * c, [(r, 1), (1, 1)], M)
            lo, hi = T.landing(1)
            x = closed(c, r)
            y = Decimal(lo) / ONE, Decimal(hi) / ONE
            good = y[0] - Decimal(10) ** -50 <= x <= y[1] + Decimal(10) ** -50
            ok &= good
            if r in (Fr(3, 2), Fr(5)):
                print('  c=%-5s r=%-4s 封闭式 %.15f  上下界之差 %.1e  %s' % (c, r, x, y[1] - y[0], 'ok' if good else 'FAILED'))
    print('RESULT: as stated' if ok else 'RESULT: FAILED')
