#!/usr/bin/env python3
"""第 2 节的加长记号系统，以及第 2.3、8.0、9.0、10.1 节的条件，在样本上的穷举核对。

只用标准库，全部是整数运算。对每个样本记号系统 N：
  1. 构造 N'（表格照抄第 2.1 节），对小于 BOUND 的数核对 (N0)(N2)(N3) 与 (E1)-(E5)；
     (E3) 含“每个旧的数都排在 Lambda_0, ..., Lambda_4 之前”；
  2. (N1) 只能在有限截断上核对：把次序限制到小于 BOUND 的数，检查无环
     （可达性由引理 2.1 证明，这里只是必要条件）；
  3. 对声称满足 (B0)-(B4) 的样本，在截断内核对 (B0)-(B4) 与顶端形状；
  4. 第 2.3 节：N 满足 (N4)；N' 满足 (N4) 当且仅当 N 没有最大的合法记号，否则恰在
     Lambda 处失败；有最大记号时，只加六个后继记号的 N+6 满足 (N0)(N2)(N3)(N4)；
  5. 第 8.0 节：四个记号上的全部线序、类别与前驱（kd 0 = 0），(N4) 与 (B2)-(B4) 等价。
对照：
  - 把第 2.1 节的表格逐格改坏，每一种都必须被查出；
  - 第 8.0 节的次序 0 < 2 < 1 < 3 < 4 < ... 必须只在 (B0) 上失败。
用法：python3 check_ext.py          正常运行，末行应是 RESULT: as stated
      python3 check_ext.py wrong    主循环改用一张改坏的表格，末行必须是 RESULT: FAILED
"""
import itertools
import sys

BOUND = 220


# ---------- 数对编码 ----------
def pair(i, j):
    return (i + j) * (i + j + 1) // 2 + j


def unpair(z):
    s = 0
    while (s + 1) * (s + 2) // 2 <= z:
        s += 1
    j = z - s * (s + 1) // 2
    return s - j, j


class System:
    """记号系统：ix, lt, kd, pd 是自然数上的全函数。"""

    def __init__(self, name, ix, lt, kd, pd, B=False, shape=None):
        self.name, self.ix, self.lt, self.kd, self.pd = name, ix, lt, kd, pd
        self.B, self.shape = B, shape


def swap01(code):
    """使 (0,0) 与 (0,1) 的编码是 0 与 1：在 pair 编码中 (0,1)=2，把 1 与 2 对调。"""
    return {1: 2, 2: 1}.get(code, code)


def enc(i, j):
    return swap01(pair(i, j))


def dec(z):
    return unpair(swap01(z))


def omega_times(k):
    """omega * k 的标准记号；k=None 表示 omega^2。"""
    def ix(p):
        i, _ = dec(p)
        return k is None or i < k

    def lt(q, p):
        return dec(q) < dec(p)

    def kd(p):
        i, j = dec(p)
        return 0 if (i, j) == (0, 0) else (2 if j == 0 else 1)

    def pd(p):
        i, j = dec(p)
        return enc(i, j - 1) if j > 0 else 0

    return ix, lt, kd, pd


def cut(base, i0, j0):
    """把 omega^2 的记号截到 (i,j) <= (i0,j0)。"""
    ix, lt, kd, pd = base
    return (lambda p: dec(p) <= (i0, j0)), lt, kd, pd


def finite(n):
    return ((lambda p: p <= n), (lambda q, p: q < p),
            (lambda p: 1 if p > 0 else 0), (lambda p: p - 1 if p > 0 else 0))


def tree():
    """非线序的样本：两条互不可比的塔 A(偶数 >= 2)、B(奇数 >= 3)，都在 0, 1 之上；
    6 mod 20 是极限类别（其下可以有最大元），4 mod 20 不合法，9 mod 20 类别为 7。"""
    def lt(q, p):
        if q == p:
            return False
        if q == 0:
            return True
        if q == 1:
            return p >= 2
        return q < p and p >= 2 and q >= 2 and (p - q) % 2 == 0

    def kd(p):
        if p == 0:
            return 0
        if p > 1 and p % 20 == 6:
            return 2
        if p % 20 == 9:
            return 7
        return 1

    def pd(p):
        if p <= 1:
            return 0
        return p - 2 if p >= 4 else 1

    return (lambda p: p % 20 != 4), lt, kd, pd


def swapped12():
    """第 8.0 节的反例：0 < 2 < 1 < 3 < 4 < ...，非零记号全是后继。1 的前驱是 2。"""
    def rk(p):
        return {1: 2, 2: 1}.get(p, p)
    return ((lambda p: True), (lambda q, p: rk(q) < rk(p)),
            (lambda p: 1 if p > 0 else 0), (lambda p: rk(rk(p) - 1) if p > 0 else 0))


def samples():
    w2 = omega_times(None)
    out = [System('omega', *omega_times(1), B=True, shape='c'),
           System('omega*2', *omega_times(2), B=True, shape='c'),
           System('omega*5', *omega_times(5), B=True, shape='c'),
           System('omega^2', *w2, B=True, shape='b'),
           System('omega*2+1 (top = limit)', *cut(w2, 2, 0), B=True, shape='d'),
           System('omega*3+4 (top = successor)', *cut(w2, 3, 3), B=True, shape='a'),
           System('{0,1}', *finite(1), B=True, shape='a'),
           System('{0,...,7}', *finite(7), B=True, shape='a'),
           System('two incomparable towers', *tree())]
    return out


# ---------- 第 2.1 节的加长 ----------
def e(p):
    return p if p <= 1 else p + 5


def d(r):
    return r if r <= 1 else (r - 5 if r >= 7 else 0)


def is_new(r):
    return 2 <= r <= 6


# 改坏表格的办法：每种只改一处
WRONG = ('ix(new) false', 'ix not renamed', 'kd(Lambda) = 1', 'kd(Lambda+3) = 2', 'kd not renamed',
         'pd(Lambda+2) = Lambda', 'pd argument not renamed', 'pd value not renamed',
         'lt(old,old) not renamed', 'new below old', 'old not below Lambda',
         'old not below Lambda+2', 'old not below Lambda+4', 'Lambda+1 not below Lambda+2',
         'Lambda+4 below itself')


def extend(N, wrong=None):
    """第 2.1 节的表格；wrong 是 WRONG 中的一种时，故意改坏那一格。"""
    def ix(r):
        if is_new(r):
            return not (wrong == 'ix(new) false' and r == 5)
        return N.ix(r) if wrong == 'ix not renamed' else N.ix(d(r))

    def kd(r):
        if r == 2:
            return 1 if wrong == 'kd(Lambda) = 1' else 2
        if is_new(r):
            return 2 if wrong == 'kd(Lambda+3) = 2' and r == 5 else 1
        return N.kd(r) if wrong == 'kd not renamed' else N.kd(d(r))

    def pd(r):
        if r == 2:
            return 0
        if is_new(r):
            return 2 if wrong == 'pd(Lambda+2) = Lambda' and r == 4 else r - 1
        if wrong == 'pd argument not renamed':
            return e(N.pd(r))
        return N.pd(d(r)) if wrong == 'pd value not renamed' else e(N.pd(d(r)))

    def lt(q, r):
        if is_new(q) and is_new(r):
            if wrong == 'Lambda+1 not below Lambda+2' and (q, r) == (3, 4):
                return False
            return q < r or (wrong == 'Lambda+4 below itself' and q == r == 6)
        if is_new(q):
            return wrong == 'new below old'
        if is_new(r):
            return not (wrong == 'old not below Lambda' and r == 2
                        or wrong == 'old not below Lambda+2' and r == 4
                        or wrong == 'old not below Lambda+4' and r == 6)
        return N.lt(q, r) if wrong == 'lt(old,old) not renamed' else N.lt(d(q), d(r))

    return System(N.name + "'", ix, lt, kd, pd)


def acyclic(S, bound):
    """对截断的关系图 q -> p (q < p in lt) 检查无环（拓扑排序）。"""
    below = [[q for q in range(bound) if S.lt(q, p)] for p in range(bound)]
    indeg = [len(b) for b in below]
    above = [[] for _ in range(bound)]
    for p in range(bound):
        for q in below[p]:
            above[q].append(p)
    stack = [p for p in range(bound) if indeg[p] == 0]
    seen = 0
    while stack:
        q = stack.pop()
        seen += 1
        for p in above[q]:
            indeg[p] -= 1
            if indeg[p] == 0:
                stack.append(p)
    return seen == bound


def check_N(S, bound):
    bad = []
    if not (S.ix(0) and S.kd(0) == 0):
        bad.append('N0')
    for p in range(bound):
        if S.ix(p) and S.kd(p) == 1 and not S.lt(S.pd(p), p):
            bad.append(('N2', p))
            break
    if not (S.ix(1) and S.kd(1) == 1 and S.pd(1) == 0):
        bad.append('N3')
    if not acyclic(S, bound):
        bad.append('N1(truncated)')
    return bad


def check_E(N, M, bound):
    bad = []
    es = [e(p) for p in range(bound)]
    if len(set(es)) != bound or e(0) != 0 or e(1) != 1:
        bad.append('E1')
    if any(d(e(p)) != p or is_new(e(p)) for p in range(bound)):
        bad.append('E1d')
    for p in range(bound):
        r = e(p)
        if M.ix(r) != N.ix(p) or M.kd(r) != N.kd(p) or M.pd(r) != e(N.pd(p)):
            bad.append(('E2', p))
            break
    if any(M.lt(e(q), e(p)) != N.lt(q, p) for q in range(bound) for p in range(bound)):
        bad.append('E2lt')
    if not all(M.ix(2 + j) for j in range(5)) or M.kd(2) != 2 \
            or any(M.kd(2 + j) != 1 or M.pd(2 + j) != 1 + j for j in range(1, 5)) \
            or any(M.lt(2 + i, 2 + j) != (i < j) for i in range(5) for j in range(5)):
        bad.append('E3')
    if any(not M.lt(r, 2 + j) for r in es for j in range(5)):
        bad.append('E3 old below Lambda+j')
    old = set(es)
    lim = max(es)
    if any(M.lt(r, 2) != (r in old) for r in range(lim)):
        bad.append('E4a')
    if any(M.lt(r, e(p)) and r not in old for r in range(lim) for p in range(bound)):
        bad.append('E4b')
    if N.kd(0) != 0 or not N.ix(0) or not (N.ix(1) and N.kd(1) == 1 and N.pd(1) == 0):
        bad.append('E5')
    return bad


def check_B(S, bound):
    """(B0)-(B4) 在截断内核对。(B4) 与“无最大元”的见证可能落在截断之外，
    所以只对编码 < bound/8 的记号要求见证 < bound。"""
    L = [p for p in range(bound) if S.ix(p)]
    small = [p for p in L if p < bound // 8]
    bad = []
    if not (S.ix(1) and S.kd(1) == 1 and S.pd(1) == 0):
        bad.append('B0')
    if any(not (S.lt(p, q) or S.lt(q, p)) for p in L for q in L if p != q):
        bad.append('B1 comparable')
    if any(S.lt(p, q) and S.lt(q, r) and not S.lt(p, r) for p in L[:60] for q in L[:60] for r in L[:60]):
        bad.append('B1 transitive')
    if any(p != 0 and not S.lt(0, p) for p in L) or any((S.kd(p) == 0) != (p == 0) or S.kd(p) > 2 for p in L):
        bad.append('B2')
    for p in L:
        if S.kd(p) == 1:
            q = S.pd(p)
            if not S.ix(q) or not S.lt(q, p) or any(S.lt(q, r) and S.lt(r, p) for r in L):
                bad.append(('B3', p))
                break
    for l in small:
        if S.kd(l) == 2:
            for k in small:
                if S.lt(k, l) and not any(S.lt(k, r) and S.lt(r, l) for r in L):
                    bad.append(('B4', l, k))
    return bad, L, small


def shape_of(S, L, small, top_known):
    """顶端形状。top_known：截断内的最大元就是真的最大元（有限系统）。"""
    top = [p for p in L if not any(S.lt(p, q) for q in L)][0]
    if not top_known:                              # 数对记号：看下一个记号是否合法
        i, j = dec(top)
        top_known = not S.ix(enc(i, j + 1))
    if top_known:
        return 'a' if S.kd(top) == 1 else 'd'
    unb = all(any(S.kd(l) == 2 and S.lt(k, l) for l in L) for k in small)
    return 'b' if unb else 'c'


# ---------- 第 2.3 节：相容条件 (N4) ----------
def n4_fail(S, L, cand):
    """cand 中违反 (N4) 的记号。紧邻前元在 cand 中找，夹在中间的记号在 L 中找。"""
    bad = []
    for p in cand:
        imm = [q for q in cand if S.lt(q, p) and not any(S.lt(q, r) and S.lt(r, p) for r in L)]
        least = not any(S.lt(q, p) for q in L)
        good = (S.kd(p) == 1) == bool(imm) and (S.kd(p) == 2) == (not least and not imm)
        if not good or (imm and S.pd(p) not in imm):
            bad.append(p)
    return bad


def extend6(N, top):
    """第 9.1 节的注：最大记号 top 之后只加六个后继记号 2,...,7；旧记号 p >= 2 改名为 p + 6。"""
    def e6(p):
        return p if p <= 1 else p + 6

    def new(r):
        return 2 <= r <= 7

    def d6(r):
        return r if r <= 1 else r - 6

    def lt(q, r):
        if new(q) and new(r):
            return q < r
        return new(r) if new(q) != new(r) else N.lt(d6(q), d6(r))

    return System(N.name + '+6', lambda r: new(r) or N.ix(d6(r)), lt,
                  lambda r: 1 if new(r) else N.kd(d6(r)),
                  lambda r: (e6(top) if r == 2 else r - 1) if new(r) else e6(N.pd(d6(r))))


def check_N4(N, L, small, shape, bound):
    """返回 (N 的违例, N' 的违例, N+6 的违例或 None)。"""
    M = extend(N)
    new = list(range(2, 7))
    legal = [r for r in range(bound) if M.ix(r)]
    a = n4_fail(N, L, small)
    b = n4_fail(M, legal, [e(p) for p in small] + new)
    if shape in 'bc':
        return a, b, None
    top = [p for p in L if not any(N.lt(p, q) for q in L)][0]
    S = extend6(N, top)
    legal = [r for r in range(bound) if S.ix(r)]
    cand = [p if p <= 1 else p + 6 for p in sorted(set(small) | {top})] + list(range(2, 8))
    return a, b, check_N(S, bound) + n4_fail(S, legal, cand)


def four_notations():
    """合法记号恰是 0,1,2,3：全部线序、类别 0-3、前驱，核对 (N4) 与 (B2)-(B4) 等价。"""
    X = range(4)
    total = holds = differ = 0
    for perm in itertools.permutations(X):
        rk = {p: i for i, p in enumerate(perm)}
        lt = [[rk[q] < rk[p] for p in X] for q in X]
        imm = [perm[rk[p] - 1] if rk[p] else None for p in X]
        for kds in itertools.product(range(4), repeat=3):
            kd = (0,) + kds
            for pds in itertools.product(X, repeat=3):
                pd = (0,) + pds
                n4 = all((kd[p] == 1) == (imm[p] is not None) and (imm[p] is None or pd[p] == imm[p])
                         and (kd[p] == 2) == (rk[p] > 0 and imm[p] is None) for p in X)
                b2 = all(p == 0 or (lt[0][p] and kd[p] in (1, 2)) for p in X)
                b3 = all(kd[p] != 1 or (lt[pd[p]][p] and not any(lt[pd[p]][q] and lt[q][p] for q in X))
                         for p in X)
                b4 = all(kd[l] != 2 or all(not lt[k][l] or any(lt[k][q] and lt[q][l] for q in X) for k in X)
                         for l in X)
                total += 1
                holds += n4
                differ += n4 != (b2 and b3 and b4)
    return total, holds, differ


def main():
    wrong = 'old not below Lambda+4' if sys.argv[1:] == ['wrong'] else None
    if sys.argv[1:] and wrong is None:
        sys.exit('usage: check_ext.py [wrong]')
    ok = True
    for N in samples():
        bN = check_N(N, BOUND)
        M = extend(N, wrong)
        bM = check_N(M, BOUND)
        bE = check_E(N, M, BOUND)
        line = f'{N.name:28s} N:{bN or "ok"}  N\':{bM or "ok"}  E1-E5:{bE or "ok"}'
        ok &= not bN and not bM and not bE
        if N.B:
            bB, L, small = check_B(N, BOUND)
            sh = shape_of(N, L, small, N.name.startswith('{'))
            line += f'  B0-B4:{bB or "ok"}  shape:{sh} (expected {N.shape})'
            ok &= not bB and sh == N.shape
            a, b, c = check_N4(N, L, small, sh, BOUND)
            line += '  N4: N ' + ('ok' if not a else str(a)) + ", N' " + ('ok' if not b else f'fails at {b}')
            ok &= not a and b == ([] if sh in 'bc' else [2])
            if c is not None:
                line += ', N+6 ' + ('ok' if not c else str(c))
                ok &= not c
        print(line)
    print('damaged tables on omega*3+4 (each must be rejected):')
    base = System('omega*3+4', *cut(omega_times(None), 3, 3))
    for v in WRONG:
        M = extend(base, v)
        b = check_N(M, BOUND) + check_E(base, M, BOUND)
        print(f'  {v:28s} -> {b[:4]}')
        ok &= bool(b)
    S = System('0<2<1<3<4<...', *swapped12())
    bN, (bB, L, small) = check_N(S, BOUND), check_B(S, BOUND)
    print(f'order 0<2<1<3<4<... (must fail in N3 and B0 only): {bN}  {bB}')
    ok &= bN == ['N3'] and bB == ['B0']
    total, holds, differ = four_notations()
    print(f'four notations: {total} systems, (N4) holds in {holds}, differs from (B2)-(B4) in {differ}')
    ok &= differ == 0 < holds
    print('RESULT: as stated' if ok else 'RESULT: FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
