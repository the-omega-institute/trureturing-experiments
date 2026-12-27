#!/usr/bin/env python3
"""四组小核对，只用标准库，全部精确。

A. 层数：按构造子（单点集 +1、库拉托夫斯基对 +2、集合 +1）逐个算各种编码所在的层，
   核对“Lambda 之上四层”（第 3.2、3.4 节）与“w(n) 之上六层”（第 9.1 节）。
B. 引理 8.2 的配对：极限层 lambda = omega*3 之下的统一升层与 J_0，中间隔着零到两个
   极限（omega 与 omega*2）；在一批带类型的对象上核对层号正确、升层与配对是单射、
   可以解码；J_1、数的配对 J(a,b)=(a+b)^2+a 与点的有限序列的编码同样核对。
C. 命题 9.3 的组合部分：折叠函数 h 在接缝附近的取值；近、远两种情形中 R-模式由
   2R-模式决定、相连者落在同一个 2R-簇。对照：把 2R 换成 R 时这些说法失败。
D. 与标签相容的良序：第 1.3 节的次序（先比标签个数，再比底，再比标签数列）与命题 1.1
   的次序（先比层号，再逐层拆标签）在一批带标签对象上满足 (G1)(G3)(G4)。对照：先比底、
   再比标签个数的次序违反 (G4)；再强行把自然数提到最前，就违反 (G3)。
用法：python3 misc_check.py          正常运行，末行应是 RESULT: as stated
      python3 misc_check.py wrong    B 组的配对去掉两个层号，末行必须是 RESULT: FAILED
"""
import itertools
import random
import sys


# ---------------------------------------------------------------- A
def part_A():
    sing = lambda k: k + 1
    pair = lambda k: k + 2
    setof = lambda k: k + 1
    hat = 0                                       # x^ = iota(Lambda, x)
    rows = [('set of objects', setof(hat), 1), ('ordered pair', pair(hat), 2),
            ('binary relation', setof(pair(hat)), 3),
            ('finite sequence', setof(pair(hat)), 3),
            ('set of sequences / Sat', setof(setof(pair(hat))), 4)]
    ok = all(a == b for _, a, b in rows)
    print('A. layers above Lambda:', ', '.join(f'{n}={a}' for n, a, _ in rows))
    for n in range(1, 40):
        lv = set()
        for j in range(n + 1):
            u = j
            for _ in range(n - j):
                u = sing(u)
            num = 0
            for _ in range(n):
                num = sing(num)
            assert u == num == n
            lv.add(pair(u))
        x = 0                                      # iota(lambda_0, x) 在 w(0)
        for _ in range(n):
            x = sing(x)
        assert x == n
        lv.add(pair(x))
        ok &= lv == {n + 2} and setof(setof(pair(n + 2))) == n + 6
    print('   encoding of section 9.1: code layer w(n+2), top layer w(n+6), n=1..39:', ok)
    return ok


# ---------------------------------------------------------------- B
# 层 (i,j) 表示 omega*i+j，i 为 0、1 或 2；lambda = omega*3 在它们之上。
def layer(x):
    return (0, 0) if x[0] == 'n' else x[1]


def succ(p):
    return (p[0], p[1] + 1)


def mk(p, s):
    s = frozenset(s)
    assert all(succ(layer(y)) == p for y in s), 'ill-typed set'
    return ('s', p, s)


def lab(x, i):                                    # 标签：极限 omega*i 处
    assert layer(x) < (i, 0)
    return ('i', (i, 0), x)


def code(p):                                      # 记号的自然数编码
    s = p[0] + p[1]
    return ('n', s * (s + 1) // 2 + p[1])


def lift(x, m):
    p = layer(x)
    assert p <= m
    if p[0] < m[0]:                               # (p, m] 中最大的极限：omega*m[0]
        x = lab(x, m[0])
        p = (m[0], 0)
    for _ in range(m[1] - p[1]):
        x = mk(succ(layer(x)), [x])
    assert layer(x) == m
    return x


def unlift(y, p):
    """已知原层 p，从 lift(x, m) 求 x。"""
    while layer(y) != p:
        if y[0] == 'i':
            y = y[2]
        else:
            (y,) = y[2]
    return y


def kpair(a, b):
    p = succ(layer(a))
    return mk(succ(p), [mk(p, [a]), mk(p, [a, b])])


def unkpair(c):
    ss = sorted(c[2], key=lambda s: len(s[2]))
    (a,) = ss[0][2]
    if len(ss) == 1:
        return a, a
    (b,) = ss[1][2] - {a}
    return a, b


def J0(x, y, wrong=False):
    m = max(layer(x), layer(y))
    p, q = (code((0, 0)),) * 2 if wrong else (code(layer(x)), code(layer(y)))
    r = kpair(kpair(lift(p, m), lift(q, m)), kpair(lift(x, m), lift(y, m)))
    assert layer(r) == (m[0], m[1] + 4)
    return r


def dec_code(n):
    s = 0
    while (s + 1) * (s + 2) // 2 <= n:
        s += 1
    j = n - s * (s + 1) // 2
    return (s - j, j)


def unJ0(r):
    a, b = unkpair(r)
    pc, qc = unkpair(a)
    p, q = (dec_code(unlift(c, (0, 0))[1]) for c in (pc, qc))
    xl, yl = unkpair(b)
    return unlift(xl, p), unlift(yl, q)


def pool(rng):
    L = {(0, 0): [('n', i) for i in range(6)]}
    for p in [(0, 1), (0, 2), (0, 3)]:
        prev = L[(0, p[1] - 1)]
        s = {mk(p, [])}
        while len(s) < 12:
            s.add(mk(p, rng.sample(prev, rng.randint(0, 3))))
        L[p] = sorted(s, key=repr)
    L[(1, 0)] = [lab(x, 1) for p in [(0, 0), (0, 1), (0, 2), (0, 3)] for x in L[p][:7]]
    L[(2, 0)] = [lab(x, 2) for p in [(0, 0), (0, 2), (1, 0)] for x in L[p][:4]]
    for p in [(1, 1), (1, 2), (2, 1)]:
        if p == (2, 1):                           # 层 (2,0) 补上 (1,1)、(1,2) 的对象的标签
            L[(2, 0)] += [lab(x, 2) for r in [(1, 1), (1, 2)] for x in L[r][:4]]
        prev = L[(p[0], p[1] - 1)]
        s = {mk(p, [])}
        while len(s) < 12:
            s.add(mk(p, rng.sample(prev, rng.randint(0, 3))))
        L[p] = sorted(s, key=repr)
    return L


def J(a, b):
    return (a + b) * (a + b) + a


def part_B(wrong=False):
    rng = random.Random(8)
    L = pool(rng)
    objs = [x for p in sorted(L) for x in L[p]]
    ok = True
    for p in L:                                   # 升层在每层上单射
        for m in [(0, 5), (1, 0), (1, 2), (1, 4), (2, 0), (2, 3)]:
            if p <= m:
                im = {lift(x, m) for x in L[p]}
                ok &= len(im) == len(L[p]) and all(unlift(lift(x, m), p) == x for x in L[p])
    seen, clash = {}, 0
    for x in objs:
        for y in objs:
            r = J0(x, y, wrong)
            clash += r in seen
            if not wrong:
                ok &= unJ0(r) == (x, y)
            seen[r] = (x, y)
    ok &= clash == 0
    print(f'B. lift and J_0: {len(objs)} objects in layers up to omega*2+1, {len(objs) ** 2} pairs, '
          f'{clash} collisions, injective and decodable: {ok}')
    # J_1：层 t_1 的集合配对（用 lambda 的标签，标签外壳省略，只看集合）
    nu0, nu1 = ('n', 0), ('n', 1)
    small = objs[:7]
    subs = [frozenset(c) for r in range(3) for c in itertools.combinations(small, r)]
    J1 = lambda X, Y: frozenset([J0(nu0, x) for x in X] + [J0(nu1, y) for y in Y])
    im = {J1(X, Y) for X in subs for Y in subs}
    ok1 = len(im) == len(subs) ** 2
    # 数的配对与点的有限序列
    vals = {J(a, b) for a in range(500) for b in range(500)}
    ok2 = len(vals) == 250000 and all(a <= J(a, b) and b <= J(a, b) and (a == 0 or b < J(a, b))
                                      for a in range(120) for b in range(120))

    def seq(u):
        r = J(0, 0)
        for v in u:
            r = J(1, J(r, v))
        return r
    ss = [u for n in range(5) for u in itertools.product(range(5), repeat=n)]
    ok3 = len({seq(u) for u in ss}) == len(ss)
    print(f'   J_1 on {len(subs)}^2 pairs of sets: {ok1}; J on 500x500 and bounds: {ok2}; '
          f'sequence code on {len(ss)} sequences: {ok3}')
    return ok and ok1 and ok2 and ok3


# ---------------------------------------------------------------- C
def pattern(ks, R):
    ks = (0,) + tuple(ks)
    n = len(ks)
    return frozenset((i, j, ks[j] - ks[i]) for i in range(n) for j in range(n)
                     if abs(ks[j] - ks[i]) <= R)


def clusters(ks, R):
    ks = (0,) + tuple(ks)
    comp = list(range(len(ks)))
    ch = True
    while ch:
        ch = False
        for i in range(len(ks)):
            for j in range(len(ks)):
                if abs(ks[i] - ks[j]) <= R and comp[i] != comp[j]:
                    m = min(comp[i], comp[j])
                    comp[i] = comp[j] = m
                    ch = True
    return tuple(comp)


def patterns_ok(R, Rp, q, top):
    near, far = {}, {}
    det = link = lone = True
    for ks in itertools.product(range(1, top), repeat=q):
        P, Cp = pattern(ks, Rp), clusters(ks, Rp)
        all_k = (0,) + ks
        for k in range(1, top + Rp + 2):
            Q = pattern(ks + (k,), R)
            hits = [i for i in range(q + 1) if abs(k - all_k[i]) <= R]
            if hits:
                i = hits[0]
                key = (P, i, k - all_k[i])
                det &= near.setdefault(key, Q) == Q
                link &= all(Cp[j] == Cp[i] for j in hits)
            else:
                det &= far.setdefault(P, Q) == Q
                c = clusters(ks + (k,), R)
                lone &= all(c[j] != c[q + 1] for j in range(q + 1))
    return det, link, lone


def part_C():
    ok = True
    B = 15
    for K1, P, tail in [(100, 90, 200), (137, 64, 333), (60, 201, 77)]:
        K2 = K1 + P
        h = lambda k: k if k < K2 else K1 + (k - K1) % P
        for k in range(0, K2 + 6 * P):
            seam = k + 1 >= K2 and (k + 1 - K1) % P == 0
            ok &= h(k) < K2 and (h(k + 1) == (K1 if seam else h(k) + 1))
        for a in range(1, 6):
            s = K1 + a * P
            for m in range(-B, B + 1):
                ok &= h(s + m) == (K1 + m if m >= 0 else K2 + m)
    print('C. folding function near seams:', ok)
    for R, q, top in [(1, 2, 14), (2, 2, 22), (1, 3, 11), (2, 3, 13)]:
        r = patterns_ok(R, 2 * R, q, top)
        bad = patterns_ok(R, R, q, top)
        print(f'   R={R} q={q}: with 2R (determined, linked, isolated) = {r}; control with R = {bad}')
        ok &= all(r) and not all(bad)
    return ok


# ---------------------------------------------------------------- D
def part_D():
    # 对象 = (标签元组, 底)；底 = (层, 编号)；层 (i, j) 代表 omega*i + j。
    base = [((0, 0), n) for n in range(4)]
    base += [((0, 1), 'a'), ((0, 1), 'b'), ((0, 2), 'c'), ((1, 1), 'd'), ((1, 1), 'e'), ((2, 3), 'f')]
    lims = {(1, 0): 7, (2, 0): 4, (3, 0): 9}       # 极限层 -> 记号的自然数编码，次序故意打乱
    objs = [((), b) for b in base]
    lay = lambda x: x[0][0] if x[0] else x[1][0]
    iota = lambda l, x: ((l,) + x[0], x[1])
    done = 0
    while done < len(objs):
        x = objs[done]
        done += 1
        objs += [iota(l, x) for l in lims if lay(x) < l]
    assert len(set(objs)) == len(objs)
    rank = {b: i for i, b in enumerate(base)}
    codes = lambda x: tuple(lims[l] for l in x[0])
    isnat = lambda x: x[0] == () and x[1][0] == (0, 0)

    def check(key):
        ks = [key(x) for x in objs]
        g1 = len(set(ks)) == len(ks)
        g3 = all((key(iota(l, x)) < key(iota(l, y))) == (key(x) < key(y))
                 for l in lims for x in objs for y in objs if lay(x) < l and lay(y) < l)
        first = sorted(objs, key=key)[:4]
        return g1, g3, first == [((), b) for b in base[:4]] and all(map(isnat, first))

    good = check(lambda x: (len(x[0]), rank[x[1]], codes(x)))
    peel = check(lambda x: (tuple(x[0]) + (x[1][0],), rank[x[1]]))
    old = check(lambda x: (rank[x[1]], len(x[0]), codes(x)))
    forced = check(lambda x: (not isnat(x), rank[x[1]], len(x[0]), codes(x)))
    print(f'D. well-orders compatible with labels, {len(objs)} objects, (G1, G3, G4):')
    print(f'   section 1.3 order {good}; order of Prop 1.1 {peel}')
    print(f'   controls: base first {old}; base first, numbers moved to the front {forced}')
    return all(good) and all(peel) and old == (True, True, False) and forced == (True, False, True)


def main():
    wrong = sys.argv[1:] == ['wrong']
    if sys.argv[1:] and not wrong:
        sys.exit('usage: misc_check.py [wrong]')
    r = [part_A(), part_B(wrong), part_C(), part_D()]
    print('RESULT: as stated' if all(r) else 'RESULT: FAILED')
    return 0 if all(r) else 1


if __name__ == '__main__':
    sys.exit(main())
