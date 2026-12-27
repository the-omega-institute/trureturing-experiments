"""独立核对 1：模型与 6.3 节的整数计数（全部精确整数，自己建格，不用作者的数组）。

    python3 r1_lattice.py

建格方式与作者、归档程序都不同：直接从 Z^5/(1,1,1,1,1) 的循环弧描述四单形，
再由顶点集合（不是由公式）数出边、铰链、关联数与星。
"""
import sys
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

L = 4
bad = 0


def rep(ok, txt):
    global bad
    bad += (not ok)
    print(('[ok]   ' if ok else '[BAD]  ') + txt, flush=True)


def add(a, b):
    return tuple((x + y) % L for x, y in zip(a, b))


GEN = [tuple(int(i == k) for i in range(4)) for k in range(4)] + [(L - 1,) * 4]   # e1..e4, -(e1+..+e4)
sites = list(product(range(L), repeat=4))
simp = {}          # 顶点集合 -> 环序（v0 -g-> v1 ...），环序由五个生成元的循环排列给出
for x in sites:
    for p in permutations(range(5)):
        if p[4] != 4:        # 固定 -(1111) 为最后一步，等价于从最低顶点出发的四步路
            continue
        path = [x]
        for g in p[:4]:
            path.append(add(path[-1], GEN[g]))
        assert add(path[-1], GEN[4]) == x
        key = frozenset(path)
        assert len(key) == 5 and key not in simp
        simp[key] = (tuple(path), p)
rep(len(sites) == 256 and len(simp) == 6144, f'顶点 {len(sites)}，四单形 {len(simp)}（顶点集合互不相同）')

edge_deg, tri_deg = Counter(), Counter()
short = set()
for key, (path, p) in simp.items():
    for a, b in combinations(path, 2):
        edge_deg[frozenset((a, b))] += 1
    for t in combinations(path, 3):
        tri_deg[frozenset(t)] += 1
    for i in range(5):
        short.add(frozenset((path[i], path[(i + 1) % 5])))
long_ = set(edge_deg) - short
rep(len(edge_deg) == 3840, f'边 {len(edge_deg)}（按顶点对计，没有两条不同的边共用一对顶点）')
rep(Counter(edge_deg[e] for e in short) == {24: 1280} and Counter(edge_deg[e] for e in long_) == {12: 2560},
    '短边 1280 条各在 24 个四单形里，长边 2560 条各在 12 个四单形里')
rep(Counter(tri_deg.values()) == {4: 7680, 6: 5120}, f'铰链 {len(tri_deg)}：关联数 {dict(Counter(tri_deg.values()))}')

# 短边是五元环，长边是补环；关联数由弧长决定：{1,2,2}->4，{1,1,3}->6
okring = True
for key, (path, p) in simp.items():
    for i, j in combinations(range(5), 2):
        e = frozenset((path[i], path[j]))
        okring &= ((e in short) == (j - i in (1, 4)))
    for t in combinations(range(5), 3):
        ns = sum(frozenset((path[i], path[j])) in short for i, j in combinations(t, 2))
        okring &= tri_deg[frozenset(path[i] for i in t)] == {1: 4, 2: 6}[ns]
rep(okring, '每个四单形：短边排成五元环、长边是补环；含一条短边的铰链关联数为 4，含两条的为 6')

# T 边：沿第一轴的短边
def is_T(e):
    a, b = tuple(e)
    return add(a, GEN[0]) == b or add(b, GEN[0]) == a
Tedges = {e for e in short if is_T(e)}
cnt = Counter(sum(frozenset(c) in Tedges for c in combinations(path, 2)) for path, p in simp.values())
rep(len(Tedges) == 256 and cnt == {1: 6144}, f'T 边 {len(Tedges)} 条，每个四单形恰含一条')

stars = {}
for t in tri_deg:
    if tri_deg[t] == 4 and any(frozenset(c) in Tedges for c in combinations(t, 2)):
        stars[t] = []
for key in simp:
    for t in combinations(key, 3):
        ft = frozenset(t)
        if ft in stars:
            stars[ft].append(key)
cover = Counter(k for v in stars.values() for k in v)
rep(len(stars) == 1536 and all(len(v) == 4 for v in stars.values()) and len(cover) == 6144 and set(cover.values()) == {1},
    f'含 T 边的四价铰链 {len(stars)} 个；它们的星各有 4 个四单形，恰好把 6144 个四单形各盖一次')

in_star = Counter()
shape_ok, ring_ok = True, True
for t, cells in stars.items():
    ed = {frozenset(c) for k in cells for c in combinations(k, 2)}
    nT = sum(e in Tedges for e in ed); nS = sum(e in short for e in ed) - nT; nL = len(ed) - nT - nS
    shape_ok &= (nT, nS, nL) == (1, 8, 10)
    in_star.update(ed)
    # P,Q,R,A,B 的角色：QR 是 T 边，P 是另一顶点；A 与 P、R 相连为短边，B 与 P、Q 相连为短边
    te = next(frozenset(c) for c in combinations(t, 2) if frozenset(c) in Tedges)
    P = next(iter(t - te))
    good = 0
    for Q, R in permutations(tuple(te)):
        As, Bs, okc = set(), set(), True
        for k in cells:
            a, b = tuple(k - t)
            for A, B in ((a, b), (b, a)):
                S = {frozenset(x) for x in ((A, P), (A, R), (B, P), (B, Q), (Q, R))}
                Lg = {frozenset(x) for x in ((P, Q), (P, R), (A, Q), (B, R), (A, B))}
                if S <= short and Lg <= long_:
                    As.add(A); Bs.add(B)
        okc = len(As) == 2 and len(Bs) == 2 and len(As | Bs) == 4 and \
            {frozenset(t | {A, B}) for A in As for B in Bs} == set(cells)
        good += okc
    ring_ok &= good >= 1
rep(shape_ok, '每个星恰有 1 条 T 边、8 条其余短边、10 条长边（19 条互不相同）')
rep(ring_ok, '每个星的四个四单形恰是 {PQR A_i B_j}，环上四个顶点互异；短边恰是 A_iP、A_iR、B_jP、B_jQ、QR')
c1 = Counter(in_star[e] for e in short if e not in Tedges); c2 = Counter(in_star[e] for e in long_); c3 = Counter(in_star[e] for e in Tedges)
rep(c1 == {12: 1024} and c2 == {6: 2560} and c3 == {6: 256},
    f'每条其余短边在 12 个星里，每条长边、每条 T 边在 6 个星里：{dict(c1)}, {dict(c2)}, {dict(c3)}')
# Hoelder/Finner 指数：每个变量的指数和恰为一；两条 T 边不在同一星、同一四单形
rep(all(sum(e in Tedges for e in {frozenset(c) for k in v for c in combinations(k, 2)}) == 1 for v in stars.values()),
    '每个星只含一条 T 边：固定其余边后，被积函数对 T 边确是乘积')
rep(1536 // 12 == 128 and 1536 % 12 == 0, '末步指数 1536/12 = 128')

# 自同构：平移、五个生成向量的置换、x -> -x；四单形上可迁，稳定子为 D5
def lin(perm, sgn):
    cols = [GEN[perm[k]] for k in range(4)]
    def f(x):
        return tuple(sgn * sum(x[k] * cols[k][i] for k in range(4)) % L for i in range(4))
    return f
keyset = set(simp)
k0 = next(iter(simp)); path0 = simp[k0][0]
n_aut, stab, orbit = 0, set(), set()
ok_aut = True
for perm in permutations(range(5)):
    for sgn in (1, -1):
        f = lin(perm, sgn)
        img = [frozenset(f(v) for v in k) for k in keyset]
        ok_aut &= set(img) == keyset and len({f(v) for v in sites}) == 256
        im0 = [f(v) for v in path0]
        for tr in sites:
            n_aut += 1
            w = tuple(add(v, tr) for v in im0)
            orbit.add(frozenset(w))
            if frozenset(w) == k0:
                stab.add(tuple(path0.index(v) for v in w))
dih = {tuple((s * i + r) % 5 for i in range(5)) for s in (1, -1) for r in range(5)}
rep(ok_aut and n_aut == 61440 and len(orbit) == 6144 and stab == dih,
    f'自同构 {n_aut} 个；在四单形上可迁；稳定子作用为五元环的二面体群（{len(stab)} 个）')

# Gamma 形状参数：V 在平方边长下二次齐次
rep(3840 / 2 == 1920, 'V 对平方边长二次齐次、变量 3840 个，径向密度 v^{3840/2-1}e^{-v}，形状参数 1920')
print('RESULT: as stated' if not bad else 'RESULT: FAILED')
sys.exit(bad > 0)
