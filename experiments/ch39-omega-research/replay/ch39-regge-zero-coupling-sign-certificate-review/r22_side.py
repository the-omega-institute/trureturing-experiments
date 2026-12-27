"""独立核对 22：说明里不进入定理 A 的旁支（第 2 节引理 3、第 3 节、第 4 节、6.2 的计数表、7.1 的引理 8）。
    python3 r22_side.py
"""
import itertools, random, sys, time
from collections import defaultdict
import mpmath as mp
import sympy as sp
bad = 0
def rep(ok, t):
    global bad; bad += (not ok); print(('[ok]   ' if ok else '[BAD]  ') + t, flush=True)
# ---- 引理 3：展开 (u-X)(X+c)^2，EX=0
u, c, s2, m3, mu = sp.symbols('u c s2 m3 mu', real=True)
E = lambda p: sum(co * {0: 1, 1: 0, 2: s2, 3: m3}[k[0]] for k, co in sp.Poly(p, sp.Symbol('X')).terms())
X = sp.Symbol('X'); lhs = sp.expand(E(sp.expand((u - X) * (X + c) ** 2)))
rep(sp.simplify(lhs - ((u - 2 * c) * s2 + u * c ** 2 - m3)) == 0 and sp.simplify(((u - 2 * c) * s2 + u * c ** 2).subs(c, s2 / u) - (u * s2 - s2 ** 2 / u)) == 0, '引理 3 的展开与 c=s^2/u 的取法')
# ---- 命题 4：det G 沿一条平方边
q = {p: sp.Symbol('q%d%d' % p, positive=True) for p in itertools.combinations(range(5), 2)}; g = lambda i, j: 0 if i == j else q[min(i, j), max(i, j)]
G = sp.Matrix(4, 4, lambda a, b: sp.Rational(1, 2) * (g(0, a + 1) + g(0, b + 1) - g(a + 1, b + 1))); D = sp.expand(G.det()); t = q[3, 4]          # 对面三角形 012
A2x4 = sp.expand(g(0, 1) * g(0, 2) - (g(0, 1) + g(0, 2) - g(1, 2)) ** 2 / 4)                                                                            # 4A^2
D1, D2 = sp.diff(D, t), sp.diff(D, t, 2); rep(sp.expand(D2 + A2x4 / 2) == 0, "命题 4：det G 对 t 的二阶导是 -2A^2（所以 det G=K-4A^2(c-t/2)^2）")
d, d1, a2 = sp.symbols('d d1 a2', positive=True); K = d + d1 ** 2 / (4 * a2); rep(sp.simplify((-2 * a2) / (2 * sp.sqrt(d)) - d1 ** 2 / (4 * d ** sp.Rational(3, 2)) + a2 * K / d ** sp.Rational(3, 2)) == 0, '命题 4：(sqrt det G)_tt = -A^2 K/(det G)^{3/2}')
# ---- 第 3 节：等边处的坐标族
x, p = sp.symbols('x p', positive=True); V = sp.sqrt(8 * x - 3 * x ** 2) / 4; N2 = sp.simplify(sp.diff(V, x, 2).subs(x, 1) * p ** 2 + sp.diff(V, x).subs(x, 1) * p * (p - 1) + p - 1)
rep(sp.simplify(N2 - (-sp.Rational(11, 100) * sp.sqrt(5) * p ** 2 + (1 - sp.sqrt(5) / 20) * p - 1)) == 0 and sp.simplify(sp.discriminant(N2, p) - (sp.Rational(81, 80) - 27 * sp.sqrt(5) / 50)) == 0 and float(sp.discriminant(N2, p)) < 0, '第 3 节：q=y^p 坐标族的二阶导与判别式')
rep(abs(float((sp.diff(V, x, 2) + sp.diff(V, x)).subs(x, 1)) + .2460) < 5e-5, '第 3 节：对数坐标下短边对角元 -0.2460（长边在一半个单形里，-0.1230）')
# ---- 6.2 的块计数
def lattice(L):
    add = lambda v, m: tuple((v[k] + (m >> k & 1)) % L for k in range(4)); S = []
    for v in itertools.product(range(L), repeat=4):
        for pm in itertools.permutations(range(4)):
            vs, cs = [v], [0]
            for a in pm: vs.append(add(vs[-1], 1 << a)); cs.append(cs[-1] | 1 << a)
            S.append((vs, cs))
    return S
S = lattice(4); edges = []; tri = defaultdict(list); tet = defaultdict(list); star = defaultdict(list)
for n, (vs, cs) in enumerate(S):
    e = {(i, j): (vs[i], cs[j] ^ cs[i]) for i in range(5) for j in range(i + 1, 5)}; edges.append(frozenset(e.values()))
    for h in itertools.combinations(range(5), 3): tri[frozenset(e[p] for p in itertools.combinations(h, 2))].append(n)
    for h in itertools.combinations(range(5), 4): tet[frozenset(e[p] for p in itertools.combinations(h, 2))].append(n)
    for z in e.values(): star[z].append(n)
short = lambda z: bin(z[1]).count('1') in (1, 4)
def fam(B):
    ce, cs = defaultdict(int), defaultdict(int)
    for b in B:
        for z in set().union(*(edges[n] for n in b)): ce[z] += 1
        for n in b: cs[n] += 1
    a = {v for z, v in ce.items() if short(z)}; l = {v for z, v in ce.items() if not short(z)}; m = set(cs.values()); return (len(B), *(next(iter(w)) if len(w) == 1 else w for w in (a, l, m)))
got = [fam([[n] for n in range(6144)]), fam(list(tet.values())), fam([b for b in tri.values() if len(b) == 4]), fam([b for b in tri.values() if len(b) == 6]), fam([b for z, b in star.items() if not short(z)])]
rep(got == [(6144, 24, 12, 1), (15360, 84, 42, 5), (7680, 54, 30, 5), (5120, 56, 26, 5), (2560, 32, 19, 5)], f'6.2 的块数与 c_S/c_L/m：{got}')
# ---- 引理 8：顶点直线运动
mp.mp.dps = 40; rng = random.Random(8); worst = 0
def angF(P, dl):
    F = 0; th = {}
    for h in itertools.combinations(range(5), 3):
        y, z = [i for i in range(5) if i not in h]; o = P[h[0]]; e1 = P[h[1]] - o; e1 = e1 / mp.norm(e1); w = P[h[2]] - o; w = w - (w.T * e1)[0] * e1; e2 = w / mp.norm(w); pr = lambda v: v - (v.T * e1)[0] * e1 - (v.T * e2)[0] * e2
        Y, Z = pr(P[y] - o), pr(P[z] - o); th[h] = mp.acos((Y.T * Z)[0] / mp.norm(Y) / mp.norm(Z)); F += mp.norm(P[h[1]] - o) * mp.norm(w) / 2 * (dl[h] - th[h])
    return F, th
for _ in range(12):
    P = [mp.matrix([mp.mpf(rng.gauss(0, 1)) for _ in range(4)]) for _ in range(5)]; U = mp.matrix([mp.mpf(rng.gauss(0, 1)) for _ in range(4)]); dl = {h: 2 * mp.pi / rng.choice((4, 6)) for h in itertools.combinations(range(5), 3)}; e = mp.mpf(10) ** -10; f = [angF([P[0] + k * e * U] + P[1:], dl) for k in (-1, 0, 1)]
    num = (f[0][0] - 2 * f[1][0] + f[2][0]) / e ** 2; th = f[1][1]; s = lb = 0
    for h in th:
        if 0 not in h: continue
        i, j = h[1], h[2]; y, z = [k for k in range(1, 5) if k not in h]; o = P[i]; b1 = P[j] - o; l = mp.norm(b1); b1 = b1 / l; w = P[0] - o; w = w - (w.T * b1)[0] * b1; H = mp.norm(w); b2 = w / H; pr = lambda v: v - (v.T * b1)[0] * b1 - (v.T * b2)[0] * b2
        Y, Z = pr(P[y] - o), pr(P[z] - o); Y, Z = Y / mp.norm(Y), Z / mp.norm(Z); bi = Y + Z; bi = bi / mp.norm(bi); uN = pr(U); r = mp.norm(uN); cb = (uN.T * bi)[0] / r; s += l * r ** 2 / (2 * H) * (dl[h] - th[h] + mp.sin(th[h]) * (2 * cb ** 2 - 1)); lb -= l * r ** 2 / (2 * H) * (mp.pi - dl[h])
    worst = max(worst, abs(num - s) / (1 + abs(s))); bad += s < lb
rep(worst < mp.mpf(10) ** -15, f'引理 8：12 个随机四单形，二阶导公式对四十位差分的相对误差 <= {float(worst):.1e}，下界成立')
# ---- 第 4 节：收缩退化度给的树宽下界（任何收缩次序都给合法下界）
def lower(L, tm, seed=0):
    rr = random.Random(seed); tie = defaultdict(rr.random) if seed else defaultdict(int); t0 = time.time(); S = lattice(L); adj = defaultdict(set)
    for vs, cs in S:
        e = {(vs[i], cs[j] ^ cs[i]) for i in range(5) for j in range(i + 1, 5)}
        for z in e: adj[z] |= e
    for z in adj: adj[z].discard(z)
    n = len(adj); best = 0; ids = {z: i for i, z in enumerate(sorted(adj))}; adj = {ids[z]: {ids[w] for w in W} for z, W in adj.items()}
    while len(adj) > best + 1:
        v = min(adj, key=lambda z: (len(adj[z]), tie[z], z)); best = max(best, len(adj[v]))
        if not adj[v]: del adj[v]; continue
        w = min(adj[v], key=lambda z: (len(adj[v] & adj[z]), len(adj[z]), tie[z], z)); N = adj.pop(v)
        for z in N: adj[z].discard(v)
        for z in N:
            if z != w: adj[w].add(z); adj[z].add(w)
        if time.time() - t0 > tm: break
    return n, best
for L, cl in ((2, 57), (3, 105), (4, 175)):
    n, b = lower(L, 200); r = 0
    while b < cl and r < 40: r += 1; b = max(b, lower(L, 200, r)[1])                        # 平局随机打破，多试几个次序
    print(f'  周期 {L}：{n} 条边，我的收缩次序给树宽 >= {b}（说明写 {cl}；随机重试 {r} 次）', flush=True); rep(b >= cl, f'第 4 节：周期 {L} 的树宽至少 {cl}')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad > 0)
