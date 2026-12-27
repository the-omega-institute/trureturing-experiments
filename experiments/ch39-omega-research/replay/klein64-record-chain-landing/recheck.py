#!/usr/bin/env python3
"""recheck.py -- 核对说明 klein64-record-chain-landing.md（只用标准库）。

阶段
  A  精确：证明里用到的多项式恒等式，m = 2..6（Fraction 系数的稀疏多项式，两边逐项相等）
  B  精确：证明里每条代数不等式，在有理点上抽样（Fraction）
  C  浮点：引理 2、3、5，(E)，(11)，分解 (2)(3)，导数公式 (7)；每个概率带上下界
  D  浮点：定理与推论本身，m = 2..6；两个槽时与书页的封闭式比；与书页的蒙特卡罗频率比
  E  浮点：一条没有证明的加强（只报数值，不影响末行，除非出现反例）
A、B 核对证明；C、D 是独立的旁证，证明不依赖它们。
末行输出 RESULT: as stated 或 RESULT: FAILED。
用法：python3 recheck.py [A B C D E]
"""
import sys, time, math, random
from fractions import Fraction as Fr

FAILS = []
def check(name, ok, info=''):
    print('  [%s] %s%s' % ('ok' if ok else 'FAILED', name, ('  ' + info) if info else ''), flush=True)
    if not ok: FAILS.append(name)

# ================================================================ 稀疏多项式
class Poly:
    """键：((变量名, 次数), ...) 按变量名排序；值：Fraction。"""
    __slots__ = ('d',)
    def __init__(self, d=None): self.d = d or {}
    @staticmethod
    def of(o): return o if isinstance(o, Poly) else Poly({(): Fr(o)} if o else {})
    @staticmethod
    def var(n): return Poly({((n, 1),): Fr(1)})
    def __add__(self, o):
        r = dict(self.d)
        for k, c in Poly.of(o).d.items():
            n = r.get(k, 0) + c
            if n: r[k] = n
            else: r.pop(k, None)
        return Poly(r)
    __radd__ = __add__
    def __neg__(self): return Poly({k: -c for k, c in self.d.items()})
    def __sub__(self, o): return self + (-Poly.of(o))
    def __rsub__(self, o): return Poly.of(o) - self
    def __mul__(self, o):
        r = {}; od = Poly.of(o).d
        for k1, c1 in self.d.items():
            for k2, c2 in od.items():
                e = dict(k1)
                for n, p in k2: e[n] = e.get(n, 0) + p
                k = tuple(sorted(e.items())); r[k] = r.get(k, 0) + c1 * c2
        return Poly({k: c for k, c in r.items() if c})
    __rmul__ = __mul__
    def __eq__(self, o): return not (self - Poly.of(o)).d
    __hash__ = None
    def euler(self, n):
        """n 的欧拉算子 n d/dn"""
        r = {k: c * dict(k).get(n, 0) for k, c in self.d.items()}
        return Poly({k: c for k, c in r.items() if c})
    def nonneg(self): return all(c > 0 for c in self.d.values())

def stage_A():
    print('阶段 A：多项式恒等式（精确，齐次形式，不设 U=1）')
    q = Poly.var('q'); e = 1 - q
    for m in range(2, 7):
        u = [Poly.var('u%d' % (i + 1)) for i in range(m)]; U = sum(u, Poly()); Q = [q * U + e * x for x in u]
        R = [x * y for x, y in zip(u, Q)]; D = sum(R, Poly()); De = u[0] - u[1]; Si = u[0] + u[1]; T = q * U + e * Si
        dd = lambda p: p.euler('u1') - p.euler('u2')
        Rg = [u[0] * (Q[0] + u[0] - q * u[1]), u[1] * (q * u[0] - u[1] - Q[1])] + [u[j] * q * De for j in range(2, m)]
        ok = [('D = qU^2 + eps sum u^2', D == q * U * U + e * sum((x * x for x in u), Poly())),
              ('(5) g_j', all(dd(R[j]) == Rg[j] for j in range(m))),
              ('Q_1 = u_1+q u_2+..., Q_2 同', Q[0] - u[0] - q * u[1] == q * (U - Si) and Q[1] - u[1] - q * u[0] == q * (U - Si)),
              ('(8) R1g1+R2g2', Rg[0] + Rg[1] == De * (T + Si)),
              ('(8) sum R g = 2 Delta T', sum(Rg, Poly()) == 2 * De * T and dd(D) == 2 * De * T),
              ('u1Q1-u2Q2 = Delta T', R[0] - R[1] == De * T),
              ('Sigma T-(R1+R2) = 2 eps u1u2', Si * T - (R[0] + R[1]) == 2 * e * u[0] * u[1]),
              ('读后总和 = Q_j/q', all(q * U + e * u[j] == Q[j] for j in range(m)))]
        v = [u[0]] + [q * x for x in u[1:]]; V = sum(v, Poly()); Qv = q * V + e * v[0]; Dv = sum((x * (q * V + e * x) for x in v), Poly())   # v = q u^(1)
        ok.append(('(12)', D * Qv * U - Dv * U * U == e * u[0] * ((1 + q) * D * U - 2 * q * q * U * U * U - e * (1 + 2 * q) * u[0] * U * U)))
        if m == 3: ok.append(('三个槽 T Q_3 = qU^2 + eps^2 u_3 Sigma', T * Q[2] == q * U * U + e * e * u[2] * Si))
        ok.append(('U^2-D = eps*(非负系数)', (U * U - D) == e * (U * U - sum((x * x for x in u), Poly())) and (U * U - sum((x * x for x in u), Poly())).nonneg()))
        bad = [n for n, t in ok if not t]
        check('m=%d：%d 条恒等式' % (m, len(ok)), not bad, '；'.join(bad))

# ================================================================ 有理点抽样
def rnd_state(rng, m, spread):
    u = [Fr(rng.randint(1, 1000)) * Fr(1, 10 ** rng.randint(0, spread)) for _ in range(m)]
    return u
def rnd_q(rng):
    t = rng.random()
    if t < .3: return Fr(rng.randint(1, 999), 1000)
    return Fr(rng.randint(1, 499), 1000) / rng.choice((1, 1, 3, 30, 1000))

def stage_B(N=60000):
    print('阶段 B：证明里的代数不等式，有理点抽样（精确）')
    rng = random.Random(20261227); t0 = time.time()
    # 引理 2 的速率比较 (1)
    bad = eq = 0
    for it in range(N):
        m = rng.choice((2, 3, 4, 6)); q = rnd_q(rng); y = rnd_state(rng, m, 4)
        lam = 1 / q * (1 if rng.random() < .5 else 1 + Fr(rng.randint(0, 300), 100))
        x = [lam * y[0]] + [t * (1 if rng.random() < .5 else Fr(rng.randint(1, 100), 100)) for t in y[1:]]
        X, Y = sum(x), sum(y); e = 1 - q; Qx = [q * X + e * t for t in x]; Qy = [q * Y + e * t for t in y]
        for j in range(1, m):
            a, b = x[j] * Qx[j] / (lam * Qx[0]), y[j] * Qy[j] / Qy[0]
            bad += a > b; eq += a == b
        bad += not all(q < Qx[i] / Qx[j] < 1 / q for i in range(m) for j in range(m))
    check('(1) 与 q < Q_i/Q_j < 1/q：%d 组' % N, bad == 0, '违反 %d' % bad)
    # 引理 1(a)
    bad = 0
    for it in range(N // 10):
        m = rng.choice((2, 3, 4, 6)); q = rnd_q(rng); u = rnd_state(rng, m, 3); l = u.index(max(u))
        for n in range(5):
            U = sum(u); R = [t * (q * U + (1 - q) * t) for t in u]; bad += (sum(R) - R[l]) / R[l] > (m - 1) * q ** n; u[l] /= q
    check('引理 1(a)：(1-P)/P <= (m-1)q^n', bad == 0, '违反 %d' % bad)
    # 引理 4、5 的代数
    cnt = {'A': 0, 'B': 0, '0': 0}; bad = {}; tight = None
    def need(name, ok): bad.setdefault(name, 0); bad[name] += (not ok)
    for it in range(N):
        m = rng.choice((2, 3, 3, 4, 5, 6, 9, 15)); q = rnd_q(rng); e = 1 - q; u = rnd_state(rng, m, 5)
        if m > 3 and rng.random() < .7: u[2] = Fr(rng.randint(1, 1000) * rng.choice((1, 10, 1000)))
        if m > 4 and rng.random() < .3: u[3] = u[2] * Fr(rng.randint(1, 20), 20)
        if u[0] < u[1]: u[0], u[1] = u[1], u[0]
        if m > 2 and rng.random() < .15: u[1] = Fr(0); cnt['0'] += 1            # 7.2 节用到 u_2 = 0
        U = sum(u); u = [t / U for t in u]; Q = [q + e * t for t in u]; R = [a * b for a, b in zip(u, Q)]; D = sum(R); P = [r / D for r in R]
        De, Si = u[0] - u[1], u[0] + u[1]; T = q + e * Si
        g = [1 + (u[0] - q * u[1]) / Q[0], -1 + (q * u[0] - u[1]) / Q[1]] + [q * De / Q[j] for j in range(2, m)]; gb = sum(a * b for a, b in zip(P, g))
        need('|g| 的界', 0 <= g[0] <= 2 and -2 <= g[1] <= 0 and all(abs(t) <= 1 for t in g[2:]))
        need('sum P|g-gbar| <= 8L', sum(a * abs(b - gb) for a, b in zip(P, g)) <= 8 * (1 - max(P)))
        need('gbar = 2 Delta T/D >= 0 >= g_2', gb == 2 * De * T / D and g[1] <= 0 <= gb)
        need('(9)', all(P[j] * (gb - g[j]) == De / D * u[j] * (2 * T * Q[j] / D - q) for j in range(2, m)))
        weak = [j for j in range(2, m) if 2 * T * Q[j] < q * D]
        need('m<=3 或 q>=1/2 时没有情形 B', not (weak and (m <= 3 or 2 * q >= 1)))
        if not weak:
            cnt['A'] += 1; need('情形 A：g_j <= gbar (j>=2)', all(t <= gb for t in g[1:])); continue
        cnt['B'] += 1; need('(10) 与 2q<1', 2 * T < D and 2 * q < 1)
        P11 = (u[0] / q) * (Q[0] + e * u[0] / q) / (D + 2 * e * u[0] + e * e * (1 + 2 * q) * u[0] ** 2 / q ** 2)
        v = [u[0] / q] + u[1:]; V = sum(v); Rv = [t * (q * V + e * t) for t in v]
        need('P_1(u^(1)) 的公式', P11 == Rv[0] / sum(Rv)); need('P_1(u^(1)) >= u_1/D', P11 >= u[0] / D)
        A = T + Si - 2 * T * (P[0] + P[1]); need('A >= T+Sigma-Sigma T', A >= T + Si - Si * T); tot = Fr(0)
        for j in range(2, m):
            rat = min(Fr(1), q * u[0] / (e * u[j] * P11)) if u[j] >= q * u[0] else Fr(1)
            Bj = u[j] * rat * max(Fr(0), 2 * T * Q[j] / D - q); tot += Bj; need('B_j <= 2qT u_j', Bj <= 2 * q * T * u[j])
        need('A - sum B_j >= Sigma', A - tot >= Si); r = float((A - tot) / Si); tight = r if tight is None else min(tight, r)
    for n, b in bad.items(): check(n, b == 0, '违反 %d' % b if b else '')
    check('两种情形都取到', min(cnt.values()) > 1000, 'A %d 组，B %d 组，其中 u_2=0 的 %d 组；(A-sum B_j)/Sigma 最小 %.4f；%.0fs' % (cnt['A'], cnt['B'], cnt['0'], tight, time.time() - t0))

# ================================================================ 落点概率的上下界（浮点）
# 从初态起按读数把概率质量一层层往前推。某个槽 l 领先、d = sum_{k!=l} u_k/(u_l (1-q)) 时，
# 以后不是每次都读到 l 的概率 <= d（引理 1(a) 的逐项和）。质量乘 d 小于 eta 就停在那里，差额计入上界。
def win1(q, u, n=None, rel=1e-7, eta=1e-11):
    """n=None：P(落进第 1 个槽) 的 (下界, 上界)。n>=0：e(u,n) 的 (下界, 上界)。n<0：(0,0)。"""
    if n is not None and n < 0: return 0.0, 0.0
    m = len(u); e = 1 - q; pw = [q ** -k for k in range(min(4000, int(-140 / math.log10(q))))]
    while True:
        lo = unk = 0.0; lev = {(0,) * m: 1.0}
        while lev:
            nxt = {}
            for c, ms in lev.items():
                v = [a * pw[k] for a, k in zip(u, c)]; U = sum(v); big = max(v)
                if v[0] == big:
                    d = (U - big) / (big * e)
                    if ms * d < eta or d < 1e-15: lo += ms * max(0.0, 1 - d); unk += ms * min(1.0, d); continue
                else:
                    d = v[0] / (big * e)                       # 引理 3：以后再读到槽 1 的概率 <= d
                    if ms * d < eta: unk += ms * d; continue
                R = [a * (q * U + e * a) for a in v]; f = ms / sum(R)
                for j in range(m):
                    if n is not None and j == 1 and n + c[0] - c[1] - 1 < 0: continue
                    k = c[:j] + (c[j] + 1,) + c[j + 1:]; nxt[k] = nxt.get(k, 0.0) + f * R[j]
            lev = nxt
        if unk <= rel * max(lo, 1e-300) or eta < 1e-40: return lo * (1 - 1e-12), (lo + unk) * (1 + 1e-12)
        eta *= max(1e-5, min(1e-2, .1 * rel * lo / unk))

def ever1(q, u, eta=1e-13):
    """槽 1 至少被读到一次的概率的上下界。"""
    m = len(u); e = 1 - q; lo = unk = 0.0; lev = {(0,) * m: 1.0}
    while lev:
        nxt = {}
        for c, ms in lev.items():
            v = [a * q ** -k for a, k in zip(u, c)]; U = sum(v); big = max(v[1:]); d = v[0] / (big * e)
            if big >= v[0] and ms * d < eta: unk += ms * d; continue
            R = [a * (q * U + e * a) for a in v]; f = ms / sum(R); lo += f * R[0]
            for j in range(1, m):
                k = c[:j] + (c[j] + 1,) + c[j + 1:]; nxt[k] = nxt.get(k, 0.0) + f * R[j]
        lev = nxt
    return lo * (1 - 1e-12), (lo + unk) * (1 + 1e-12)

def read(q, u, j): return tuple(a / q if i == j else a for i, a in enumerate(u))
def logu(rng, a, b): return math.exp(rng.uniform(math.log(a), math.log(b)))
CAP = {2: .8, 3: .72, 4: .55, 5: .42, 6: .33}

def stage_C():
    print('阶段 C：引理与 (E) 的数值核对（浮点，每个概率带上下界）')
    rng = random.Random(1); t0 = time.time()
    # 引理 2
    worst = math.inf; N = 0
    for m, reps in ((2, 200), (3, 200), (4, 100), (5, 40)):
        for it in range(reps):
            c = rng.uniform(.05, CAP[m]); q = c * c; y = [logu(rng, .01, 1) for _ in range(m)]
            x = [y[0] / q * (1 if it % 2 else rng.uniform(1, 3))] + [t * (1 if rng.random() < .5 else rng.random()) for t in y[1:]]
            ny = rng.choice((0, 0, 1, 2)); nx = ny + rng.choice((0, 0, 1)); a = win1(q, x, nx); b = win1(q, y, ny); N += 1
            worst = min(worst, (a[1] - b[0]) / a[1])
    check('引理 2：e(x,n_x) >= e(y,n_y)，%d 组' % N, worst >= -1e-10, '(左-右)/左 最小 %.3g；%.0fs' % (worst, time.time() - t0)); t0 = time.time()
    # 引理 3
    worst = math.inf; N = 0
    for m, reps in ((2, 200), (3, 200), (4, 100), (5, 40)):
        for it in range(reps):
            c = rng.uniform(.05, CAP[m]); q = c * c; u = [logu(rng, 1e-3, 1)] + [logu(rng, 1e-3, 1) for _ in range(m - 1)]
            u[1] = u[0] * (1 if it % 5 == 0 else logu(rng, 1, 300)); big = max(u[1:]); hi = ever1(q, u)[1]; N += 1
            worst = min(worst, u[0] / ((1 - q) * big) / hi)
    check('引理 3：P(读到槽 1) <= u_1/((1-q)u_j)，%d 组' % N, worst >= 1, '界/概率 最小 %.4f；%.0fs' % (worst, time.time() - t0)); t0 = time.time()
    # (E)
    res = {}
    for m, reps in ((2, 300), (3, 300), (4, 150), (5, 60), (6, 20)):
        for it in range(reps):
            c = rng.uniform(.05, CAP[m]); q = c * c; x2 = 1.0; near = it % 3 < 2
            x1 = q ** -(rng.random() ** 2 if near else 1 + rng.random()); r = [logu(rng, 1e-2, 1e3 if it % 2 else 3) for _ in range(m - 2)]
            a = win1(q, [x1 / q, x2] + r, 0); b = win1(q, [x2 / q, x1] + r, 0); k = '近' if near else '远'
            o = res.setdefault(k, [0, math.inf]); o[0] += 1; o[1] = min(o[1], (a[1] - b[0]) / a[1])
    for k, o in res.items(): check('(E)，%s：%d 组' % ('1<=x1/x2<=1/q' if k == '近' else 'x1/x2>1/q', o[0]), o[1] >= -1e-10, '(左-右)/左 最小 %.3g' % o[1])
    print('       %.0fs' % (time.time() - t0)); t0 = time.time()
    # 引理 5 与 (11)
    cnt = dict(A=0, B=0); wA = wB = w11 = math.inf; n11 = 0
    for m, reps in ((2, 60), (3, 300), (4, 500), (5, 200), (6, 40)):
        for it in range(reps):
            c = rng.uniform(.05, CAP[m]); q = c * c; e = 1 - q; n = rng.choice((0, 0, 1, 2)); u = [1.0, q ** (2 * rng.random()) if it % 4 else rng.uniform(.9, 1)]
            u += [logu(rng, 1e-2, 1e3 if it % 2 else 3) for _ in range(m - 2)]
            U = sum(u); u = [t / U for t in u]; Q = [q + e * t for t in u]; R = [a * b for a, b in zip(u, Q)]; D = sum(R); De, Si = u[0] - u[1], u[0] + u[1]; T = q + e * Si
            br = [win1(q, read(q, u, j), n + (1, -1)[j] if j < 2 else n, rel=1e-6) for j in range(m)]; a = [(s + t) / 2 for s, t in br]; er = [(t - s) / 2 for s, t in br]
            G = [u[0] * (Q[0] + u[0] - q * u[1]), u[1] * (q * u[0] - u[1] - Q[1])] + [u[j] * q * De for j in range(2, m)]; gb = 2 * De * T / D
            co = [(G[j] - R[j] * gb) / D for j in range(m)]; C = sum(x * y for x, y in zip(co, a)); err = sum(abs(x) * y for x, y in zip(co, er)); s0 = De * Si * a[0] / D
            if any(2 * T * Q[j] < q * D for j in range(2, m)):
                cnt['B'] += 1; wB = min(wB, (C + err) / s0)
                for j in range(2, m):
                    if u[j] >= q * u[0]: n11 += 1; w11 = min(w11, q * D / (e * u[j]) * a[0] / br[j][1])
            else: cnt['A'] += 1; wA = min(wA, (C + err) / s0)
    check('引理 5，情形 A：C >= 0，%d 组' % cnt['A'], wA >= -1e-9 and cnt['A'] > 0, 'C/(Delta Sigma a_1/D) 最小 %.3f' % wA)
    check('引理 5，情形 B：C >= Delta Sigma a_1/D，%d 组' % cnt['B'], wB >= 1 and cnt['B'] > 0, 'C/(Delta Sigma a_1/D) 最小 %.3f' % wB)
    check('(11)：%d 次' % n11, w11 >= 1 and n11 > 0, '界/a_j 最小 %.3f；%.0fs' % (w11, time.time() - t0)); t0 = time.time()
    # 7.2：自己的权重变大，落点概率不变小
    worst = math.inf; N = 0
    for m, reps in ((2, 150), (3, 300), (4, 300), (5, 100), (6, 20)):
        for it in range(reps):
            c = rng.uniform(.05, CAP[m]); q = c * c; r = [logu(rng, 1e-2, 1e2 if it % 2 else 3) for _ in range(m - 1)]; x = logu(rng, 1e-2, 30); f = 1 + rng.choice((.01, .1, .5, 2, 8)) * rng.random()
            a = win1(q, [x] + r); b = win1(q, [x * f] + r); N += 1; worst = min(worst, (b[1] - a[0]) / a[0])
    check('7.2：pi_1 随 u_1 不减，%d 组' % N, worst >= 0, '相对增量的上界最小 %.1e；%.0fs' % (worst, time.time() - t0)); t0 = time.time()
    # (2)(3) 与 (7)：完整的读数树
    for m, M, cs in ((2, 60, (.3, .6)), (3, 36, (.15, .35, .5)), (4, 20, (.15, .3))):
        for c in cs:
            q = c * c; e = 1 - q; u = [1.0, rng.uniform(q, 1)] + [logu(rng, .1, 10) for _ in range(m - 2)]; nodes = {}; levs = [[(0,) * m]]
            for s in range(M):
                nx = {}
                for k in levs[-1]:
                    for j in range(m): nx[k[:j] + (k[j] + 1,) + k[j + 1:]] = 1
                levs.append(list(nx))
            for L in levs:
                for k in L:
                    v = [a * q ** -t for a, t in zip(u, k)]; U = sum(v); Q = [q * U + e * t for t in v]; R = [a * b for a, b in zip(v, Q)]; D = sum(R); nodes[k] = (v, Q, R, D)
            up = lambda k, j: k[:j] + (k[j] + 1,) + k[j + 1:]
            pi = [{}, {}]; E = [{}, {}]; e0 = {}           # E[i]：从该读数起 i 一直严格领先另一个并且赢；e0：n1-n2>=0 一直成立并且 1 赢
            for L in reversed(levs):
                for k in L:
                    v, Q, R, D = nodes[k]; last = sum(k) == M; dk = k[0] - k[1]
                    for i in (0, 1):
                        lead = v[i] == max(v); pi[i][k] = float(lead) if last else sum(R[j] * pi[i][up(k, j)] for j in range(m)) / D
                        E[i][k] = 0.0 if (dk if i == 0 else -dk) < 1 else (float(lead) if last else sum(R[j] * E[i][up(k, j)] for j in range(m)) / D)
                    e0[k] = 0.0 if dk < 0 else (float(v[0] == max(v)) if last else sum(R[j] * e0[up(k, j)] for j in range(m)) / D)
            mass = {levs[0][0]: 1.0}; alive = dict(mass); S = [0.0, 0.0]; Csum = 0.0
            for L in levs[:-1]:
                for k in L:
                    v, Q, R, D = nodes[k]; ms = mass.get(k, 0.0); al = alive.get(k, 0.0)
                    if k[0] == k[1]:
                        for i in (0, 1): S[i] += ms * R[i] / D * E[i][up(k, i)]
                    if al:
                        De = v[0] - v[1]; G = [v[0] * (Q[0] + v[0] - q * v[1]), v[1] * (q * v[0] - v[1] - Q[1])] + [v[j] * q * De for j in range(2, m)]; gb = sum(G) / D
                        Csum += al * sum((G[j] - R[j] * gb) / D * e0[up(k, j)] for j in range(m))
                    for j in range(m):
                        w = up(k, j); mass[w] = mass.get(w, 0.0) + ms * R[j] / D
                        if al and w[0] >= w[1]: alive[w] = alive.get(w, 0.0) + al * R[j] / D
            h = 1e-3; f = lambda s: sum(win1(q, [u[0] * math.exp(s), u[1] * math.exp(-s)] + u[2:], 0, rel=1e-11)) / 2; der = (f(h) - f(-h)) / (2 * h)
            er2 = max(abs(S[i] - pi[i][levs[0][0]]) for i in (0, 1)); er7 = abs(Csum - der)
            check('(2)(3) 与 (7)：m=%d c=%.2f，%d 个状态' % (m, c, len(nodes)), er2 < 1e-6 and er7 < 1e-4 * max(1, abs(der)) and der > 0, '分解的误差 %.1e；导数 %.6f，协方差之和 %.6f' % (er2, der, Csum))
    print('       %.0fs' % (time.time() - t0))

# ================================================================ 定理本身
def two_slot(c, r):
    """书页的封闭式：w_1/w_2 = r 时落进槽 2 的概率。"""
    def h(x):
        s = 0.0; k = 0
        while True:
            t = c ** ((k + 1) * (k + 2)) * x ** -k / ((x + c ** (2 * k)) * (x + c ** (2 * k + 2))); s += t; k += 1
            if t < 1e-20 * s and k > 3: return s
    return h(r) / (h(r) + h(1 / r) / r)

def landing(q, u, rel=1e-7):
    """每个槽的落点概率的 (下界, 上界)，逐槽分别算"""
    return [win1(q, [u[i]] + [a for j, a in enumerate(u) if j != i], rel=rel) for i in range(len(u))]

DATA = []
def stage_D():
    print('阶段 D：定理与推论的直接核对（浮点，带上下界；证明不依赖它）')
    t0 = time.time(); worst = 0.0
    for c in (.1, .3, .5, .7, .85):
        for r in (1., 1.5, 2., 5., 30.):
            lo, hi = win1(c * c, [1.0, r], rel=1e-10); x = two_slot(c, r); worst = max(worst, lo - x, x - hi, (hi - lo))
    check('两个槽：与书页的封闭式', worst < 1e-9, '25 组，最大偏差 %.1e' % worst)
    for c, want in ((.9, (.869, .118, .012)), (.97, (.982, .018, 6e-5))):
        L = [win1(c * c, u, rel=1e9, eta=1e-9) for u in ((.5, .3, .2), (.3, .5, .2), (.2, .5, .3))]
        ok = all(s - d <= x <= t + d for (s, t), x, d in zip(L, want, (1e-3, 1e-3, 1e-3 if c < .95 else 1e-5)))
        check('w=(1/2,3/10,1/5)，c=%.2f：与书页的蒙特卡罗频率' % c, ok, ' '.join('[%.5f,%.5f]' % st for st in L) + ' 对 ' + ' '.join('%g' % x for x in want) + '  %.0fs' % (time.time() - t0))
    rng = random.Random(2); t0 = time.time()
    for m, reps in ((2, 240), (3, 600), (4, 420), (5, 150), (6, 42)):
        npair = cert = neq = 0; mr = ms = mg = math.inf; bad = 0
        for it in range(reps):
            c = rng.uniform(.05, CAP[m]); q = c * c; k = it % 6
            if k == 0: u = [logu(rng, 1e-3, 1) for _ in range(m)]
            elif k == 1: u = [1.0] + [rng.uniform(.9, 1) for _ in range(m - 1)]
            elif k == 2: u = [rng.uniform(1, 1.5)] + [1.0] * (m - 1)
            elif k == 3: u = [1.0] * (m - 1) + [rng.uniform(.5, 1)]
            elif k == 4: u = [q ** (3 * rng.random()) for _ in range(m)]
            else: u = [1.0] * max(1, m // 2) + [logu(rng, 1e-2, 1) for _ in range(m - max(1, m // 2))]
            u.sort(reverse=True); U = sum(u); w = [t / U for t in u]; b = landing(q, u); DATA.append((q, w, b))
            for i in range(m):
                for j in range(i + 1, m):
                    npair += 1; bad += b[i][1] * w[j] < b[j][0] * w[i] * (1 - 1e-10)
                    if w[i] > w[j]: neq += 1; cert += b[i][0] * w[j] > b[j][1] * w[i]
                    mr = min(mr, b[i][1] * w[j] / (b[j][0] * w[i]))
            for j in range(1, m):
                s = sum(x[1] for x in b[:j]) - sum(w[:j]); ms = min(ms, s)
            low = 1 - two_slot(c, w[0] / (1 - w[0])); mg = min(mg, b[0][1] - low); bad += b[0][1] < low - 1e-9            # 7.4 节
            s1 = sum(x[0] for x in b); s2 = sum(x[1] for x in b); bad += not s1 <= 1 + 1e-9 or not s2 >= 1 - 1e-9
        check('m=%d：%d 组权重，%d 对' % (m, reps, npair), bad == 0 and ms > -1e-6,
              '权重不等的 %d 对里，严格不等式由上下界确认 %d 对；(pi_i/pi_k)/(w_i/w_k) 最小 %.6f；前 k 大之和的差最小 %.1g；7.4 的差最小 %.1g；%.0fs' % (neq, cert, mr, ms, mg, time.time() - t0)); t0 = time.time()

def stage_E():
    print('阶段 E：没有证明的加强 pi_i/pi_k >= p_i/p_k（p 是第一次读到的概率，w_i>=w_k）；只报数值')
    if not DATA: stage_D()
    for m in range(2, 7):
        lo = math.inf; bad = n = 0
        for q, w, b in DATA:
            if len(w) != m: continue
            R = [a * (q + (1 - q) * a) for a in w]
            for i in range(m):
                for j in range(i + 1, m):
                    n += 1; lo = min(lo, b[i][1] * R[j] / (b[j][0] * R[i])); bad += b[i][1] * R[j] < b[j][0] * R[i] * (1 - 1e-10)
        print('       m=%d：%d 对，(pi_i/pi_k)/(p_i/p_k) 最小 %.6f，反例 %d 个%s' % (m, n, lo, bad, '（两个槽时已证）' if m == 2 else ''))

if __name__ == '__main__':
    t00 = time.time(); want = sys.argv[1:] or list('ABCDE')
    for nm in want: globals()['stage_' + nm]()
    print('用时 %.0f 秒' % (time.time() - t00))
    if FAILS: print('未通过：', FAILS)
    print('RESULT: FAILED' if FAILS else 'RESULT: as stated')
