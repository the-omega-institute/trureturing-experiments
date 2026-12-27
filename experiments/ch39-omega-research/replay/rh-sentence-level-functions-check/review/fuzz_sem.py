"""用模型里的集合直接核对检查器给出的层数。不借用任何一个检查器的层数计算，所以与 new_rank_check.py（新旧两个检查器相比）不重复。

lam(S) = 使 S 属于 V_k 的最小的 k（k >= 0，V_0 是遗传有限集）；rk(S) = max(1, lam(S))。
S 无限时 lam(S) = 1 + max lam(x)，x 取遍 S 的元素（没有大于 0 的就是 1）；遗传有限时是 0。
函数是图 {<x,y> : x 在定义域, y 在 f(x)}，lam<x,y> = max(lam x, lam y)；归纳类型的元素的 lam 是各字段的最大值。这些是判据引理 1.3、1.3a、1.4 与第 4 节的编码。
每个类型只取几个样本元素（取 lam 大的），所以算出的是 lam 的下界；变元取的集合（V_j、单点集、它们的族）lam 是准的。
核对：随机造类型与项，语境里有自然数、类型变元、有界族、带层函数的族、(O2) 形的假设；取几个满足语境的赋值，检查
    检查器给出的层数式在赋值下的值 >= 样本给出的下界。
对照：把检查器的六处改松，应当查得出毛病。
用法：python3 -B fuzz_sem.py [条数] [种子]
"""
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import checker                                                    # noqa: E402
from vlib import *                                                # noqa: E402,F401,F403

CK = checker.Checker
INF = 10 ** 6


class Skip(Exception):
    """样本不够，说不准。"""


class O:
    """集合。lam：下界，exact 时是准的；ne：是不是非空集；inf：一定无限；els：元素的样本（表或求表的函数）；ap：函数作用；num、truth、fields。"""

    def __init__(self, lam=0, ne=True, inf=False, els=None, ap=None, num=None, truth=None, fields=None, exact=False):
        self._lam, self._ne, self.inf, self._els, self.ap = lam, ne, inf, els, ap
        self.num, self.truth, self.fields, self.exact = num, truth, fields, exact

    @property
    def els(self):
        if callable(self._els):
            self._els = self._els()
        return self._els

    @property
    def ne(self):
        if self._ne is None:
            self._ne = bool(self.els)
        return self._ne

    @property
    def lam(self):
        if self._lam is None:
            top = max([x.lam for x in self.els] or [0])
            self._lam = 1 + top if top else int(self.is_inf())
        return self._lam

    def is_inf(self):
        if callable(self.inf):
            self.inf = self.inf()
        return self.inf

    def below(self):
        """非空集的元素里 lam 的最大值。"""
        return max(0, self.lam - 1)


EMPTY, STAR = O(0, False, els=[], exact=True), O(0, True, exact=True)
_V = {}


def V(k):
    if k not in _V:
        els = [EMPTY, O(0, True, els=[EMPTY], exact=True)] if k == 0 else [EMPTY, V(k - 1)] + ([sing(V(k - 2))] if k >= 2 else [])
        _V[k] = O(k + 1, True, True, els, exact=True)
    return _V[k]


def sing(x):
    return O(1 + x.lam if x.lam else 0, True, els=[x], exact=x.exact)


NUM = lambda i: O(0, True, num=i, exact=True)
NATS = O(1, True, True, [NUM(i) for i in range(5)], exact=True)
BOOL = O(0, True, False, [STAR, STAR], exact=True)
PROPS = O(0, True, False, [O(0, False, truth=False, els=[], exact=True), O(0, True, truth=True, els=[EMPTY], exact=True)], exact=True)
VW = O(INF, True, True, [EMPTY, V(0), V(2), sing(V(1))])


def graph(dom, f):
    """函数 f 的图的 lam 与是否非空。dom：定义域（集合）；f：样本 -> 值。"""
    m, low, ne, full = 0, 0, False, True
    for x in dom.els:
        z = f(x)
        if z.ne:
            ne = True
            m = max(m, x.lam, z.below())
            low = max(low, z.lam)
        else:
            full = False
    lam_ = 1 + m if m else max(low, int(dom.is_inf() and full and bool(dom.els)))
    return min(lam_, INF), ne


def fun(dom, f):
    box = []

    def g():
        if not box:
            box.append(graph(dom, f))
        return box[0]
    o = O(0, True, ap=f)
    o.__class__ = Fun
    o.g = g
    return o


class Fun(O):
    lam = property(lambda self: self.g()[0])
    ne = property(lambda self: self.g()[1])


def pi_set(dom, B):
    def els():
        if not dom.els:
            return [fun(dom, B)]
        picks = []
        for x in dom.els:
            zs = B(x).els
            if not zs:
                return []
            zs = sorted(zs, key=lambda z: (z.below() if z.ne else -1, z.lam))
            picks.append((x, zs[-1], zs[0]))
        out = []
        for i in (1, 2):
            tab = {id(p[0]): p[i] for p in picks}

            def f(x, tab=tab):
                if id(x) not in tab:
                    raise Skip('函数样本在别的点上的值')
                return tab[id(x)]
            out.append(fun(dom, f))
        return out
    return O(None, None, lambda: bool(els()) and bool(dom.els) and (any(B(x).is_inf() for x in dom.els) or dom.is_inf() and all(len(B(x).els) > 1 for x in dom.els)), els)


def sum_set(parts, inf):
    """parts：字段表的表。"""
    return O(None, None, inf, lambda: [O(max([y.lam for y in ys] or [0]), True, fields=ys) for ys in parts()])


def some(xs):
    if not xs:
        raise Skip('和类型里没有样本')
    return xs


def ev(t, env):
    k = t[0]
    if k == 'v':
        return env[t[1]]
    if k == 'Prop':
        return PROPS
    if k == 'Type':
        g = t[1]
        return VW if g == OMEGA else V(ev_lv(g, env) if is_lv(g) else g[1] if g[0] == 0 else INF)
    if k == 'rk':
        o = ev(t[1], env)
        if not o.exact:
            raise Skip('rk 的值不准')
        return NUM(max(1, o.lam))
    if k == 'Res':
        A = ev(t[1], env)
        b = INF - 1 if t[2] == OMEGA else ev_lv(t[2], env)

        def els():
            out = [x for x in A.els if x.lam <= b]
            if A.els and not out:
                raise Skip('限制类型里没有样本')
            return out
        return O(None, None, lambda: A.is_inf() and len(els()) == len(A.els) and b >= 1, els)
    if k in ('Pi', 'Lam'):
        A, x = ev(t[2], env), fresh(t[1])
        body = instantiate(t[3], x)
        memo = {}

        def B(a):
            if id(a) not in memo:
                memo[id(a)] = (a, ev(body, {**env, x[1]: a}))
            return memo[id(a)][1]
        return fun(A, B) if k == 'Lam' else pi_set(A, B)
    h, args = spine(t)
    if h[0] == 'c':
        name = h[1]
        if name == 'Nat':
            return NATS
        if name == 'Bool':
            return BOOL
        if name == 'True.intro' or name == 'refl!':
            return EMPTY
        if name == 'True':
            return O(0, True, truth=True, els=[EMPTY], exact=True)
        if name == 'False':
            return O(0, False, truth=False, els=[], exact=True)
        if name == 'Nat.zero':
            return NUM(0)
        if name == 'Nat.succ':
            return NUM(ev(args[0], env).num + 1)
        if name == 'Nat.add':
            return NUM(ev(args[0], env).num + ev(args[1], env).num)
        if name == 'Le':
            v = ev(args[0], env).num <= ev(args[1], env).num
            return O(0, v, truth=v, els=[EMPTY] if v else [], exact=True)
        if name == 'Nl':
            i, o = ev(args[0], env).num, NATS
            for _ in range(i):
                o = pi_set(o, lambda x: PROPS)
            return o
        if name == 'Prod':
            A, B = ev(args[0], env), ev(args[1], env)
            return sum_set(lambda: [[a, b] for a in A.els for b in B.els], lambda: bool(A.els and B.els) and (A.is_inf() or B.is_inf()))
        if name == 'Sum':
            A, B = ev(args[0], env), ev(args[1], env)
            return sum_set(lambda: [[a] for a in A.els] + [[b] for b in B.els], lambda: A.is_inf() or B.is_inf())
        if name in ('Sigma', 'Subtype'):
            A, B = ev(args[0], env), ev(args[1], env)

            def parts():
                out = [[a, b] for a in A.els for b in B.ap(a).els]
                if A.els and not out:
                    raise Skip('和类型里没有样本')
                return out
            return sum_set(parts, lambda: bool(A.els) and (any(B.ap(a).is_inf() for a in A.els) or A.is_inf() and all(B.ap(a).els for a in A.els)))
        if name in ('BelowN', 'BelowT'):
            b, f = ev(args[0], env).num, ev(args[1], env)
            if name == 'BelowN':
                return sum_set(lambda: some([[y, z] for y in (NUM(i) for i in range(min(b, 7) + 1)) for z in f.ap(y).ap(EMPTY).els]), False)
            return sum_set(lambda: some([[y, z] for y in [EMPTY, V(b - 1), sing(V(max(0, b - 2)))] if max(1, y.lam) <= b for z in f.ap(y).ap(EMPTY).els]) if b else [], False)
        if name == 'List':
            A = ev(args[0], env)
            return sum_set(lambda: [[]] + [[a] for a in A.els], lambda: bool(A.els))
        if name == 'Quot':                                          # 关系取 False，每个类只有一个元素
            return ev(args[0], env)
        n_par = {'Prod.mk': 2, 'Sigma.mk': 2, 'Subtype.mk': 2, 'Sum.inl': 2, 'Sum.inr': 2}.get(name)
        if n_par:
            ys = [ev(a, env) for a in args[n_par:]]
            return O(max(y.lam for y in ys), True, fields=ys, exact=all(y.exact for y in ys))
    if h[0] == 'rec' and h[1] in ('Prod', 'Sigma', 'Subtype') and len(args) == 5:
        f, p = ev(args[3], env), ev(args[4], env)
        for y in p.fields:
            f = f.ap(y)
        return f
    if args:
        return ev(t[1], env).ap(ev(t[2], env))
    raise Skip('没有写：' + show(t))


def ev_lv(g, env):
    vals = []
    for c, atoms in g[1]:
        vals.append(c + sum(k * ev(u, env).num for u, k in atoms))
    return max(vals)


def claimed(e, env):
    return e[1] if e[0] == 'k' else max(1, ev_lv(e, env)) if e[0] == 'lv' else INF


# ---------- 语境与赋值 ----------
E = vbase()
E.define('Nl', pi('n', NAT, lambda n: Ty(L(1, n))), lam('n', NAT, lambda n: natrec(T, lambda j: Ty(L(1, j)), NAT, lambda j, X: pow_(X), n)))
# 有界和写成一个结构的三个字段 (y, h : y <= x, F y h)，检查器取上界时假设 h 已在语境里；写成两层 Sigma 时它用不上 h，跳到 w
BelowN = below(E, 'BelowN', NAT, Le)
E.inductive(Ind('BelowT', [lambda ps: NAT, lambda ps: pi('y', TYW, lambda y: arrow(Le(rk(y), ps[0]), T))], [], BIG, [
    Ctor('BelowT.mk', [lambda ps, ys: TYW, lambda ps, ys: Le(rk(ys[0]), ps[0]), lambda ps, ys: app(ps[1], ys[0], ys[1])])]))
BelowT = lambda x, F: app(C('BelowT'), x, lam('y', TYW, lambda y: lam('h', Le(rk(y), x), lambda h: F(y, h))))
assert solve(E)[0] is not None
n, m, X, Y, F, G, H, Kf, p = (('v', x) for x in ('n', 'm', 'X', 'Y', 'F', 'G', 'H', 'K', 'p'))
PT = sigma(TYW, lambda A: Ty(L(1, rk(A))))                            # 一对 (A, B)，B 的层数不超过 rk A + 1
CTX = {'n': NAT, 'm': NAT, 'X': TYW, 'Y': Ty(L(2, n)), 'F': Res(arrow(NAT, TYW)), 'G': pi('k', NAT, lambda k: Ty(L(1, k))),
       'H': pi('A', TYW, lambda A: Ty(L(1, rk(A)))), 'K': Res(arrow(NAT, TYW), L(3, n)), 'p': PT,
       'hX': Le(rk(X), n), 'hF': Le(rk(F), add(n, num(2)))}


LONG = O(1, True, True, [NUM(i) for i in range(20)], exact=True)


def family(f):
    """Nat 上的族，取值从某处起不再变大。lam 用前 20 项算，并核对最大值在前 10 项已经取到（否则它不属于有界族）。"""
    lam_ = graph(LONG, f)[0]
    assert lam_ == graph(O(1, True, True, LONG.els[:10], exact=True), f)[0], '族没有界'
    return O(lam_, True, ap=f, exact=True)


def assignment(nv, mv, x, y, f, q):
    k_ = lambda i: V(min(i.num, nv + 2))
    env = {'n': NUM(nv), 'm': NUM(mv), 'X': x, 'Y': y, 'F': family(f), 'G': O(0, True, ap=lambda i: V(i.num)),
           'H': O(0, True, ap=lambda A: V(max(1, A.lam))), 'K': family(k_), 'p': O(max(q[0].lam, q[1].lam), True, fields=list(q), exact=True), 'hX': EMPTY, 'hF': EMPTY}
    rkv = lambda o: max(1, o.lam)
    assert rkv(x) <= nv and rkv(y) <= nv + 2 and rkv(env['F']) <= nv + 2 and rkv(env['K']) <= nv + 3 and rkv(q[1]) <= rkv(q[0]) + 1
    return env


ENVS = [assignment(1, 0, V(0), V(2), lambda i: V(min(i.num, 2)), (V(1), V(2))),
        assignment(3, 2, V(2), sing(V(3)), lambda i: V(4) if i.num == 2 else EMPTY, (V(3), sing(V(3)))),
        assignment(2, 1, sing(V(0)), V(3), lambda i: sing(V(2)), (EMPTY, V(1))),
        assignment(4, 3, V(3), EMPTY, lambda i: V(min(1 + i.num, 4)), (sing(V(2)), V(0)))]


# ---------- 随机的类型与项 ----------
class Gen:
    def __init__(self, r):
        self.r = r

    def nat(self, S):
        r = self.r
        k = r.random()
        base_ = r.choice(S['nat'] + [n, m])
        return num(r.randrange(4)) if k < 0.2 else base_ if k < 0.75 else add(base_, num(r.randrange(1, 3)))

    def natrk(self, S):
        return self.r.choice([self.nat(S), rk(X), rk(F), add(rk(F), num(1))])

    def level(self, S):
        r = self.r
        atoms = [r.choice(S['nat'] + [n, m, rk(X), rk(F), rk(Kf)] + [rk(A) for A in S['ty']]) for _ in range(r.choice([0, 1, 1, 2]))]
        g = L(r.randrange(1, 4), *atoms)
        return lmax(g, L(r.randrange(1, 5))) if r.random() < 0.2 else g

    def typ(self, d, S):
        r = self.r
        if d == 0 or r.random() < 0.12:
            c = [NAT, PROP, C('Bool'), X, Y, app(F, self.nat(S)), app(G, self.nat(S)), app(Kf, self.nat(S)), app(C('Nl'), self.nat(S)),
                 app(H, r.choice(S['ty'] + [X])), Ty(self.level(S)), fst(p), snd(p), app(H, fst(p))] + 3 * S['ty'] + 2 * [app(G, x) for x in S['nat']]
            return r.choice(c)
        k = r.choice(['arrow', 'arrow', 'pow', 'prod', 'sum', 'sigmac', 'list', 'quot', 'sub', 'res', 'resw', 'pin', 'sign', 'pinb', 'signb', 'pity', 'sigty', 'sigtyb', 'signb', 'sigtyb', 'pityb', 'fam'])
        t = lambda S=S: self.typ(d - 1, S)
        nS = lambda x: {**S, 'nat': S['nat'] + [x]}
        tS = lambda A: {**S, 'ty': S['ty'] + [A]}
        if k == 'arrow':
            return arrow(t(), t())
        if k == 'pow':
            return pow_(t())
        if k == 'prod':
            return prod(t(), t())
        if k == 'sum':
            return app(C('Sum'), t(), t())
        if k == 'sigmac':
            A, B = t(), t()
            return sigma(A, lambda _: B)
        if k == 'list':
            return app(C('List'), t())
        if k == 'quot':
            A = t()
            return app(C('Quot'), A, lam('a', A, lambda a: lam('b', A, lambda b: C('False'))))
        if k == 'sub':
            A = t()
            return app(C('Subtype'), A, lam('a', A, lambda a: TRUE))
        if k == 'res':
            return Res(t(), self.level(S))
        if k == 'resw':
            return Res(r.choice([t(), TYW, arrow(t(), TYW)]))
        if k == 'pin':
            return pi('k', NAT, lambda x: t(nS(x)))
        if k == 'sign':
            return sigma(NAT, lambda x: t(nS(x)))
        if k == 'pinb':
            b = self.natrk(S)
            return pi('k', NAT, lambda x: pi('h', Le(x, b), lambda _: t(nS(x))))
        if k == 'signb':
            b = self.natrk(S)
            return BelowN(b, lambda x, _: t(nS(x))) if r.random() < 0.8 else sigma(NAT, lambda x: sigma(Le(x, b), lambda _: t(nS(x))))
        g = self.level(S)
        if k == 'pity':
            return pi('A', Ty(g), lambda A: t(tS(A)))
        if k == 'sigty':
            return sigma(Ty(g), lambda A: t(tS(A)))
        b = self.natrk(S)
        if k == 'sigtyb':
            return BelowT(b, lambda A, _: t(tS(A)))
        if k == 'pityb':
            return pi('A', TYW, lambda A: pi('h', Le(rk(A), b), lambda _: t(tS(A))))
        return sigma(NAT, lambda x: app(r.choice([F, Kf]), x))

    def term(self, d, S):
        """项（函数、有序对、投影等），值也是集合。"""
        r = self.r
        t = lambda S=S: self.typ(d, S)
        nS = lambda x: {**S, 'nat': S['nat'] + [x]}
        tS = lambda A: {**S, 'ty': S['ty'] + [A]}
        k = r.choice(['famn', 'famnb', 'famt', 'pair', 'sig', 'inl', 'subm', 'ap', 'idx', 'curry', 'proj', 'type'])
        if k == 'famn':
            return lam('k', NAT, lambda x: t(nS(x)))
        if k == 'famnb':
            b = self.natrk(S)
            return lam('k', NAT, lambda x: lam('h', Le(x, b), lambda _: t(nS(x))))
        if k == 'famt':
            return lam('A', Ty(self.level(S)), lambda A: t(tS(A)))
        if k == 'pair':
            return app(C('Prod.mk'), TYW, TYW, t(), t())
        if k == 'sig':
            j = self.nat(S)
            return app(C('Sigma.mk'), NAT, lam('k', NAT, lambda x: Ty(L(1, x))), j, app(C('Nl'), j))
        if k == 'inl':
            return app(C('Sum.inl'), TYW, r.choice([NAT, app(C('Nl'), num(6))]), t())
        if k == 'subm':
            return app(C('Subtype.mk'), TYW, lam('A', TYW, lambda A: TRUE), t(), TT)
        if k == 'ap':
            return app(r.choice([F, Kf]), self.nat(S))
        if k == 'idx':
            A = t()
            return lam('x', A, lambda x: x)
        if k == 'curry':
            return lam('k', NAT, lambda x: lam('j', NAT, lambda y: app(r.choice([F, Kf]), r.choice([x, y]))))
        if k == 'proj':
            return r.choice([fst(p), snd(p)])
        return t()


def fst(q):
    fam_ = lam('A', TYW, lambda A: Ty(L(1, rk(A))))
    return app(('rec', 'Sigma', T), TYW, fam_, lam('_', PT, lambda _: TYW), lam('A', TYW, lambda A: lam('B', app(fam_, A), lambda B: A)), q)


def snd(q):
    fam_ = lam('A', TYW, lambda A: Ty(L(1, rk(A))))
    return app(('rec', 'Sigma', T), TYW, fam_, lam('q', PT, lambda q: app(fam_, fst(q))), lam('A', TYW, lambda A: lam('B', app(fam_, A), lambda B: B)), q)


def trial(seed, count):
    """返回统计：核对的次数、相等的次数、跳过、拒绝、层数在 w 以上、毛病。"""
    r = random.Random(seed)
    g = Gen(r)
    st = dict(比=0, 等=0, 跳过=0, 拒绝=0, 无限=0, 毛病=[])
    ck = CK(E, {})
    ck.visible = None
    S0 = {'nat': [], 'ty': []}
    for i in range(count):
        is_type = r.random() < 0.6
        t = g.typ(r.choice([1, 2, 2, 3]), S0) if is_type else g.term(r.choice([0, 1, 2]), S0)
        try:
            es = [ck.rank(CTX, t)] if is_type else ck.term_ranks(CTX, t)
        except Reject:
            st['拒绝'] += 1
            continue
        for e in es:
            if e[0] == 'w':
                st['无限'] += 1
                continue
            for j, env in enumerate(ENVS):
                try:
                    hi = claimed(e, env)
                    lo = max(1, ev(t, env).lam)
                except Skip:
                    st['跳过'] += 1
                    continue
                st['比'] += 1
                st['等'] += hi == lo
                if hi < lo:
                    st['毛病'].append((show(t)[:160], show_rank(e)[:80], j, hi, lo))
    return st


def show_st(st):
    return '核对 %d 次，其中相等 %d 次；跳过 %d，拒绝 %d，层数在 w 以上 %d；毛病 %d' % (
        st['比'], st['等'], st['跳过'], st['拒绝'], st['无限'], len(st['毛病']))


# ---------- 对照：改松的检查器 ----------
elt0, hyps0, ranks0, rank0, uppers0, level0 = CK.elt, CK.hyps, CK.term_ranks, CK._rank, CK.uppers, CK.level


def loose_rank(what):
    def f(self, ctx, T_):
        e = rank0(self, ctx, T_)
        U = self.whnf(T_)
        if what == 'res' and U[0] == 'Res' and U[2] != OMEGA:                 # A|<l> 放在 l，不是 l+1
            return min_(self.level(ctx, U[2]), e)
        if what == 'pi' and U[0] == 'Pi' and e[0] == 'lv' and not self.is_prop(ctx, U):      # 定义域不加 1
            x = fresh('x')
            b = self.under([x[1]], self.rank, {**ctx, x[1]: U[2]}, instantiate(U[3], x))
            return r_max(self.rank(ctx, U[2]), checker.r_sharp(self.sup({**ctx, x[1]: U[2]}, b, [x[1]])))
        if what == 'univ' and U[0] == 'Type' and is_lv(U[1]):                 # Type<l> 放在 l
            return self.level(ctx, U[1])
        return e
    return f


min_ = lambda a, b: a if a[0] != 'w' else b
MUT = [
    ('元素比类型低两层', 'elt', lambda self, e: elt0(self, elt0(self, e))),
    ('把假设 a <= b 当成 a + 1 <= b', 'hyps', lambda self, ctx: [((a[0] + 1, a[1]), b) for a, b in hyps0(self, ctx)]),
    ('rk 的上界再减 1', 'uppers', lambda self, ctx, t: ((tuple((c - 1, a) for c, a in u) if t[0] == 'rk' else u) for u in uppers0(self, ctx, t))),
    ('A|<l> 放在 l', '_rank', loose_rank('res')),
    ('Pi 的定义域不加 1', '_rank', loose_rank('pi')),
    ('Type<l> 放在 l', '_rank', loose_rank('univ')),
]

if __name__ == '__main__':
    count = int(sys.argv[1]) if len(sys.argv) > 1 else 9000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    ok = True
    # 取样的方法自己先查一遍：N_i 的 lam 是 i+1，V_k 的 lam 是 k+1
    for i in range(6):
        ok &= ev(app(C('Nl'), num(i)), {}).lam == i + 1 == V(i).lam
    print('%s  样本法在 N_0..N_5、V_0..V_5 上给出准确的层数' % ('ok  ' if ok else 'FAIL'))
    st = trial(seed, count)
    good = not st['毛病'] and st['比'] > 1000 and st['等'] > 100
    ok &= good
    print('%s  改过的检查器：%s' % ('ok  ' if good else 'FAIL', show_st(st)))
    for x in st['毛病'][:12]:
        print('       ', x)
    for name, attr, f in MUT:
        keep = getattr(CK, attr)
        setattr(CK, attr, f)
        st = trial(seed, count // 3)
        setattr(CK, attr, keep)
        hit = bool(st['毛病'])
        ok &= hit
        print('%s  对照，%s：%s' % ('ok  ' if hit else 'FAIL', name, show_st(st)))
        if hit:
            print('        例：', st['毛病'][0])
    print('RESULT: ' + ('as stated' if ok else 'FAILED'))
    sys.exit(0 if ok else 1)
