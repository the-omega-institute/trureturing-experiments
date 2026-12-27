"""四处热点的骨架，加上新规则以后重判。只用标准库。
骨架取自归档的 rh-sentence-frozen-proof-level-survey-check/ 里的 toys_core.py 与 toys2.py，或照 Lean 行号另写；环结构、上同调、可表示性都是局部假设，
保留的是类型层：哪个量词量在哪个 Type 上，哪个类型由哪些类型造出，归纳假设用在什么对象上。
通过与拒绝只说明这些骨架，不是对真实源码的检查。

三种改动，由轻到重：
  标注    只把 Type 写成 Type<l>，l 可以含 rk 与语境里的变元（规则 V、K）；
  限制    另外允许把类型 A 写成 A|<l>（规则 B）；
  层变元  另外允许给定义、引理、动机添一个约束 forall v : Nat，v 只出现在级里（名字写成 lv，实参写成 lv t）。
erase 把三种标注都擦掉。“擦掉以后同归档”一栏用它核对：擦掉标注以后，每条声明与归档骨架逐字相同。
"""
import ast
import os

from vlib import *

HERE = os.path.dirname(os.path.abspath(__file__))
SURVEY = os.path.normpath(os.path.join(HERE, '..', 'rh-sentence-frozen-proof-level-survey-check'))
import toys_core as K                                          # noqa: E402

FIN, W5 = TYW, Ty(w(5))
rkL = lambda X, c=0: L(c, rk(X))


# ---------- 擦掉标注 ----------
def erase(t):
    k = t[0]
    if k == 'Type':
        return TYW
    if k == 'Res':
        return erase(t[1])
    if k in ('Pi', 'Lam'):
        x = fresh('x')
        b = erase(instantiate(t[3], x))
        if t[1] == 'lv':                                       # 层变元：整个约束擦掉
            assert x[1] not in fv(b), '层变元用在级以外'
            return b
        return (k, '', erase(t[2]), abstract(b, x[1]))
    if k == 'App':
        if t[2][0] == 'App' and t[2][1] == C('lv'):
            return erase(t[1])
        return ('App', erase(t[1]), erase(t[2]))
    if k == 'rec':
        return ('rec', t[1], erase(t[2]))
    assert k != 'rk', 'rk 用在级以外'
    return t


def erased(build):
    e = vbase()
    n = len(e.order)
    build(e)
    return [(d, erase(e.types[d[1]]), erase(e.defs[d[1]]) if d[0] == 'def' else None) for d in e.order[n:] if d[1] != 'lv']


def same_text(name, build, old):
    a, b = erased(build), erased(old)
    ok = a == b
    RESULTS.append(ok)
    print('%s  %-66s %s' % ('ok  ' if ok else 'FAIL', name, '擦掉标注以后同归档，%d 条声明' % len(a) if ok else '与归档不同：' + '、'.join(
        x[0][1] for x, y in zip(a, b) if x != y)))


def archived(path, name, extra=()):
    """从归档程序里取出一个函数，不运行那个程序。"""
    with open(os.path.join(SURVEY, path), encoding='utf-8') as f:
        tree = ast.parse(f.read())
    ns = dict(vars(K))
    ns.update(extra)
    exec(compile(ast.Module([n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name], []), path, 'exec'), ns)
    return ns[name]


# ---------- 层变元与合取 ----------
def LV(e):
    e.define('lv', arrow(NAT, NAT), lam('x', NAT, lambda x: x))


def lvar(on, kind, f):
    """on 时在外面加一个层变元的约束。"""
    return (pi if kind == 'Pi' else lam)('lv', NAT, f) if on else f(None)


def lapp(on, f, t):
    return app(f, app(C('lv'), t)) if on else f


And = lambda p, q: app(C('And'), p, q)


def both(p, q, a, b):
    return app(C('And.intro'), p, q, a, b)


def split(p, q, goal, body, h):
    return app(('rec', 'And', PROP), p, q, lam('_', And(p, q), lambda _: goal), lam('a', p, lambda a: lam('b', q, lambda b: body(a, b))), h)


def pick_spec(G, p, h):
    """pick G p h 满足 p。"""
    pl = lam('X', G, p)
    S = app(C('Subtype'), G, pl)
    ne = app(('rec', 'Exists', PROP), G, pl, lam('_', ex(G, pl), lambda _: app(C('Nonempty'), S)),
             lam('X', G, lambda X: lam('hX', app(pl, X), lambda hX: app(
                 C('Nonempty.intro'), S, app(C('Subtype.mk'), G, pl, X, hX)))), h)
    val = lambda y: app(('rec', 'Subtype', T), G, pl, lam('_', S, lambda _: G), lam('X', G, lambda X: lam('hX', app(pl, X), lambda hX: X)), y)
    return app(('rec', 'Subtype', PROP), G, pl, lam('y', S, lambda y: app(pl, val(y))),
               lam('X', G, lambda X: lam('hX', app(pl, X), lambda hX: hX)), app(C('choice'), S, ne))


def members(A, k):
    """链 k 的成员 {s // k s}，连同取值与证明。"""
    pl = lam('s', A, lambda s: app(k, s))
    S = app(C('Subtype'), A, pl)
    val = lambda x: app(('rec', 'Subtype', T), A, pl, lam('_', S, lambda _: A), lam('s', A, lambda s: lam('m', app(k, s), lambda m: s)), x)
    prf = lambda x: app(('rec', 'Subtype', PROP), A, pl, lam('y', S, lambda y: app(k, val(y))),
                        lam('s', A, lambda s: lam('m', app(k, s), lambda m: m)), x)
    return S, val, prf


rel = lambda a: arrow(a, a, PROP)


# ---------- 环怎样写：裸类型，或者打包的结构 ----------
class Bare:
    """归档骨架的写法：环就是它的载体，运算省去。站点的对象是 Type<w>，标成 l 就是 Type<l>。"""
    ob = FIN
    le = staticmethod(Ty)
    car = staticmethod(lambda x: x)
    mk = staticmethod(lambda X, m=None, f=None: X)
    mul = unit = None
    extra = []

    @staticmethod
    def declare(e):
        pass


class Struct:
    """源码的写法：环是结构（载体、运算、公理）。这里留一个运算代替全部运算，公理是证明，省去。
    站点的对象是这个结构，标成 l 就是它的限制 |<l>（规则 B）；载体的层数用 (E-Proj)，造出的环用 (E-Mk)。
    base：固定的环 S 上的代数（源码的 PerfectAlg S），再加结构映射 S -> 载体。它的层数还要看 rk S，extra 是级里要添的项。"""

    def __init__(self, name, base=False):
        self.name, self.ob, self.base = name, C(name), base
        self.extra = [L(0, rk(C('S')))] if base else []
        self.fields = [lambda ps, ys: FIN, lambda ps, ys: arrow(ys[0], ys[0], ys[0])] + [lambda ps, ys: arrow(C('S'), ys[0])] * base

    def le(self, g):
        return Res(self.ob, g)

    def declare(self, e):
        if self.base:
            e.axiom('S', FIN)
        e.inductive(Ind(self.name, [], [], Ty('alg'), [Ctor(self.name + '.mk', self.fields)]))
        X = self.car
        for i, mot in enumerate([lambda a: FIN, lambda a: arrow(X(a), X(a), X(a)), lambda a: arrow(C('S'), X(a))][:len(self.fields)]):
            e.define('%s.%d' % (self.name, i), pi('a', self.ob, mot), lam('a', self.ob, lambda a: app(
                ('rec', self.name, T), lam('a', self.ob, mot), self.minor([], i), a)))

    def minor(self, ys, i):
        k = len(ys)
        return ys[i] if k == len(self.fields) else lam('Xmf'[k], self.fields[k]([], ys), lambda y: self.minor(ys + [y], i))

    def car(self, x):
        return app(C(self.name + '.0'), x)

    def mul(self, c, x, y):
        return app(C(self.name + '.1'), c, x, y)

    def unit(self, c, s):
        """结构映射 S -> c 在 s 处的值。"""
        return app(C(self.name + '.2'), c, s)

    def mk(self, X, m=None, f=None):
        """m(x, y) 是乘积；不写时取 x（只看层数时够用）。f(s) 是结构映射，只在有底环时用。"""
        c = app(C(self.name + '.mk'), X, lam('x', X, lambda x: lam('y', X, lambda y: m(x, y) if m else x)))
        return app(c, lam('s', C('S'), f)) if self.base else c


Alg, Over = Struct('Alg'), Struct('Over', True)


def pi_ring(k, hint, I, f):
    """环的乘积 Pi i : I, f i，运算逐点。"""
    return k.mk(pi(hint, I, lambda i: k.car(f(i))), lambda x, y: lam('i', I, lambda i: k.mul(f(i), app(x, i), app(y, i))),
                lambda s: lam('i', I, lambda i: k.unit(f(i), s)))


def tensor(k, a, b):
    """张量积，写成载体的乘积。"""
    return k.mk(prod(k.car(a), k.car(b)))


def colimit(k, J, B):
    """B 的余极限，照归档骨架写成 Sigma 的商（关系取 True）。"""
    S = sigma(J, lambda j: k.car(app(B, j)))
    return k.mk(app(C('Quot'), S, lam('x', S, lambda x: lam('y', S, lambda y: TRUE))))


# ====================== 热点 2：VDescent.lean 138-158、224-267 ======================


def hot2(Ba, up=None, kit=Bare):
    """归档骨架 hot2(False)：链的上界引理，再对次数归纳。a : Type<w>，B : Ba(a)。
    给了 up 就改用层变元：a : Type<v+1>，B : Type<v+1+up>，不用 rk。kit：环的写法。"""
    on = up is not None
    TA = (lambda v: kit.le(L(1, v))) if on else (lambda v: kit.ob)
    TB = (lambda v, a: kit.le(L(1 + up, v))) if on else (lambda v, a: Ba(a))
    some = lambda a: (lambda B: app(C('Nonempty'), arrow(kit.car(a), kit.car(B))))
    rel_ = lambda a: rel(kit.car(a))
    Q = lambda f: lvar(on, 'Pi', lambda v: pi('a', TA(v), lambda a: f(v, a)))
    F = lambda f: lvar(on, 'Lam', lambda v: lam('a', TA(v), lambda a: f(v, a)))
    hyp = lambda v, a, c: pi('s', rel_(a), lambda s: arrow(app(c, s), exq(TB(v, a), some(a))))

    def build(e):
        LV(e)
        kit.declare(e)
        e.axiom('toBound', Q(lambda v, a: pi('B', TB(v, a), lambda B: some(a)(B))))

        def bound(v, a, c, h):
            t, val, prf = members(rel_(a), c)
            return pi_ring(kit, 't', t, lambda x: pick(TB(v, a), some(a), app(h, val(x), prf(x))))
        e.define('chain_bound', Q(lambda v, a: pi('k', pow_(rel_(a)), lambda c: arrow(hyp(v, a, c), exq(TB(v, a), some(a))))), F(
            lambda v, a: lam('k', pow_(rel_(a)), lambda c: lam('h', hyp(v, a, c), lambda h: exists_intro(
                TB(v, a), some(a), bound(v, a, c, h), app(lapp(on, C('toBound'), v), a, bound(v, a, c, h)))))))
        e.axiom('G', arrow(NAT, kit.ob, PROP))
        G = lambda n, a: app(C('G'), n, a)
        e.axiom('G0', Q(lambda v, a: G(zero, a)))
        e.axiom('Gstep', pi('n', NAT, lambda n: Q(lambda v, a: arrow(
            pi('B', TB(v, a), lambda B: arrow(some(a)(B), G(n, B))), G(app(succ, n), a)))))
        mot = lambda n: Q(lambda v, a: G(n, a))
        e.define('isCover', pi('n', NAT, mot), rec_prop(mot, C('G0'), lambda n, ih: F(lambda v, a: app(
            lapp(on, app(C('Gstep'), n), v), a, lam('B', TB(v, a), lambda B: lam('_', some(a)(B), lambda _: app(
                lapp(on, ih, add(v, num(up))) if on else ih, B)))))))
    return build


def descent(up, test=None, kit=Bare):
    """同一处，照源码的次序写全：
      138-158 极大元引理：Zorn，链的上界是乘积（局部化代价 0），起点 B := a；
      241-256 局部引理 C：取极大的 B，三张图 B0 B1 B2 与 B 同层，B1 B2 仍在谓词里，B0 交给归纳假设；
      257-258 C 用两次，第二次用在 B 上；
      259 赋值环 V，代价 0；
      263-267 由 V 造测试环 c = (Unit, V')，它的倾斜 c^b 要在站点里，再用 hy 与忠实平坦下降（test 是 Cell 的类型；None 时省去这一段）。
    kit：环的写法。"""
    OB, X = kit.ob, kit.car
    low = lambda *gs: kit.le(lmax(*gs, *kit.extra))              # 载体不高于 gs 的环
    Ba = lambda a: low(L(up, rk(a)))
    rel_ = lambda a: rel(X(a))
    le2 = lambda a, s, t: pi('x', X(a), lambda x: pi('y', X(a), lambda y: arrow(app(s, x, y), app(t, x, y))))

    def build(e):
        c = lambda f, *xs: app(C(f), *xs)
        kit.declare(e)
        e.axiom('Chain', pi('X', T, lambda Y: arrow(arrow(Y, Y, PROP), pow_(Y), PROP)))
        maxi = lambda Y, P, r, m: And(app(P, m), pi('s', Y, lambda s: arrow(app(P, s), app(r, m, s), app(r, s, m))))
        ub = lambda Y, P, r, k, u: And(app(P, u), pi('x', Y, lambda x: arrow(app(k, x), app(r, x, u))))
        e.axiom('zorn', pi('X', T, lambda Y: pi('P', pow_(Y), lambda P: pi('r', arrow(Y, Y, PROP), lambda r: arrow(
            pi('k', pow_(Y), lambda k: arrow(pi('x', Y, lambda x: arrow(app(k, x), app(P, x))), c('Chain', Y, r, k),
                                             exq(Y, lambda u: ub(Y, P, r, k, u)))),
            exq(Y, lambda x: app(P, x)), exq(Y, lambda m: maxi(Y, P, r, m)))))))
        # good a B s：有 psi : a -> B，使 z 不被 psi 杀死，而且 s = (psi . | psi .)
        e.axiom('good', pi('a', OB, lambda a: arrow(OB, rel_(a), PROP)))
        Pl = lambda a: lam('s', rel_(a), lambda s: exq(Ba(a), lambda B: c('good', a, B, s)))
        rl = lambda a: lam('s', rel_(a), lambda s: lam('t', rel_(a), lambda t: le2(a, s, t)))
        e.axiom('good_self', pi('a', OB, lambda a: exq(rel_(a), lambda s: c('good', a, a, s))))
        prodT = lambda a, k, f: pi_ring(kit, 't', members(rel_(a), k)[0], lambda t: app(f, t))
        fam = lambda a, k: pi('t', members(rel_(a), k)[0], lambda t: Ba(a))
        famok = lambda a, k, f: pi('t', members(rel_(a), k)[0], lambda t: c('good', a, app(f, t), members(rel_(a), k)[1](t)))
        up_ = lambda a, k, f, s: And(c('good', a, prodT(a, k, f), s), pi('x', rel_(a), lambda x: arrow(app(k, x), app(rl(a), x, s))))
        e.axiom('upper', pi('a', OB, lambda a: pi('k', pow_(rel_(a)), lambda k: pi('f', fam(a, k), lambda f: arrow(
            famok(a, k, f), exq(rel_(a), lambda s: up_(a, k, f, s)))))))

        def maximal(a):
            R, P, r = rel_(a), Pl(a), rl(a)
            gd = lambda s: (lambda B: c('good', a, B, s))

            def chain(k, hk):
                S, val, prf = members(R, k)
                h = lambda t: app(hk, val(t), prf(t))
                f = lam('t', S, lambda t: pick(Ba(a), gd(val(t)), h(t)))
                fh = lam('t', S, lambda t: pick_spec(Ba(a), gd(val(t)), h(t)))
                goal = exq(R, lambda u: ub(R, P, r, k, u))
                ub2 = lambda s: pi('x', R, lambda x: arrow(app(k, x), app(r, x, s)))
                return exists_elim(R, lambda s: up_(a, k, f, s), goal, lambda s, hs: exists_intro(
                    R, lambda u: ub(R, P, r, k, u), s, split(gd(s)(prodT(a, k, f)), ub2(s), ub(R, P, r, k, s), lambda x, y: both(
                        app(P, s), ub2(s), exists_intro(Ba(a), gd(s), prodT(a, k, f), x), y), hs)), c('upper', a, k, f, fh))
            start = exists_elim(R, lambda s: gd(s)(a), exq(R, lambda s: app(P, s)), lambda s, hs: exists_intro(
                R, lambda s: app(P, s), s, exists_intro(Ba(a), gd(s), a, hs)), c('good_self', a))
            return c('zorn', R, P, r, lam('k', pow_(R), lambda k: lam('hk', pi('x', R, lambda x: arrow(app(k, x), app(P, x))), lambda hk: lam(
                'hc', c('Chain', R, r, k), lambda _: chain(k, hk)))), start)
        e.define('exists_maximal', pi('a', OB, lambda a: exq(rel_(a), lambda m: maxi(rel_(a), Pl(a), rl(a), m))), lam('a', OB, maximal))

        # 三张图与 B 同层（ValuativeDensity.lean 438-451、465-493：商的完美化；多项式环在第 2 层以上代价 0）
        e.axiom('chart', arrow(OB, OB, OB, OB, PROP))
        Bc = lambda B: low(2, rkL(B))
        Vc = lambda D: low(rkL(D))
        ch = lambda B, x, y, z: c('chart', B, x, y, z)
        e.axiom('blowup', pi('B', OB, lambda B: exq(Bc(B), lambda x: exq(Bc(B), lambda y: exq(Bc(B), lambda z: ch(B, x, y, z))))))
        inP = lambda a, m, D: exq(rel_(a), lambda s: And(c('good', a, D, s), le2(a, m, s)))
        eqP = lambda a, m, D: exq(rel_(a), lambda s: And(c('good', a, D, s), le2(a, s, m)))
        q4 = lambda f: pi('a', OB, lambda a: pi('B', OB, lambda B: pi('m', rel_(a), lambda m: pi('B0', OB, lambda x: pi(
            'B1', OB, lambda y: pi('B2', OB, lambda z: arrow(c('good', a, B, m), ch(B, x, y, z), f(a, B, m, x, y, z))))))))
        e.axiom('chart_mem', q4(lambda a, B, m, x, y, z: And(inP(a, m, y), inP(a, m, z))))
        e.axiom('H', arrow(NAT, OB, PROP))
        H = lambda n, a: c('H', n, a)
        e.axiom('Tot', arrow(OB, OB, PROP))                  # B 里 a 的像按整除全序
        e.axiom('total', pi('n', NAT, lambda n: q4(lambda a, B, m, x, y, z: arrow(
            H(n, x), eqP(a, m, y), eqP(a, m, z), c('Tot', a, B)))))
        e.axiom('H0', pi('a', OB, lambda a: H(zero, a)))
        IH = lambda n: pi('a', OB, lambda a: H(n, a))

        def local_C(n, ih, a):
            R, P, r = rel_(a), Pl(a), rl(a)
            goal = exq(Ba(a), lambda B: c('Tot', a, B))
            gd = lambda m: (lambda B: c('good', a, B, m))

            def with_B(m, mx, B, hB):
                def back(D, h):
                    """D 是图 B1 或 B2：D 在 Ba a 里，所以它的关系在谓词里，由极大性不超过 m。"""
                    body = lambda s: And(gd(s)(D), le2(a, m, s))
                    return exists_elim(R, body, eqP(a, m, D), lambda s, hs: exists_intro(
                        R, lambda s: And(gd(s)(D), le2(a, s, m)), s, split(gd(s)(D), le2(a, m, s), And(gd(s)(D), le2(a, s, m)), lambda g, l: both(
                            gd(s)(D), le2(a, s, m), g, app(mx, s, exists_intro(Ba(a), gd(s), D, g), l)), hs)), h)
                p1 = lambda x: exq(Bc(B), lambda y: exq(Bc(B), lambda z: ch(B, x, y, z)))
                p2 = lambda x, y: exq(Bc(B), lambda z: ch(B, x, y, z))

                def use(x, y, z, hc):
                    mem = c('chart_mem', a, B, m, x, y, z, hB, hc)
                    return split(inP(a, m, y), inP(a, m, z), goal, lambda h1, h2: exists_intro(
                        Ba(a), lambda B: c('Tot', a, B), B, c('total', n, a, B, m, x, y, z, hB, hc, app(ih, x), back(y, h1), back(z, h2))), mem)
                return exists_elim(Bc(B), p1, goal, lambda x, h1: exists_elim(Bc(B), lambda y: p2(x, y), goal, lambda y, h2: exists_elim(
                    Bc(B), lambda z: ch(B, x, y, z), goal, lambda z, hc: use(x, y, z, hc), h2), h1), c('blowup', B))
            mxT = lambda m: pi('s', R, lambda s: arrow(app(P, s), app(r, m, s), app(r, s, m)))
            return exists_elim(R, lambda m: maxi(R, P, r, m), goal, lambda m, hm: split(app(P, m), mxT(m), goal, lambda h, mx: exists_elim(
                Ba(a), gd(m), goal, lambda B, hB: with_B(m, mx, B, hB), h), hm), c('exists_maximal', a))
        e.define('C', pi('n', NAT, lambda n: arrow(IH(n), pi('a', OB, lambda a: exq(Ba(a), lambda B: c('Tot', a, B))))), lam(
            'n', NAT, lambda n: lam('ih', IH(n), lambda ih: lam('a', OB, lambda a: local_C(n, ih, a)))))
        e.axiom('val', arrow(OB, OB, PROP))
        e.axiom('factor', pi('a', OB, lambda a: pi('B', OB, lambda B: pi('D', OB, lambda D: arrow(
            c('Tot', a, B), c('Tot', B, D), exq(Vc(D), lambda V: c('val', a, V)))))))
        if test is None:
            e.axiom('finish', pi('n', NAT, lambda n: pi('a', OB, lambda a: pi('V', OB, lambda V: arrow(c('val', a, V), H(app(succ, n), a))))))
            last = lambda n, a, V, hV: c('finish', n, a, V, hV)
        else:
            TS = Tests(e, test)
            tilt = lambda c_: kit.mk(arrow(NAT, TS.ring(c_)))  # 倾斜：环里的一列元素
            one = lambda V: TS.mk(C('Unit'), lam('_', C('Unit'), lambda _: arrow(NAT, X(V))))  # 胞腔由 W(V) 造出
            e.axiom('Cov', arrow(OB, PROP))
            e.axiom('hy', pi('c', TS.type, lambda c_: app(C('Cov'), tilt(c_))))
            e.axiom('ff_descent', pi('n', NAT, lambda n: pi('a', OB, lambda a: pi('V', OB, lambda V: arrow(
                c('val', a, V), app(C('Cov'), tilt(one(V))), H(app(succ, n), a))))))
            last = lambda n, a, V, hV: c('ff_descent', n, a, V, hV, c('hy', one(V)))

        def step(n, ih):
            def body(a):
                goal = H(app(succ, n), a)
                tot = lambda a: (lambda B: c('Tot', a, B))
                return exists_elim(Ba(a), tot(a), goal, lambda B, hB: exists_elim(
                    Ba(B), tot(B), goal, lambda D, hD: exists_elim(Vc(D), lambda V: c('val', a, V), goal, lambda V, hV: last(
                        n, a, V, hV), c('factor', a, B, D, hB, hD)), c('C', n, ih, B)), c('C', n, ih, a))
            return lam('a', OB, body)
        e.define('isCover', pi('n', NAT, IH), rec_prop(IH, C('H0'), step))
    return build


# ====================== 热点 3：ReductionModP.lean 97-112，TestCover.lean 73-85、106-126 ======================
class Tests:
    """结构 PadicTest：Index : Type<w>，Cell : cellT Index。env 是 (R-I) 的一个实例。"""

    def __init__(self, e, cellT):
        self.fields = [lambda ps, ys: FIN, lambda ps, ys: cellT(ys[0])]
        self.cellT, self.type = cellT, C('Test')
        e.inductive(Ind('Test', [], [], Ty('t'), [Ctor('Test.mk', self.fields)]))

    def proj(self, c, k):
        mot = (lambda x: FIN) if k == 0 else (lambda x: self.cellT(self.proj(x, 0)))

        def minor(ys, fs):
            return ys[k] if not fs else lam('y', fs[0]([], ys), lambda y: minor(ys + [y], fs[1:]))
        return app(('rec', 'Test', T), lam('x', self.type, mot), minor([], self.fields), c)

    def cell(self, c, i):
        return app(self.proj(c, 1), i)

    def ring(self, c):
        return pi('i', self.proj(c, 0), lambda i: self.cell(c, i))

    def mk(self, I, W):
        return app(C('Test.mk'), I, W)


quo = lambda B, q: app(C('Quot'), B, lam('x', B, lambda x: lam('y', B, lambda y: arrow(app(q, x), app(q, y)))))


def hot3(cellT, others=False, kit=Bare):
    """归档骨架 hot3(False)：测试环的覆盖加归纳。others：另加源码里其余四种造测试环的办法。
    kit：站点里的环怎样写。胞腔在源码里本来就是裸类型的族，环结构是另外的字段，所以 Cell 不变。"""
    OB, X = kit.ob, kit.car

    def build(e):
        kit.declare(e)
        TS = Tests(e, cellT)
        S = TS.type
        Ring = e.define('Ring', arrow(S, OB), lam('c', S, lambda c: kit.mk(TS.ring(c))))
        good = lambda B: (lambda c: app(C('Nonempty'), arrow(X(B), X(app(Ring, c)))))
        e.axiom('coverGood', pi('B', OB, lambda B: pi('c', S, lambda c: good(B)(c))))
        cover = lambda B: TS.mk(pow_(X(B)), lam('q', pow_(X(B)), lambda q: quo(X(B), q)))
        e.define('exists_cover', pi('B', OB, lambda B: exq(S, good(B))),
                 lam('B', OB, lambda B: exists_intro(S, good(B), cover(B), app(C('coverGood'), B, cover(B)))))
        e.define('same', arrow(OB, OB), lam('B', OB, lambda B: B))
        if others:
            e.define('single', arrow(OB, S), lam('V', OB, lambda V: TS.mk(C('Unit'), lam('_', C('Unit'), lambda _: X(V)))))    # VDescent:60
            e.define('twist', arrow(S, S), lam('c', S, lambda c: TS.mk(TS.proj(c, 0), TS.proj(c, 1))))                        # ReductionModP:132
            sb = lambda c, p: app(C('Subtype'), TS.proj(c, 0), p)
            e.define('idem', pi('c', S, lambda c: arrow(pow_(TS.proj(c, 0)), S)), lam('c', S, lambda c: lam(                 # ConnectedComponents:123
                'p', pow_(TS.proj(c, 0)), lambda p: TS.mk(sb(c, p), lam('i', sb(c, p), lambda i: TS.cell(c, app(
                    ('rec', 'Subtype', T), TS.proj(c, 0), p, lam('_', sb(c, p), lambda _: TS.proj(c, 0)), lam(
                        'i', TS.proj(c, 0), lambda i: lam('_', app(p, i), lambda _: i)), i)))))))
            e.define('point', S, TS.mk(C('Unit'), lam('_', C('Unit'), lambda _: arrow(NAT, NAT))))                           # ProjectivePointClass:79
        e.axiom('H', arrow(NAT, OB, PROP))
        H = lambda n, B: app(C('H'), n, B)
        e.axiom('H0', pi('B', OB, lambda B: H(zero, B)))
        e.axiom('Hstep', pi('n', NAT, lambda n: pi('B', OB, lambda B: pi('D', OB, lambda D: arrow(H(n, D), H(app(succ, n), B))))))
        mot = lambda n: pi('B', OB, lambda B: H(n, B))

        def step(n, ih):
            def body(B):
                def use(c, _h):
                    R = app(C('List'), X(app(Ring, c)))
                    D = kit.mk(app(C('Quot'), R, lam('x', R, lambda x: lam('y', R, lambda y: TRUE))))
                    return app(C('Hstep'), n, B, D, app(ih, D))
                return exists_elim(S, good(B), H(app(succ, n), B), use, app(C('exists_cover'), B))
            return lam('B', OB, body)
        e.define('devissage', pi('n', NAT, mot), rec_prop(mot, C('H0'), step))
    return build


def hot3_level_field(e):
    """结构里多一个层的字段 lev : Nat，Index 与 Cell 都在 Type<lev+1>。不用限制类型。"""
    at = lambda l: Ty(L(1, l))
    fields = [lambda ps, ys: NAT, lambda ps, ys: at(ys[0]), lambda ps, ys: arrow(ys[1], at(ys[0]))]
    e.inductive(Ind('Test', [], [], Ty('t'), [Ctor('Test.mk', fields)]))
    S = C('Test')
    types = {0: lambda x: NAT, 1: lambda x: at(proj(x, 0)), 2: lambda x: arrow(proj(x, 1), at(proj(x, 0)))}

    def proj(c, k):
        def minor(ys, fs):
            return ys[k] if not fs else lam('y', fs[0]([], ys), lambda y: minor(ys + [y], fs[1:]))
        return app(('rec', 'Test', T), lam('x', S, types[k]), minor([], fields), c)
    Ring = e.define('Ring', arrow(S, FIN), lam('c', S, lambda c: pi('i', proj(c, 1), lambda i: app(proj(c, 2), i))))
    good = lambda B: (lambda c: app(C('Nonempty'), arrow(B, app(Ring, c))))
    e.axiom('coverGood', pi('B', FIN, lambda B: pi('c', S, lambda c: good(B)(c))))
    cover = lambda B: app(C('Test.mk'), rk(B), pow_(B), lam('q', pow_(B), lambda q: quo(B, q)))
    e.define('exists_cover', pi('B', FIN, lambda B: exq(S, good(B))), lam('B', FIN, lambda B: exists_intro(
        S, good(B), cover(B), app(C('coverGood'), B, cover(B)))))
    e.define('single', arrow(FIN, S), lam('V', FIN, lambda V: app(C('Test.mk'), rk(V), C('Unit'), lam('_', C('Unit'), lambda _: V))))


# ====================== 热点 4：LerayHirschBasis.lean 93-97，用 TestEnvelope.lean 70-76 ======================
def envelope(e, RT, dom, cod, on=False, kit=Bare):
    """归档骨架 envelope_lemma：forall [v] (I : Type<w>) (R : RT v I), exists E : dom -> cod, forall S, S -> Nonempty (E S)。
    E S = Pi (o : I), (R o -> Prop) -> (S -> R o) -> R o，运算逐点；多项式环与它的商省去，它们只会让层数再高几层。"""
    EE = lambda v, I, R: arrow(dom(v, I, R), cod(v, I, R))
    good = lambda v, I, R: (lambda E: pi('S', dom(v, I, R), lambda S: arrow(kit.car(S), app(C('Nonempty'), kit.car(app(E, S))))))

    def proof(v, I, R):
        D = dom(v, I, R)
        X = lambda o: kit.car(app(R, o))
        at = lambda S, f: lam('o', I, lambda o: lam('q', pow_(X(o)), lambda q: lam('f', arrow(kit.car(S), X(o)), lambda g: f(o, q, g))))
        E = lam('S', D, lambda S: kit.mk(K.env_set(X)(I, kit.car(S)), lambda x, y: at(
            S, lambda o, q, g: kit.mul(app(R, o), app(x, o, q, g), app(y, o, q, g)))))
        h = lam('S', D, lambda S: lam('x', kit.car(S), lambda x: app(C('Nonempty.intro'), kit.car(app(E, S)), at(S, lambda o, q, g: app(g, x)))))
        return exists_intro(EE(v, I, R), good(v, I, R), E, h)
    e.define('envelope', lvar(on, 'Pi', lambda v: pi('I', FIN, lambda I: pi('R', RT(v, I), lambda R: exq(EE(v, I, R), good(v, I, R))))),
             lvar(on, 'Lam', lambda v: lam('I', FIN, lambda I: lam('R', RT(v, I), lambda R: proof(v, I, R)))))
    return EE, good


def ANY(kit=Bare):
    """E 的定义域与值域：站点的一切对象。"""
    return lambda v, I, R: kit.ob


def BF(kit=Bare):
    """有界族 (I -> 站点)|<w>。"""
    return lambda v, I: Res(arrow(I, kit.ob))


def level_envelope(e, kit=Bare):
    """带层变元 s 的包络引理：R : I -> 第 s+1 层，E : 第 s+1 层 -> 第 max(rk I + 1, s + 3) 层。"""
    return envelope(e, lambda v, I: arrow(I, kit.le(L(1, v))), lambda v, I, R: kit.le(L(1, v)), lambda v, I, R: kit.le(lmax(rkL(I, 1), L(3, v))), True, kit)


def hot4(RT, on=False, cases_=False, kit=Bare):
    """归档骨架 testover('family')：对任意一族环陈述的包络引理，用在只有一个成员的族 ![B] 上，得到同一级里的覆盖。
    cases_：把 ![B] 写成递归子，动机标成 Type<rk B>，与源码的 Matrix.vecCons 更近。"""
    ONE = C('Bool') if cases_ else C('Unit')

    def build(e):
        LV(e)
        kit.declare(e)
        p = lambda B: (lambda c: arrow(kit.car(B), app(C('Nonempty'), kit.car(c))))
        goal = lambda B: exq(kit.ob, p(B))
        EE, good = envelope(e, RT, ANY(kit), ANY(kit), on, kit)
        fam = (lambda B: lam('o', ONE, lambda o: app(('rec', 'Bool', T), lam('_', ONE, lambda _: kit.le(rkL(B))), B, B, o))) if cases_ else (
            lambda B: lam('o', ONE, lambda o: B))
        e.define('cover', pi('B', kit.ob, goal), lam('B', kit.ob, lambda B: exists_elim(
            EE(None, ONE, None), good(None, ONE, None), goal(B), lambda E, h: exists_intro(kit.ob, p(B), app(E, B), app(h, B)),
            app(lapp(on, C('envelope'), rk(B)), ONE, fam(B)))))
    return build


# ====================== 热点 1：ContinuityAtlas.lean 53-55、106-134 ======================
def hot1_archived(e):
    """归档骨架 hot1()：归纳直接量在族 B : J -> Type 上。族标成有界族，E 带层函数。"""
    fam = lambda J: BF()(None, J)
    Q = e.axiom('Q', arrow(NAT, pi('J', FIN, lambda J: arrow(fam(J), PROP))))
    e.axiom('Q0', pi('J', FIN, lambda J: pi('B', fam(J), lambda B: app(Q, zero, J, B))))
    e.axiom('Qstep', pi('n', NAT, lambda n: pi('J', FIN, lambda J: pi('B', fam(J), lambda B: pi(
        "B'", fam(J), lambda B2: arrow(FIN, app(Q, n, J, B2), app(Q, app(succ, n), J, B)))))))
    EE, good = envelope(e, BF(), lambda v, I, R: Ty(rkL(R)), lambda v, I, R: Ty(lmax(rkL(I, 1), rkL(R, 2))))

    def step(n, ih):
        def body(J, B):
            B2 = lambda E: lam('j', J, lambda j: app(E, app(B, j)))
            return exists_elim(EE(None, J, B), good(None, J, B), app(Q, app(succ, n), J, B), lambda E, _h: app(
                C('Qstep'), n, J, B, B2(E), colimit(Bare, J, B), app(ih, J, B2(E))), app(C('envelope'), J, B))
        return lam('J', FIN, lambda J: lam('B', fam(J), lambda B: body(J, B)))
    mot = lambda n: pi('J', FIN, lambda J: pi('B', fam(J), lambda B: app(Q, n, J, B)))
    e.define('of_atlas', pi('n', NAT, mot), rec_prop(mot, C('Q0'), step))


def nat_of(g):
    """层函数 g 的一个上界，写成 Nat 项（各式相加）。"""
    out = None
    for c, atoms in g[1]:
        for t in [num(c)] * bool(c) + [t for t, k in atoms for _ in range(k)]:
            out = t if out is None else add(out, t)
    return out


def atlas(ell=None, users=False, kit=Bare):
    """照源码写的骨架。D j 是 Y 上的函子（层数无限，不能取 rk）；它相对仿射：对每个环 a 有环 b 表示它在 a 上的拉回。
    归纳步：B j 是 D j 在 T 上的见证（109-111），L = colimit B，R = Option.rec L B，E 由包络引理给出（112），
    新的系统 D' j = cov (D j) (E (B j))，它在 a 上的见证是 b 与 E (B j) 的张量积（125-134），这里写成乘积。
    ell(J, n, a)：见证 b 的级，只改标注；ell = None：给 IsRelAffine 与动机添层变元 v，见证在 Type<rk a + v>。
    包络引理带层变元 s：R : I -> Type<s+1>，E : Type<s+1> -> Type<max(rk I + 1, s + 3)>；见证标成 Type<w+j> 时没有公共的 s，
    改用 R : (I -> Type<w>)|<w>，E : Type<w> -> Type<w>。kit：环的写法。"""
    OB, X = kit.ob, kit.car
    on = ell is None
    fin = on or is_lv(ell(('v', 'J'), ('v', 'n'), ('v', 'a')))         # 见证的级是层函数，还是常数 w+j
    lev = (lambda v, J, n, a: L(0, rk(a), v)) if on else (lambda v, J, n, a: ell(J, n, a))
    wit = lambda *xs: kit.le(lev(*xs))
    aff = lambda v, J, n: (lambda D: pi('a', OB, lambda a: exq(wit(v, J, n, a), lambda b: app(C('Rep'), D, a, b))))
    fam = lambda J: arrow(J, C('PF'))
    sys_ = lambda v, J, n, D: pi('j', J, lambda j: aff(v, J, n)(app(D, j)))

    def build(e):
        LV(e)
        kit.declare(e)
        e.axiom('T', OB)
        e.axiom('PF', Ty(w(2)))
        e.axiom('Rep', arrow(C('PF'), OB, OB, PROP))
        e.axiom('cov', arrow(C('PF'), OB, C('PF')))
        e.axiom('covRep', pi('D', C('PF'), lambda D: pi('e', OB, lambda E: pi('a', OB, lambda a: pi('b', OB, lambda b: arrow(
            app(C('Rep'), D, a, b), app(C('Rep'), app(C('cov'), D, E), a, tensor(kit, b, E))))))))
        e.axiom('Q', pi('J', FIN, lambda J: arrow(NAT, fam(J), PROP)))
        Q = lambda J, n, D: app(C('Q'), J, n, D)
        e.axiom('Q0', pi('J', FIN, lambda J: pi('D', fam(J), lambda D: Q(J, zero, D))))
        e.axiom('Qstep', pi('J', FIN, lambda J: pi('n', NAT, lambda n: pi('D', fam(J), lambda D: pi("D'", fam(J), lambda D2: arrow(
            OB, Q(J, n, D2), Q(J, app(succ, n), D)))))))
        e.inductive(Ind('Option', [lambda ps: T], [], BIG, [Ctor('Option.none'), Ctor('Option.some', [lambda ps, ys: ps[0]])]))
        EE, good = level_envelope(e, kit) if fin else envelope(e, BF(kit), ANY(kit), ANY(kit), False, kit)

        def step(J, n, ih):
            def body(v, D, d):
                goal = Q(J, app(succ, n), D)
                Tt, s1 = C('T'), app(succ, n)
                G = wit(v, J, s1, Tt)
                Bj = lambda j: pick(G, lambda b: app(C('Rep'), app(D, j), Tt, b), app(d, j, Tt))
                B = lam('j', J, Bj)
                s = add(rk(J), nat_of(lev(v, J, s1, Tt))) if fin else None  # B j 与 L 都在 Type<s+1>
                Ss = kit.le(L(1, s)) if fin else OB
                Lc = colimit(kit, J, B)
                I = app(C('Option'), J)
                R = lam('o', I, lambda o: app(('rec', 'Option', T), J, lam('_', I, lambda _: Ss), Lc, B, o))
                v2 = add(v, add(s, num(3))) if on else None

                def use(E):
                    D2 = lam('j', J, lambda j: app(C('cov'), app(D, j), app(E, Bj(j))))

                    def d2(j, a):
                        W, W2 = wit(v, J, s1, a), wit(v2, J, n, a)
                        rep = lambda b: app(C('Rep'), app(D, j), a, b)
                        rep2 = lambda b: app(C('Rep'), app(C('cov'), app(D, j), app(E, Bj(j))), a, b)
                        return exists_elim(W, rep, exq(W2, rep2), lambda b, hb: exists_intro(
                            W2, rep2, tensor(kit, b, app(E, Bj(j))), app(C('covRep'), app(D, j), app(E, Bj(j)), a, b, hb)), app(d, j, a))
                    h2 = lam('j', J, lambda j: lam('a', OB, lambda a: d2(j, a)))
                    return app(C('Qstep'), J, n, D, D2, app(E, Lc), app(lapp(on, ih, v2), D2, h2))
                return exists_elim(EE(s, I, R), good(s, I, R), goal, lambda E, _h: use(E), app(lapp(fin, C('envelope'), s), I, R))
            return lvar(on, 'Lam', lambda v: lam('D', fam(J), lambda D: lam('d', sys_(v, J, app(succ, n), D), lambda d: body(v, D, d))))
        mot = lambda J: (lambda n: lvar(on, 'Pi', lambda v: pi('D', fam(J), lambda D: arrow(sys_(v, J, n, D), Q(J, n, D)))))
        z = lambda J: lvar(on, 'Lam', lambda v: lam('D', fam(J), lambda D: lam('_', sys_(v, J, zero, D), lambda _: app(C('Q0'), J, D))))
        e.define('of_atlas', pi('J', FIN, lambda J: pi('n', NAT, mot(J))), lam('J', FIN, lambda J: rec_prop(mot(J), z(J), lambda n, ih: step(J, n, ih))))
        if users:
            affv = lambda v: aff(v, None, None)
            # 71-77、ConnectedComponents:187：一族子函子，见证的代价是同一个常数
            V = arrow(NAT, C('PF'))
            e.define('antitone', pi('V', V, lambda V: arrow(pi('i', NAT, lambda i: affv(num(1))(app(V, i))), pi('J', FIN, lambda J: pi(
                'dd', arrow(J, NAT), lambda dd: pi('n', NAT, lambda n: Q(J, n, lam('j', J, lambda j: app(V, app(dd, j))))))))), lam(
                'V', V, lambda V: lam('ht', pi('i', NAT, lambda i: affv(num(1))(app(V, i))), lambda ht: lam('J', FIN, lambda J: lam(
                    'dd', arrow(J, NAT), lambda dd: lam('n', NAT, lambda n: app(lapp(True, app(C('of_atlas'), J, n), num(1)), lam(
                        'j', J, lambda j: app(V, app(dd, j))), lam('j', J, lambda j: app(ht, app(dd, j))))))))))
            # 63-64：与一个相对仿射的 q 复合，层变元相加
            e.axiom('push', arrow(C('PF'), C('PF')))
            e.axiom('RepQ', arrow(OB, OB, PROP))
            rq = lambda a: (lambda b: app(C('RepQ'), a, b))
            e.axiom('pushRep', pi('D', C('PF'), lambda D: pi('a', OB, lambda a: pi('x', OB, lambda x: pi('b', OB, lambda b: arrow(
                rq(a)(x), app(C('Rep'), D, x, b), app(C('Rep'), app(C('push'), D), a, b)))))))
            affq = lambda u: pi('a', OB, lambda a: exq(kit.le(L(0, rk(a), u)), rq(a)))

            def comp(u, v, D, hq, d, a):
                goal = exq(kit.le(L(0, rk(a), u, v)), lambda b: app(C('Rep'), app(C('push'), D), a, b))
                return exists_elim(kit.le(L(0, rk(a), u)), rq(a), goal, lambda x, hx: exists_elim(
                    kit.le(L(0, rk(x), v)), lambda b: app(C('Rep'), D, x, b), goal, lambda b, hb: exists_intro(
                        kit.le(L(0, rk(a), u, v)), lambda b: app(C('Rep'), app(C('push'), D), a, b), b,
                        app(C('pushRep'), D, a, x, b, hx, hb)), app(d, x)), app(hq, a))
            e.define('comp', pi('lv', NAT, lambda u: pi('lv', NAT, lambda v: pi('D', C('PF'), lambda D: arrow(
                affq(u), affv(v)(D), affv(add(u, v))(app(C('push'), D)))))), lam('lv', NAT, lambda u: lam('lv', NAT, lambda v: lam(
                    'D', C('PF'), lambda D: lam('hq', affq(u), lambda hq: lam('d', affv(v)(D), lambda d: lam(
                        'a', OB, lambda a: comp(u, v, D, hq, d, a))))))))
            # ValuativeDensity:559-572：有共同层变元的一族见证，乘积仍在站点里
            e.define('affine_cover', pi('lv', NAT, lambda v: pi('V', V, lambda V: arrow(pi('i', NAT, lambda i: affv(v)(app(V, i))), OB))), lam(
                'lv', NAT, lambda v: lam('V', V, lambda V: lam('r', pi('i', NAT, lambda i: affv(v)(app(V, i))), lambda r: pi_ring(
                    kit, 'i', NAT, lambda i: pick(kit.le(L(0, rk(C('T')), v)), lambda b: app(C('Rep'), app(V, i), C('T'), b), app(r, i, C('T'))))))))
    return build


def atlas_full(on, times=True, kit=Bare):
    """热点 1 照源码写全：atlas 之外再加两样。
      r（106 行）：q 自己相对仿射，它在 b 上的见证 x 在 Type<rk b + w>，w 是引理的另一个层变元；
      m（125-134 行）：归纳假设对每个 m 用一次，用在 h (E (B j)) -> D j 的第 m 个 Cech 对象上。
    见证分三步取，次序同 129 行的 .comp ?_ <| .comp ?R <| d ·：
      d 给 b，b 在 Type<rk a + v>；
      ?R（134 行）给 y = x × E (B j)，x 是 r 在 b 上的见证，乘积代替张量积；
      ?_（133 行，对 m 归纳）给 z：第 m+1 个投影在 b 上的见证，是先取 ?R 在 b 上的见证 y，再取第 m 个投影在 y 上的见证。
    on：添层变元，第 m 次用归纳假设时 v 换成 v + w + m 倍的 w + s + 3，对一切 j 相同；否则见证都标成 Type<w>（只用来比较文字）。
    times=False：漏掉 m 倍的 w。kit：环的写法。"""
    OB = kit.ob
    O = lambda *xs: L(0, *xs) if on else None                # 各项之和
    F = lambda *forms: kit.le(lmax(*forms)) if on else OB
    mul = lambda u, m: natrec(ONE_, lambda _: NAT, zero, lambda _n, ih: add(ih, u), m) if on else None
    c = lambda f, *xs: app(C(f), *xs)
    fam = lambda J: arrow(J, C('PF'))
    aff = lambda v, D: pi('a', OB, lambda a: exq(F(O(rk(a), v)), lambda b: c('Rep', D, a, b)))
    affq = lambda u: pi('a', OB, lambda a: exq(F(O(rk(a), u)), lambda x: c('RepQ', a, x)))
    sys_ = lambda v, J, D: pi('j', J, lambda j: aff(v, app(D, j)))
    zT = lambda u, e, m, b: F(O(rk(b), mul(u, m)), O(rk(e), mul(u, m)))
    at = lambda f, t: lapp(on, f, t)

    def build(e):
        LV(e)
        kit.declare(e)
        PF = C('PF')
        e.axiom('T', OB)
        e.axiom('PF', Ty(w(2)))
        e.axiom('Rep', arrow(PF, OB, OB, PROP))
        e.axiom('RepQ', arrow(OB, OB, PROP))
        e.axiom('RepP', arrow(PF, OB, OB, OB, PROP))
        e.axiom('RepC', arrow(PF, OB, NAT, OB, OB, PROP))
        e.axiom('cov', arrow(PF, OB, NAT, PF))
        DE = lambda f: pi('D', PF, lambda D: pi('e', OB, lambda E: f(D, E)))
        ob = lambda f: pi('b', OB, f)
        e.axiom('pRep', DE(lambda D, E: ob(lambda b: ob(lambda x: arrow(c('RepQ', b, x), c('RepP', D, E, b, tensor(kit, x, E)))))))
        e.axiom('cech0', DE(lambda D, E: ob(lambda b: c('RepC', D, E, zero, b, b))))
        e.axiom('cechS', DE(lambda D, E: pi('m', NAT, lambda m: ob(lambda b: ob(lambda y: ob(lambda z: arrow(
            c('RepP', D, E, b, y), c('RepC', D, E, m, y, z), c('RepC', D, E, app(succ, m), b, z))))))))
        e.axiom('covRep', DE(lambda D, E: pi('m', NAT, lambda m: ob(lambda a: ob(lambda b: ob(lambda y: ob(lambda z: arrow(
            c('Rep', D, a, b), c('RepP', D, E, b, y), c('RepC', D, E, m, y, z), c('Rep', c('cov', D, E, m), a, z)))))))))
        e.axiom('Q', pi('J', FIN, lambda J: arrow(NAT, fam(J), PROP)))
        Q = lambda J, n, D: c('Q', J, n, D)
        e.axiom('Q0', pi('J', FIN, lambda J: pi('D', fam(J), lambda D: Q(J, zero, D))))
        e.axiom('Qstep', pi('J', FIN, lambda J: pi('n', NAT, lambda n: pi('D', fam(J), lambda D: pi("D'", arrow(NAT, fam(J)), lambda D2: arrow(
            OB, pi('m', NAT, lambda m: Q(J, n, app(D2, m))), Q(J, app(succ, n), D)))))))
        e.inductive(Ind('Option', [lambda ps: T], [], BIG, [Ctor('Option.none'), Ctor('Option.some', [lambda ps, ys: ps[0]])]))
        EE, good = level_envelope(e, kit) if on else envelope(e, BF(kit), ANY(kit), ANY(kit), False, kit)

        def through(u, r, D, E, b, goal, k):
            """?R：r 在 b 上的见证 x，y = x × E；k(y, RepP D E b y)。"""
            return exists_elim(F(O(rk(b), u)), lambda x: c('RepQ', b, x), goal, lambda x, hx: k(
                tensor(kit, x, E), c('pRep', D, E, b, x, hx)), app(r, b))

        # ?_：对 m 归纳，第 m 个投影在每个 b 上有见证
        def proj_step(u, r, D, E, m, ih):
            def body(b):
                W, p = zT(u, E, app(succ, m), b), lambda z: c('RepC', D, E, app(succ, m), b, z)
                return through(u, r, D, E, b, exq(W, p), lambda y, hy: exists_elim(
                    zT(u, E, m, y), lambda z: c('RepC', D, E, m, y, z), exq(W, p), lambda z, hz: exists_intro(
                        W, p, z, c('cechS', D, E, m, b, y, z, hy, hz)), app(ih, y)))
            return lam('b', OB, body)
        pm = lambda u, D, E: (lambda m: pi('b', OB, lambda b: exq(zT(u, E, m, b), lambda z: c('RepC', D, E, m, b, z))))
        e.define('proj', lvar(on, 'Pi', lambda u: arrow(affq(u), DE(lambda D, E: pi('m', NAT, pm(u, D, E))))), lvar(on, 'Lam', lambda u: lam(
            'r', affq(u), lambda r: lam('D', PF, lambda D: lam('e', OB, lambda E: rec_prop(pm(u, D, E), lam('b', OB, lambda b: exists_intro(
                zT(u, E, zero, b), lambda z: c('RepC', D, E, zero, b, z), b, c('cech0', D, E, b))), lambda m, ih: proj_step(u, r, D, E, m, ih)))))))

        def step(u, r, J, n, ih):
            def body(v, D, d):
                goal = Q(J, app(succ, n), D)
                Tt, G = C('T'), F(O(rk(C('T')), v))
                Bj = lambda j: pick(G, lambda b: c('Rep', app(D, j), Tt, b), app(d, j, Tt))
                B = lam('j', J, Bj)
                s = add(add(rk(J), rk(Tt)), v) if on else None
                Ss = kit.le(L(1, s)) if on else OB
                Lc, I = colimit(kit, J, B), app(C('Option'), J)
                R = lam('o', I, lambda o: app(('rec', 'Option', T), J, lam('_', I, lambda _: Ss), Lc, B, o))

                def use(E):
                    D2 = lambda m: lam('j', J, lambda j: c('cov', app(D, j), app(E, Bj(j)), m))
                    v2 = lambda m: add(add(v, add(u, mul(u, m)) if times else u), add(s, num(3))) if on else None

                    def wit(m, j, a):
                        Dj, Ej = app(D, j), app(E, Bj(j))
                        W, p = F(O(rk(a), v2(m))), lambda z: c('Rep', c('cov', Dj, Ej, m), a, z)
                        return exists_elim(F(O(rk(a), v)), lambda b: c('Rep', Dj, a, b), exq(W, p), lambda b, hb: through(
                            u, r, Dj, Ej, b, exq(W, p), lambda y, hy: exists_elim(
                                zT(u, Ej, m, y), lambda z: c('RepC', Dj, Ej, m, y, z), exq(W, p), lambda z, hz: exists_intro(
                                    W, p, z, c('covRep', Dj, Ej, m, a, b, y, z, hb, hy, hz)), app(at(C('proj'), u), r, Dj, Ej, m, y))), app(d, j, a))
                    return c('Qstep', J, n, D, lam('m', NAT, D2), app(E, Lc), lam('m', NAT, lambda m: app(at(ih, v2(m)), D2(m), lam(
                        'j', J, lambda j: lam('a', OB, lambda a: wit(m, j, a))))))
                return exists_elim(EE(s, I, R), good(s, I, R), goal, lambda E, _h: use(E), app(at(C('envelope'), s), I, R))
            return lvar(on, 'Lam', lambda v: lam('D', fam(J), lambda D: lam('d', sys_(v, J, D), lambda d: body(v, D, d))))
        mot = lambda J: (lambda n: lvar(on, 'Pi', lambda v: pi('D', fam(J), lambda D: arrow(sys_(v, J, D), Q(J, n, D)))))
        z0 = lambda J: lvar(on, 'Lam', lambda v: lam('D', fam(J), lambda D: lam('_', sys_(v, J, D), lambda _: c('Q0', J, D))))
        e.define('of_atlas', lvar(on, 'Pi', lambda u: arrow(affq(u), pi('J', FIN, lambda J: pi('n', NAT, mot(J))))), lvar(on, 'Lam', lambda u: lam(
            'r', affq(u), lambda r: lam('J', FIN, lambda J: rec_prop(mot(J), z0(J), lambda n, ih: step(u, r, J, n, ih))))))
    return build


def grid(name, builds, expect=()):
    good = [k for k, b in builds.items() if run(b)[0] is not None]
    ok = sorted(good) == sorted(expect)
    RESULTS.append(ok)
    print('%s  %-66s %d 种标法，通过 %d%s' % ('ok  ' if ok else 'FAIL', name, len(builds), len(good), '：' + '、'.join(good) if good else ''))


if __name__ == '__main__':
    Bup = lambda c: (lambda a: Ty(L(c, rk(a))))
    print('== 热点 2（VDescent.lean 138-158、224-267）==')
    same_text('归档骨架 hot2，标注：a : Type<w>，B : Type<rk a + 2>', hot2(Bup(2)), K.hot2(False))
    case('    证书：B : Type<rk a + 2>', hot2(Bup(2)), True)
    case('    少一层：B : Type<rk a + 1>', hot2(Bup(1)), False, reason='rk a')
    grid('    常数级：B : Type<g>', {show_grade(g): hot2(lambda a, g=g: Ty(g)) for g in [(0, 1), (0, 3), (0, 9)] + [w(j) for j in range(5)]})
    same_text('同一骨架，改用层变元：a : Type<v+1>，B : Type<v+3>', hot2(None, 2), K.hot2(False))
    case('    层变元，每步加 2', hot2(None, 2), True)
    case('    层变元，每步加 1', hot2(None, 1), False)
    case('照源码写全（极大元、三张图、C 用两次、赋值环），到测试环以前', descent(2), True)
    case('    少一层', descent(1), False, reason='rk a')
    free, res = (lambda I: arrow(I, FIN)), (lambda I: Res(arrow(I, FIN)))
    case('    连同测试环，Cell : Index -> Type<w>', descent(2, free), False)
    case('    连同测试环，Cell : (Index -> Type<w>)|<w>', descent(2, res), True)

    print('\n== 热点 3（ReductionModP.lean 97-112，TestCover.lean 73-126）==')
    same_text('归档骨架 hot3，Cell : (Index -> Type<w>)|<w>', hot3(res), K.hot3(False))
    case('    证书：Test : Type<w+1>，Ring c : Type<w>', hot3(res), True, {'t': w(1)})
    case('    连同源码里另外四种造测试环的办法', hot3(res, True), True, {'t': w(1)})
    cells = {show_grade(g): (lambda I, g=g: arrow(I, Ty(g))) for g in [(0, 1), (0, 4)] + [w(j) for j in range(5)]}
    for c in range(1, 6):
        cells['rk I+%d' % c] = lambda I, c=c: arrow(I, Ty(L(c, rk(I))))
        cells['2 rk I+%d' % c] = lambda I, c=c: arrow(I, Ty(L(c, (rk(I), 2))))
    grid('    只改标注：Cell : Index -> Type<l>，l 可含 rk Index', {k: hot3(f, True) for k, f in cells.items()})
    case('    结构里添一个层的字段', hot3_level_field, True, {'t': w(1)})

    print('\n== 热点 4（LerayHirschBasis.lean 93-97）==')
    testover = archived('toys2.py', 'testover', {'ONE': C('Unit'), 'Tg': Ty('g'), 'B2': C('Bool')})('family')
    same_text("归档骨架 testover('family')，R : (J -> Type<w>)|<w>", hot4(BF()), testover)
    case('    证书：E : Type<w> -> Type<w>', hot4(BF()), True)
    case('    ![B] 写成递归子，动机 Type<rk B>', hot4(BF(), cases_=True), True)
    fams = {show_grade(g): (lambda v, I, g=g: arrow(I, Ty(g))) for g in [(0, 1), (0, 4)] + [w(j) for j in range(5)]}
    for c in range(1, 6):
        fams['rk J+%d' % c] = lambda v, I, c=c: arrow(I, Ty(L(c, rk(I))))
    grid('    只改标注：R : J -> Type<l>，l 可含 rk J', {k: hot4(f) for k, f in fams.items()})
    lvf = lambda v, I: arrow(I, Ty(L(1, v)))
    same_text('    引理添层变元 v，R : J -> Type<v+1>', hot4(lvf, True), testover)
    case('    同上', hot4(lvf, True), True)

    print('\n== 热点 1（ContinuityAtlas.lean 53-55、106-134）==')
    same_text('归档骨架 hot1，族标成有界族，E 带层函数', hot1_archived, K.hot1())
    case('    它通过；但归档骨架直接量在族 B 上，源码不是这样', hot1_archived, True)
    same_text('照源码写的骨架：添层变元 v 与只改标注，擦掉以后相同', atlas(), atlas(lambda J, n, a: OMEGA))
    case('    添层变元：见证 b : Type<rk a + v>，动机 forall v', atlas(), True)
    case('    连同下游三种用法（子函子族、与 q 复合、共同层变元的乘积）', atlas(users=True), True)
    same_text('照源码写全（q 的可表示性 r，Cech 次数 m）：两种标法擦掉以后相同', atlas_full(True), atlas_full(False))
    case('    添层变元：第 m 次用归纳假设时 v 换成 v + w + m 倍的 w + s + 3', atlas_full(True), True)
    case('    漏掉 m 倍的 w', atlas_full(True, False), False)
    lev = {'w': lambda J, n, a: OMEGA, 'w+1': lambda J, n, a: w(1), 'w+2': lambda J, n, a: w(2)}
    for c in (0, 1, 4, 9):
        lev['rk a+%d' % c] = lambda J, n, a, c=c: L(c, rk(a))
        lev['rk a+rk J+rk T+%d' % c] = lambda J, n, a, c=c: L(c, rk(a), rk(J), rk(C('T')))
        for k in (1, 2, 5):
            lev['rk a+%d+%dn' % (c, k)] = lambda J, n, a, c=c, k=k: L(c, rk(a), (n, k))
            lev['%d(rk a+rk J)+%d+%dn' % (k + 1, c, k)] = lambda J, n, a, c=c, k=k: L(c, (rk(a), k + 1), (rk(J), k + 1), (n, k))
    grid('    只改标注：见证 b : Type<l>，l 可含 J、n、a', {k: atlas(f) for k, f in lev.items()})

    print('\n== 环写成打包的结构（载体加一个运算）：站点的对象是 Alg，标成 l 就是 Alg|<l> ==')
    A2 = lambda c: (lambda a: Alg.le(L(c, rk(a))))
    case('热点 2：B : Alg|<rk a + 2>', hot2(A2(2), kit=Alg), True)
    case('    少一层', hot2(A2(1), kit=Alg), False)
    case('    照源码写全，连同测试环', descent(2, res, Alg), True)
    AS = lambda c, *t: (lambda a: Over.le(lmax(L(c, rk(a)), *t)))
    case('    固定的环 S 上的代数（多一个字段 S -> 载体）：级 max(rk a + 2, rk S)', hot2(AS(2, *Over.extra), kit=Over), True)
    case('        少一层：max(rk a + 1, rk S)', hot2(AS(1, *Over.extra), kit=Over), False)
    case('        漏掉 rk S', hot2(AS(2), kit=Over), False)
    case('        照源码写全，到测试环以前', descent(2, None, Over), True)
    case('热点 3：Cell : (Index -> Type<w>)|<w>，五种造测试环的办法', hot3(res, True, Alg), True, {'t': w(1)})
    case('    Cell : Index -> Type<w>', hot3(free, True, Alg), False)
    case('热点 4：R : (J -> Alg)|<w>', hot4(BF(Alg), kit=Alg), True)
    case('    ![B] 写成递归子，动机 Alg|<rk B>', hot4(BF(Alg), cases_=True, kit=Alg), True)
    case('    R : J -> Alg', hot4(lambda v, I: arrow(I, Alg.ob), kit=Alg), False)
    case('    层变元 v，R : J -> Alg|<v+1>', hot4(lambda v, I: arrow(I, Alg.le(L(1, v))), True, kit=Alg), True)
    case('热点 1：层变元，连同下游三种用法', atlas(users=True, kit=Alg), True)
    case('    只改标注：见证 b : Alg', atlas(lambda J, n, a: OMEGA, kit=Alg), False)
    case('    照源码写全', atlas_full(True, kit=Alg), True)
    case('    漏掉 m 倍的 w', atlas_full(True, False, Alg), False)
    finish('条骨架与核对')
