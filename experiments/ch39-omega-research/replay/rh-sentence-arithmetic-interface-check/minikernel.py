#!/usr/bin/env python3
"""自写的小型依赖类型检查器（只用标准库）。它不是 Lean。

理论：Sort 0 = Prop，Sort 1 = Type，Sort 2 = Type 1，...；Π（Prop 非直谓，imax 规则）、λ、应用；
δ（展开定义）、β、ι（Nat.rec、Bool.rec）。
常量只有：Nat zero succ Nat.rec、Bool false true Bool.rec、Eq refl Eq.rec（只到 Prop）、
And/Or/Exists/False/True 的引入与到 Prop 的消去。没有公理，没有证明无关性，没有 η，没有 K，没有 Nat 字面量。
这些规则都是 Lean 4 类型论规则的一部分；所以这里通过的项在 Lean 的类型论里也良类型
（最后一句是对 Lean 类型论的判断，只凭记忆，没有用 Lean 核对）。

局部无名表示：约束变元用 de Bruijn 下标，自由变元有唯一编号，类型存在 FV 表中。项做了 hash-consing。
可信部分：infer、conv、whnf_core、define。其余是写项的辅助函数，写错只会被 define 拒绝。
"""
import sys
sys.setrecursionlimit(200000)


class KernelError(Exception):
    pass


class Tm:
    __slots__ = ('tag', 'x', 'y', 'loose', 'uid', 'hasf')


_tab = {}


def mk(tag, x=None, y=None):
    key = (tag, x.uid if isinstance(x, Tm) else x, y.uid if isinstance(y, Tm) else y)
    t = _tab.get(key)
    if t is not None:
        return t
    t = Tm()
    t.tag, t.x, t.y, t.uid = tag, x, y, len(_tab)
    if tag == 'b':
        t.loose, t.hasf = x + 1, False
    elif tag == 'f':
        t.loose, t.hasf = 0, True
    elif tag in ('s', 'c'):
        t.loose, t.hasf = 0, False
    elif tag == 'a':
        t.loose, t.hasf = max(x.loose, y.loose), x.hasf or y.hasf
    else:  # 'l' / 'p'
        t.loose, t.hasf = max(x.loose, y.loose - 1, 0), x.hasf or y.hasf
    _tab[key] = t
    return t


def Sort(n): return mk('s', n)
PROP, TYPE = Sort(0), Sort(1)
def Const(n): return mk('c', n)


FV = {}          # 自由变元编号 -> (类型, 名字)
def fvar(ty, hint='x'):
    i = len(FV)
    FV[i] = (ty, hint)
    return mk('f', i)


def app(f, *args):
    for a in args:
        f = mk('a', f, a)
    return f


def inst(t, v, d=0, memo=None):
    """把下标 d 的约束变元换成 v（v 没有悬空下标），更大的下标减一。"""
    if t.loose <= d:
        return t
    if memo is None:
        memo = {}
    key = (t.uid, d)
    r = memo.get(key)
    if r is not None:
        return r
    if t.tag == 'b':
        r = v if t.x == d else mk('b', t.x - 1)
    elif t.tag == 'a':
        r = mk('a', inst(t.x, v, d, memo), inst(t.y, v, d, memo))
    else:
        r = mk(t.tag, inst(t.x, v, d, memo), inst(t.y, v, d + 1, memo))
    memo[key] = r
    return r


def abstr(t, fv, d=0, memo=None):
    """把自由变元 fv 换成下标 d 的约束变元。"""
    if not t.hasf:
        return t
    if memo is None:
        memo = {}
    key = (t.uid, d)
    r = memo.get(key)
    if r is not None:
        return r
    if t.tag == 'f':
        r = mk('b', d) if t is fv else t
    elif t.tag == 'a':
        r = mk('a', abstr(t.x, fv, d, memo), abstr(t.y, fv, d, memo))
    else:
        r = mk(t.tag, abstr(t.x, fv, d, memo), abstr(t.y, fv, d + 1, memo))
    memo[key] = r
    return r


def Lam(A, f, hint='x'):
    x = fvar(A, hint)
    return mk('l', A, abstr(f(x), x))


def Pi(A, f, hint='x'):
    x = fvar(A, hint)
    return mk('p', A, abstr(f(x), x))


def arrow(*ts):
    r = ts[-1]
    for A in reversed(ts[:-1]):
        r = mk('p', A, r)
    return r


ENV = {}         # 名字 -> (类型, 值或 None, 序号)
def spine(t):
    args = []
    while t.tag == 'a':
        args.append(t.y)
        t = t.x
    args.reverse()
    return t, args


def beta(f, args):
    i = 0
    while i < len(args) and f.tag == 'l':
        f = inst(f.y, args[i])
        i += 1
    return app(f, *args[i:])


NAT, ZERO, SUCC = Const('Nat'), Const('zero'), Const('succ')
BOOL, FF, TT = Const('Bool'), Const('false'), Const('true')


_wc = {}
def whnf_core(t):
    """β 与 ι；ι 的主前提用 whnf（可以展开定义）。不展开头部的定义。"""
    r = _wc.get(t.uid)
    if r is not None:
        return r
    t0 = t
    while True:
        h, args = spine(t)
        if h.tag == 'l' and args:
            t = beta(h, args)
            continue
        if h.tag == 'c' and h.x in ('Nat.rec0', 'Nat.rec1') and len(args) >= 4:
            C, z, s, n = args[:4]
            nh, na = spine(whnf(n))
            if nh is ZERO and not na:
                t = app(z, *args[4:])
                continue
            if nh is SUCC and len(na) == 1:
                t = beta(s, [na[0], app(h, C, z, s, na[0])] + args[4:])
                continue
        if h.tag == 'c' and h.x in ('Bool.rec0', 'Bool.rec1') and len(args) >= 4:
            C, f, tr, b = args[:4]
            bv = whnf(b)
            if bv is FF:
                t = app(f, *args[4:])
                continue
            if bv is TT:
                t = app(tr, *args[4:])
                continue
        break
    _wc[t0.uid] = t
    return t


def unfold(t):
    h, args = spine(t)
    if h.tag == 'c':
        val = ENV[h.x][1]
        if val is not None:
            return beta(val, args)
    return None


_wh = {}
def whnf(t):
    r = _wh.get(t.uid)
    if r is not None:
        return r
    t0 = t
    while True:
        t = whnf_core(t)
        u = unfold(t)
        if u is None:
            break
        t = u
    _wh[t0.uid] = t
    return t


_cv = {}
def conv(t, u):
    if t is u:
        return True
    key = (t.uid, u.uid)
    r = _cv.get(key)
    if r is not None:
        return r
    r = _conv(t, u)
    _cv[key] = r
    return r


def _conv(t, u):
    t, u = whnf_core(t), whnf_core(u)
    if t is u:
        return True
    if t.tag == u.tag and t.tag in ('l', 'p'):
        if not conv(t.x, u.x):
            return False
        x = fvar(t.x)
        return conv(inst(t.y, x), inst(u.y, x))
    ht, at = spine(t)
    hu, au = spine(u)
    if ht is hu and len(at) == len(au) and at:
        if all(conv(a, b) for a, b in zip(at, au)):
            return True
    vt = ENV[ht.x] if ht.tag == 'c' else (None, None, -1)
    vu = ENV[hu.x] if hu.tag == 'c' else (None, None, -1)
    if vt[1] is None and vu[1] is None:
        return False
    # 先展开后定义的那个；同一个常量就两边都展开
    if vt[1] is not None and (vu[1] is None or vt[2] >= vu[2]):
        nt = unfold(t)
        if vu[1] is not None and vt[2] == vu[2]:
            return conv(nt, unfold(u))
        return conv(nt, u)
    return conv(t, unfold(u))


_inf = {}
def infer(t):
    r = _inf.get(t.uid)
    if r is not None:
        return r
    if t.loose:
        raise KernelError("loose bound variable")
    k = t.tag
    if k == 's':
        r = Sort(t.x + 1)
    elif k == 'f':
        r = FV[t.x][0]
    elif k == 'c':
        r = ENV[t.x][0]
    elif k == 'a':
        fty = whnf(infer(t.x))
        if fty.tag != 'p':
            raise KernelError("applying a non-function: " + show(t.x) + " : " + show(fty))
        aty = infer(t.y)
        if not conv(aty, fty.x):
            raise KernelError("argument type mismatch\n  term     " + show(t.y) + "\n  has type " + show(aty)
                              + "\n  expected " + show(fty.x) + "\n  in       " + show(t)[:300])
        r = inst(fty.y, t.y)
    elif k == 'l':
        sort_of(t.x)
        x = fvar(t.x)
        bt = infer(inst(t.y, x))
        r = mk('p', t.x, abstr(bt, x))
    else:
        s1 = sort_of(t.x)
        x = fvar(t.x)
        s2 = sort_of(inst(t.y, x))
        r = Sort(0 if s2 == 0 else max(s1, s2))
    _inf[t.uid] = r
    return r


def sort_of(A):
    s = whnf(infer(A))
    if s.tag != 's':
        raise KernelError("not a type: " + show(A))
    return s.x


def axiom_const(name, ty):
    """只用于第 1 段注释里列出的归纳类型的构造子与递归子。"""
    sort_of(ty)
    ENV[name] = (ty, None, len(ENV))
    return Const(name)


DECLS = []
def define(name, ty, val):
    """可信入口：val 必须是闭项，类型与 ty 可转换。"""
    if name in ENV:
        raise KernelError("duplicate " + name)
    if ty.hasf or val.hasf:
        raise KernelError(name + ": free variables in a closed declaration")
    sort_of(ty)
    got = infer(val)
    if not conv(got, ty):
        raise KernelError(name + ": type mismatch\n  got      " + show(got) + "\n  expected " + show(ty))
    ENV[name] = (ty, val, len(ENV))
    DECLS.append(name)
    return Const(name)


def show(t, names=()):
    if t.tag == 'b':
        return names[t.x] if t.x < len(names) else '#%d' % (t.x - len(names))
    if t.tag == 'f':
        return '%s_%d' % (FV[t.x][1], t.x)
    if t.tag == 's':
        return {0: 'Prop', 1: 'Type'}.get(t.x, 'Sort%d' % t.x)
    if t.tag == 'c':
        return t.x
    if t.tag == 'a':
        h, a = spine(t)
        return '(' + ' '.join([show(h, names)] + [show(b, names) for b in a]) + ')'
    n = 'v%d' % len(names)
    return '(%s%s:%s, %s)' % ('λ' if t.tag == 'l' else 'Π', n, show(t.x, names), show(t.y, (n,) + tuple(names)))


# ---------------------------------------------------------------- 归纳类型
axiom_const('Nat', TYPE); axiom_const('zero', NAT); axiom_const('succ', arrow(NAT, NAT))
axiom_const('Bool', TYPE); axiom_const('false', BOOL); axiom_const('true', BOOL)
for u in (0, 1):
    axiom_const('Nat.rec%d' % u, Pi(arrow(NAT, Sort(u)), lambda C: arrow(
        app(C, ZERO), Pi(NAT, lambda n: arrow(app(C, n), app(C, app(SUCC, n)))), Pi(NAT, lambda n: app(C, n)))))
    axiom_const('Bool.rec%d' % u, Pi(arrow(BOOL, Sort(u)), lambda C: arrow(
        app(C, FF), app(C, TT), Pi(BOOL, lambda b: app(C, b)))))
EQ = axiom_const('Eq', Pi(TYPE, lambda A: arrow(A, A, PROP)))
REFL = axiom_const('refl', Pi(TYPE, lambda A: Pi(A, lambda a: app(EQ, A, a, a))))
# Eq.rec 只取动机不依赖等式证明、到 Prop 的情形，即 Eq.subst
SUBST = axiom_const('Eq.subst', Pi(TYPE, lambda A: Pi(arrow(A, PROP), lambda M: Pi(A, lambda a: Pi(A, lambda b:
        arrow(app(EQ, A, a, b), app(M, a), app(M, b)))))))
FALSE = axiom_const('False', PROP)
FELIM = axiom_const('False.elim', Pi(PROP, lambda C: arrow(FALSE, C)))
TRUE = axiom_const('True', PROP)
TRIV = axiom_const('trivial', TRUE)
AND = axiom_const('And', arrow(PROP, PROP, PROP))
ANDI = axiom_const('And.intro', Pi(PROP, lambda A: Pi(PROP, lambda B: arrow(A, B, app(AND, A, B)))))
ANDL = axiom_const('And.left', Pi(PROP, lambda A: Pi(PROP, lambda B: arrow(app(AND, A, B), A))))
ANDR = axiom_const('And.right', Pi(PROP, lambda A: Pi(PROP, lambda B: arrow(app(AND, A, B), B))))
OR = axiom_const('Or', arrow(PROP, PROP, PROP))
ORL = axiom_const('Or.inl', Pi(PROP, lambda A: Pi(PROP, lambda B: arrow(A, app(OR, A, B)))))
ORR = axiom_const('Or.inr', Pi(PROP, lambda A: Pi(PROP, lambda B: arrow(B, app(OR, A, B)))))
ORE = axiom_const('Or.elim', Pi(PROP, lambda A: Pi(PROP, lambda B: Pi(PROP, lambda C:
        arrow(app(OR, A, B), arrow(A, C), arrow(B, C), C)))))
EX = axiom_const('Exists', Pi(TYPE, lambda A: arrow(arrow(A, PROP), PROP)))
EXI = axiom_const('Exists.intro', Pi(TYPE, lambda A: Pi(arrow(A, PROP), lambda P: Pi(A, lambda w:
        arrow(app(P, w), app(EX, A, P))))))
EXE = axiom_const('Exists.elim', Pi(TYPE, lambda A: Pi(arrow(A, PROP), lambda P: Pi(PROP, lambda C:
        arrow(app(EX, A, P), Pi(A, lambda w: arrow(app(P, w), C)), C)))))
BASE = list(ENV)
NOT = define('Not', arrow(PROP, PROP), Lam(PROP, lambda A: arrow(A, FALSE)))


# ---------------------------------------------------------------- 写项的辅助函数（不可信）
def S(n): return app(SUCC, n)
ONE, TWO = S(ZERO), S(S(ZERO))
def Not(A): return app(NOT, A)
def head_as(t, name):
    """把 t 展开到头部是常量 name 的形式，返回参数。"""
    while True:
        t = whnf_core(t)
        h, a = spine(t)
        if h.tag == 'c' and h.x == name:
            return a
        t = unfold(t)
        if t is None:
            raise KernelError("cannot expose " + name)
def eq(a, b): return app(EQ, infer(a), a, b)
def rfl(a): return app(REFL, infer(a), a)
def subst(h, M, p):
    A, a, b = head_as(infer(h), 'Eq')
    return app(SUBST, A, Lam(A, M), a, b, h, p)
def sym(h):
    A, a, b = head_as(infer(h), 'Eq')
    return app(SUBST, A, Lam(A, lambda x: app(EQ, A, x, a)), a, b, h, app(REFL, A, a))
def trans(h, *hs):
    for g in hs:
        A, a, b = head_as(infer(h), 'Eq')
        _, b2, c = head_as(infer(g), 'Eq')
        h = app(SUBST, A, Lam(A, lambda x: app(EQ, A, a, x)), b2, c, g, h)
    return h
def cong(f, h):
    A, a, b = head_as(infer(h), 'Eq')
    B = infer(f(a))
    return app(SUBST, A, Lam(A, lambda x: app(EQ, B, f(a), f(x))), a, b, h, app(REFL, B, f(a)))
def andI(p, q): return app(ANDI, infer(p), infer(q), p, q)
def andl(h): return app(ANDL, *head_as(infer(h), 'And'), h)
def andr(h): return app(ANDR, *head_as(infer(h), 'And'), h)
def inl(p, B): return app(ORL, infer(p), B, p)
def inr(A, q): return app(ORR, A, infer(q), q)
def orE(h, C, f, g):
    A, B = head_as(infer(h), 'Or')
    return app(ORE, A, B, C, h, Lam(A, f), Lam(B, g))
def Ex(A, P): return app(EX, A, Lam(A, P))
def exI(A, P, w, p): return app(EXI, A, Lam(A, P), w, p)
def exE(h, C, f):
    A, P = head_as(infer(h), 'Exists')
    return app(EXE, A, P, C, h, Lam(A, lambda w: Lam(beta(P, [w]), lambda p: f(w, p))))
def absurd(C, f): return app(FELIM, C, f)
def natrec(C, z, s, n):
    """C(n):Prop；s(n, ih)"""
    return app(Const('Nat.rec0'), Lam(NAT, C), z,
               Lam(NAT, lambda k: Lam(C(k), lambda ih: s(k, ih))), n)
def natcases(C, z, s, n): return natrec(C, z, lambda k, ih: s(k), n)
def boolcases(C, f, t, b): return app(Const('Bool.rec0'), Lam(BOOL, C), f, t, b)
def Lams(tys, f):
    """tys 是函数列表：第 i 个接受前面的变元，返回类型。"""
    def go(i, xs):
        if i == len(tys):
            return f(*xs)
        return Lam(tys[i](*xs), lambda x: go(i + 1, xs + [x]))
    return go(0, [])
def Pis(tys, f):
    def go(i, xs):
        if i == len(tys):
            return f(*xs)
        return Pi(tys[i](*xs), lambda x: go(i + 1, xs + [x]))
    return go(0, [])
def theorem(name, tys, concl, proof):
    """name : Π tys, concl := λ tys, proof；类型一定要是命题。"""
    T = Pis(tys, concl)
    if sort_of(T) != 0:
        raise KernelError(name + " is not a proposition")
    c = define(name, T, Lams(tys, proof))
    return lambda *a: app(c, *a)
def definition(name, tys, result, body):
    c = define(name, Pis(tys, lambda *a: result), Lams(tys, body))
    return lambda *a: app(c, *a)
