#!/usr/bin/env python3
"""第 6 节与第 9.2 节：最小版本的变换 soundPA。

输入：fol.py 里 PA 的推导对象。输出：minikernel.py 的闭项，类型是 σ†（否定翻译，量词直接跑遍 Nat）。
不经过任何集合、模型 D、SD 或 eqv。每条规则的译法见 interface-proof.md 第 6.3 节。
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fol
import pa_lemmas as P
import minikernel as K
from minikernel import NAT, ZERO, PROP, FALSE, AND, ANDI, app, arrow, Lam, Pi, Not, theorem, fvar, mk, abstr, define, infer, conv, sort_of, Const, ENV
import l0_check as L

# ================================================================ 6.2 稳定性组合子
stab_false = theorem('stab_false', [lambda: Not(Not(FALSE))], lambda h: FALSE, lambda h: app(h, Lam(FALSE, lambda x: x)))
stab_not = theorem('stab_not', [lambda: PROP, lambda A: Not(Not(Not(A)))], lambda A, h: Not(A),
                   lambda A, h: Lam(A, lambda a: app(h, Lam(Not(A), lambda n: app(n, a)))))
ST = lambda A: arrow(Not(Not(A)), A)
stab_and = theorem('stab_and', [lambda: PROP, lambda A: PROP, lambda A, B: ST(A), lambda A, B, sa: ST(B),
                                lambda A, B, sa, sb: Not(Not(app(AND, A, B)))], lambda A, B, sa, sb, h: app(AND, A, B),
                   lambda A, B, sa, sb, h: app(ANDI, A, B,
                       app(sa, Lam(Not(A), lambda n: app(h, Lam(app(AND, A, B), lambda p: app(n, K.andl(p)))))),
                       app(sb, Lam(Not(B), lambda n: app(h, Lam(app(AND, A, B), lambda p: app(n, K.andr(p))))))))
stab_imp = theorem('stab_imp', [lambda: PROP, lambda A: PROP, lambda A, B: ST(B), lambda A, B, sb: Not(Not(arrow(A, B)))],
                   lambda A, B, sb, h: arrow(A, B),
                   lambda A, B, sb, h: Lam(A, lambda a: app(sb, Lam(Not(B), lambda n: app(h, Lam(arrow(A, B), lambda f: app(n, app(f, a))))))))
NP = arrow(NAT, PROP)
stab_all = theorem('stab_all', [lambda: NP, lambda F: Pi(NAT, lambda n: ST(app(F, n))), lambda F, s: Not(Not(Pi(NAT, lambda n: app(F, n))))],
                   lambda F, s, h: Pi(NAT, lambda n: app(F, n)),
                   lambda F, s, h: Lam(NAT, lambda a: app(s, a, Lam(Not(app(F, a)), lambda n: app(
                       h, Lam(Pi(NAT, lambda n: app(F, n)), lambda f: app(n, app(f, a))))))))

# ================================================================ 6.1 翻译 †；自由变元用全局的 fvar 表示
_v = {}
def var(n):
    if n not in _v: _v[n] = fvar(NAT, n)
    return _v[n]
_letters = {}                      # 模式字母 -> (谓词, 稳定性假设)
def letter(name, ar):
    if name not in _letters:
        p = fvar(arrow(*([NAT] * ar + [PROP])), name)
        def st(xs): return ST(app(p, *xs)) if len(xs) == ar else Pi(NAT, lambda x: st(xs + [x]))
        _letters[name] = (p, fvar(st([]), 'stab'), ar)
    return _letters[name]
_tm = {}
def tm(t):
    r = _tm.get(t.uid)
    if r is None:
        g, a = t.tag, t.args
        if g == 'v': r = var(a[0])
        elif g == '0': r = ZERO
        elif g == 'S': r = K.S(tm(a[0]))
        else: r = (L.add if g == '+' else L.mul)(tm(a[0]), tm(a[1]))
        _tm[t.uid] = r
    return r
_dg = {}
def dag(A):
    """A ↦ A†（A 没有悬空下标）"""
    r = _dg.get(A.uid)
    if r is None:
        g, a = A.tag, A.args
        if g == '=': r = app(K.EQ, NAT, tm(a[0]), tm(a[1]))
        elif g == 'F': r = FALSE
        elif g == '&': r = app(AND, dag(a[0]), dag(a[1]))
        elif g == '>': r = arrow(dag(a[0]), dag(a[1]))
        elif g == '|': r = Not(app(AND, Not(dag(a[0])), Not(dag(a[1]))))
        elif g == 'P': r = app(letter(a[0], len(a) - 1)[0], *[tm(x) for x in a[1:]])
        else:
            x = fol.fresh('q'); body = dag(fol.inst(a[0], x))
            if g == 'E': body = Not(body)
            r = mk('p', NAT, abstr(body, var(x.args[0])))
            if g == 'E': r = Not(r)
        _dg[A.uid] = r
    return r
_sb = {}
def stab(A):
    """引理 A†：¬¬A† → A† 的项"""
    r = _sb.get(A.uid)
    if r is None:
        g, a = A.tag, A.args
        T = dag(A)
        if g == '=': r = Lam(Not(Not(T)), lambda h: L.stab_of_em(T, L.natEM(tm(a[0]), tm(a[1])), h))
        elif g == 'F': r = Lam(Not(Not(T)), lambda h: stab_false(h))
        elif g == '&': r = Lam(Not(Not(T)), lambda h: stab_and(dag(a[0]), dag(a[1]), stab(a[0]), stab(a[1]), h))
        elif g == '>': r = Lam(Not(Not(T)), lambda h: stab_imp(dag(a[0]), dag(a[1]), stab(a[1]), h))
        elif g == '|': r = Lam(Not(Not(T)), lambda h: stab_not(app(AND, Not(dag(a[0])), Not(dag(a[1]))), h))
        elif g == 'P': r = app(letter(a[0], len(a) - 1)[1], *[tm(x) for x in a[1:]])
        else:
            x = fol.fresh('q'); B = fol.inst(a[0], x); vx = var(x.args[0])
            if g == 'A':
                F = mk('l', NAT, abstr(dag(B), vx))
                r = Lam(Not(Not(T)), lambda h: stab_all(F, mk('l', NAT, abstr(stab(B), vx)), h))
            else:
                r = Lam(Not(Not(T)), lambda h: stab_not(mk('p', NAT, abstr(Not(dag(B)), vx)), h))
        _sb[A.uid] = r
    return r

# ================================================================ 6.3 逐条规则
_hv = {}
def hv(A):
    if A.uid not in _hv: _hv[A.uid] = fvar(dag(A), 'h')
    return _hv[A.uid]
def lamh(A, body): return mk('l', dag(A), abstr(body, hv(A)))
def lamv(x, body): return mk('l', NAT, abstr(body, var(x.args[0])))
def by_stab(C, f):
    """Stab_C (fun nc => f nc)"""
    return app(stab(C), Lam(Not(dag(C)), f))
_sd = {}
CONSTS = {}                        # id(闭引理) -> 常量
def sound(t):
    r = _sd.get(id(t))
    if r is not None: return r[1]
    if id(t) in CONSTS: return CONSTS[id(t)]
    k, p, d = t.rule, t.prems, t.data
    q = [sound(x) for x in p]
    C = t.concl
    if k == 'hyp': r = hv(C)
    elif k == 'impI': r = lamh(d, q[0])
    elif k == 'mp': r = app(*q)
    elif k == 'andI': r = app(ANDI, dag(C.args[0]), dag(C.args[1]), *q)
    elif k == 'andL': r = app(K.ANDL, *[dag(x) for x in p[0].concl.args], q[0])
    elif k == 'andR': r = app(K.ANDR, *[dag(x) for x in p[0].concl.args], q[0])
    elif k in ('orL', 'orR'):
        A, B = [dag(x) for x in C.args]
        r = Lam(app(AND, Not(A), Not(B)), lambda n: app((K.andl if k == 'orL' else K.andr)(n), q[0]))
    elif k == 'orE':
        A, B = p[0].concl.args
        r = by_stab(C, lambda nc: app(q[0], app(ANDI, Not(dag(A)), Not(dag(B)), lamh(A, app(nc, q[1])), lamh(B, app(nc, q[2])))))
    elif k == 'raa': r = app(stab(C), lamh(fol.Neg(C), q[0]))
    elif k == 'allI': r = lamv(d, q[0])
    elif k == 'allE': r = app(q[0], tm(d))
    elif k == 'exI':
        x = fol.fresh('q')
        T = mk('p', NAT, abstr(Not(dag(fol.inst(C.args[0], x))), var(x.args[0])))
        r = Lam(T, lambda n: app(n, tm(d), q[0]))
    elif k == 'exE':
        A = fol.inst(p[0].concl.args[0], d)
        r = by_stab(C, lambda nc: app(q[0], lamv(d, lamh(A, app(nc, q[1])))))
    elif k == 'refl': r = K.rfl(tm(C.args[0]))
    elif k == 'eqsub':
        a, b = p[0].concl.args
        x = fol.fresh('q')
        r = app(K.SUBST, NAT, lamv(x, dag(fol.inst(d, x))), tm(a), tm(b), q[0], q[1])
    elif k == 'PA1': r = lamh(C.args[0], L.succ_ne_zero(tm(d[0]), K.sym(hv(C.args[0]))))
    elif k == 'PA2': r = lamh(C.args[0], L.succ_inj(tm(d[0]), tm(d[1]), hv(C.args[0])))
    elif k in ('PA3', 'PA4', 'PA5', 'PA6'): r = K.rfl(tm(C.args[1]))          # 定义等式 DF10
    elif k == 'ind':
        body, x = d
        fx = fol.inst(body, x)
        r = app(Const('Nat.rec0'), lamv(x, dag(fx)), q[0], lamv(x, lamh(fx, q[1])))
    else: raise K.KernelError("sound: " + k)
    _sd[id(t)] = (t, r)
    return r
def soundPA(name, t):
    """闭的 PA 定理 t : σ ⟼ 登记闭项 name : σ†（模式字母变成对稳定谓词的全称量词）"""
    T, r = dag(t.concl), sound(t)
    for n in sorted(t.sig, reverse=True):
        pf, sf, _ = _letters[n]
        T = mk('p', K.FV[sf.x][0], abstr(T, sf)); r = mk('l', K.FV[sf.x][0], abstr(r, sf))
        T = mk('p', K.FV[pf.x][0], abstr(T, pf)); r = mk('l', K.FV[pf.x][0], abstr(r, pf))
    if sort_of(T) != 0: raise K.KernelError("not a proposition")
    c = define(name, T, r)
    if not t.sig: CONSTS[id(t)] = c
    return c
def term_size(t):
    seen = set(); st = [t]
    while st:
        u = st.pop()
        if u.uid in seen: continue
        seen.add(u.uid); st.extend(x for x in (u.x, u.y) if isinstance(x, K.Tm))
    return len(seen)

if __name__ == '__main__':
    t0 = time.time()
    n0 = len(K.DECLS)
    for name, t in P.LEMMAS.items():
        assert fol.is_PA_theorem(t)
        soundPA('pa.' + name, t)
    print('PA derivations translated and accepted by the type checker:', len(K.DECLS) - n0)
    for n in ('D1', 'D2', 'Bez', 'Eu', 'Cop', 'CRT', 'SE', 'INI', 'EXT', 'Pair'):
        print('  %-5s PA nodes %5d -> term nodes %6d' % (n, fol.count(P.LEMMAS[n]), term_size(ENV['pa.' + n][1])))
    # 五个具体图像的初值与延长
    import t_side as T
    for nm, g0, St, par in (('pw', P.ONE, T.StPw, 1), ('fact', P.ONE, T.StFact, 0), ('A', P.ONE, T.StA, 1), ('isq', fol.Z, T.StIsq, 0), ('bl', fol.Z, T.StBl, 0)):
        if par:
            a = fol.alls(1, lambda a: P.INI(g0, St(a))); b = fol.alls(4, lambda a, u, v, w: P.EXT(g0, St(a), u, v, w))
        else:
            a = P.INI(g0, St); b = fol.alls(3, lambda u, v, w: P.EXT(g0, St, u, v, w))
        for tag, t in (('ini', a), ('ext', b)):
            assert fol.is_PA_theorem(t); soundPA('pa.%s.%s' % (tag, nm), t)
    print('initial value and extension for the five concrete graphs: accepted')
    # 语句核对：机器翻译的 Φ_ar† 与第 8 节 final_ar 的前提 PhiArD 是同一个类型
    phi = T.PhiAr()
    print('PhiAr-dagger convertible with the hypothesis of final_ar:', conv(dag(phi), L.PhiAr))
    wrong = fol.ALL(lambda m: fol.IMP(P.Le(P.TWO, m), T.Rar(m)))
    print('altered formula convertible (must be False):', conv(dag(wrong), L.PhiAr))
    # 合成：若有闭项 h : Φ_ar†，则 final_ar h : ∀ m, Rψ m = true
    h = fvar(dag(phi), 'h')
    goal = Pi(NAT, lambda m: K.eq(L.Rpsi(m), K.TT))
    comp = Lam(NAT, lambda m: L.final_ar(h, m))
    print('final_ar applied to a proof of PhiAr-dagger has type ∀ m, Rψ m = true:', conv(infer(comp), goal))
    print('constants without definition (inductive types only):', [n for n in ENV if ENV[n][1] is None] == K.BASE)
    print('seconds', round(time.time() - t0, 1))
