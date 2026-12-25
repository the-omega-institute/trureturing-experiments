#!/usr/bin/env python3
"""第 4、5 节：把 PA 的推导逐条规则相对化进 𝒯（程序 rel），再在 𝒯 中证明定理 A：Φ ↔ Φ_ar^Nat。

𝒯 只用到 T2a, T2b, T2c, T5_0（k=0）, T7。所有定理对象都由 fol.py 的规则造出。
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pa_lemmas import *

# ================================================================ 第 4 节：相对化
_rf = {}
def relF(A):
    """A ↦ A^Nat；对有悬空下标的公式也有效"""
    r = _rf.get(A.uid)
    if r is None:
        g = A.tag
        if g in ('=', 'F', 'P'): r = A
        elif g in ('&', '|', '>'): r = mk(g, relF(A.args[0]), relF(A.args[1]))
        elif g == 'A': r = mk('A', IMP(Nat(mk('b', 0)), relF(A.args[0])))
        elif g == 'E': r = mk('E', AND(Nat(mk('b', 0)), relF(A.args[0])))
        else: raise ProofError("relF")
        _rf[A.uid] = r
    return r
_nt = {}
def nat(s):
    """(R1)：{Nat x : x 是 s 的变元} ⊢ Nat s"""
    r = _nt.get(s.uid)
    if r is None:
        g = s.tag
        if g == 'v': r = hyp(Nat(s))
        elif g == '0': r = T2a0()
        elif g == 'S': r = mp(T2aS(s.args[0]), nat(s.args[0]))
        else:
            p = mp(T2aF(*s.args), andI(nat(s.args[0]), nat(s.args[1])))
            r = andL(p) if g == '+' else andR(p)
        _nt[s.uid] = r
    return r
_rl = {}
def rel(t):
    """PA 的推导 Γ ⊢ A 变成 𝒯 的推导 Γ^Nat, {Nat x} ⊢ A^Nat。逐条规则，不看内容。"""
    r = _rl.get(id(t))
    if r is not None:
        return r[1]
    k, p, d = t.rule, t.prems, t.data
    q = [rel(x) for x in p]
    if k == 'hyp': r = hyp(relF(t.concl))
    elif k == 'impI': r = impI(relF(d), q[0])
    elif k == 'mp': r = mp(*q)
    elif k == 'andI': r = andI(*q)
    elif k == 'andL': r = andL(q[0])
    elif k == 'andR': r = andR(q[0])
    elif k == 'orL': r = orL(q[0], relF(t.concl.args[1]))
    elif k == 'orR': r = orR(relF(t.concl.args[0]), q[0])
    elif k == 'orE': r = orE(*q)
    elif k == 'raa': r = raa(relF(t.concl), q[0])
    elif k == 'allI': r = allI(d, impI(Nat(d), q[0]))
    elif k == 'allE': r = mp(allE(q[0], d), nat(d))
    elif k == 'exI': r = exI(relF(t.concl), d, andI(nat(d), q[0]))
    elif k == 'exE':
        h = hyp(inst(q[0].concl.args[0], d))                       # Nat x ∧ A^Nat[x]
        A = h.concl.args[1]
        r = exE(q[0], d, mp(mp(impI(Nat(d), impI(A, q[1])), andL(h)), andR(h)))
    elif k == 'refl': r = refl(t.concl.args[0])
    elif k == 'eqsub': r = eqsub(relF(d), *q)
    elif k == 'PA1': r = mp(T2b1(*d), nat(d[0]))
    elif k == 'PA2': r = imp(t.concl.args[0], lambda h: mp(T2b2(*d), conj(nat(d[0]), nat(d[1]), h)))
    elif k == 'PA3': r = mp(T2c1(*d), nat(d[0]))
    elif k == 'PA4': r = mp(T2c2(*d), andI(nat(d[0]), nat(d[1])))
    elif k == 'PA5': r = mp(T2c3(*d), nat(d[0]))
    elif k == 'PA6': r = mp(T2c4(*d), andI(nat(d[0]), nat(d[1])))
    elif k == 'ind':
        body, x = d
        r = mp(T7(relF(body)), andI(q[0], allI(x, impI(Nat(x), impI(relF(inst(body, x)), q[1])))))
    else: raise ProofError("rel: " + k)
    if r.concl is not relF(t.concl):
        raise ProofError("rel: conclusion of " + k)
    _rl[id(t)] = (t, r)                                            # 保存 t，防止 id 被回收后重用
    return r
def rel_closed(t):
    """闭的 PA 定理变成闭的 𝒯 定理；多余的 Nat x 用 x := 0 去掉"""
    r = rel(t)
    for h in list(r.hyps):
        x = h.args[1]
        if h is not Nat(x) or x.tag != 'v': raise ProofError("leftover " + show(h))
        r = mp(allE(allI(x, impI(h, r)), Z), T2a0())
    if r.hyps or r.concl is not relF(t.concl): raise ProofError("rel_closed")
    return r
_rc = {}
def RL(name):
    if name not in _rc: _rc[name] = rel_closed(LEMMAS[name])
    return _rc[name]

# ================================================================ 𝒯 中的写法：带 Nat 前提的量词
def ALLn(f, n=1):
    xs = [fresh() for _ in range(n)]
    r = f(*xs)
    for x in reversed(xs): r = mk('A', abstr(IMP(Nat(x), r), x))
    return r
def EXn(f, n=1):
    xs = [fresh() for _ in range(n)]
    r = f(*xs)
    for x in reversed(xs): r = mk('E', abstr(AND(Nat(x), r), x))
    return r
def allsn(n, f):
    xs = [fresh() for _ in range(n)]
    t = f(*xs)
    for x in reversed(xs): t = allI(x, impI(Nat(x), t))
    return t
def usen(t, *args):
    for a in args: t = mp(t, a) if type(a) is Thm else mp(allE(t, a), nat(a))
    return t
def exin(P, w, t):
    x = fresh()
    return exI(mk('E', abstr(AND(Nat(x), P(x)), x)), w, andI(nat(w), t))
def exen(t, f):
    return exe(t, lambda x, h: mp(impI(Nat(x), f(x, andR(h))), andL(h)))
def iffI(A, B, f, g): return conj(imp(A, f), imp(B, g))
def fwd(e, h): return mp(andL(e), h)
def bwd(e, h): return mp(andR(e), h)

# ================================================================ 原文 §9.1 的公式
def LeN(x, y): return EXn(lambda d: EQ(x + d, y))
def Set1(X): return Lv0(X, ONE)
def Gr(g0, Step, k, y): return ALL(lambda X: IMP(Set1(X), In(pair(Z, g0), X), Step(X), In(pair(k, y), X)))
def StepPw(a): return lambda X: ALLn(lambda u, v: IMP(In(pair(u, v), X), In(pair(S(u), v * a), X)), 2)
def StepFact(X): return ALLn(lambda u, v: IMP(In(pair(u, v), X), In(pair(S(u), v * S(u)), X)), 2)
def GrPw(a, k, y): return Gr(ONE, StepPw(a), k, y)
def StepA(e): return lambda X: ALLn(lambda u, v, z: IMP(In(pair(u, v), X), GrPw(e, S(u), z), In(pair(S(u), S(u) * v + z), X)), 3)
def StepIsq(X): return ALLn(lambda u, v: IMP(In(pair(u, v), X), AND(
    IMP(LeN(S(v) * S(v), S(u)), In(pair(S(u), S(v)), X)), IMP(Neg(LeN(S(v) * S(v), S(u))), In(pair(S(u), v), X)))), 2)
def StepBl(X): return ALLn(lambda u, v, z: IMP(In(pair(u, v), X), GrPw(TWO, v, z), AND(
    IMP(LeN(z, S(u)), In(pair(S(u), S(v)), X)), IMP(Neg(LeN(z, S(u))), In(pair(S(u), v), X)))), 3)
def CMn(m, l): return ALLn(lambda j: IMP(LeN(ONE, j), LeN(j, m), EXn(lambda q: EQ(q * j, l))))
def ehat(m, i, b): return m + i * (b * b)
def R(m):
    def body(i, b, f, r, l):
        e = ehat(m, i, b)
        return AND(Gr(Z, StepIsq, m, i), Gr(Z, StepBl, m, b), Gr(ONE, StepFact, e + e, f), Gr(ONE, StepA(e), e + e, r),
                   LeN(ONE, l), CMn(m, l), LeN(f * l, r))
    return EXn(body, 5)
def Phi(): return ALLn(lambda m: IMP(LeN(ONE, m), R(m)))

# ================================================================ 第 1.3 节的公式（L_ar）
def StPw(a): return lambda u, w, w1: EQ(w1, w * a)
def StFact(u, w, w1): return EQ(w1, w * S(u))
def StA(e): return lambda u, w, w1: EX(lambda z: AND(GrAr(ONE, StPw(e), S(u), z), EQ(w1, S(u) * w + z)))
def COND(C, w, w1): return AND(IMP(C, EQ(w1, S(w))), IMP(Neg(C), EQ(w1, w)))
def StIsq(u, w, w1): return COND(Le(S(w) * S(w), S(u)), w, w1)
def StBl(u, w, w1): return EX(lambda z: AND(GrAr(ONE, StPw(TWO), w, z), COND(Le(z, S(u)), w, w1)))
def CMar(m, l): return ALL(lambda j: IMP(Le(ONE, j), Le(j, m), EX(lambda q: EQ(q * j, l))))
def Rar(m):
    def body(i, b, f, r, l):
        e = ehat(m, i, b)
        return AND(GrAr(Z, StIsq, m, i), GrAr(Z, StBl, m, b), GrAr(ONE, StFact, e + e, f), GrAr(ONE, StA(e), e + e, r),
                   Le(ONE, l), CMar(m, l), Le(f * l, r))
    return EX(body, 5)
def PhiAr(): return ALL(lambda m: IMP(Le(ONE, m), Rar(m)))

# ================================================================ 5.1 引理 G
def StepP(St):
    """Step'(X)，St 是 L_ar 公式"""
    return lambda X: ALLn(lambda u, v, v1: IMP(In(pair(u, v), X), relF(St(u, v, v1)), In(pair(S(u), v1), X)), 3)
def lemmaG(g0, St, k, y, par=None):
    """{Nat k, Nat y, Nat par} ⊢ Gr'(k,y) ↔ Gr^ar(k,y)^Nat。par 是 St 的参数（变元）或 None；St 作为 par 的函数给出"""
    if par is None:
        ini = rel_closed(INI(g0, St)); ext = rel_closed(alls(3, lambda u, v, v1: EXT(g0, St, u, v, v1))); sp = lambda t: t; ST = St
    else:
        ini = rel_closed(alls(1, lambda a: INI(g0, St(a)))); ext = rel_closed(alls(4, lambda a, u, v, v1: EXT(g0, St(a), u, v, v1)))
        sp = lambda t: usen(t, par); ST = St(par)
    G = lambda u, v: relF(GrAr(g0, ST, u, v))
    A, B = Gr(g0, StepP(ST), k, y), G(k, y)
    def to(h):
        phi = lambda x: EXn(lambda u, v: AND(EQ(x, pair(u, v)), G(u, v)), 2)
        x = fresh()
        comp = mp(T5_0(Z, abstr(phi(x), x)), T2a0())
        def f(X, hX):
            lv, ext_ = andL(hX), andR(hX)
            def put(u, v, g):          # Gr^ar(u,v) ⟹ π(u,v) ∈ X
                P = pair(u, v)
                w = exin(lambda u1: EXn(lambda v1: AND(EQ(P, pair(u1, v1)), G(u1, v1))), u, exin(
                    lambda v1: AND(EQ(P, pair(u, v1)), G(u, v1)), v, conj(refl(P), g)))
                return bwd(use(ext_, P), conj(nat(P), w))
            def get(u, v, m):          # π(u,v) ∈ X ⟹ Gr^ar(u,v)
                def g(u1, v1, hh):
                    e = usen(RL('Pair'), u, v, u1, v1, andL(hh))
                    r = rw(lambda t: G(t, v1), sym(andL(e)), andR(hh))
                    return rw(lambda t: G(u, t), sym(andR(e)), r)
                return exen(andR(fwd(use(ext_, pair(u, v)), m)), lambda u1, h1: exen(h1, lambda v1, hh: g(u1, v1, hh)))
            step = allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), relF(ST(u, v, v1))], lambda m, s: put(
                S(u), v1, usen(sp(ext), u, v, v1, get(u, v, m), s))))
            return get(k, y, use(h, X, lv, put(Z, g0, sp(ini)), step))
        return exe(comp, f)
    def back(h):
        def f(c, d, hh):
            b0, bk, stp = parts(hh, 3)
            BT = lambda i, w: relF(Bt(c, d, i, w))
            def g(X, _, h0, hs):
                psi = lambda u: IMP(LeN(u, k), ALLn(lambda w: IMP(BT(u, w), In(pair(u, w), X))))
                base = imp(LeN(Z, k), lambda _1: allsn(1, lambda w: imp(BT(Z, w), lambda b: rw(
                    lambda t: In(pair(Z, t), X), usen(RL('D2'), c, mu(d, Z), g0, w, b0, b), h0))))
                def st(u, ih):
                    def s1(hu):        # hu : Su ≤ k
                        def s2(w1, b1):
                            ex = usen(RL('D1'), mu(d, u), c, usen(RL('o1.one'), S(u) * d))
                            return exen(ex, lambda w, b: usen(hs, u, w, w1, usen(use(ih, usen(RL('o4.g'), u, k, hu)), w, b),
                                                              usen(stp, u, hu, w, w1, b, b1)))
                        return allsn(1, lambda w1: imp(BT(S(u), w1), lambda b1: s2(w1, b1)))
                    return imp(LeN(S(u), k), s1)
                n = fresh('n')
                step = allI(n, impI(Nat(n), impI(psi(n), st(n, hyp(psi(n))))))
                allpsi = mp(T7(abstr(psi(n), n)), conj(base, step))
                return usen(allpsi, k, usen(RL('o1.refl'), k), y, bk)
            X = fresh('X')
            return allI(X, imps([Set1(X), In(pair(Z, g0), X), StepP(ST)(X)], lambda a, b, s: g(X, a, b, s)))
        return exen(h, lambda c, hc: exen(hc, lambda d, hd: f(c, d, hd)))
    return iffI(A, B, to, back)

# ================================================================ 5.2 Step(X) ↔ Step'(X)，与 (EQ)
def gr_congr(g0, Step1, Step2, k, y, se):
    """se(X) : ⊢ Step1(X) ↔ Step2(X)，得 Gr[Step1](k,y) ↔ Gr[Step2](k,y)"""
    def one(S1, S2, dir_):
        def f(h):
            X = fresh('X')
            return allI(X, imps([Set1(X), In(pair(Z, g0), X), S2(X)], lambda a, b, s: use(h, X, a, b, dir_(se(X), s))))
        return f
    return iffI(Gr(g0, Step1, k, y), Gr(g0, Step2, k, y), one(Step1, Step2, bwd), one(Step2, Step1, fwd))
def iff_trans(p, q):
    A, B = p.concl.args[0].args; C = q.concl.args[0].args[1]
    return iffI(A, C, lambda a: fwd(q, fwd(p, a)), lambda c: bwd(p, bwd(q, c)))
def step_det(X, Step, St, val):
    """Step(X): π(u,v)∈X → π(Su,val(u,v))∈X；St(u,v,v'): v' = val(u,v)"""
    return iffI(Step(X), StepP(St)(X),
        lambda h: allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), EQ(v1, val(u, v))], lambda m, e: rw(
            lambda t: In(pair(S(u), t), X), sym(e), usen(h, u, v, m)))),
        lambda h: allsn(2, lambda u, v: imp(In(pair(u, v), X), lambda m: usen(h, u, v, val(u, v), m, refl(val(u, v))))))
def EQ_pw(a, k, y):
    """{Nat a, Nat k, Nat y} ⊢ Gr_pw(a,k,y) ↔ Gr^ar_pw(a,k,y)^Nat；a, k, y 是任意项"""
    global _eqpw
    if _eqpw is None:
        def f(a, k, y):
            p = gr_congr(ONE, StepPw(a), StepP(StPw(a)), k, y, lambda X: step_det(X, StepPw(a), StPw(a), lambda u, v: v * a))
            return iff_trans(p, lemmaG(ONE, StPw, k, y, a))
        _eqpw = allsn(3, f)
        assert is_T_theorem(_eqpw)
    return usen(_eqpw, a, k, y)
_eqpw = None
def EQ_fact(k, y):
    p = gr_congr(ONE, StepFact, StepP(StFact), k, y, lambda X: step_det(X, StepFact, StFact, lambda u, v: v * S(u)))
    return iff_trans(p, lemmaG(ONE, StFact, k, y))
def cond_to(C, X, u, v, v1, pr, cd):
    """pr : (C→π(Su,Sv)∈X)∧(¬C→π(Su,v)∈X)，cd : (C→v'=Sv)∧(¬C→v'=v)，得 π(Su,v')∈X"""
    T = lambda t: In(pair(S(u), t), X)
    return ore(em(C), lambda c: rw(T, sym(mp(andL(cd), c)), mp(andL(pr), c)), lambda n: rw(T, sym(mp(andR(cd), n)), mp(andR(pr), n)))
def cond_from(C, X, u, v, use_step):
    """use_step(v', ⊢COND) : π(Su,v')∈X，得 (C→π(Su,Sv)∈X)∧(¬C→π(Su,v)∈X)"""
    yes = imp(C, lambda c: use_step(S(v), conj(imp(C, lambda _: refl(S(v))), imp(Neg(C), lambda n: absurd(EQ(S(v), v), c, n)))))
    no = imp(Neg(C), lambda n: use_step(v, conj(imp(C, lambda c: absurd(EQ(v, S(v)), c, n)), imp(Neg(C), lambda _: refl(v)))))
    return conj(yes, no)
def EQ_isq(k, y):
    def se(X):
        C = lambda u, v: LeN(S(v) * S(v), S(u))
        return iffI(StepIsq(X), StepP(StIsq)(X),
            lambda h: allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), relF(StIsq(u, v, v1))], lambda m, s: cond_to(
                C(u, v), X, u, v, v1, usen(h, u, v, m), s))),
            lambda h: allsn(2, lambda u, v: imp(In(pair(u, v), X), lambda m: cond_from(C(u, v), X, u, v, lambda v1, cd: usen(h, u, v, v1, m, cd)))))
    return iff_trans(gr_congr(Z, StepIsq, StepP(StIsq), k, y, se), lemmaG(Z, StIsq, k, y))
def EQ_A(e, k, y):
    def se(X):
        def to(h):
            def f(u, v, v1, m, s):
                return exen(s, lambda z, p: rw(lambda t: In(pair(S(u), t), X), sym(andR(p)), usen(h, u, v, z, m, bwd(EQ_pw(e, S(u), z), andL(p)))))
            return allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), relF(StA(e)(u, v, v1))], lambda m, s: f(u, v, v1, m, s)))
        def back(h):
            def f(u, v, z, m, g):
                val = S(u) * v + z
                s = exin(lambda z: AND(relF(GrAr(ONE, StPw(e), S(u), z)), EQ(val, S(u) * v + z)), z, conj(fwd(EQ_pw(e, S(u), z), g), refl(val)))
                return usen(h, u, v, val, m, s)
            return allsn(3, lambda u, v, z: imps([In(pair(u, v), X), GrPw(e, S(u), z)], lambda m, g: f(u, v, z, m, g)))
        return iffI(StepA(e)(X), StepP(StA(e))(X), to, back)
    return iff_trans(gr_congr(ONE, StepA(e), StepP(StA(e)), k, y, se), lemmaG(ONE, StA, k, y, e))
def EQ_bl(k, y):
    def se(X):
        C = lambda u, z: LeN(z, S(u))
        def to(h):
            return allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), relF(StBl(u, v, v1))], lambda m, s: exen(s, lambda z, p: cond_to(
                C(u, z), X, u, v, v1, usen(h, u, v, z, m, bwd(EQ_pw(TWO, v, z), andL(p))), andR(p)))))
        def back(h):
            def f(u, v, z, m, g):
                def us(v1, cd):
                    s = exin(lambda z: AND(relF(GrAr(ONE, StPw(TWO), v, z)), relF(COND(Le(z, S(u)), v, v1))), z, conj(fwd(EQ_pw(TWO, v, z), g), cd))
                    return usen(h, u, v, v1, m, s)
                return cond_from(C(u, z), X, u, v, us)
            return allsn(3, lambda u, v, z: imps([In(pair(u, v), X), GrPw(TWO, v, z)], lambda m, g: f(u, v, z, m, g)))
        return iffI(StepBl(X), StepP(StBl)(X), to, back)
    return iff_trans(gr_congr(Z, StepBl, StepP(StBl), k, y, se), lemmaG(Z, StBl, k, y))

# ================================================================ 5.3 定理 A
def and_congr(ps):
    """ps : 逐项等价的定理列表，得合取的等价"""
    r = ps[-1]
    for p in reversed(ps[:-1]):
        A, A1 = p.concl.args[0].args; B, B1 = r.concl.args[0].args
        r = (lambda p, r: iffI(AND(A, B), AND(A1, B1), lambda h: conj(fwd(p, andL(h)), fwd(r, andR(h))),
                               lambda h: conj(bwd(p, andL(h)), bwd(r, andR(h)))))(p, r)
    return r
def same(A): return iffI(A, A, lambda h: h, lambda h: h)
def exn_congr(P, Q, f):
    """f(x) : {Nat x} ⊢ P(x) ↔ Q(x)，得 ∃ⁿP ↔ ∃ⁿQ"""
    return iffI(EXn(P), EXn(Q), lambda h: exen(h, lambda x, p: exin(Q, x, fwd(f(x), p))), lambda h: exen(h, lambda x, p: exin(P, x, bwd(f(x), p))))
def theorem_A():
    """分层证明：每一层的公式直接从 R(m)、R_ar(m) 的语法树取出"""
    e0, b0 = fresh('e'), fresh('b')
    eqA = {}
    keyed = {}
    def closed(name, n, f):
        if name not in keyed:
            keyed[name] = allsn(n, f); assert is_T_theorem(keyed[name]), name
        return keyed[name]
    isq_ = closed('isq', 2, EQ_isq); bl_ = closed('bl', 2, EQ_bl)
    fact_ = closed('fact', 2, EQ_fact); A_ = closed('A', 3, EQ_A)
    def go(m, L, Rr, vs):
        """L, Rr 是同位置的两个公式（∃ⁿ 层或合取层），返回 {Nat} ⊢ L ↔ Rr"""
        if len(vs) < 5:
            P = lambda x, L=L: inst(L.args[0], x).args[1]
            Q = lambda x, Rr=Rr: inst(Rr.args[0], x).args[1]
            return exn_congr(P, Q, lambda x: go(m, P(x), Q(x), vs + [x]))
        i, b, f, r, l = vs
        e = ehat(m, i, b)
        rest = same(AND(LeN(ONE, l), CMn(m, l), LeN(f * l, r)))
        t = and_congr([usen(isq_, m, i), usen(bl_, m, b), usen(fact_, e + e, f), usen(A_, e, e + e, r), rest])
        if t.concl is not IFF(L, Rr): raise ProofError("theorem A: conjunction")
        return t
    LHS, RHS = Phi(), relF(PhiAr())
    def dir_(way):
        def f(h):
            return allsn(1, lambda m: imp(LeN(ONE, m), lambda h1: way(go(m, R(m), relF(Rar(m)), []), usen(h, m, h1))))
        return f
    return iffI(LHS, RHS, dir_(fwd), dir_(bwd)), keyed

if __name__ == '__main__':
    import time
    t0 = time.time()
    print('relativized PA lemmas (closed theorems of T):')
    for n in ('Pair', 'D1', 'D2', 'SE', 'INI', 'EXT'):
        r = RL(n)
        assert is_T_theorem(r) and r.concl is relF(LEMMAS[n].concl)
        print('  %-5s PA nodes %5d -> T nodes %6d  axioms %s' % (n, count(LEMMAS[n]), count(r), ' '.join(sorted(r.ax))))
    for n in LEMMAS: RL(n)
    print('  all %d lemmas relativized' % len(LEMMAS))
    tA, keyed = theorem_A()
    print('(EQ) for the five graphs:', {k: count(v) for k, v in keyed.items()}, 'pw:', count(_eqpw))
    print('theorem A closed T-theorem:', is_T_theorem(tA), '; nodes', count(tA), '; axioms', ' '.join(sorted(tA.ax)))
    print('statement is literally Phi <-> relF(PhiAr):', tA.concl is IFF(Phi(), relF(PhiAr())))
    print('Phi and PhiAr are sentences:', not Phi().fv, not PhiAr().fv, '; PhiAr is an L_ar formula:', not PhiAr().preds)
    print('seconds', round(time.time() - t0, 1))
