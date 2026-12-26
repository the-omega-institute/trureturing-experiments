#!/usr/bin/env python3
"""第 7 节末，独立复核者所写：在 T_𝔑 里只证 Φ_ar^Nat → Φ。只许用 (T2a)(T2b)(T2c)(T7)：不用概括，不用 (N3)，不用 (N4)。
公式与引理取自 ../rh-sentence-arithmetic-interface-check/ 的 t_side.py、pa_lemmas.py（未改）；这里只写每个等价的“由右到左”一半。
另把那里的 Φ ↔ Φ_ar^Nat 用本目录 fol.py 的公理重跑一遍。经 run_all.sh premise 运行。"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t_side import *
import fol

def back_G(g0, St, k, y, par=None):
    """⊢ Gr^ar(k,y)^Nat → Gr[Step'](k,y)。k、y、par 是变元或项"""
    ST = St if par is None else St(par)
    G = relF(GrAr(g0, ST, k, y))
    BTn = lambda c, d, i, w: relF(Bt(c, d, i, w))
    def f(c, d, hh):
        b0, bk, stp = parts(hh, 3); BT = lambda i, w: BTn(c, d, i, w)
        def g(X, h0, hs):
            psi = lambda u: IMP(LeN(u, k), ALLn(lambda w: IMP(BT(u, w), In(pair(u, w), X))))
            base = imp(LeN(Z, k), lambda _1: allsn(1, lambda w: imp(BT(Z, w), lambda b: rw(lambda t: In(pair(Z, t), X), usen(RL('D2'), c, mu(d, Z), g0, w, b0, b), h0))))
            def st(u, ih):
                def s1(hu):
                    def s2(w1, b1):
                        ex = usen(RL('D1'), mu(d, u), c, usen(RL('o1.one'), S(u) * d))          # 余数存在
                        return exen(ex, lambda w, b: usen(hs, u, w, w1, usen(use(ih, usen(RL('o4.g'), u, k, hu)), w, b), usen(stp, u, hu, w, w1, b, b1)))
                    return allsn(1, lambda w1: imp(BT(S(u), w1), lambda b1: s2(w1, b1)))
                return imp(LeN(S(u), k), s1)
            n = fresh('n'); step = allI(n, impI(Nat(n), impI(psi(n), st(n, hyp(psi(n))))))
            return usen(mp(T7(abstr(psi(n), n)), conj(base, step)), k, usen(RL('o1.refl'), k), y, bk)
        X = fresh('X')
        return allI(X, imps([Set1(X), In(pair(Z, g0), X), StepP(ST)(X)], lambda a, b, s: g(X, b, s)))
    return imp(G, lambda h: exen(h, lambda c, hc: exen(hc, lambda d, hd: f(c, d, hd))))

def mono(g0, Step1, Step2, k, y, s12):
    """s12(X, Step1(X)) ⊢ Step2(X)，得 ⊢ Gr[Step2](k,y) → Gr[Step1](k,y)"""
    def f(h):
        X = fresh('X')
        return allI(X, imps([Set1(X), In(pair(Z, g0), X), Step1(X)], lambda a, b, s: use(h, X, a, b, s12(X, s))))
    return imp(Gr(g0, Step2, k, y), f)
def comp(p, q): return imp(p.concl.args[0], lambda h: mp(q, mp(p, h)))
def det(Step, St, val): return lambda X, h: allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), EQ(v1, val(u, v))], lambda m, e: rw(lambda t: In(pair(S(u), t), X), sym(e), usen(h, u, v, m))))
_pw = [None]
def B_pw(a, k, y):
    if _pw[0] is None: _pw[0] = allsn(3, lambda a, k, y: comp(back_G(ONE, StPw, k, y, a), mono(ONE, StepPw(a), StepP(StPw(a)), k, y, det(StepPw(a), StPw(a), lambda u, v: v * a))))
    return usen(_pw[0], a, k, y)
def B_fact(k, y): return comp(back_G(ONE, StFact, k, y), mono(ONE, StepFact, StepP(StFact), k, y, det(StepFact, StFact, lambda u, v: v * S(u))))
def B_isq(k, y):
    C = lambda u, v: LeN(S(v) * S(v), S(u))
    s = lambda X, h: allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), relF(StIsq(u, v, v1))], lambda m, c: cond_to(C(u, v), X, u, v, v1, usen(h, u, v, m), c)))
    return comp(back_G(Z, StIsq, k, y), mono(Z, StepIsq, StepP(StIsq), k, y, s))
def B_A(e, k, y):
    def s(X, h):
        def f(u, v, v1, m, q): return exen(q, lambda z, p: rw(lambda t: In(pair(S(u), t), X), sym(andR(p)), usen(h, u, v, z, m, mp(B_pw(e, S(u), z), andL(p)))))
        return allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), relF(StA(e)(u, v, v1))], lambda m, q: f(u, v, v1, m, q)))
    return comp(back_G(ONE, StA, k, y, e), mono(ONE, StepA(e), StepP(StA(e)), k, y, s))
def B_bl(k, y):
    C = lambda u, z: LeN(z, S(u))
    def s(X, h): return allsn(3, lambda u, v, v1: imps([In(pair(u, v), X), relF(StBl(u, v, v1))], lambda m, q: exen(q, lambda z, p: cond_to(C(u, z), X, u, v, v1, usen(h, u, v, z, m, mp(B_pw(TWO, v, z), andL(p))), andR(p)))))
    return comp(back_G(Z, StBl, k, y), mono(Z, StepBl, StepP(StBl), k, y, s))

def oneway():
    isq_, bl_, fact_, A_ = allsn(2, B_isq), allsn(2, B_bl), allsn(2, B_fact), allsn(3, B_A)
    for t in (isq_, bl_, fact_, A_): assert not t.hyps and not t.concl.fv and t.ax <= fol.ARITH_AX, t.ax
    def go(m, L, Rr, vs, h):                       # h : Rr，得 L
        if len(vs) < 5: return exen(h, lambda x, p: exin(lambda x: inst(L.args[0], x).args[1], x, go(m, inst(L.args[0], x).args[1], inst(Rr.args[0], x).args[1], vs + [x], p)))
        i, b, f, r, l = vs; e = ehat(m, i, b); q = parts(h, 5)
        t = conj(mp(usen(isq_, m, i), q[0]), mp(usen(bl_, m, b), q[1]), mp(usen(fact_, e + e, f), q[2]), mp(usen(A_, e, e + e, r), q[3]), q[4])
        if t.concl is not L: raise ProofError('oneway')
        return t
    return imp(relF(PhiAr()), lambda h: allsn(1, lambda m: imp(LeN(ONE, m), lambda h1: go(m, R(m), relF(Rar(m)), [], usen(h, m, h1))))), (isq_, bl_, fact_, A_)

def nodes(t):
    seen, st, out = set(), [t], []
    while st:
        u = st.pop()
        if id(u) in seen: continue
        seen.add(id(u)); st.extend(u.prems); out.append(u)
    return out
if __name__ == '__main__':
    t0 = time.time(); t, ls = oneway()
    print('Φ_ar^Nat → Φ：闭定理', not t.hyps and not t.concl.fv, '；陈述逐字是 relF(PhiAr) → Phi', t.concl is IMP(relF(PhiAr()), Phi()), '；结点', count(t), '；公理', ' '.join(sorted(t.ax)))
    print('  五个图各自的一半：', [(n, count(x), ' '.join(sorted(x.ax))) for n, x in zip(('isq', 'bl', 'fact', 'A', 'pw'), ls + (_pw[0],))])
    ns = nodes(t); print('  推导里 (T5) 实例', sum(u.rule == 'T5' for u in ns), '，(N3) 实例', sum(u.rule == 'N3' for u in ns), '，(T7) 实例', sum(u.rule == 'T7' for u in ns))
    tA, _ = theorem_A(); na = nodes(tA); five = [u.data for u in na if u.rule == 'T5']
    print('等价 Φ ↔ Φ_ar^Nat：闭定理', is_T_theorem(tA), '；陈述', tA.concl is IFF(Phi(), relF(PhiAr())), '；公理', ' '.join(sorted(tA.ax)))
    print('  (T5) 实例', len(five), '；层号都是 S0：', all(l is S(Z) for l, _ in five), '；用到的规则种类：', ' '.join(sorted({u.rule for u in na})))
    print('  秒', round(time.time() - t0, 1))
    ok = [not t.hyps and not t.concl.fv, t.concl is IMP(relF(PhiAr()), Phi()), t.ax <= fol.ARITH_AX, not any(u.rule in ('T5', 'N3') for u in ns),
          is_T_theorem(tA), tA.concl is IFF(Phi(), relF(PhiAr())), len(five) > 0 and all(l is S(Z) for l, _ in five)]
    print('RESULT: as stated' if all(ok) else 'RESULT: FAILED'); sys.exit(0 if all(ok) else 1)
