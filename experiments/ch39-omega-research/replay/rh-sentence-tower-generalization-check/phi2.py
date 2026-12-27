"""R 的正方向、末步与端到端的主定理：L0 ⊢ ∀ Ar 可靠, Pf (AxT Ar) ⌜Φ⌝ → ∀ m, Rψ m = true。"""
from phi import *

def exN(b_, g, k):                               # h : ∃ⁿx g(x) 的译式，目标 b_ = true
    return lambda h: stb(b_, lam(Not(it(b_)), lambda nb: h(lamN(D, lambda x: SD(x), lambda x, s: And(natP(x), g(x)), lambda x, s, q: nb(k(x, pr1(q))(pr2(q)))))))
def E2(m, i, b): return ad(m, mu(i, mu(b, b)))
def _Rf(m, h):
    M = natD(m); G = core(m)
    def last(i, b, f, r, l, hl):
        def go(p):
            e = eh(Sem, M, i, b); ee = plus(e, e); I, B, Fv, Rv, Lv_ = map(toNat, (i, b, f, r, l)); q = []
            for _ in range(6): q.append(pr1(p)); p = pr2(p)
            ei, eb = isF(M, i, q[0]), blF(M, b, q[1])                                     # I = isq m, B = bl m
            ef, er = facF(ee, f, q[2]), rhsF(e, ee, r, q[3])                              # Fv = fact (ê+ê), Rv = rhsA ê (ê+ê)，ê = m + I(BB)
            c1 = leF(oneD, l, isN(l, hl), q[4]); c2 = cmF(m, l, q[5])
            c3_ = leF(times(f, l), r, isN(r, HR[0]), p)                                   # leb (Fv*L) Rv = true
            def S1_(x, y): e_ = E2(m, x, y); return it(leb(mu(fact(ad(e_, e_)), Lv_), rhsA(e_, ad(e_, e_))))
            a1 = tr(ef, lambda w: it(leb(mu(w, Lv_), Rv)), c3_); a2 = tr(er, lambda w: it(leb(mu(fact(toNat(ee)), Lv_), w)), a1)
            a3 = tr(ei, lambda x: S1_(x, B), ascribe(a2, S1_(I, B))); a4 = tr(eb, lambda y: S1_(isq(m), y), a3)
            return coreI(m, Lv_, c1, c2, a4)
        return go
    HR = [None]
    def r_(i, b, f, r, hr):
        HR[0] = hr; return exN(G, lambda l: psi_(Sem, M, i, b, f, r, l), lambda l, hl: last(i, b, f, r, l, hl))
    P5 = lambda i, b, f, r: exn(lambda l: psi_(Sem, M, i, b, f, r, l)); P4 = lambda i, b, f: exn(lambda r: P5(i, b, f, r)); P3 = lambda i, b: exn(lambda f: P4(i, b, f)); P2 = lambda i: exn(lambda b: P3(i, b))
    return exN(G, P2, lambda i, _: exN(G, lambda b: P3(i, b), lambda b, _: exN(G, lambda f: P4(i, b, f), lambda f, _: exN(G, lambda r: P5(i, b, f, r), lambda r, hr: r_(i, b, f, r, hr)))))(h)
R_fwd = ThmN('R_fwd', Nat, lambda m: R_(Sem, natD(m)), lambda m, h: it(core(m)), _Rf)
final = ThmN('final', PhiS, lambda h: pi(Nat, lambda m: it(Rpsi(m))), lambda h: lam(Nat, lambda m: natrec(lambda m: it(Rpsi(m)), rfl(tt), lambda m, _:
    ascribe(R_fwd(su(m), h(natD(su(m)), triv, natI1(natD(su(m)), rfl(Z)), leB(oneD, natD(su(m)), rfl(Z), ascribe(rfl(tt), it(leb(one, su(m))))))), it(Rpsi(su(m)))), m)))
# 代码与译式一致（定义等式），再接上定理 A 的内部形式
PHI_sat = Thm('PHI_sat', arr(Sat(PHI, r0), PhiS), lam(Sat(PHI, r0), lambda h: h))
MAIN = ThmN('MAIN', FP, ARS, lambda ar, har: Pf(AxT(ar), PHI), lambda ar, har, h: pi(Nat, lambda m: eq(Rpsi(m), tt)), lambda ar, har, h: final(PHI_sat(ThmA(ar, har, PHI, h, r0, ok0))))
# Ar 取空集的特例：不留任何参数
MAIN0 = Thm('MAIN0', arr(Pf(AxT(lam(Fm, lambda _: F)), PHI), pi(Nat, lambda m: eq(Rpsi(m), tt))),
    MAIN(lam(Fm, lambda _: F), lamN(Fm, lambda a: F, lambda a, h: bot(h, SOUND(a)))))
