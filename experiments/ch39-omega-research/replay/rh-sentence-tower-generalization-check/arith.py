"""第 7 节用到的自然数引理（rh-sentence-zero-axiom-interpretation.md 第 9.3 节中正方向需要的那些），以及 Rψ 的定义。a ≤ b 指 ∃ d, a + d = b。"""
from logic3 import *

def ad(a, b): return addN(a, b)
def mu(a, b): return mulN(a, b)
n2 = ThmN('r_N2', Nat, lambda n: eq(ad(Z, n), n), lambda n: natrec(lambda n: eq(ad(Z, n), n), rfl(Z), lambda k, i: cong(lambda x: su(x), i), n))
n3_ = ThmN('r_N3', Nat, Nat, lambda n, m: eq(ad(su(n), m), su(ad(n, m))), lambda n, m: natrec(lambda m: eq(ad(su(n), m), su(ad(n, m))), rfl(su(n)), lambda k, i: cong(lambda x: su(x), i), m))
n4 = ThmN('r_N4', Nat, Nat, lambda n, m: eq(ad(n, m), ad(m, n)), lambda n, m: natrec(lambda m: eq(ad(n, m), ad(m, n)), sym(n2(n)), lambda k, i: trans(cong(lambda x: su(x), i), sym(n3_(k, n))), m))
n5 = ThmN('r_N5', Nat, Nat, Nat, lambda n, m, k: eq(ad(ad(n, m), k), ad(n, ad(m, k))), lambda n, m, k: natrec(lambda k: eq(ad(ad(n, m), k), ad(n, ad(m, k))), rfl(ad(n, m)), lambda k, i: cong(lambda x: su(x), i), k))
def sinj(e): return cong(lambda x: pred(x), e)
n6 = ThmN('r_N6', Nat, Nat, Nat, lambda n, m, k: arr(eq(ad(n, m), ad(n, k)), eq(m, k)), lambda n, m, k: natrec(lambda n: arr(eq(ad(n, m), ad(n, k)), eq(m, k)), lam(eq(ad(Z, m), ad(Z, k)), lambda h: trans(sym(n2(m)), trans(h, n2(k)))),
    lambda n, i: lam(eq(ad(su(n), m), ad(su(n), k)), lambda h: i(ascribe(sinj(trans(sym(n3_(n, m)), trans(h, n3_(n, k)))), eq(ad(n, m), ad(n, k))))), n))
n9 = ThmN('r_N9', Nat, lambda n: eq(mu(Z, n), Z), lambda n: natrec(lambda n: eq(mu(Z, n), Z), rfl(Z), lambda k, i: i, n))
def swap(a, b, c): return trans(n5(a, b, c), trans(cong(lambda x: ad(a, x), n4(b, c)), sym(n5(a, c, b))))      # (a+b)+c = (a+c)+b
n10 = ThmN('r_N10', Nat, Nat, lambda n, m: eq(mu(su(n), m), ad(mu(n, m), m)), lambda n, m: natrec(lambda m: eq(mu(su(n), m), ad(mu(n, m), m)), rfl(Z),
    lambda m, i: ascribe(cong(lambda x: su(x), trans(cong(lambda x: ad(x, n), i), swap(mu(n, m), m, n))), eq(mu(su(n), su(m)), ad(mu(n, su(m)), su(m)))), m))
n11 = ThmN('r_N11', Nat, Nat, lambda n, m: eq(mu(n, m), mu(m, n)), lambda n, m: natrec(lambda m: eq(mu(n, m), mu(m, n)), sym(n9(n)), lambda m, i: trans(ascribe(cong(lambda x: ad(x, n), i), eq(mu(n, su(m)), ad(mu(m, n), n))), sym(n10(m, n))), m))
n12 = ThmN('r_N12', Nat, Nat, Nat, lambda n, m, k: eq(mu(n, ad(m, k)), ad(mu(n, m), mu(n, k))), lambda n, m, k: natrec(lambda k: eq(mu(n, ad(m, k)), ad(mu(n, m), mu(n, k))), rfl(mu(n, m)),
    lambda k, i: ascribe(trans(cong(lambda x: ad(x, n), i), n5(mu(n, m), mu(n, k), n)), eq(mu(n, ad(m, su(k))), ad(mu(n, m), mu(n, su(k))))), k))
# --- 序 ---
LE = Def('r_le', lamN(Nat, Nat, lambda a, b: Ex(Nat, lambda d: eq(ad(a, d), b))))
def leI(a, b, d, e): return ascribe(exI(Nat, lambda d: eq(ad(a, d), b), d, e), LE(a, b))
def leE(h, a, b, goal, k): return exE(ascribe(h, Ex(Nat, lambda d: eq(ad(a, d), b))), goal, k)
lrf = ThmN('r_O1a', Nat, lambda a: LE(a, a), lambda a: leI(a, a, Z, rfl(a)))
lad = ThmN('r_O1b', Nat, Nat, lambda a, k: LE(a, ad(a, k)), lambda a, k: leI(a, ad(a, k), k, rfl(ad(a, k))))
l1s = ThmN('r_O1c', Nat, lambda j: LE(one, su(j)), lambda j: leI(one, su(j), j, trans(n3_(Z, j), cong(lambda x: su(x), n2(j)))))
ltr = ThmN('r_O2', Nat, Nat, Nat, lambda a, b, c: LE(a, b), lambda a, b, c, h: LE(b, c), lambda a, b, c, h, k: LE(a, c), lambda a, b, c, h, k:
    leE(h, a, b, LE(a, c), lambda d, e: leE(k, b, c, LE(a, c), lambda d2, e2: leI(a, c, ad(d, d2), trans(sym(n5(a, d, d2)), trans(cong(lambda x: ad(x, d2), e), e2))))))
lsr = ThmN('r_O3', Nat, Nat, lambda a, b: LE(a, b), lambda a, b, h: LE(a, su(b)), lambda a, b, h: leE(h, a, b, LE(a, su(b)), lambda d, e: leI(a, su(b), su(d), cong(lambda x: su(x), e))))
def _o4(n, m, h):
    g = Or(LE(n, m), eq(n, su(m)))
    def k(d, e): return natrec(lambda d: arr(eq(ad(n, d), su(m)), g), lam(eq(ad(n, Z), su(m)), lambda e: inr(LE(n, m), eq(n, su(m)), ascribe(e, eq(n, su(m))))),
        lambda d, _: lam(eq(ad(n, su(d)), su(m)), lambda e: inl(LE(n, m), eq(n, su(m)), leI(n, m, d, ascribe(sinj(e), eq(ad(n, d), m))))), d)(e)
    return leE(h, n, su(m), g, k)
o4 = ThmN('r_O4', Nat, Nat, lambda n, m: LE(n, su(m)), lambda n, m, h: Or(LE(n, m), eq(n, su(m))), _o4)
o5 = ThmN('r_O5', Nat, lambda n: LE(n, Z), lambda n, h: eq(n, Z), lambda n, h: leE(h, n, Z, eq(n, Z), lambda d, e: natrec(lambda d: arr(eq(ad(n, d), Z), eq(n, Z)), lam(eq(ad(n, Z), Z), lambda e: ascribe(e, eq(n, Z))),
    lambda d, _: lam(eq(ad(n, su(d)), Z), lambda e: bot(succ_ne_zero(ad(n, d), e), eq(n, Z))), d)(e)))
o6 = ThmN('r_O6', Nat, lambda n: Not(LE(su(n), n)), lambda n: lam(LE(su(n), n), lambda h: leE(h, su(n), n, F, lambda d, e: succ_ne_zero(d, n6(n, su(d), Z, ascribe(trans(sym(n3_(n, d)), e), eq(ad(n, su(d)), ad(n, Z))))))))
lss = ThmN('r_ss', Nat, Nat, lambda a, b: LE(a, b), lambda a, b, h: LE(su(a), su(b)), lambda a, b, h: leE(h, a, b, LE(su(a), su(b)), lambda d, e: leI(su(a), su(b), d, trans(n3_(a, d), cong(lambda x: su(x), e)))))
lss2 = ThmN('r_ss2', Nat, Nat, lambda a, b: LE(su(a), su(b)), lambda a, b, h: LE(a, b), lambda a, b, h: leE(h, su(a), su(b), LE(a, b), lambda d, e: leI(a, b, d, ascribe(sinj(trans(sym(n3_(a, d)), e)), eq(ad(a, d), b)))))
def TRI(a, b): return Or(LE(su(a), b), Or(eq(a, b), LE(su(b), a)))
def _o7(a):
    def t1_(a, b, h): return inl(LE(su(a), b), Or(eq(a, b), LE(su(b), a)), h)
    def t2_(a, b, h): return inr(LE(su(a), b), Or(eq(a, b), LE(su(b), a)), inl(eq(a, b), LE(su(b), a), h))
    def t3_(a, b, h): return inr(LE(su(a), b), Or(eq(a, b), LE(su(b), a)), inr(eq(a, b), LE(su(b), a), h))
    return natrec(lambda a: pi(Nat, lambda b: TRI(a, b)), lam(Nat, lambda b: natrec(lambda b: TRI(Z, b), t2_(Z, Z, rfl(Z)), lambda k, _: t1_(Z, su(k), l1s(k)), b)),
        lambda a, i: lam(Nat, lambda b: natrec(lambda b: TRI(su(a), b), t3_(su(a), Z, l1s(a)), lambda k, _: orE(i(k), TRI(su(a), su(k)), lambda h: t1_(su(a), su(k), lss(su(a), k, h)),
            lambda h: orE(h, TRI(su(a), su(k)), lambda e: t2_(su(a), su(k), cong(lambda x: su(x), e)), lambda e: t3_(su(a), su(k), lss(su(k), a, e)))), b)), a)
o7 = ThmN('r_O7', Nat, lambda a: pi(Nat, lambda b: TRI(a, b)), _o7)
mleft = ThmN('r_ml', Nat, Nat, Nat, lambda c, a, b: LE(a, b), lambda c, a, b, h: LE(mu(c, a), mu(c, b)), lambda c, a, b, h: leE(h, a, b, LE(mu(c, a), mu(c, b)), lambda d, e: leI(mu(c, a), mu(c, b), mu(c, d), trans(sym(n12(c, a, d)), cong(lambda x: mu(c, x), e)))))
o8 = ThmN('r_O8', Nat, Nat, lambda a, b: LE(a, b), lambda a, b, h: LE(mu(a, a), mu(b, b)), lambda a, b, h: ltr(mu(a, a), mu(a, b), mu(b, b), mleft(a, a, b, h), tr(n11(b, a), lambda w: LE(w, mu(b, b)), mleft(b, a, b, h))))
aleft = ThmN('r_al', Nat, Nat, Nat, lambda c, a, b: LE(a, b), lambda c, a, b, h: LE(ad(c, a), ad(c, b)), lambda c, a, b, h: leE(h, a, b, LE(ad(c, a), ad(c, b)), lambda d, e: leI(ad(c, a), ad(c, b), d, trans(n5(c, a, d), cong(lambda x: ad(c, x), e)))))
def _o9(a, s, h):                                # su s * su s ≡ su (su s * s + s) = su ((s*s + s) + s)
    k = ltr(ad(mu(s, s), a), ad(mu(s, s), s), ad(ad(mu(s, s), s), s), aleft(mu(s, s), a, s, h), lad(ad(mu(s, s), s), s))
    e = ascribe(cong(lambda x: su(ad(x, s)), sym(n10(s, s))), eq(su(ad(ad(mu(s, s), s), s)), mu(su(s), su(s))))
    return tr(e, lambda w: LE(su(ad(mu(s, s), a)), w), lss(ad(mu(s, s), a), ad(ad(mu(s, s), s), s), k))
o9 = ThmN('r_O9', Nat, Nat, lambda a, s: LE(a, s), lambda a, s, h: LE(su(ad(mu(s, s), a)), mu(su(s), su(s))), _o9)
def no1(h, goal): return bot(succ_ne_zero(Z, o5(one, h)), goal)                                                                 # 1 ≤ 0 矛盾
o10a = ThmN('r_O10a', Nat, Nat, lambda f, l: LE(one, f), lambda f, l, h: LE(l, mu(f, l)), lambda f, l, h: natrec(lambda f: arr(LE(one, f), LE(l, mu(f, l))), lam(LE(one, Z), lambda h: no1(h, LE(l, mu(Z, l)))),
    lambda f, _: lam(LE(one, su(f)), lambda _: tr(trans(n4(l, mu(f, l)), sym(n10(f, l))), lambda w: LE(l, w), lad(l, mu(f, l)))), f)(h))
o10b = ThmN('r_O10b', Nat, Nat, lambda j, q: LE(one, j), lambda j, q, h: LE(q, mu(q, j)), lambda j, q, h: tr(n11(j, q), lambda w: LE(q, w), o10a(j, q, h)))
# --- P1：配对单射 ---
def _p1a(a, s, a2, s2, h, e):                    # a ≤ s，s² + a = s2² + a2 ⟹ ¬ s < s2
    def f(k):
        x = ad(mu(s, s), a); y = ltr(mu(su(s), su(s)), mu(s2, s2), x, o8(su(s), s2, k), tr(sym(e), lambda w: LE(mu(s2, s2), w), lad(mu(s2, s2), a2)))
        return o6(x, ltr(su(x), mu(su(s), su(s)), x, o9(a, s, h), y))
    return lam(LE(su(s), s2), f)
p1a = ThmN('r_P1a', Nat, Nat, Nat, Nat, lambda a, s, a2, s2: LE(a, s), lambda a, s, a2, s2, h: eq(ad(mu(s, s), a), ad(mu(s2, s2), a2)), lambda a, s, a2, s2, h, e: Not(LE(su(s), s2)), _p1a)
def _p1(a, b, a2, b2, e):
    s, s2 = ad(a, b), ad(a2, b2); g = And(eq(a, a2), eq(b, b2)); e1 = ascribe(e, eq(ad(mu(s, s), a), ad(mu(s2, s2), a2)))
    def mid(h):
        ea = n6(mu(s, s), a, a2, trans(e1, cong(lambda x: ad(mu(x, x), a2), sym(h))))
        return conj(ea, n6(a, b, b2, trans(h, cong(lambda x: ad(x, b2), sym(ea)))))
    return orE(o7(s, s2), g, lambda h: bot(p1a(a, s, a2, s2, lad(a, b), e1, h), g), lambda h: orE(h, g, mid, lambda k: bot(p1a(a2, s2, a, s, lad(a2, b2), sym(e1), k), g)))
P1 = ThmN('r_P1', Nat, Nat, Nat, Nat, lambda a, b, a2, b2: eq(pr(a, b), pr(a2, b2)), lambda a, b, a2, b2, e: And(eq(a, a2), eq(b, b2)), _p1)
