"""第 3.6 节：不用 Acc 的结构递归 J，引理 3.6 的两条。"""
from eps0b import *
import layers as Y
SEL, natL, powL, sumN = Y.SEL, Y.natL, Y.powL, Y.sumN
Fun = Def('Fun', lam(Nat, lambda k: natrec(lambda _: Type1, SEL, lambda k, ih: arr(ih, ih), k)))
LimF = Def('LimF', lam(Nat, lambda k: natrec(lambda k: arr(arr(Nat, Fun(k)), Fun(k)), sumN,
    lambda k, ih: ascribe(lam(arr(Nat, Fun(su(k))), lambda g: lam(Fun(k), lambda x: ih(lam(Nat, lambda n: g(n)(x))))), arr(arr(Nat, Fun(su(k))), Fun(su(k)))), k)))
def itr(k, f, n, x): return natrec(lambda _: Fun(k), x, lambda _, ih: f(ih), n)      # f 的 n 次迭代
Sk = Def('Sk', lam(Nat, lambda k: natrec(lambda k: Fun(su(k)), powL, lambda k, ih: ascribe(
    lam(Fun(su(k)), lambda f: lam(Fun(k), lambda x: LimF(k, lam(Nat, lambda n: itr(k, f, n, x))))), Fun(su(su(k)))), k)))
JT = pi(Nat, lambda k: arr(Fun(k), Fun(k)))
def JW(he, hr, n, k, x): return hr(k, itr(k, he(su(k), Sk(k)), su(n), x))
JJ = Def('JJ', lam(Cn, lambda a: cnrec(lambda _: JT, lamN(Nat, lambda k: Fun(k), lambda k, x: x), lambda e, n, r, he, hr: lamN(Nat, lambda k: Fun(k), lambda k, x: JW(he, hr, n, k, x)), a)))
layS = Def('layS', lam(Cn, lambda a: JJ(a, Z, natL)), arr(Cn, SEL))
scC = Def('scC', lam(Cn, lambda a: cnrec(lambda _: Cn, W(O, Z, O), lambda e, n, r, he, hr:
    cncase(lambda _: Cn, cncase(lambda _: Cn, W(O, su(n), O), lambda e2, n2, r2: W(W(e2, n2, r2), n, W(O, Z, O)), e), lambda e2, n2, r2: W(e, n, hr), r), a)))
def kx(f): return piN(Nat, lambda k: Fun(k), f)
def lkx(f): return lamN(Nat, lambda k: Fun(k), f)
S1 = lambda a: kx(lambda k, x: eq(JJ(scC(a), k, x), Sk(k)(JJ(a, k, x))))
def _S1(a):
    def w(e, n, r, he, hr):
        ro = cncase(lambda e: S1(W(e, n, O)), lkx(lambda k, x: rfl(JJ(scC(W(O, n, O)), k, x))), lambda e2, n2, r2: lkx(lambda k, x: rfl(JJ(scC(W(W(e2, n2, r2), n, O)), k, x))), e)
        rw = lambda e2, n2, r2: lam(S1(W(e2, n2, r2)), lambda ih: lkx(lambda k, x: ascribe(ih(k, itr(k, JJ(e, su(k), Sk(k)), su(n), x)),
            eq(JJ(scC(W(e, n, W(e2, n2, r2))), k, x), Sk(k)(JJ(W(e, n, W(e2, n2, r2)), k, x))))))
        return cncase(lambda r: arr(S1(r), S1(W(e, n, r))), lam(S1(O), lambda _: ro), rw, r)(hr)
    return cnrec(S1, lkx(lambda k, x: rfl(JJ(scC(O), k, x))), w, a)
J1_ = ThmN('J_succ', Cn, S1, _S1)
lay_succ = ThmN('layS_succ', Cn, lambda a: eq(layS(scC(a)), powL(layS(a))), lambda a: J1_(a, Z, natL))
def scpd_st(a): return arr(nfT(a), eq(kdC(a), one_), eq(scC(pdC(a)), a))
def _scpd(a):
    def w(e, n, r, he, hr):
        def eo(n): return natrec(lambda n: scpd_st(W(O, n, O)), lamN(nfT(W(O, Z, O)), eq(kdC(W(O, Z, O)), one_), lambda h, k: rfl(W(O, Z, O))),
            lambda m, _: lamN(nfT(W(O, su(m), O)), eq(kdC(W(O, su(m), O)), one_), lambda h, k: rfl(W(O, su(m), O))), n)
        ro = cncase(lambda e: scpd_st(W(e, n, O)), eo(n), lambda e2, n2, r2: lamN(nfT(W(W(e2, n2, r2), n, O)), eq(two_, one_), lambda h, k: bot(succ_ne_zero(Z, cong(lambda x: pred(x), k)), eq(scC(pdC(W(W(e2, n2, r2), n, O))), W(W(e2, n2, r2), n, O)))), e)
        def rw(e2, n2, r2):
            r = W(e2, n2, r2); a = W(e, n, r)
            def f(ih, h, k):
                i = ih(nf_r(e, n, r, h), ascribe(k, eq(kdC(r), one_)))      # scC (pdC r) = r
                # pdC r = o 时 scC (w e n o) 要看 e；nf 排除 e = o
                Q = lambda p: arr(eq(scC(p), r), eq(scC(W(e, n, p)), a))
                def po():
                    def on(e, hh): return cncase(lambda e: arr(eq(isLt(cmp(e2, e)), tt), eq(scC(O), r), eq(scC(W(e, n, O)), W(e, n, r))),
                        lamN(eq(isLt(cmp(e2, O)), tt), eq(scC(O), r), lambda h, _: bot(cncase(lambda x: arr(eq(isLt(cmp(x, O)), tt), F), lam(eq(ff, tt), lambda h: tf(sym(h))), lambda *_: lam(eq(ff, tt), lambda h: tf(sym(h))), e2)(h), eq(scC(W(O, n, O)), W(O, n, r)))),
                        lambda e3, n3, r3: lamN(eq(isLt(cmp(e2, W(e3, n3, r3))), tt), eq(scC(O), r), lambda h, q: ascribe(cong(lambda r: W(W(e3, n3, r3), n, r), q), eq(scC(W(W(e3, n3, r3), n, O)), W(W(e3, n3, r3), n, r)))), e)(hh)
                    return lam(eq(scC(O), r), lambda q: on(e, ascribe(nf_h(e, n, r, h), eq(isLt(cmp(e2, e)), tt)))(q))
                return ascribe(cncase(Q, po(), lambda e3, n3, r3: lam(eq(scC(W(e3, n3, r3)), r), lambda q: ascribe(cong(lambda r: W(e, n, r), q), eq(scC(W(e, n, W(e3, n3, r3))), a))), pdC(r))(i), eq(scC(pdC(a)), a))
            return lamN(scpd_st(r), nfT(a), eq(kdC(a), one_), f)
        return cncase(lambda r: arr(scpd_st(r), scpd_st(W(e, n, r))), lam(scpd_st(O), lambda _: ro), rw, r)(hr)
    return cnrec(scpd_st, lamN(nfT(O), eq(Z, one_), lambda h, k: bot(succ_ne_zero(Z, sym(k)), eq(scC(pdC(O)), O))), w, a)
scpd = ThmN('scpd', Cn, scpd_st, _scpd)
# 基本列 fs a m = a[m]
def Bas(e, fe, m):                               # (ω^e)[m]：e 是后继时 ω^{e⁻}·m，否则 ω^{e[m]}
    return natrec(lambda _: Cn, O, lambda k, _: natrec(lambda _: Cn, natrec(lambda _: Cn, O, lambda m2, _: W(pdC(e), m2, O), m), lambda _, __: W(fe(m), Z, O), k), kdC(e))
fs = Def('fs', lam(Cn, lambda a: cnrec(lambda _: arr(Nat, Cn), lam(Nat, lambda _: O), lambda e, n, r, he, hr: lam(Nat, lambda m:
    cncase(lambda _: Cn, natrec(lambda _: Cn, Bas(e, he, m), lambda n1, _: W(e, n1, Bas(e, he, m)), n), lambda *_: W(e, n, hr(m)), r)), a)))
def B(e, m): return Bas(e, fs(e), m)
def LG(k, a, x): return Ex(arr(Nat, Fun(k)), lambda g: And(eq(JJ(a, k, x), LimF(k, g)), pi(Nat, lambda m: eq(g(m), JJ(fs(a, m), k, x)))))
def LGi(k, a, x, g, h1, h2): return exI(arr(Nat, Fun(k)), lambda g: And(eq(JJ(a, k, x), LimF(k, g)), pi(Nat, lambda m: eq(g(m), JJ(fs(a, m), k, x)))), g, conj(h1, h2))
S2 = lambda a: arr(nfT(a), eq(kdC(a), two_), kx(lambda k, x: LG(k, a, x)))
kd3 = ThmN('kd3', Cn, lambda a: Or(eq(kdC(a), Z), Or(eq(kdC(a), one_), eq(kdC(a), two_))), lambda a: (lambda G, g0, g1_, g2_: cnrec(lambda a: G(kdC(a)), g0,
    lambda e, n, r, he, hr: cncase(lambda r: arr(G(kdC(r)), G(kdC(W(e, n, r)))), lam(G(Z), lambda _: cncase(lambda e: G(kdC(W(e, n, O))), g1_, lambda *_: g2_, e)), lambda *_: lam(G(kdC(W(*_))), lambda h: h), r)(hr), a))(
    lambda c: Or(eq(c, Z), Or(eq(c, one_), eq(c, two_))), inl(eq(Z, Z), Or(eq(Z, one_), eq(Z, two_)), rfl(Z)),
    inr(eq(one_, Z), Or(eq(one_, one_), eq(one_, two_)), inl(eq(one_, one_), eq(one_, two_), rfl(one_))), inr(eq(two_, Z), Or(eq(two_, one_), eq(two_, two_)), inr(eq(two_, one_), eq(two_, two_), rfl(two_)))))
def S2(a): return arr(nfT(a), eq(kdC(a), two_), kx(lambda k, x: LG(k, a, x)))
def _S2(a):
    def w(e, n, r, he, hr):
        def step(ne, e2, n2, r2):                # e = w e2 n2 r2 ≠ o：ω^e 步的极限形式，对任意 k y
            ee = W(e2, n2, r2)
            St = lambda ee: kx(lambda k, y: Ex(arr(Nat, Fun(k)), lambda g: And(eq(JJ(ee, su(k), Sk(k))(y), LimF(k, g)), pi(Nat, lambda m: eq(g(m), JJ(B(ee, m), k, y))))))
            return St
        Es = lambda e, k, y: Ex(arr(Nat, Fun(k)), lambda g: And(eq(JJ(e, su(k), Sk(k))(y), LimF(k, g)), pi(Nat, lambda m: eq(g(m), JJ(B(e, m), k, y)))))
        def Ei(e, k, y, g, h1, h2): return exI(arr(Nat, Fun(k)), lambda g: And(eq(JJ(e, su(k), Sk(k))(y), LimF(k, g)), pi(Nat, lambda m: eq(g(m), JJ(B(e, m), k, y)))), g, conj(h1, h2))
        def core(ne, hk0, k, y):                 # nf e、kdC e ≠ 0 ⟹ Es e k y
            def c1(h1):                          # e 是后继
                d = pdC(e); q = scpd(e, ne, h1); G_ = JJ(d, su(k), Sk(k)); g = lam(Nat, lambda n: itr(k, G_, n, y))
                a1 = ascribe(cong(lambda f: f(y), J1_(d, su(k), Sk(k))), eq(JJ(scC(d), su(k), Sk(k))(y), LimF(k, g)))
                a1 = tr(q, lambda e: eq(JJ(e, su(k), Sk(k))(y), LimF(k, g)), a1)
                bm = lambda c, m: natrec(lambda _: Cn, O, lambda k_, _: natrec(lambda _: Cn, natrec(lambda _: Cn, O, lambda m2, _: W(d, m2, O), m), lambda _, __: W(fs(e, m), Z, O), k_), c)
                pt = lam(Nat, lambda m: tr(sym(h1), lambda c: eq(g(m), JJ(bm(c, m), k, y)), natrec(lambda m: eq(g(m), JJ(bm(one_, m), k, y)), rfl(y), lambda m2, _: rfl(g(su(m2))), m)))
                return Ei(e, k, y, g, a1, pt)
            def c2(h2):                          # e 是极限：用归纳假设在级别 k+1 上
                def f(g2, hh):
                    g = lam(Nat, lambda m: g2(m)(y)); a1 = ascribe(cong(lambda f: f(y), pr1(hh)), eq(JJ(e, su(k), Sk(k))(y), LimF(k, g)))
                    bm = lambda c, m: natrec(lambda _: Cn, O, lambda k_, _: natrec(lambda _: Cn, natrec(lambda _: Cn, O, lambda m2, _: W(pdC(e), m2, O), m), lambda _, __: W(fs(e, m), Z, O), k_), c)
                    pt = lam(Nat, lambda m: tr(sym(h2), lambda c: eq(g(m), JJ(bm(c, m), k, y)), ascribe(cong(lambda f: f(y), pr2(hh)(m)), eq(g(m), JJ(bm(two_, m), k, y)))))
                    return Ei(e, k, y, g, a1, pt)
                return exE(he(ne, h2)(su(k), Sk(k)), Es(e, k, y), f)
            return orE(kd3(e), Es(e, k, y), lambda h: bot(hk0(h), Es(e, k, y)), lambda h: orE(h, Es(e, k, y), c1, c2))
        def ro():                                # r = o
            def f(h, kk):
                ne = nf_e(e, n, O, h)
                hk0 = lam(eq(kdC(e), Z), lambda h0: cncase(lambda e: arr(eq(kdC(W(e, n, O)), two_), eq(kdC(e), Z), F), lamN(eq(one_, two_), eq(Z, Z), lambda h, _: succ_ne_zero(Z, sym(cong(lambda x: pred(x), h)))),
                    lambda e2, n2, r2: lamN(eq(two_, two_), eq(kdC(W(e2, n2, r2)), Z), lambda _, h: K0(e2, n2, r2, h)), e)(kk, h0))
                def g(k, x):
                    y = itr(k, JJ(e, su(k), Sk(k)), n, x)
                    def u(g_, hh):
                        pt = lam(Nat, lambda m: trans(pr2(hh)(m), natrec(lambda n: eq(JJ(B(e, m), k, itr(k, JJ(e, su(k), Sk(k)), n, x)), JJ(fs(W(e, n, O), m), k, x)), rfl(JJ(B(e, m), k, x)), lambda n1, _: rfl(JJ(B(e, m), k, itr(k, JJ(e, su(k), Sk(k)), su(n1), x))), n)))
                        return LGi(k, W(e, n, O), x, g_, ascribe(pr1(hh), eq(JJ(W(e, n, O), k, x), LimF(k, g_))), pt)
                    return exE(core(ne, hk0, k, y), LG(k, W(e, n, O), x), u)
                return lkx(g)
            return lamN(nfT(W(e, n, O)), eq(kdC(W(e, n, O)), two_), f)
        def rw(e2, n2, r2):
            r = W(e2, n2, r2); a = W(e, n, r)
            def f(ih, h, kk):
                i = ih(nf_r(e, n, r, h), ascribe(kk, eq(kdC(r), two_)))
                def g(k, x):
                    y = itr(k, JJ(e, su(k), Sk(k)), su(n), x)
                    return exE(i(k, y), LG(k, a, x), lambda g_, hh: LGi(k, a, x, g_, ascribe(pr1(hh), eq(JJ(a, k, x), LimF(k, g_))), ascribe(pr2(hh), pi(Nat, lambda m: eq(g_(m), JJ(fs(a, m), k, x))))))
                return lkx(g)
            return lamN(S2(r), nfT(a), eq(kdC(a), two_), f)
        return cncase(lambda r: arr(S2(r), S2(W(e, n, r))), lam(S2(O), lambda _: ro()), rw, r)(hr)
    return cnrec(S2, lamN(nfT(O), eq(Z, two_), lambda h, k: bot(succ_ne_zero(one_, sym(k)), kx(lambda k, x: LG(k, O, x)))), w, a)
# 非 o 的记号类别不是 0
_K0 = ThmN('K0', Cn, lambda r: piN(Cn, Nat, lambda e, n: Not(eq(kdC(W(e, n, r)), Z))), lambda r: cnrec(lambda r: piN(Cn, Nat, lambda e, n: Not(eq(kdC(W(e, n, r)), Z))),
    lamN(Cn, Nat, lambda e, n: cncase(lambda e: Not(eq(kdC(W(e, n, O)), Z)), lam(eq(one_, Z), lambda h: succ_ne_zero(Z, h)), lambda *_: lam(eq(two_, Z), lambda h: succ_ne_zero(one_, h)), e)),
    lambda e2, n2, r2, _, hr: lamN(Cn, Nat, lambda e, n: ascribe(hr(e2, n2), Not(eq(kdC(W(e, n, W(e2, n2, r2))), Z)))), r))
def K0(e, n, r, h): return _K0(r, e, n)(h)
J2_ = ThmN('J_lim', Cn, S2, _S2)
lay_lim = ThmN('layS_lim', Cn, lambda a: nfT(a), lambda a, h: eq(kdC(a), two_), lambda a, h, k: Ex(arr(Nat, SEL), lambda g: And(eq(layS(a), sumN(g)), pi(Nat, lambda m: eq(g(m), layS(fs(a, m)))))),
    lambda a, h, k: ascribe(J2_(a, h, k, Z, natL), Ex(arr(Nat, SEL), lambda g: And(eq(layS(a), sumN(g)), pi(Nat, lambda m: eq(g(m), layS(fs(a, m))))))))
