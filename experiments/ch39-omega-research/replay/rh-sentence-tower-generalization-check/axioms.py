"""第 6、7 节：非逻辑公理的译式。译式由下面的公式构造子机械生成（∃ 译成 ¬∀¬，量词相对化到 SD）。"""
from atoms import *

# --- 翻译 ---
def fa(f): return pi(D, lambda x: arr(SD(x), f(x)))
def ex(f): return Not(pi(D, lambda x: arr(SD(x), Not(f(x)))))
def all_and(*xs):
    r = xs[-1]
    for x in reversed(xs[:-1]): r = And(x, r)
    return r
def biimp(a, b): return And(arr(a, b), arr(b, a))
natP = Def('natP', lam(D, lambda x: Lv(x, zeroD)))
def fan(f): return fa(lambda x: arr(natP(x), f(x)))
def exn(f): return ex(lambda x: And(natP(x), f(x)))
oneD = succD(zeroD); twoD = succD(oneD)
fD = Def('fD', lam(arr(Nat, Nat), lambda f: lam(D, lambda a: natD(f(toNat(a))))))
fD2 = Def('fD2', lam(arr(Nat, Nat, Nat), lambda f: lam(D, lambda a: lam(D, lambda b: natD(f(toNat(a), toNat(b)))))))
bn = Def('bn', lam(Bool, lambda b: boolrec(lambda _: Nat, Z, one, b)))
ixN = Def('ixN', lam(Nat, lambda n: bn(ix(n)))); ltN = Def('ltN', lam(Nat, lambda q: lam(Nat, lambda p: bn(lt(q, p)))))
def Ix(k): return eqv(fD(ixN, k), oneD)
def Suc(k): return And(Ix(k), eqv(fD(kd, k), oneD))
def Lim(k): return And(Ix(k), eqv(fD(kd, k), twoD))
def pm(k): return fD(pd, k)
def prec(q, p): return eqv(fD2(ltN, q, p), oneD)
def exIntro(f, w, sw, pf): return lam(pi(D, lambda x: arr(SD(x), Not(f(x)))), lambda H: H(w, sw, pf))

# --- (R1)–(R3) ---
bn1 = ThmN('bn1', Bool, lambda b: arr(eq(bn(b), one), eq(b, tt)), lambda b: boolrec(lambda b: arr(eq(bn(b), one), eq(b, tt)),
    lam(eq(bn(ff), one), lambda h: bot(succ_ne_zero(Z, sym(h)), eq(ff, tt))), lam(eq(bn(tt), one), lambda h: rfl(tt)), b))
def natI(a, b, e): return mpr(iff_symm(eqv_nat_iff(a, b, rfl(Z), rfl(Z))), e)       # 两个数项：Nat 等式给出 eqv
def ofIx(k, h): return bn1(ix(toNat(k)), toNat_cong(fD(ixN, k), oneD, h))
def toIx(k, e): return natI(fD(ixN, k), oneD, ascribe(cong(lambda b: bn(b), e), eq(toNat(fD(ixN, k)), toNat(oneD))))
def ofPrec(q, p, h): return bn1(lt(toNat(q), toNat(p)), toNat_cong(fD2(ltN, q, p), oneD, h))
def toPrec(q, p, e): return natI(fD2(ltN, q, p), oneD, ascribe(cong(lambda b: bn(b), e), eq(toNat(fD2(ltN, q, p)), toNat(oneD))))
R3s = ThmN('R3s', D, lambda k: Iff(Suc(k), Sc(toNat(k))), lambda k: iffI(Suc(k), Sc(toNat(k)),
    lambda h: ascribe(conj(ofIx(k, pr1(h)), toNat_cong(fD(kd, k), oneD, pr2(h))), Sc(toNat(k))),
    lambda h: conj(toIx(k, pr1(h)), natI(fD(kd, k), oneD, pr2(h)))))
R3l = ThmN('R3l', D, lambda k: Iff(Lim(k), Lm(toNat(k))), lambda k: iffI(Lim(k), Lm(toNat(k)),
    lambda h: ascribe(conj(ofIx(k, pr1(h)), toNat_cong(fD(kd, k), twoD, pr2(h))), Lm(toNat(k))),
    lambda h: conj(toIx(k, pr1(h)), natI(fD(kd, k), twoD, pr2(h)))))
def lvI(a, k, h1, h2): return ascribe(conj(h1, h2), Lv(a, k))
def natI1(k, h): return ascribe(conj(ascribe(rfl(Z), IsNat(zeroD)), ascribe(h, eq(f1(k), toNat(zeroD)))), natP(k))      # IsNat k 给出 Nat(k)*

# --- (T0)(T1) ---
def _T0(x, k, h):
    n = toNat(k); g = Ix(k)
    def no(e):
        E = trans(cong(lambda m: Ly(m), pr2(h)), U3(n, e))
        return C('Empty.rec', 0)(lam(Empty, lambda _: g), ascribe(CST(E, f2(x)), Empty))
    return conj(natI1(k, pr1(h)), orE(bool_cases(ix(n)), g, lambda e: toIx(k, e), no))
T0 = Thm('T0', fa(lambda x: fa(lambda k: arr(Lv(x, k), And(natP(k), Ix(k))))),
    lamN(D, lambda x: SD(x), D, lambda x, _, k: SD(k), lambda x, _, k, _2: Lv(x, k), lambda x, _, k, _2, h: _T0(x, k, h)))
T1a = Thm('T1a', fa(lambda x: exn(lambda k: Lv(x, k))), lamN(D, lambda x: SD(x), lambda x, _: exIntro(lambda k: And(natP(k), Lv(x, k)),
    natD(f1(x)), triv, conj(natI1(natD(f1(x)), rfl(Z)), lvI(x, natD(f1(x)), rfl(Z), rfl(f1(x)))))))
T1b = Thm('T1b', fa(lambda x: fa(lambda k: fa(lambda k2: arr(And(Lv(x, k), Lv(x, k2)), eqv(k, k2))))),
    lamN(D, lambda x: SD(x), D, lambda x, a, k: SD(k), D, lambda x, a, k, b, k2: SD(k2), lambda x, a, k, b, k2, c: And(Lv(x, k), Lv(x, k2)),
        lambda x, a, k, b, k2, c, h: mp(eqv_nat_iff(k, k2, pr1(pr1(h)), pr1(pr2(h))), trans(sym(pr2(pr1(h))), pr2(pr2(h))))))
# --- (T3) ---
def _T3(x, X, h):
    k = natD(f1(X)); body = lambda k: And(natP(k), all_and(Suc(k), Lv(X, k), Lv(x, pm(k)))); g = ex(body)
    return memE(ascribe(h, MEM(x, X)), g, lambda hp, e, m: exIntro(body, k, triv, conj(natI1(k, rfl(Z)), conj(mpr(R3s(k), hp),
        conj(lvI(X, k, rfl(Z), rfl(f1(X))), lvI(x, pm(k), rfl(Z), e))))))
T3 = Thm('T3', fa(lambda x: fa(lambda X: arr(mem(x, X), exn(lambda k: all_and(Suc(k), Lv(X, k), Lv(x, pm(k))))))),
    lamN(D, lambda x: SD(x), D, lambda x, a, X: SD(X), lambda x, a, X, b: mem(x, X), lambda x, a, X, b, h: _T3(x, X, h)))
# --- (T4a) ---
def _T4a(l, k):
    n = toNat(l)
    def on(q, v):
        x = dp(q, v); pre = all_and(Lim(l), natP(l), Lv(x, k), prec(k, l))
        def body(h):
            hp = mp(R3l(l), pr1(h)); hl = pr2(pr1(pr2(h))); e = pr2(pr1(pr2(pr2(h)))); hq = ofPrec(k, l, pr2(pr2(pr2(h))))
            hq2 = tr(sym(e), lambda w: eq(lt(w, n), tt), hq)
            return lvI(iotaD(l, x), l, hl, tr(sym(I1(n, hp, q, hq2, v)), lambda w: eq(f1(w), n), rfl(n)))
        return lam(pre, body)
    return on
T4a = Thm('T4a', fa(lambda l: fa(lambda x: fa(lambda k: arr(all_and(Lim(l), natP(l), Lv(x, k), prec(k, l)), Lv(iotaD(l, x), l))))),
    lamN(D, lambda l: SD(l), D, lambda l, a, x: SD(x), D, lambda l, a, x, b, k: SD(k), lambda l, a, x, b, k, c:
        dcase(lambda x: arr(all_and(Lim(l), natP(l), Lv(x, k), prec(k, l)), Lv(iotaD(l, x), l)), _T4a(l, k), x)))
# --- (T4b) ---
def T4bG(l, y): return exn(lambda k: ex(lambda x: all_and(prec(k, l), Lv(x, k), eqv(y, iotaD(l, x)))))
def _T4b(l, hp):                                 # 目标：∀ z, SD ⟨n,z⟩ → G ⟨n,z⟩，n = toNat l
    n = toNat(l)
    def body(z, s):
        g = T4bG(l, dp(n, z))
        def go(q, hq, v, ez):
            Y = dp(n, inj(n, hp, q, hq, v)); x = dp(q, v); k = natD(q)
            def pf(s):
                sv = mp(J2(n, hp, q, hq, v), s)
                inner = lambda x: all_and(prec(k, l), Lv(x, k), eqv(Y, iotaD(l, x)))
                e = tr(sym(I1(n, hp, q, hq, v)), lambda w: eqv(Y, w), eqv_refl(Y))
                p2 = exIntro(inner, x, sv, conj(toPrec(k, l, hq), conj(lvI(x, k, rfl(Z), rfl(q)), e)))
                return exIntro(lambda k: And(natP(k), ex(lambda x: all_and(prec(k, l), Lv(x, k), eqv(Y, iotaD(l, x))))), k, triv, conj(natI1(k, rfl(Z)), p2))
            return tr(sym(ez), lambda w: arr(SD(dp(n, w)), T4bG(l, dp(n, w))), lam(SD(Y), pf))(s)
        return exE(J1(n, hp, z), g, lambda q, r: exE(r, g, lambda hq, r2: exE(r2, g, lambda v, ez: go(q, hq, v, ez))))
    return lamN(cC(Ly(n)), lambda z: SD(dp(n, z)), body)
def _T4b2(l):
    def on(p, z):
        y = dp(p, z)
        def body(s, h):
            hp = mp(R3l(l), pr1(h)); e = pr2(pr2(h))
            return J(sym(e), lambda p, e: pi(cC(Ly(p)), lambda z: arr(SD(dp(p, z)), T4bG(l, dp(p, z)))), _T4b(l, hp))(z, s)
        return lamN(SD(y), lambda s: And(Lim(l), Lv(y, l)), body)
    return on
T4b = Thm('T4b', fa(lambda l: fa(lambda y: arr(And(Lim(l), Lv(y, l)), T4bG(l, y)))),
    lamN(D, lambda l: SD(l), D, lambda l, a, y: dcase(lambda y: arr(SD(y), And(Lim(l), Lv(y, l)), T4bG(l, y)), _T4b2(l), y)))
# --- (T4c) ---
def T4cH(l, x, k, x2, k2): return all_and(Lim(l), natP(l), Lv(x, k), prec(k, l), Lv(x2, k2), prec(k2, l), eqv(iotaD(l, x), iotaD(l, x2)))
def _T4c(l, k, k2):
    n = toNat(l)
    def on(q, v):
        def on2(q2, v2):
            x, x2 = dp(q, v), dp(q2, v2)
            def body(h):
                hp = mp(R3l(l), pr1(h)); r = pr2(pr2(h))
                hq = tr(sym(pr2(pr1(r))), lambda w: eq(lt(w, n), tt), ofPrec(k, l, pr1(pr2(r)))); r2 = pr2(pr2(r))
                hq2 = tr(sym(pr2(pr1(r2))), lambda w: eq(lt(w, n), tt), ofPrec(k2, l, pr1(pr2(r2)))); e = pr2(pr2(r2))
                i1, i2 = inj(n, hp, q, hq, v), inj(n, hp, q2, hq2, v2)
                e1 = tr(I1(n, hp, q, hq, v), lambda w: eqv(w, iotaD(l, x2)), e)
                e2 = tr(I1(n, hp, q2, hq2, v2), lambda w: eqv(dp(n, i1), w), e1)
                return exE(e2, eqv(x, x2), lambda h0, e0: mp(J3(n, hp, q, hq, v, q2, hq2, v2), tr(trF_self(Ly, n, h0, i1), lambda w: cE(Ly(n), w, i2), e0)))
            return lam(T4cH(l, x, k, x2, k2), body)
        return lam(D, lambda x2: dcase(lambda x2: arr(T4cH(l, dp(q, v), k, x2, k2), eqv(dp(q, v), x2)), on2, x2))
    return on
T4c = Thm('T4c', fa(lambda l: fa(lambda x: fa(lambda k: fa(lambda x2: fa(lambda k2: arr(T4cH(l, x, k, x2, k2), eqv(x, x2))))))),
    lamN(D, lambda l: SD(l), D, lambda l, a, x: SD(x), D, lambda l, a, x, b, k: SD(k), D, lambda l, a, x, b, k, c, x2: SD(x2), D, lambda l, a, x, b, k, c, x2, d, k2: SD(k2),
        lambda l, a, x, b, k, c, x2, d, k2, e: dcase(lambda x: pi(D, lambda x2: arr(T4cH(l, x, k, x2, k2), eqv(x, x2))), _T4c(l, k, k2), x)(x2)))
# --- (T5) ---
PD = arr(D, Prop)
def cP(p, G): return lam(cC(Ly(pd(p))), lambda v: And(cS(Ly(pd(p)), v), G(dp(pd(p), v))))
compD = Def('compD', lamN(Nat, lambda p: Sc(p), PD, lambda p, hp, G: dp(p, up(p, hp, cP(p, G)))), piN(Nat, lambda p: Sc(p), PD, lambda p, hp, G: D))
def STAB(G): return pi(D, lambda a: arr(SD(a), nn(G(a)), G(a)))
def REP(G): return piN(D, D, lambda a, b: arr(SD(a), SD(b), eqv(a, b), G(a), G(b)))
def _cSD(p, hp, G, hs, hr):
    A = Ly(pd(p)); Q = cP(p, G); q = lambda v: dp(pd(p), v)
    c1 = lamN(cC(A), lambda x: Q(x), lambda x, h: pr1(h))
    c2 = lamN(cC(A), lambda x: cS(A, x), lambda x, s: nn(Q(x)), lambda x, s, h: ascribe(conj(s, hs(q(x), s, lam(Not(G(q(x))), lambda n: h(lam(Q(x), lambda k: n(pr2(k))))))), Q(x)))
    c3_ = lamN(cC(A), cC(A), lambda x, y: cS(A, x), lambda x, y, s: cS(A, y), lambda x, y, s, s2: cE(A, x, y), lambda x, y, s, s2, e: Q(x),
               lambda x, y, s, s2, e, h: ascribe(conj(s2, hr(q(x), q(y), s, s2, same(Ly, pd(p), x, y, e), pr2(h))), Q(y)))
    cl = ascribe(conj(ascribe(c1, cl1(A, Q)), conj(ascribe(c2, cl2(A, Q)), ascribe(c3_, cl3(A, Q)))), cS(powL(A), Q))
    return mpr(K1(p, hp, up(p, hp, Q)), tr(sym(K3(p, hp, Q)), lambda w: cS(powL(A), w), cl))
compD_SD = ThmN('compD_SD', Nat, lambda p: Sc(p), PD, lambda p, hp, G: STAB(G), lambda p, hp, G, hs: REP(G),
    lambda p, hp, G, hs, hr: SD(compD(p, hp, G)), _cSD)
def _cmem(p, hp, G):
    X = compD(p, hp, G); Q = cP(p, G); c = lambda a: And(eq(f1(a), pd(p)), And(SD(a), G(a))); m0 = lambda v: M0(p, hp, up(p, hp, Q), v)
    def on(q, v):
        a = dp(q, v)
        def fwd(h): return memE(ascribe(h, MEM(a, X)), c(a), lambda hp2, e, m: J(sym(e), lambda q, e: pi(cC(Ly(q)), lambda v: arr(mem(dp(q, v), X), c(dp(q, v)))),
            lamN(cC(Ly(pd(p))), lambda v: mem(dp(pd(p), v), X), lambda v, h: (lambda k: ascribe(conj(rfl(pd(p)), k), c(dp(pd(p), v))))(ascribe(tr(K3(p, hp, Q), lambda w: w(v), mp(m0(v), h)), Q(v)))))(v, h))
        def bwd(h): return J(sym(pr1(h)), lambda q, e: pi(cC(Ly(q)), lambda v: arr(SD(dp(q, v)), G(dp(q, v)), mem(dp(q, v), X))),
            lamN(cC(Ly(pd(p))), lambda v: SD(dp(pd(p), v)), lambda v, s: G(dp(pd(p), v)), lambda v, s, g:
                mpr(m0(v), tr(sym(K3(p, hp, Q)), lambda w: w(v), ascribe(conj(s, g), Q(v))))))(v, pr1(pr2(h)), pr2(pr2(h)))
        return iffI(mem(a, X), c(a), fwd, bwd)
    return lam(D, lambda a: dcase(lambda a: Iff(mem(a, X), c(a)), on, a))
compD_mem = Thm('compD_mem', piN(Nat, lambda p: Sc(p), PD, lambda p, hp, G: pi(D, lambda a: Iff(mem(a, compD(p, hp, G)), And(eq(f1(a), pd(p)), And(SD(a), G(a)))))),
    lamN(Nat, lambda p: Sc(p), PD, _cmem))
def T5G(l, G): return lambda X: And(Lv(X, l), fa(lambda x: biimp(mem(x, X), And(Lv(x, pm(l)), G(x)))))
def _T5(l, sl, G, hs, hr, hl, hc):
    n = toNat(l); hp = mp(R3s(l), hc); X = compD(n, hp, G)
    def each(x, sx):
        r = compD_mem(n, hp, G, x)
        return conj(lam(mem(x, X), lambda h: conj(lvI(x, pm(l), rfl(Z), pr1(mp(r, h))), pr2(pr2(mp(r, h))))),
                    lam(And(Lv(x, pm(l)), G(x)), lambda h: mpr(r, conj(pr2(pr1(h)), conj(sx, pr2(h))))))
    return exIntro(T5G(l, G), X, compD_SD(n, hp, G, hs, hr), conj(lvI(X, l, pr2(hl), rfl(n)), lamN(D, lambda x: SD(x), each)))
T5 = ThmN('T5', D, lambda l: SD(l), PD, lambda l, s, G: STAB(G), lambda l, s, G, h: REP(G), lambda l, s, G, h, h2: natP(l), lambda l, s, G, h, h2, h3: Suc(l),
    lambda l, s, G, *r: ex(T5G(l, G)), _T5)
# --- (T6) ---
def T6H(l, X, Y): return all_and(Suc(l), Lv(X, l), Lv(Y, l), fa(lambda x: biimp(mem(x, X), mem(x, Y))))
def _T6(l):
    n = toNat(l)
    def on(p, U):
        def on2(p2, W):
            def body(h):
                hp = mp(R3s(l), pr1(h)); e1 = pr2(pr1(pr2(h))); e2 = pr2(pr1(pr2(pr2(h)))); H = pr2(pr2(pr2(h)))
                hyp = lambda X, Y: fa(lambda x: biimp(mem(x, X), mem(x, Y)))
                def base(U, W, H):
                    def pt(v, s):
                        z = dp(pd(n), v); a, b = M0(n, hp, U, v), M0(n, hp, W, v); k = H(z, s)
                        return iffI(dn(n, hp, U, v), dn(n, hp, W, v), lambda d: mp(b, pr1(k)(mpr(a, d))), lambda d: mp(a, pr2(k)(mpr(b, d))))
                    return same(Ly, n, U, W, mpr(K2(n, hp, U, W), lamN(cC(Ly(pd(n))), lambda v: cS(Ly(pd(n)), v), pt)))
                B = lamN(cC(Ly(n)), cC(Ly(n)), lambda U, W: hyp(dp(n, U), dp(n, W)), base)
                M1 = lambda p2: lambda p: piN(cC(Ly(p)), cC(Ly(p2)), lambda U, W: arr(hyp(dp(p, U), dp(p2, W)), eqv(dp(p, U), dp(p2, W))))
                s1 = J(sym(e1), lambda p, e: M1(n)(p), B)
                return J(sym(e2), lambda p2, e: M1(p2)(p), s1)(U, W, H)
            return lam(T6H(l, dp(p, U), dp(p2, W)), body)
        return lam(D, lambda Y: dcase(lambda Y: arr(T6H(l, dp(p, U), Y), eqv(dp(p, U), Y)), on2, Y))
    return on
T6 = Thm('T6', fa(lambda l: fa(lambda X: fa(lambda Y: arr(T6H(l, X, Y), eqv(X, Y))))),
    lamN(D, lambda l: SD(l), D, lambda l, a, X: SD(X), D, lambda l, a, X, b, Y: SD(Y), lambda l, a, X, b, Y, c:
        dcase(lambda X: pi(D, lambda Y: arr(T6H(l, X, Y), eqv(X, Y))), _T6(l), X)(Y)))
# --- (T7)(T8) ---
def _T7(Q, h, n, sn, hn):
    key = lambda m: natrec(lambda m: Q(natD(m)), pr1(h), lambda m, ih: pr2(h)(natD(m), triv, natI1(natD(m), rfl(Z)), ih), m)
    return tr(nat_norm(n, pr2(hn)), lambda w: Q(w), key(toNat(n)))
T7 = ThmN('T7', PD, lambda Q: And(Q(zeroD), fan(lambda n: arr(Q(n), Q(succD(n))))), D, lambda Q, h, n: SD(n), lambda Q, h, n, s: natP(n), lambda Q, h, n, s, hn: Q(n), _T7)
def _T8(Q, hs, p, sp, hp):
    M = lam(Nat, lambda m: lam(Acc(m), lambda _: Q(natD(m))))
    def minor(m, h1, ih):
        def low(q, sq, hq, hlt): return tr(nat_norm(q, pr2(hq)), lambda w: Q(w), ih(toNat(q), ascribe(ofPrec(q, natD(m), hlt), Rn(toNat(q), m))))
        return hs(natD(m), triv, natI1(natD(m), rfl(Z)), lamN(D, lambda q: SD(q), lambda q, s: natP(q), lambda q, s, h: prec(q, natD(m)), low))
    return tr(nat_norm(p, pr2(hp)), lambda w: Q(w), accrec(M, minor, toNat(p), N1(toNat(p)), 0))
T8 = ThmN('T8', PD, lambda Q: fan(lambda p: arr(fan(lambda q: arr(prec(q, p), Q(q))), Q(p))), D, lambda Q, h, p: SD(p), lambda Q, h, p, s: natP(p), lambda Q, h, p, s, hp: Q(p), _T8)
# --- 第 7 节：层 1 的特殊对象；推论 A2 ---
addN = C('add') if 'add' in ENV else Def('add', lamN(Nat, Nat, lambda a, b: natrec(lambda _: Nat, a, lambda k, ih: su(ih), b)))
mulN = Def('mul', lamN(Nat, Nat, lambda a, b: natrec(lambda _: Nat, Z, lambda k, ih: addN(ih, a), b)))
pr = Def('pr', lamN(Nat, Nat, lambda a, b: addN(mulN(addN(a, b), addN(a, b)), a))); hp1 = conj(N3a, N3b)      # π(a, b) = (a+b)²+a
def gG(G): return lam(D, lambda a: nn(Ex(Nat, lambda u: eq(toNat(a), pr(u, G(u))))))
X0 = Def('X0', lam(arr(Nat, Nat), lambda G: compD(one, ascribe(hp1, Sc(one)), gG(G))))
def n3(t, h): return lam(t, lambda x: h(lam(Not(t), lambda n: n(x))))     # ¬¬¬t → ¬t
X0_SD = ThmN('X0_SD', arr(Nat, Nat), lambda G: SD(X0(G)), lambda G: compD_SD(one, ascribe(hp1, Sc(one)), gG(G),
    lamN(D, lambda a: SD(a), lambda a, s: nn(gG(G)(a)), lambda a, s, h: ascribe(n3(Not(Ex(Nat, lambda u: eq(toNat(a), pr(u, G(u))))), h), gG(G)(a))),
    lamN(D, D, lambda a, b: SD(a), lambda a, b, s: SD(b), lambda a, b, s, s2: eqv(a, b), lambda a, b, s, s2, e: gG(G)(a), lambda a, b, s, s2, e, h:
        tr(toNat_cong(a, b, e), lambda w: nn(Ex(Nat, lambda u: eq(w, pr(u, G(u))))), h))))
mem_X0 = ThmN('mem_X0', arr(Nat, Nat), Nat, lambda G, c: Iff(mem(natD(c), X0(G)), nn(Ex(Nat, lambda u: eq(c, pr(u, G(u)))))), lambda G, c:
    iffI(mem(natD(c), X0(G)), nn(Ex(Nat, lambda u: eq(c, pr(u, G(u))))), lambda h: pr2(pr2(mp(compD_mem(one, ascribe(hp1, Sc(one)), gG(G), natD(c)), h))),
         lambda h: mpr(compD_mem(one, ascribe(hp1, Sc(one)), gG(G), natD(c)), conj(ascribe(sym(N3c), eq(f1(natD(c)), pd(one))), conj(triv, ascribe(h, gG(G)(natD(c))))))))
A2 = ThmN('A2', arr(Nat, Nat), lambda f: fan(lambda m: eqv(fD(f, m), oneD)), Nat, lambda f, h, m: eq(f(m), one),
    lambda f, h, m: toNat_cong(fD(f, natD(m)), oneD, h(natD(m), triv, natI1(natD(m), rfl(Z)))))
# --- (T2) ---
def plus(a, b): return fD2(addN, a, b)
def times(a, b): return fD2(mulN, a, b)
T2a = Thm('T2a', And(natP(zeroD), And(fan(lambda n: natP(succD(n))), fan(lambda n: fan(lambda m: And(natP(plus(n, m)), natP(times(n, m))))))),
    conj(natI1(zeroD, rfl(Z)), conj(lamN(D, lambda n: SD(n), lambda n, s: natP(n), lambda n, s, h: natI1(succD(n), rfl(Z))),
        lamN(D, lambda n: SD(n), lambda n, s: natP(n), D, lambda n, s, h, m: SD(m), lambda n, s, h, m, s2: natP(m), lambda n, s, h, m, s2, h2: conj(natI1(plus(n, m), rfl(Z)), natI1(times(n, m), rfl(Z)))))))
T2b = Thm('T2b', And(fan(lambda n: Not(eqv(zeroD, succD(n)))), fan(lambda n: fan(lambda m: arr(eqv(succD(n), succD(m)), eqv(n, m))))),
    conj(lamN(D, lambda n: SD(n), lambda n, s: natP(n), lambda n, s, h: eqv(zeroD, succD(n)), lambda n, s, h, e: succ_ne_zero(toNat(n), sym(ascribe(toNat_cong(zeroD, succD(n), e), eq(Z, su(toNat(n))))))),
         lamN(D, lambda n: SD(n), lambda n, s: natP(n), D, lambda n, s, h, m: SD(m), lambda n, s, h, m, s2: natP(m), lambda n, s, h, m, s2, h2: eqv(succD(n), succD(m)), lambda n, s, h, m, s2, h2, e:
              mp(eqv_nat_iff(n, m, ascribe(pr2(h), IsNat(n)), ascribe(pr2(h2), IsNat(m))), cong(lambda x: pred(x), ascribe(toNat_cong(succD(n), succD(m), e), eq(su(toNat(n)), su(toNat(m)))))))))
T2c = Thm('T2c', fan(lambda n: all_and(eqv(plus(n, zeroD), n), eqv(times(n, zeroD), zeroD), fan(lambda m: And(eqv(plus(n, succD(m)), succD(plus(n, m))), eqv(times(n, succD(m)), plus(times(n, m), n)))))),
    lamN(D, lambda n: SD(n), lambda n, s: natP(n), lambda n, s, h: conj(mp(eqv_nat_iff(plus(n, zeroD), n, rfl(Z), ascribe(pr2(h), IsNat(n))), rfl(toNat(n))), conj(natI(times(n, zeroD), zeroD, rfl(Z)),
        lamN(D, lambda m: SD(m), lambda m, s: natP(m), lambda m, s, h: conj(natI(plus(n, succD(m)), succD(plus(n, m)), rfl(toNat(plus(n, succD(m))))), natI(times(n, succD(m)), plus(times(n, m), n), rfl(toNat(times(n, succD(m)))))))))))
