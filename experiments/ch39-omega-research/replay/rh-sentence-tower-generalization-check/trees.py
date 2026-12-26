"""第 9.1 节：树序数指标。eqO、来回搬运 T、引理 9.1、定理 9.1（eqv'、mem' 的四条性质）。"""
from layers import *

Ot = C('Ot'); FO = arr(Nat, Ot)
add_ind('Ot', 0, 0, lambda: Type, [('Ot.z', lambda: Ot), ('Ot.s', lambda: arr(Ot, Ot)), ('Ot.lim', lambda: arr(FO, Ot))])
oz, os_, ol = C('Ot.z'), C('Ot.s'), C('Ot.lim')
def orec(mot, z, s, l, o):                       # s(o, ih), l(f, ih)
    M = lam(Ot, mot); return C('Ot.rec', sortof(M(oz)))(M, z, lamN(Ot, lambda o: mot(o), s), lamN(FO, lambda f: pi(Nat, lambda n: mot(f(n))), l), o)
layO = Def('layO', lam(Ot, lambda o: orec(lambda _: SEL, natL, lambda o, ih: powL(ih), lambda f, ih: sumN(ih), o)))
eqO = Def('eqO', lam(Ot, lambda o: orec(lambda _: arr(Ot, Prop), lam(Ot, lambda p: orec(lambda _: Prop, T, lambda q, _: F, lambda g, _: F, p)),
    lambda o, ih: lam(Ot, lambda p: orec(lambda _: Prop, F, lambda q, _: ih(q), lambda g, _: F, p)),
    lambda f, ih: lam(Ot, lambda p: orec(lambda _: Prop, F, lambda q, _: F, lambda g, _: pi(Nat, lambda n: ih(n, g(n))), p)), o)))
def fam(f): return lam(Nat, lambda n: layO(f(n)))
def cO(o): return cC(layO(o))
def two(o, mot, zz, ss, ll, sort=0):
    """对 (o, o') 同时分形状。mot(o,o') 形如 eqO o o' → …；形状不同时前提是 False。ss(o,ih,q)、ll(f,ih,g)：形状相同的情形。"""
    M = lambda o: pi(Ot, lambda p: mot(o, p))
    def absd(o, p):
        t = whnf(mot(o, p)); x = fresh(t.a); return lams([x], bot(ascribe(x, F), inst(t.b, x)))
    c = lambda o, z, s, l: lam(Ot, lambda p: orec(lambda p: mot(o, p), z if z else absd(o, oz), (lambda q, _: s(q)) if s else (lambda q, _: absd(o, os_(q))),
                                                  (lambda g, _: l(g)) if l else (lambda g, _: absd(o, ol(g))), p))
    return orec(M, c(oz, zz, None, None), lambda o, ih: c(os_(o), None, lambda q: ss(o, ih, q), None), lambda f, ih: c(ol(f), None, None, lambda g: ll(f, ih, g)), o)
O_refl = ThmN('O_refl', Ot, lambda o: eqO(o, o), lambda o: orec(lambda o: eqO(o, o), triv, lambda o, ih: ascribe(ih, eqO(os_(o), os_(o))), lambda f, ih: ascribe(ih, eqO(ol(f), ol(f))), o))
O_symm = ThmN('O_symm', Ot, lambda o: pi(Ot, lambda p: arr(eqO(o, p), eqO(p, o))), lambda o: two(o, lambda o, p: arr(eqO(o, p), eqO(p, o)), lam(T, lambda h: h),
    lambda o, ih, q: lam(eqO(os_(o), os_(q)), lambda h: ih(q, h)), lambda f, ih, g: lam(eqO(ol(f), ol(g)), lambda h: lam(Nat, lambda n: ih(n, g(n), h(n))))))
O_stab = ThmN('O_stab', Ot, lambda o: pi(Ot, lambda p: arr(nn(eqO(o, p)), eqO(o, p))), lambda o: (lambda M, sh: orec(M,
    sh(oz, lam(nn(T), lambda _: triv), None, None), lambda o, ih: sh(os_(o), None, lambda q: lam(nn(eqO(os_(o), os_(q))), lambda h: ih(q, h)), None),
    lambda f, ih: sh(ol(f), None, None, lambda g: lam(nn(eqO(ol(f), ol(g))), lambda h: lam(Nat, lambda n: ih(n, g(n), lam(Not(eqO(f(n), g(n))), lambda k: h(lam(eqO(ol(f), ol(g)), lambda e: k(e(n))))))))), o))(
    lambda o: pi(Ot, lambda p: arr(nn(eqO(o, p)), eqO(o, p))),
    lambda o, z, s, l: lam(Ot, lambda p: orec(lambda p: arr(nn(eqO(o, p)), eqO(o, p)), z or lam(nn(F), lambda h: h(lam(F, lambda x: x))),
        lambda q, _: s(q) if s else lam(nn(F), lambda h: h(lam(F, lambda x: x))), lambda g, _: l(g) if l else lam(nn(F), lambda h: h(lam(F, lambda x: x))), p))))
def _otr(o):                                     # 传递：对 (o,p) 分形状，再对 r 分形状
    G = lambda o, p: arr(eqO(o, p), pi(Ot, lambda r: arr(eqO(p, r), eqO(o, r))))
    def inner(p, o, z, s, l):
        no = lambda r: lam(F, lambda x: bot(x, eqO(o, r)))
        return lam(eqO(o, p), lambda h: lam(Ot, lambda r: orec(lambda r: arr(eqO(p, r), eqO(o, r)), z or no(oz), lambda q, _: s(h, q) if s else no(os_(q)), lambda g, _: l(h, g) if l else no(ol(g)), r)))
    return two(o, G, inner(oz, oz, lam(T, lambda x: x), None, None),
        lambda o, ih, q: inner(os_(q), os_(o), None, lambda h, r: lam(eqO(os_(q), os_(r)), lambda k: ih(q, h, r, k)), None),
        lambda f, ih, g: inner(ol(g), ol(f), None, None, lambda h, r: lam(eqO(ol(g), ol(r)), lambda k: lam(Nat, lambda n: ih(n, g(n), h(n), r(n), k(n))))))
O_trans = ThmN('O_trans', Ot, lambda o: pi(Ot, lambda p: arr(eqO(o, p), pi(Ot, lambda r: arr(eqO(p, r), eqO(o, r))))), _otr)

# --- 来回搬运 ---
def Pr(A, B): return C('Sigma', 1, 1)(arr(A, B), lam(arr(A, B), lambda _: arr(B, A)))
def pmk(A, B, u, v): return C('Sigma.mk', 1, 1)(arr(A, B), lam(arr(A, B), lambda _: arr(B, A)), u, v)
def pu(A, B, t): return C('Sigma.rec', 1, 1, 1)(arr(A, B), lam(arr(A, B), lambda _: arr(B, A)), lam(Pr(A, B), lambda _: arr(A, B)), lamN(arr(A, B), arr(B, A), lambda u, v: u), t)
def pv(A, B, t): return C('Sigma.rec', 1, 1, 1)(arr(A, B), lam(arr(A, B), lambda _: arr(B, A)), lam(Pr(A, B), lambda _: arr(B, A)), lamN(arr(A, B), arr(B, A), lambda u, v: v), t)
def powmap(A, B, back): return lamN(arr(cC(A), Prop), cC(B), lambda X, y: And(cS(B, y), X(back(y))))           # 𝒫(A) → 𝒫(B)
def summap(f, g, w): return lam(SigT(fam(f)), lambda a: pair(fam(g), fst(fam(f), a), w(fst(fam(f), a))(snd(fam(f), a))))
def _T(o):
    m = lambda o, p: arr(eqO(o, p), Pr(cO(o), cO(p)))
    def ss(o, ih, q):
        A, B = layO(o), layO(q)
        return lam(eqO(os_(o), os_(q)), lambda h: (lambda t: ascribe(pmk(arr(cC(A), Prop), arr(cC(B), Prop), powmap(A, B, pv(cC(A), cC(B), t)), powmap(B, A, pu(cC(A), cC(B), t))), Pr(cO(os_(o)), cO(os_(q)))))(ih(q, h)))
    def ll(f, ih, g):
        return lam(eqO(ol(f), ol(g)), lambda h: ascribe(pmk(SigT(fam(f)), SigT(fam(g)), summap(f, g, lambda n: pu(cO(f(n)), cO(g(n)), ih(n, g(n), h(n)))),
            summap(g, f, lambda n: pv(cO(f(n)), cO(g(n)), ih(n, g(n), h(n))))), Pr(cO(ol(f)), cO(ol(g)))))
    return two(o, m, lam(T, lambda _: ascribe(pmk(Nat, Nat, lam(Nat, lambda x: x), lam(Nat, lambda x: x)), Pr(cO(oz), cO(oz)))), ss, ll)
TT = Def('TT', lam(Ot, _T), pi(Ot, lambda o: pi(Ot, lambda p: arr(eqO(o, p), Pr(cO(o), cO(p))))))
Up = Def('Up', lamN(Ot, Ot, lambda o, p: eqO(o, p), lambda o, p, h: pu(cO(o), cO(p), TT(o, p, h))))
Dn = Def('Dn', lamN(Ot, Ot, lambda o, p: eqO(o, p), lambda o, p, h: pv(cO(o), cO(p), TT(o, p, h))))
def sO(o, x): return cS(layO(o), x)
def eO(o, x, y): return cE(layO(o), x, y)
# 引理 9.1 的 1–3
def Q1(o, p, w): return pi(cO(o), lambda x: arr(sO(o, x), sO(p, w(x))))
def Q2(o, p, w): return piN(cO(o), cO(o), lambda x, y: arr(sO(o, x), sO(o, y), eO(o, x, y), eO(p, w(x), w(y))))
def Q3(o, w, w2): return pi(cO(o), lambda x: arr(sO(o, x), eO(o, w2(w(x)), x)))
def all6(o, p, u, v): return And(Q1(o, p, u), And(Q1(p, o, v), And(Q2(o, p, u), And(Q2(p, o, v), And(Q3(o, u, v), Q3(p, v, u))))))
def six(h): return [pr1(h), pr1(pr2(h)), pr1(pr2(pr2(h))), pr1(pr2(pr2(pr2(h)))), pr1(pr2(pr2(pr2(pr2(h))))), pr2(pr2(pr2(pr2(pr2(h)))))]
def con6(*x): 
    r = x[-1]
    for y in reversed(x[:-1]): r = conj(y, r)
    return r
def pow1(o, p, v, a2, b2):                       # S X → S (U X)，U X y = S y ∧ X (v y)
    A, B = layO(o), layO(p); U = powmap(A, B, v)
    def f(X, sX):
        sX = ascribe(sX, And(cl1(A, X), And(cl2(A, X), cl3(A, X)))); Q = U(X); q = lambda y: And(cS(B, y), X(v(y)))
        c1 = lamN(cC(B), lambda y: q(y), lambda y, h: pr1(h))
        c2 = lamN(cC(B), lambda y: cS(B, y), lambda y, s: nn(q(y)), lambda y, s, h: conj(s, pr1(pr2(sX))(v(y), a2(y, s), lam(Not(X(v(y))), lambda k: h(lam(q(y), lambda z: k(pr2(z))))))))
        c3 = lamN(cC(B), cC(B), lambda y, z: cS(B, y), lambda y, z, s: cS(B, z), lambda y, z, s, s2: cE(B, y, z), lambda y, z, s, s2, e: q(y),
            lambda y, z, s, s2, e, h: conj(s2, pr2(pr2(sX))(v(y), v(z), a2(y, s), a2(z, s2), b2(y, z, s, s2, e), pr2(h))))
        return conj(ascribe(c1, cl1(B, Q)), conj(ascribe(c2, cl2(B, Q)), ascribe(c3, cl3(B, Q))))
    return ascribe(lamN(arr(cC(A), Prop), lambda X: cS(powL(A), X), f), Q1(os_(o), os_(p), U))
def pow2(o, p, v, a2):
    A, B = layO(o), layO(p); U = powmap(A, B, v); c = arr(cC(A), Prop)
    def f(X, Y, sX, sY, e): return lamN(cC(B), lambda y: cS(B, y), lambda y, s: iffI(And(cS(B, y), X(v(y))), And(cS(B, y), Y(v(y))),
        lambda h: conj(s, mp(e(v(y), a2(y, s)), pr2(h))), lambda h: conj(s, mpr(e(v(y), a2(y, s)), pr2(h)))))
    return ascribe(lamN(c, c, lambda X, Y: cS(powL(A), X), lambda X, Y, s: cS(powL(A), Y), lambda X, Y, s, s2: cE(powL(A), X, Y), f), Q2(os_(o), os_(p), U))
def pow3(o, p, u, v, a1, a2, c1):                # S X → E (V (U X)) X
    A, B = layO(o), layO(p); U, Vv = powmap(A, B, v), powmap(B, A, u); c = arr(cC(A), Prop)
    def f(X, sX):
        k = pr2(pr2(ascribe(sX, And(cl1(A, X), And(cl2(A, X), cl3(A, X))))))
        def pt(x, s):
            y = v(u(x)); sy = a2(u(x), a1(x, s)); e = c1(x, s); L_ = And(cS(A, x), And(cS(B, u(x)), X(y)))
            return ascribe(iffI(L_, X(x), lambda h: k(y, x, sy, s, e, pr2(pr2(h))), lambda h: conj(s, conj(a1(x, s), k(x, y, s, sy, sE(A, y, x, e), h)))), Iff(Vv(U(X))(x), X(x)))
        return lamN(cC(A), lambda x: cS(A, x), pt)
    return ascribe(lamN(c, lambda X: cS(powL(A), X), f), Q3(os_(o), U, Vv))
def _L123(o):
    m = lambda o, p: pi(eqO(o, p), lambda h: all6(o, p, Up(o, p, h), Dn(o, p, h)))
    idm = lam(Nat, lambda x: x)
    def zz():
        q1 = ascribe(lamN(Nat, T, lambda x, s: s), Q1(oz, oz, idm)); q2 = ascribe(lamN(Nat, Nat, T, T, lambda x, y, a, b: eq(x, y), lambda x, y, a, b, e: e), Q2(oz, oz, idm)); q3 = ascribe(lamN(Nat, T, lambda x, s: rfl(x)), Q3(oz, idm, idm))
        return lam(eqO(oz, oz), lambda h: ascribe(con6(q1, q1, q2, q2, q3, q3), all6(oz, oz, Up(oz, oz, h), Dn(oz, oz, h))))
    def ss(o, ih, q):
        def f(h):
            u, v = Up(o, q, h), Dn(o, q, h); a1, a2, b1, b2, c1, c2 = six(ih(q, h))
            r = con6(pow1(o, q, v, a2, b2), pow1(q, o, u, a1, b1), pow2(o, q, v, a2), pow2(q, o, u, a1), pow3(o, q, u, v, a1, a2, c1), pow3(q, o, v, u, a2, a1, c2))
            return ascribe(r, all6(os_(o), os_(q), Up(os_(o), os_(q), h), Dn(os_(o), os_(q), h)))
        return lam(eqO(os_(o), os_(q)), f)
    def ll(f, ih, g):
        def body(h):
            I = lambda n: six(ih(n, g(n), h(n))); u = lambda n: Up(f(n), g(n), h(n)); v = lambda n: Dn(f(n), g(n), h(n))
            def s1(f, g, w, k):
                W_ = summap(f, g, w); F_ = fam(f)
                return ascribe(lam(SigT(F_), lambda a: sigrec(F_, 0, lambda a: arr(sumS(F_, a), sumS(fam(g), W_(a))), lambda n, x: lam(cS(F_(n), x), lambda s: I(n)[k](x, s)), a)), Q1(ol(f), ol(g), W_))
            def s2(f, g, w, k):
                W_ = summap(f, g, w); F_, G_ = fam(f), fam(g)
                def fn(a, b, sa, sb, e):
                    return sume_elim(F_, lambda a, b: arr(sumS(F_, a), sumS(F_, b), sumE(G_, W_(a), W_(b))), lambda n, x, y, e: lamN(cS(F_(n), x), cS(F_(n), y), lambda s, s2: same(G_, n, w(n)(x), w(n)(y), I(n)[k](x, y, s, s2, e))))(a, b, e)(sa, sb)
                return ascribe(lamN(SigT(F_), SigT(F_), lambda a, b: sumS(F_, a), lambda a, b, s: sumS(F_, b), lambda a, b, s, s2: sumE(F_, a, b), fn), Q2(ol(f), ol(g), W_))
            def s3(f, g, w, w2, k):
                W1, W2, F_ = summap(f, g, w), summap(g, f, w2), fam(f)
                return ascribe(lam(SigT(F_), lambda a: sigrec(F_, 0, lambda a: arr(sumS(F_, a), sumE(F_, W2(W1(a)), a)), lambda n, x: lam(cS(F_(n), x), lambda s: same(F_, n, w2(n)(w(n)(x)), x, I(n)[k](x, s))), a)), Q3(ol(f), W1, W2))
            r = con6(s1(f, g, u, 0), s1(g, f, v, 1), s2(f, g, u, 2), s2(g, f, v, 3), s3(f, g, u, v, 4), s3(g, f, v, u, 5))
            return ascribe(r, all6(ol(f), ol(g), Up(ol(f), ol(g), h), Dn(ol(f), ol(g), h)))
        return lam(eqO(ol(f), ol(g)), body)
    return two(o, m, zz(), ss, ll)
L123 = ThmN('L123', Ot, lambda o: pi(Ot, lambda p: pi(eqO(o, p), lambda h: all6(o, p, Up(o, p, h), Dn(o, p, h)))), _L123)
