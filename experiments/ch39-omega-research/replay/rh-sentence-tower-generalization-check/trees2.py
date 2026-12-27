"""引理 9.1 的 4–6 与定理 9.1。"""
from trees import *

def comp(o, p, r, h, k, l):
    return And(pi(cO(o), lambda x: arr(sO(o, x), eO(r, Up(o, r, l, x), Up(p, r, k, Up(o, p, h, x))))),
               pi(cO(r), lambda y: arr(sO(r, y), eO(o, Dn(o, r, l, y), Dn(o, p, h, Dn(p, r, k, y))))))
def _L4(o):
    G = lambda o, p: arr(eqO(o, p), pi(Ot, lambda r: piN(eqO(o, p), eqO(p, r), eqO(o, r), lambda h, k, l: comp(o, p, r, h, k, l))))
    def inner(o, p, z, s, l):                    # 对 r 分形状；形状不合时 eqO p r 是 False
        no = lambda r: lamN(eqO(o, p), eqO(p, r), eqO(o, r), lambda h, k, l: bot(ascribe(k, F), comp(o, p, r, h, k, l)))
        return lam(eqO(o, p), lambda _: lam(Ot, lambda r: orec(lambda r: piN(eqO(o, p), eqO(p, r), eqO(o, r), lambda h, k, l: comp(o, p, r, h, k, l)),
            z or no(oz), lambda q, _: s(q) if s else no(os_(q)), lambda g, _: l(g) if l else no(ol(g)), r)))
    zz = inner(oz, oz, lamN(T, T, T, lambda h, k, l: ascribe(conj(lamN(Nat, T, lambda x, s: rfl(x)), lamN(Nat, T, lambda x, s: rfl(x))), comp(oz, oz, oz, h, k, l))), None, None)
    def ss(o, ih, q):
        def sr(r):
            def f(h, k, l):
                A, B, E_ = layO(o), layO(q), layO(r); i = ih(q, h, r, h, k, l); hh = six(L123(o, q, h)); kk = six(L123(q, r, k)); ll_ = six(L123(o, r, l))
                def half(A, C_, X, w1, w2, w3, S1, S2, S3, e):   # X : 𝒫(A) 的对象；w1 直达，w2∘w3 两步，都从 C_ 到 A
                    k3 = pr2(pr2(ascribe(X[1], And(cl1(A, X[0]), And(cl2(A, X[0]), cl3(A, X[0]))))))
                    def pt(y, s):
                        a, b = w1(y), w2(w3(y)); L_ = And(cS(C_, y), X[0](a)); m = S3(y, s); R_ = And(cS(C_, y), And(infer(m), X[0](b)))
                        return iffI(L_, R_, lambda t: conj(s, conj(m, k3(a, b, S1(y, s), S2(w3(y), m), e(y, s), pr2(t)))),
                                    lambda t: conj(s, k3(b, a, S2(w3(y), m), S1(y, s), sE(A, a, b, e(y, s)), pr2(pr2(t)))))
                    return lamN(cC(C_), lambda y: cS(C_, y), pt)
                first = lamN(arr(cC(A), Prop), lambda X: cS(powL(A), X), lambda X, sX: half(A, E_, (X, sX), Dn(o, r, l), Dn(o, q, h), Dn(q, r, k), ll_[1], hh[1], kk[1], pr2(i)))
                second = lamN(arr(cC(E_), Prop), lambda X: cS(powL(E_), X), lambda X, sX: half(E_, A, (X, sX), Up(o, r, l), Up(q, r, k), Up(o, q, h), ll_[0], kk[0], hh[0], pr1(i)))
                g = comp(os_(o), os_(q), os_(r), h, k, l)
                _, (g1, g2) = dec(g, 'And')
                return conj(ascribe(first, g1), ascribe(second, g2))
            return lamN(eqO(os_(o), os_(q)), eqO(os_(q), os_(r)), eqO(os_(o), os_(r)), f)
        return inner(os_(o), os_(q), None, sr, None)
    def ll(f, ih, g):
        def lr(r):
            def body(h, k, l):
                Ff, Fr = fam(f), fam(r); i = lambda n: ih(n, g(n), h(n), r(n), h(n), k(n), l(n))
                _, (g1, g2) = dec(comp(ol(f), ol(g), ol(r), h, k, l), 'And')
                U1_, U2_ = lambda a: Up(ol(f), ol(r), l, a), lambda a: Up(ol(g), ol(r), k, Up(ol(f), ol(g), h, a))
                V1_, V2_ = lambda a: Dn(ol(f), ol(r), l, a), lambda a: Dn(ol(f), ol(g), h, Dn(ol(g), ol(r), k, a))
                a1 = lam(SigT(Ff), lambda a: sigrec(Ff, 0, lambda a: arr(sumS(Ff, a), sumE(Fr, U1_(a), U2_(a))), lambda n, x: lam(cS(Ff(n), x), lambda s:
                    same(Fr, n, Up(f(n), r(n), l(n), x), Up(g(n), r(n), k(n), Up(f(n), g(n), h(n), x)), pr1(i(n))(x, s))), a))
                a2 = lam(SigT(Fr), lambda a: sigrec(Fr, 0, lambda a: arr(sumS(Fr, a), sumE(Ff, V1_(a), V2_(a))), lambda n, x: lam(cS(Fr(n), x), lambda s:
                    same(Ff, n, Dn(f(n), r(n), l(n), x), Dn(f(n), g(n), h(n), Dn(g(n), r(n), k(n), x)), pr2(i(n))(x, s))), a))
                return conj(ascribe(a1, g1), ascribe(a2, g2))
            return lamN(eqO(ol(f), ol(g)), eqO(ol(g), ol(r)), eqO(ol(f), ol(r)), body)
        return inner(ol(f), ol(g), None, None, lr)
    return two(o, G, zz, ss, ll)
L4 = ThmN('L4', Ot, lambda o: pi(Ot, lambda p: arr(eqO(o, p), pi(Ot, lambda r: piN(eqO(o, p), eqO(p, r), eqO(o, r), lambda h, k, l: comp(o, p, r, h, k, l))))), _L4)
def L4_(o, p, r, h, k, l): return L4(o, p, h, r, h, k, l)
def P5(o, h): return And(pi(cO(o), lambda x: arr(sO(o, x), eO(o, Up(o, o, h, x), x))), pi(cO(o), lambda x: arr(sO(o, x), eO(o, Dn(o, o, h, x), x))))
def _L5(o):
    m = lambda o: pi(eqO(o, o), lambda h: P5(o, h))
    def suc(o, ih):
        def f(h):
            A = layO(o); i = ih(h); L = six(L123(o, o, h)); _, (g1, g2) = dec(P5(os_(o), h), 'And')
            def half(w, Sw, e):
                def g(X, sX):
                    k3 = pr2(pr2(ascribe(sX, And(cl1(A, X), And(cl2(A, X), cl3(A, X))))))
                    return lamN(cC(A), lambda y: cS(A, y), lambda y, s: iffI(And(cS(A, y), X(w(y))), X(y), lambda t: k3(w(y), y, Sw(y, s), s, e(y, s), pr2(t)),
                        lambda t: conj(s, k3(y, w(y), s, Sw(y, s), sE(A, w(y), y, e(y, s)), t))))
                return lamN(arr(cC(A), Prop), lambda X: cS(powL(A), X), g)
            return conj(ascribe(half(Dn(o, o, h), L[1], pr2(i)), g1), ascribe(half(Up(o, o, h), L[0], pr1(i)), g2))
        return lam(eqO(os_(o), os_(o)), f)
    def lim(f, ih):
        def g(h):
            Ff = fam(f); _, (g1, g2) = dec(P5(ol(f), h), 'And')
            mk_ = lambda W_, w, pr_: lam(SigT(Ff), lambda a: sigrec(Ff, 0, lambda a: arr(sumS(Ff, a), sumE(Ff, W_(a), a)), lambda n, x: lam(cS(Ff(n), x), lambda s: same(Ff, n, w(n, x), x, pr_(ih(n, h(n)))(x, s))), a))
            return conj(ascribe(mk_(lambda a: Up(ol(f), ol(f), h, a), lambda n, x: Up(f(n), f(n), h(n), x), pr1), g1), ascribe(mk_(lambda a: Dn(ol(f), ol(f), h, a), lambda n, x: Dn(f(n), f(n), h(n), x), pr2), g2))
        return lam(eqO(ol(f), ol(f)), g)
    zero = lam(eqO(oz, oz), lambda h: ascribe(conj(lamN(Nat, T, lambda x, s: rfl(x)), lamN(Nat, T, lambda x, s: rfl(x))), P5(oz, h)))
    return orec(m, zero, suc, lim, o)
L5 = ThmN('L5', Ot, lambda o: pi(eqO(o, o), lambda h: P5(o, h)), _L5)
def _L6(o, p, h, k, y, s):
    a = L123(o, p, h); b = six(L123(p, o, k)); a = six(a); l = O_refl(o); x = Dn(o, p, h, y); sx = a[1](y, s)
    ux = Up(o, p, h, x); e1 = b[2](ux, y, a[0](x, sx), s, a[5](y, s)); e2 = pr1(L4_(o, p, o, h, k, l))(x, sx); e3 = pr1(L5(o, l))(x, sx)
    A = layO(o); u = Up(o, o, l, x); w = Up(p, o, k, ux)
    return tE(A, x, u, Up(p, o, k, y), sE(A, u, x, e3), tE(A, u, w, Up(p, o, k, y), e2, e1))
L6 = ThmN('L6', Ot, Ot, lambda o, p: eqO(o, p), lambda o, p, h: eqO(p, o), lambda o, p, h, k: cO(p), lambda o, p, h, k, y: sO(p, y),
          lambda o, p, h, k, y, s: eO(o, Dn(o, p, h, y), Up(p, o, k, y)), _L6)

# --- 论域、eqv'、mem' ---
FA = lam(Ot, cO); DO = C('Sigma', 1, 1)(Ot, FA)
def P(o, x): return C('Sigma.mk', 1, 1)(Ot, FA, o, x)
def drec(v, mot, k, a): return C('Sigma.rec', v, 1, 1)(Ot, FA, lam(DO, mot), lamN(Ot, lambda o: cO(o), k), a)
g1 = Def('g1', lam(DO, lambda a: drec(1, lambda _: Ot, lambda o, x: o, a))); g2 = Def('g2', lam(DO, lambda a: drec(1, lambda a: cO(g1(a)), lambda o, x: x, a)))
def SDo(a): return sO(g1(a), g2(a))
def EQ(a, b): return Ex(eqO(g1(a), g1(b)), lambda h: eO(g1(b), Up(g1(a), g1(b), h, g2(a)), g2(b)))
def EQi(a, b, h, e): return exI(eqO(g1(a), g1(b)), lambda h: eO(g1(b), Up(g1(a), g1(b), h, g2(a)), g2(b)), h, e)
def on(a, mot, k): return drec(0, mot, k, a)
eqv_refl_ = ThmN('O_eqv_refl', DO, lambda a: arr(SDo(a), EQ(a, a)), lambda a: lam(SDo(a), lambda s: EQi(a, a, O_refl(g1(a)), pr1(L5(g1(a), O_refl(g1(a))))(g2(a), s))))
def _sym(a, b, sa, sb, h):
    o, p, x, y = g1(a), g1(b), g2(a), g2(b)
    def f(h, e):
        k = O_symm(o, p, h); L = six(L123(o, p, h)); A = layO(o); u = Up(o, p, h, x); vu, vy = Dn(o, p, h, u), Dn(o, p, h, y)
        e1 = L[3](u, y, L[0](x, sa), sb, e); e2 = L[4](x, sa); e3 = L6(o, p, h, k, y, sb); w = Up(p, o, k, y)
        return EQi(b, a, k, tE(A, w, vy, x, sE(A, vy, w, e3), tE(A, vy, vu, x, sE(A, vu, vy, e1), e2)))
    return exE(h, EQ(b, a), f)
eqv_symm_ = ThmN('O_eqv_symm', DO, DO, lambda a, b: SDo(a), lambda a, b, s: SDo(b), lambda a, b, s, s2: EQ(a, b), lambda a, b, s, s2, h: EQ(b, a), _sym)
def _tran(a, b, c, sa, sb, sc, h, k):
    o, p, r, x, y, z = g1(a), g1(b), g1(c), g2(a), g2(b), g2(c)
    def f(h, e, k, e2):
        l = O_trans(o, p, h, r, k); B = layO(r); ux = Up(o, p, h, x)
        e3 = pr1(L4_(o, p, r, h, k, l))(x, sa); e4 = six(L123(p, r, k))[2](ux, y, six(L123(o, p, h))[0](x, sa), sb, e)
        return EQi(a, c, l, tE(B, Up(o, r, l, x), Up(p, r, k, ux), z, e3, tE(B, Up(p, r, k, ux), Up(p, r, k, y), z, e4, e2)))
    return exE(h, EQ(a, c), lambda h, e: exE(k, EQ(a, c), lambda k, e2: f(h, e, k, e2)))
eqv_trans_ = ThmN('O_eqv_trans', DO, DO, DO, lambda a, b, c: SDo(a), lambda a, b, c, s: SDo(b), lambda a, b, c, s, s2: SDo(c), lambda a, b, c, *s: EQ(a, b), lambda a, b, c, *s: EQ(b, c), lambda a, b, c, *s: EQ(a, c), _tran)
def _stab(a, b, sa, sb, n):
    o, p = g1(a), g1(b); h = O_stab(o, p, lam(Not(eqO(o, p)), lambda k: n(lam(EQ(a, b), lambda t: exE(t, F, lambda h, e: k(h)))))); u = Up(o, p, h, g2(a)); g = eO(p, u, g2(b))
    return EQi(a, b, h, stE(layO(p), u, g2(b), six(L123(o, p, h))[0](g2(a), sa), sb, lam(Not(g), lambda k: n(lam(EQ(a, b), lambda t: exE(t, F, lambda h2, e: k(e)))))))
eqv_stab_ = ThmN('O_eqv_stab', DO, DO, lambda a, b: SDo(a), lambda a, b, s: SDo(b), lambda a, b, s, s2: nn(EQ(a, b)), lambda a, b, *s: EQ(a, b), _stab)
def mb(a, o, X): return Ex(eqO(g1(a), o), lambda h: X(Up(g1(a), o, h, g2(a))))     # a ∈ ⟨s o, X⟩
MEMo = Def('MEMo', lam(DO, lambda a: lam(DO, lambda b: orec(lambda o: arr(cO(o), Prop), lam(cO(oz), lambda _: F), lambda o, _: ascribe(lam(arr(cO(o), Prop), lambda X: mb(a, o, X)), arr(cO(os_(o)), Prop)),
    lambda f, _: lam(cO(ol(f)), lambda _: F), g1(b))(g2(b)))))
def byb(b, mot, k):                              # 对容器 b 的指标分形状；不是后继时 MEMo a b 是 False
    return on(b, mot, lambda o, X: orec(lambda o: pi(cO(o), lambda X: mot(P(o, X))), k(oz, None), lambda o, _: k(os_(o), o), lambda f, _: k(ol(f), None), o)(X))
def _ms(a):
    mot = lambda b: arr(SDo(a), SDo(b), nn(MEMo(a, b)), MEMo(a, b))
    def k(p, o):
        if o is None: return lam(cO(p), lambda X: lamN(SDo(a), SDo(P(p, X)), nn(F), lambda s, s2, h: ascribe(h(lam(F, lambda x: x)), MEMo(a, P(p, X)))))
        def f(X, sa, sX, h):
            q = g1(a); A = layO(o); sX = ascribe(sX, And(cl1(A, X), And(cl2(A, X), cl3(A, X))))
            e = O_stab(q, o, lam(Not(eqO(q, o)), lambda k: h(lam(mb(a, o, X), lambda t: exE(t, F, lambda h, _: k(h)))))); u = Up(q, o, e, g2(a))
            r = pr1(pr2(sX))(u, six(L123(q, o, e))[0](g2(a), sa), lam(Not(X(u)), lambda k: h(lam(mb(a, o, X), lambda t: exE(t, F, lambda h2, m: k(m))))))
            return ascribe(exI(eqO(q, o), lambda h: X(Up(q, o, h, g2(a))), e, r), MEMo(a, P(p, X)))
        return ascribe(lamN(arr(cO(o), Prop), lambda X: SDo(a), lambda X, s: cS(powL(layO(o)), X), lambda X, s, s2: nn(mb(a, o, X)), f), pi(cO(p), lambda X: mot(P(p, X))))
    return lam(DO, lambda b: byb(b, mot, k))
mem_stab_ = ThmN('O_mem_stab', DO, lambda a: pi(DO, lambda b: arr(SDo(a), SDo(b), nn(MEMo(a, b)), MEMo(a, b))), _ms)
def _ml(a, a2):
    mot = lambda b: arr(SDo(a), SDo(a2), SDo(b), MEMo(a, b), EQ(a, a2), MEMo(a2, b))
    def k(p, o):
        if o is None: return lam(cO(p), lambda X: lamN(SDo(a), SDo(a2), SDo(P(p, X)), F, EQ(a, a2), lambda s, s2, s3, h, e: ascribe(h, MEMo(a2, P(p, X)))))
        def f(X, sa, sa2, sX, m, e):
            q, q2 = g1(a), g1(a2); x, x2 = g2(a), g2(a2); A = layO(o); c3 = pr2(pr2(ascribe(sX, And(cl1(A, X), And(cl2(A, X), cl3(A, X))))))
            def g(h, mx, j, ej):                 # h : q≈o，j : q≈q2
                k = O_trans(q2, q, O_symm(q, q2, j), o, h); L = six(L123(q2, o, k)); Lj = six(L123(q, q2, j)); Lh = six(L123(q, o, h)); uj = Up(q, q2, j, x)
                e1 = pr1(L4_(q, q2, o, j, k, h))(x, sa); e2 = L[2](uj, x2, Lj[0](x, sa), sa2, ej)
                a_, b_ = Up(q, o, h, x), Up(q2, o, k, x2)
                r = c3(a_, b_, Lh[0](x, sa), L[0](x2, sa2), tE(A, a_, Up(q2, o, k, uj), b_, e1, e2), mx)
                return exI(eqO(q2, o), lambda h: X(Up(q2, o, h, x2)), k, r)
            return exE(m, mb(a2, o, X), lambda h, mx: exE(e, mb(a2, o, X), lambda j, ej: g(h, mx, j, ej)))
        return ascribe(lamN(arr(cO(o), Prop), lambda X: SDo(a), lambda X, s: SDo(a2), lambda X, s, s2: cS(powL(layO(o)), X), lambda X, *s: mb(a, o, X), lambda X, *s: EQ(a, a2), f), pi(cO(p), lambda X: mot(P(p, X))))
    return lam(DO, lambda b: byb(b, mot, k))
mem_left_ = ThmN('O_mem_left', DO, DO, lambda a, a2: pi(DO, lambda b: arr(SDo(a), SDo(a2), SDo(b), MEMo(a, b), EQ(a, a2), MEMo(a2, b))), _ml)
def _mr(a, b, b2):
    G = lambda b, b2: arr(SDo(a), SDo(b), SDo(b2), MEMo(a, b), EQ(b, b2), MEMo(a, b2))
    def k(p, o):
        if o is None: return lam(cO(p), lambda X: lamN(SDo(a), SDo(P(p, X)), SDo(b2), F, EQ(P(p, X), b2), lambda s, s2, s3, h, e: bot(h, MEMo(a, b2))))
        def k2(p2, o2):
            if o2 is None: return lamN(cO(p), cO(p2), lambda X, Y: SDo(a), lambda X, Y, s: SDo(P(p, X)), lambda X, Y, *s: SDo(P(p2, Y)), lambda X, Y, *s: MEMo(a, P(p, X)), lambda X, Y, *s: EQ(P(p, X), P(p2, Y)),
                lambda X, Y, *s: exE(s[-1], MEMo(a, P(p2, Y)), lambda h, _: bot(ascribe(h, F), MEMo(a, P(p2, Y)))))
            def f(X, Y, sa, sX, sY, m, e):
                q = g1(a); x = g2(a); A, B = layO(o), layO(o2); c3 = pr2(pr2(ascribe(sX, And(cl1(A, X), And(cl2(A, X), cl3(A, X))))))
                def g(h, mx, j, ej):             # h : q≈o，j : o≈o2
                    k = O_trans(q, o, h, o2, j); Lh, Lj, Lk = six(L123(q, o, h)), six(L123(o, o2, j)), six(L123(q, o2, k)); y = Up(q, o2, k, x); a_ = Up(q, o, h, x); sy = Lk[0](x, sa); sa_ = Lh[0](x, sa)
                    e1 = pr1(L4_(q, o, o2, h, j, k))(x, sa); e2 = Lj[3](y, Up(o, o2, j, a_), sy, Lj[0](a_, sa_), e1); e3 = Lj[4](a_, sa_); vy = Dn(o, o2, j, y); w = Dn(o, o2, j, Up(o, o2, j, a_))
                    r = c3(a_, vy, sa_, Lj[1](y, sy), sE(A, vy, a_, tE(A, vy, w, a_, e2, e3)), mx)
                    ej2 = ascribe(ej, pi(cO(o2), lambda y: arr(sO(o2, y), Iff(And(sO(o2, y), X(Dn(o, o2, j, y))), Y(y)))))
                    return exI(eqO(q, o2), lambda h: Y(Up(q, o2, h, x)), k, mp(ej2(y, sy), conj(sy, r)))
                return exE(m, mb(a, o2, Y), lambda h, mx: exE(e, mb(a, o2, Y), lambda j, ej: g(h, mx, j, ej)))
            r = lamN(arr(cO(o), Prop), arr(cO(o2), Prop), lambda X, Y: SDo(a), lambda X, Y, s: cS(powL(layO(o)), X), lambda X, Y, *s: cS(powL(layO(o2)), Y), lambda X, Y, *s: mb(a, o, X), lambda X, Y, *s: EQ(P(p, X), P(p2, Y)), f)
            return ascribe(r, piN(cO(p), cO(p2), lambda X, Y: G(P(p, X), P(p2, Y))))
        def main(X):
            return on(b2, lambda b2: G(P(p, X), b2), lambda o3, Y: orec(lambda o3: piN(cO(p), cO(o3), lambda X, Y: G(P(p, X), P(o3, Y))), k2(oz, None), lambda o3, _: k2(os_(o3), o3), lambda f, _: k2(ol(f), None), o3)(X, Y))
        return lam(cO(p), main)
    return byb(b, lambda b: G(b, b2), k)
mem_right_ = ThmN('O_mem_right', DO, DO, DO, lambda a, b, b2: arr(SDo(a), SDo(b), SDo(b2), MEMo(a, b), EQ(b, b2), MEMo(a, b2)), _mr)
