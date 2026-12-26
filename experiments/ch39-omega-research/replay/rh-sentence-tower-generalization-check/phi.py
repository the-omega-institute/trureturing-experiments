"""公式 Φ（照 rh-sentence-zero-axiom-interpretation.md 第 9.1 节，只把 Lv0(X,1) 改成 Lv(X,1)），可表示性的正方向，末步，端到端的主定理。
每条公式只写一次；Syn 把它变成 Fm 的代码，Sem 把它变成译式，两者是否一致由检查器判定。"""
from rpsi import *

class Syn:                                       # 项与公式都是 深度 → 代码
    zero = staticmethod(lambda d: tc(Z))
    S = staticmethod(lambda t: lambda d: t1(SUC, t(d)))
    plus = staticmethod(lambda t, u: lambda d: t2(addN, t(d), u(d)))
    times = staticmethod(lambda t, u: lambda d: t2(mulN, t(d), u(d)))
    eq = staticmethod(lambda t, u: lambda d: Feq(t(d), u(d)))
    mem = staticmethod(lambda t, u: lambda d: Fin(t(d), u(d)))
    lv = staticmethod(lambda t, u: lambda d: Flv(t(d), u(d)))
    imp = staticmethod(lambda a, b: lambda d: Fimp(a(d), b(d)))
    and_ = staticmethod(lambda a, b: lambda d: Fand(a(d), b(d)))
    neg = staticmethod(lambda a: lambda d: nneg(a(d)))
    all = staticmethod(lambda f: lambda d: Fall(f(lambda e: v(e - 1 - d))(d + 1)))
    ex = staticmethod(lambda f: lambda d: Fex(f(lambda e: v(e - 1 - d))(d + 1)))
class Sem:                                       # 项是 D 的元素，公式是 Prop
    zero = zeroD; S = staticmethod(succD); plus = staticmethod(plus); times = staticmethod(times); eq = staticmethod(eqv); mem = staticmethod(mem)
    lv = staticmethod(Lv); imp = staticmethod(arr); and_ = staticmethod(And); neg = staticmethod(Not); all = staticmethod(fa); ex = staticmethod(ex)
def nat_(A, x): return A.lv(x, A.zero)
def alln(A, f): return A.all(lambda x: A.imp(nat_(A, x), f(x)))
def exn_(A, f): return A.ex(lambda x: A.and_(nat_(A, x), f(x)))
def imps(A, *xs):
    r = xs[-1]
    for x in reversed(xs[:-1]): r = A.imp(x, r)
    return r
def ands(A, *xs):
    r = xs[-1]
    for x in reversed(xs[:-1]): r = A.and_(x, r)
    return r
def ONE(A): return A.S(A.zero)
def le_(A, x, y): return exn_(A, lambda d: A.eq(A.plus(x, d), y))
def pi_(A, x, y): return A.plus(A.times(A.plus(x, y), A.plus(x, y)), x)
def gr(A, g0, step, k, y): return A.all(lambda X: imps(A, A.lv(X, ONE(A)), A.mem(pi_(A, A.zero, g0), X), step(A, X), A.mem(pi_(A, k, y), X)))
def stPw(a): return lambda A, X: alln(A, lambda u: alln(A, lambda w: A.imp(A.mem(pi_(A, u, w), X), A.mem(pi_(A, A.S(u), A.times(w, a)), X))))
def stFact(A, X): return alln(A, lambda u: alln(A, lambda w: A.imp(A.mem(pi_(A, u, w), X), A.mem(pi_(A, A.S(u), A.times(w, A.S(u))), X))))
def gPw(A, a, k, y): return gr(A, ONE(A), stPw(a), k, y)
def stA(e): return lambda A, X: alln(A, lambda u: alln(A, lambda w: alln(A, lambda z: imps(A, A.mem(pi_(A, u, w), X), gPw(A, e, A.S(u), z), A.mem(pi_(A, A.S(u), A.plus(A.times(A.S(u), w), z)), X)))))
def two_(A, X, c, u, w): return A.and_(A.imp(c, A.mem(pi_(A, A.S(u), A.S(w)), X)), A.imp(A.neg(c), A.mem(pi_(A, A.S(u), w), X)))
def stIsq(A, X): return alln(A, lambda u: alln(A, lambda w: A.imp(A.mem(pi_(A, u, w), X), two_(A, X, le_(A, A.times(A.S(w), A.S(w)), A.S(u)), u, w))))
def stBl(A, X): return alln(A, lambda u: alln(A, lambda w: alln(A, lambda z: imps(A, A.mem(pi_(A, u, w), X), gPw(A, A.S(ONE(A)), w, z), two_(A, X, le_(A, z, A.S(u)), u, w)))))
def cm_(A, m, l): return alln(A, lambda j: imps(A, le_(A, ONE(A), j), le_(A, j, m), exn_(A, lambda q: A.eq(A.times(q, j), l))))
def eh(A, m, i, b): return A.plus(m, A.times(i, A.times(b, b)))
def psi_(A, m, i, b, f, r, l):
    e = eh(A, m, i, b); ee = A.plus(e, e)
    return ands(A, gr(A, A.zero, stIsq, m, i), gr(A, A.zero, stBl, m, b), gr(A, ONE(A), stFact, ee, f), gr(A, ONE(A), stA(e), ee, r), le_(A, ONE(A), l), cm_(A, m, l), le_(A, A.times(f, l), r))
def R_(A, m): return exn_(A, lambda i: exn_(A, lambda b: exn_(A, lambda f: exn_(A, lambda r: exn_(A, lambda l: psi_(A, m, i, b, f, r, l))))))
def Phi_(A): return alln(A, lambda m: A.imp(le_(A, ONE(A), m), R_(A, m)))
PHI = Def('PHI', Phi_(Syn)(0))                   # Φ 的代码，Fm 的闭项
PhiS = Phi_(Sem)                                 # Φ 的译式

# --- 工具 ---
def isN(x, h): return ascribe(pr2(h), IsNat(x))  # Nat(x)* ⟹ IsNat x
def stb(b, h): return stab_em(bem(b), it(b), h)
def leS(x, y): return le_(Sem, x, y)
leF = ThmN('leF', D, D, lambda x, y: IsNat(y), lambda x, y, hy: leS(x, y), lambda x, y, hy, h: it(leb(toNat(x), toNat(y))), lambda x, y, hy, h: stb(leb(toNat(x), toNat(y)), lam(Not(it(leb(toNat(x), toNat(y)))), lambda nb:
    h(lamN(D, lambda d: SD(d), lambda d, s: And(natP(d), eqv(plus(x, d), y)), lambda d, s, p: nb(lebB(toNat(x), toNat(y), leI(toNat(x), toNat(y), toNat(d), toNat_cong(plus(x, d), y, pr2(p))))))))))
leB = ThmN('leB', D, D, lambda x, y: IsNat(y), lambda x, y, hy: it(leb(toNat(x), toNat(y))), lambda x, y, hy, h: leS(x, y), lambda x, y, hy, h: leE(lebF(toNat(x), toNat(y), h), toNat(x), toNat(y), leS(x, y),
    lambda d, e: exIntro(lambda d: And(natP(d), eqv(plus(x, d), y)), natD(d), triv, conj(natI1(natD(d), rfl(Z)), mp(eqv_nat_iff(plus(x, natD(d)), y, rfl(Z), hy), e)))))
def dvS(j, l): return exn(lambda q: eqv(times(q, j), l))
dvF = ThmN('dvF', D, D, lambda j, l: LE(one, toNat(j)), lambda j, l, hj: dvS(j, l), lambda j, l, hj, h: it(dvdb(toNat(j), toNat(l))), lambda j, l, hj, h: stb(dvdb(toNat(j), toNat(l)), lam(Not(it(dvdb(toNat(j), toNat(l)))), lambda nb:
    h(lamN(D, lambda q: SD(q), lambda q, s: And(natP(q), eqv(times(q, j), l)), lambda q, s, p: nb(dvdI(toNat(j), toNat(l), toNat(q), hj, toNat_cong(times(q, j), l, pr2(p)))))))))
def _cm(m, l, h):
    Q = lam(Nat, lambda j: orb(isZ(j), dvdb(j, toNat(l))))
    def ea(j): return natrec(lambda j: arr(LE(j, m), it(Q(j))), lam(LE(Z, m), lambda _: ascribe(rfl(tt), it(Q(Z)))), lambda k, _: lam(LE(su(k), m), lambda hj: (lambda x: ascribe(dvF(x, l, l1s(k),
        h(x, triv, natI1(x, rfl(Z)), leB(oneD, x, rfl(Z), lebB(one, su(k), l1s(k))), leB(x, natD(m), rfl(Z), lebB(su(k), m, hj)))), it(Q(su(k)))))(natD(su(k)))), j)
    return ascribe(allI(Q, m, lam(Nat, ea)), it(cmb(m, toNat(l))))
cmF = ThmN('cmF', Nat, D, lambda m, l: cm_(Sem, natD(m), l), lambda m, l, h: it(cmb(m, toNat(l))), _cm)
# --- 模板的正方向 ---
F1 = arr(Nat, Nat); PDD = arr(D, Prop)
def GrL(g0, St, a, b): return fa(lambda X: arr(Lv(X, oneD), mem(natD(pr(Z, g0)), X), St(X), mem(natD(pr(a, b)), X)))
def img(G, c): return Ex(Nat, lambda u: eq(c, pr(u, G(u))))
def _gf(G, St, i, a, b, h):
    p = mp(mem_X0(G, pr(a, b)), h(X0(G), X0_SD(G), conj(rfl(Z), rfl(one)), mpr(mem_X0(G, pr(Z, G(Z))), lam(Not(img(G, pr(Z, G(Z)))), lambda n: n(exI(Nat, lambda u: eq(pr(Z, G(Z)), pr(u, G(u))), Z, rfl(pr(Z, G(Z))))))), i))
    g = eq(b, G(a))
    return stab_em(natEM(b, G(a)), g, lam(Not(g), lambda nb: p(lam(img(G, pr(a, b)), lambda x: exE(x, F, lambda u, e: (lambda q: nb(trans(pr2(q), cong(lambda x: G(x), sym(pr1(q))))))(P1(a, b, u, G(u), e)))))))
grF = ThmN('grF', F1, PDD, lambda G, St: St(X0(G)), Nat, Nat, lambda G, St, i, a, b: GrL(G(Z), St, a, b), lambda G, St, i, a, b, h: eq(b, G(a)), _gf)
def _push(G, u, w, w2, k, p):
    def f(n): return p(lam(img(G, pr(u, w)), lambda x: exE(x, F, lambda t, e: (lambda q: n(exI(Nat, lambda s: eq(pr(su(u), w2), pr(s, G(s))), su(u), cong(lambda x: pr(su(u), x), sym(k(tr(sym(pr1(q)), lambda y: eq(G(y), w), sym(pr2(q)))))))))(P1(u, w, t, G(t), e)))))
    return lam(Not(img(G, pr(su(u), w2))), f)
push = ThmN('push', F1, Nat, Nat, Nat, lambda G, u, w, w2: arr(eq(G(u), w), eq(G(su(u)), w2)), lambda G, u, w, w2, k: nn(img(G, pr(u, w))), lambda G, u, w, w2, k, p: nn(img(G, pr(su(u), w2))), _push)
def stp(G, u, w, w2, k, hm):                     # X0 G 对一步封闭
    U, W = toNat(u), toNat(w); return mpr(mem_X0(G, pr(su(U), w2)), push(G, U, W, w2, lam(eq(G(U), W), k), mp(mem_X0(G, pr(U, W)), hm)))
def on2(X, f): return lamN(D, lambda u: SD(u), lambda u, s: natP(u), D, lambda u, s, h, w: SD(w), lambda u, s, h, w, s2: natP(w), lambda u, s, h, w, s2, h2, *r: f(u, h, w, h2))
def hmT(X, u, w): return mem(pi_(Sem, u, w), X)
# --- 五个实例 ---
def _ipw(a):
    G = pw(toNat(a)); X = X0(G); St = lam(D, lambda X: stPw(a)(Sem, X))
    return ascribe(on2(X, lambda u, h, w, h2: lam(hmT(X, u, w), lambda hm: stp(G, u, w, mu(toNat(w), toNat(a)), lambda e: cong(lambda x: mu(x, toNat(a)), e), hm))), St(X)), St, G
pwF = ThmN('pwF', D, D, D, lambda a, k, y: gPw(Sem, a, k, y), lambda a, k, y, h: eq(toNat(y), pw(toNat(a), toNat(k))), lambda a, k, y, h: (lambda q: grF(q[2], q[1], q[0], toNat(k), toNat(y), h))(_ipw(a)))
def _ifa():
    G = fact; X = X0(G); St = lam(D, lambda X: stFact(Sem, X))
    return ascribe(on2(X, lambda u, h, w, h2: lam(hmT(X, u, w), lambda hm: stp(G, u, w, mu(toNat(w), su(toNat(u))), lambda e: cong(lambda x: mu(x, su(toNat(u))), e), hm))), St(X)), St, G
facF = ThmN('facF', D, D, lambda k, y: gr(Sem, oneD, stFact, k, y), lambda k, y, h: eq(toNat(y), fact(toNat(k))), lambda k, y, h: (lambda q: grF(q[2], q[1], q[0], toNat(k), toNat(y), h))(_ifa()))
def _iA(e):
    G = rhsA(toNat(e)); X = X0(G); St = lam(D, lambda X: stA(e)(Sem, X))
    def f(u, h, w, h2):
        U, W = toNat(u), toNat(w)
        def g(z, hm, hz):
            ez = pwF(e, succD(u), z, hz)         # toNat z = pw e (U+1)
            return stp(G, u, w, ad(mu(su(U), W), toNat(z)), lambda q: trans(cong(lambda x: ad(mu(su(U), x), pw(toNat(e), su(U))), q), cong(lambda x: ad(mu(su(U), W), x), sym(ez))), hm)
        return lamN(D, lambda z: SD(z), lambda z, s: natP(z), lambda z, s, h3: hmT(X, u, w), lambda z, s, h3, hm: gPw(Sem, e, succD(u), z), lambda z, s, h3, hm, hz: g(z, hm, hz))
    return ascribe(on2(X, f), St(X)), St, G
rhsF = ThmN('rhsF', D, D, D, lambda e, k, y: gr(Sem, oneD, stA(e), k, y), lambda e, k, y, h: eq(toNat(y), rhsA(toNat(e), toNat(k))), lambda e, k, y, h: (lambda q: grF(q[2], q[1], q[0], toNat(k), toNat(y), h))(_iA(e)))
def twoI(G, X, u, w, cS_, cb, cF, cB, hm, val_G):        # cS_：条件的译式；cb：布尔条件；val_G(e) : G(U+1) = cnd cb (W+1) W
    U, W = toNat(u), toNat(w); up1, up0 = pi_(Sem, succD(u), succD(w)), pi_(Sem, succD(u), w)
    def yes(c): return stp(G, u, w, su(W), lambda e: trans(val_G(e), cong(lambda b: cndN(b, su(W), W), cF(c))), hm)
    def no(nc):
        hb = orE(bool_cases(cb), eq(cb, ff), lambda t: bot(nc(cB(t)), eq(cb, ff)), lambda t: t)
        return stp(G, u, w, W, lambda e: trans(val_G(e), cong(lambda b: cndN(b, su(W), W), hb)), hm)
    return conj(lam(cS_, lambda c: ascribe(yes(c), mem(up1, X))), lam(Not(cS_), lambda c: ascribe(no(c), mem(up0, X))))
def _iis():
    G = isq; X = X0(G); St = lam(D, lambda X: stIsq(Sem, X))
    def f(u, h, w, h2):
        U, W = toNat(u), toNat(w); x, y = times(succD(w), succD(w)), succD(u); cb = leb(mu(su(W), su(W)), su(U))
        return lam(hmT(X, u, w), lambda hm: twoI(G, X, u, w, leS(x, y), cb, lambda c: leF(x, y, rfl(Z), c), lambda t: leB(x, y, rfl(Z), t), hm, lambda e: cong(lambda q: cndN(leb(mu(su(q), su(q)), su(U)), su(q), q), e)))
    return ascribe(on2(X, f), St(X)), St, G
isF = ThmN('isF', D, D, lambda k, y: gr(Sem, zeroD, stIsq, k, y), lambda k, y, h: eq(toNat(y), isq(toNat(k))), lambda k, y, h: (lambda q: grF(q[2], q[1], q[0], toNat(k), toNat(y), h))(_iis()))
def _ibl():
    G = bl; X = X0(G); St = lam(D, lambda X: stBl(Sem, X))
    def f(u, h, w, h2):
        U, W = toNat(u), toNat(w); y = succD(u); cb = leb(pw(two, W), su(U))
        def g(z, hm, hz):
            ez = pwF(twoD, w, z, hz)             # toNat z = pw 2 W
            return twoI(G, X, u, w, leS(z, y), cb, lambda c: tr(ez, lambda q: it(leb(q, su(U))), leF(z, y, rfl(Z), c)), lambda t: leB(z, y, rfl(Z), tr(sym(ez), lambda q: it(leb(q, su(U))), t)), hm, lambda e: cong(lambda q: cndN(leb(pw(two, q), su(U)), su(q), q), e))
        return lamN(D, lambda z: SD(z), lambda z, s: natP(z), lambda z, s, h3: hmT(X, u, w), lambda z, s, h3, hm: gPw(Sem, twoD, w, z), lambda z, s, h3, hm, hz: g(z, hm, hz))
    return ascribe(on2(X, f), St(X)), St, G
blF = ThmN('blF', D, D, lambda k, y: gr(Sem, zeroD, stBl, k, y), lambda k, y, h: eq(toNat(y), bl(toNat(k))), lambda k, y, h: (lambda q: grF(q[2], q[1], q[0], toNat(k), toNat(y), h))(_ibl()))
