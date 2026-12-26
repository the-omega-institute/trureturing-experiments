"""反方向：∀ m, Rψ m = true 推出 Φ 的译式。它不是主定理要用的，作用是说明 Φ 的代码没有写得过强。"""
from phi2 import *

andE = ThmN('r_andE', Bool, Bool, lambda x, y: it(andb(x, y)), lambda x, y, h: And(it(x), it(y)), lambda x, y, h: boolrec(lambda x: arr(it(andb(x, y)), And(it(x), it(y))), lam(it(andb(ff, y)), lambda h: ff_tt(ascribe(h, eq(ff, tt)), And(it(ff), it(y)))),
    lam(it(andb(tt, y)), lambda h: conj(rfl(tt), ascribe(h, it(y)))), x)(h))
eqnE = ThmN('r_S2f', Nat, lambda a: pi(Nat, lambda b: arr(it(eqn(a, b)), eq(a, b))), lambda a: natrec(lambda a: pi(Nat, lambda b: arr(it(eqn(a, b)), eq(a, b))),
    lam(Nat, lambda b: natrec(lambda b: arr(it(eqn(Z, b)), eq(Z, b)), lam(it(eqn(Z, Z)), lambda _: rfl(Z)), lambda k, _: lam(it(eqn(Z, su(k))), lambda h: ff_tt(ascribe(h, eq(ff, tt)), eq(Z, su(k)))), b)),
    lambda a, i: lam(Nat, lambda b: natrec(lambda b: arr(it(eqn(su(a), b)), eq(su(a), b)), lam(it(eqn(su(a), Z)), lambda h: ff_tt(ascribe(h, eq(ff, tt)), eq(su(a), Z))), lambda k, _: lam(it(eqn(su(a), su(k))), lambda h: cong(lambda x: su(x), i(k, ascribe(h, it(eqn(a, k)))))), b)), a))
def XP(Q, n): return Ex(Nat, lambda l: And(LE(l, n), it(Q(l))))
def _s3f(Q, n):
    def st(k, i):
        g = XP(Q, su(k)); P_ = lambda l: And(LE(l, su(k)), it(Q(l)))
        l1 = lambda h: exE(i(h), g, lambda l, q: exI(Nat, P_, l, conj(lsr(l, k, pr1(q)), pr2(q)))); l2 = lambda h: exI(Nat, P_, su(k), conj(lrf(su(k)), h))
        return lam(it(anyU(Q, su(k))), lambda h: orE(bool_cases(anyU(Q, k)), g, l1, lambda f: l2(ascribe(tr(f, lambda w: it(orb(w, Q(su(k)))), h), it(Q(su(k)))))))
    return natrec(lambda n: arr(it(anyU(Q, n)), XP(Q, n)), lam(it(anyU(Q, Z)), lambda h: exI(Nat, lambda l: And(LE(l, Z), it(Q(l))), Z, conj(lrf(Z), ascribe(h, it(Q(Z)))))), st, n)
anyE = ThmN('r_S3f', NB, Nat, lambda Q, n: arr(it(anyU(Q, n)), XP(Q, n)), _s3f)
def _s4f(Q, n):
    M = lambda n: arr(it(allU(Q, n)), pi(Nat, lambda j: arr(LE(j, n), it(Q(j)))))
    def st(k, i): return lam(it(allU(Q, su(k))), lambda h: (lambda p: lamN(Nat, lambda j: LE(j, su(k)), lambda j, hj: orE(o4(j, k, hj), it(Q(j)), lambda u: i(pr1(p))(j, u), lambda e: tr(sym(e), lambda w: it(Q(w)), pr2(p)))))(andE(allU(Q, k), Q(su(k)), ascribe(h, it(andb(allU(Q, k), Q(su(k))))))))
    return natrec(M, lam(it(allU(Q, Z)), lambda h: lamN(Nat, lambda j: LE(j, Z), lambda j, hj: tr(sym(o5(j, hj)), lambda w: it(Q(w)), ascribe(h, it(Q(Z)))))), st, n)
allE = ThmN('r_S4f', NB, Nat, lambda Q, n: arr(it(allU(Q, n)), pi(Nat, lambda j: arr(LE(j, n), it(Q(j))))), _s4f)
dvdE = ThmN('r_S5f', Nat, Nat, lambda j, l: it(dvdb(j, l)), lambda j, l, h: Ex(Nat, lambda q: eq(mu(q, j), l)), lambda j, l, h: (lambda Q: exE(anyE(Q, l, ascribe(h, it(anyU(Q, l)))), Ex(Nat, lambda q: eq(mu(q, j), l)),
    lambda q, p: exI(Nat, lambda q: eq(mu(q, j), l), q, eqnE(mu(q, j), l, ascribe(pr2(p), it(eqn(mu(q, j), l)))))))(lam(Nat, lambda q: eqn(mu(q, j), l))))
# --- 模板的反方向 ---
def ELt(G, St): return pi(D, lambda X: arr(SD(X), St(X), pi(Nat, lambda u: arr(mem(natD(pr(u, G(u))), X), mem(natD(pr(su(u), G(su(u)))), X)))))
def _gb(G, St, el, a):
    def body(X, s, l, h0, hs): return natrec(lambda a: mem(natD(pr(a, G(a))), X), h0, lambda u, i: el(X, s, hs, u, i), a)
    return lamN(D, lambda X: SD(X), lambda X, s: Lv(X, oneD), lambda X, s, l: mem(natD(pr(Z, G(Z))), X), lambda X, s, l, h: St(X), body)
grB = ThmN('grB', F1, PDD, lambda G, St: ELt(G, St), Nat, lambda G, St, el, a: GrL(G(Z), St, a, G(a)), _gb)
def back(G, St, el, k, y, e):          # e : toNat y = G (toNat k)
    return tr(sym(e), lambda w: GrL(G(Z), St, toNat(k), w), grB(G, St, el, toNat(k)))
def ELX(G, St, f): return ascribe(lamN(D, lambda X: SD(X), lambda X, s: St(X), Nat, lambda X, s, hs, u: mem(natD(pr(u, G(u))), X), lambda X, s, hs, u, hm: f(X, hs, u, hm)), ELt(G, St))
nT = lambda n: natI1(natD(n), rfl(Z))            # Nat(natD n)*
def _bpw(a):
    G = pw(toNat(a)); St = lam(D, lambda X: stPw(a)(Sem, X)); return G, St, ELX(G, St, lambda X, hs, u, hm: hs(natD(u), triv, nT(u), natD(G(u)), triv, nT(G(u)), hm))
pwB = ThmN('pwB', D, D, D, lambda a, k, y: eq(toNat(y), pw(toNat(a), toNat(k))), lambda a, k, y, e: gPw(Sem, a, k, y), lambda a, k, y, e: (lambda q: back(q[0], q[1], q[2], k, y, e))(_bpw(a)))
def _bfa():
    G = fact; St = lam(D, lambda X: stFact(Sem, X)); return G, St, ELX(G, St, lambda X, hs, u, hm: hs(natD(u), triv, nT(u), natD(G(u)), triv, nT(G(u)), hm))
facB = ThmN('facB', D, D, lambda k, y: eq(toNat(y), fact(toNat(k))), lambda k, y, e: gr(Sem, oneD, stFact, k, y), lambda k, y, e: (lambda q: back(q[0], q[1], q[2], k, y, e))(_bfa()))
def _bA(e):
    G = rhsA(toNat(e)); St = lam(D, lambda X: stA(e)(Sem, X))
    def f(X, hs, u, hm): z = natD(pw(toNat(e), su(u))); return hs(natD(u), triv, nT(u), natD(G(u)), triv, nT(G(u)), z, triv, nT(pw(toNat(e), su(u))), hm, pwB(e, succD(natD(u)), z, rfl(toNat(z))))
    return G, St, ELX(G, St, f)
rhsB = ThmN('rhsB', D, D, D, lambda e, k, y: eq(toNat(y), rhsA(toNat(e), toNat(k))), lambda e, k, y, h: gr(Sem, oneD, stA(e), k, y), lambda e, k, y, h: (lambda q: back(q[0], q[1], q[2], k, y, h))(_bA(e)))
def two2(G, X, u, cb, two, cB, cF):              # two : (c → …(S u, S v)) ∧ (¬c → …(S u, v))，v = G u，G (u+1) ≡ cnd cb (v+1) v
    V_ = G(u); g = mem(natD(pr(su(u), G(su(u)))), X); at = lambda b: mem(natD(pr(su(u), cndN(b, su(V_), V_))), X)
    return ascribe(orE(bool_cases(cb), g, lambda t: ascribe(tr(sym(t), at, ascribe(pr1(two)(cB(t)), at(tt))), g), lambda t: ascribe(tr(sym(t), at, ascribe(pr2(two)(cF(t)), at(ff))), g)), g)
def _bis():
    G = isq; St = lam(D, lambda X: stIsq(Sem, X))
    def f(X, hs, u, hm):
        w = natD(G(u)); x, y = times(succD(w), succD(w)), succD(natD(u)); cb = leb(mu(su(G(u)), su(G(u))), su(u))
        return two2(G, X, u, cb, hs(natD(u), triv, nT(u), w, triv, nT(G(u)), hm), lambda t: leB(x, y, rfl(Z), t), lambda t: lam(leS(x, y), lambda c: tf(trans(sym(leF(x, y, rfl(Z), c)), t))))
    return G, St, ELX(G, St, f)
isB = ThmN('isB', D, D, lambda k, y: eq(toNat(y), isq(toNat(k))), lambda k, y, h: gr(Sem, zeroD, stIsq, k, y), lambda k, y, h: (lambda q: back(q[0], q[1], q[2], k, y, h))(_bis()))
def _bbl():
    G = bl; St = lam(D, lambda X: stBl(Sem, X))
    def f(X, hs, u, hm):
        w = natD(G(u)); z = natD(pw(two, G(u))); y = succD(natD(u)); cb = leb(pw(two, G(u)), su(u))
        return two2(G, X, u, cb, hs(natD(u), triv, nT(u), w, triv, nT(G(u)), z, triv, nT(pw(two, G(u))), hm, pwB(twoD, w, z, rfl(toNat(z)))), lambda t: leB(z, y, rfl(Z), t), lambda t: lam(leS(z, y), lambda c: tf(trans(sym(leF(z, y, rfl(Z), c)), t))))
    return G, St, ELX(G, St, f)
blB = ThmN('blB', D, D, lambda k, y: eq(toNat(y), bl(toNat(k))), lambda k, y, h: gr(Sem, zeroD, stBl, k, y), lambda k, y, h: (lambda q: back(q[0], q[1], q[2], k, y, h))(_bbl()))
# --- 公倍数与 R ---
nzE = ThmN('r_nz', Nat, Bool, lambda j, b: LE(one, j), lambda j, b, h: it(orb(isZ(j), b)), lambda j, b, h, k: it(b), lambda j, b, h, k: natrec(lambda j: arr(LE(one, j), it(orb(isZ(j), b)), it(b)), lamN(LE(one, Z), it(orb(isZ(Z), b)), lambda h, _: no1(h, it(b))),
    lambda j, _: lamN(LE(one, su(j)), it(orb(isZ(su(j)), b)), lambda _, k: ascribe(k, it(b))), j)(h, k))
def _cmB(m, l, h):
    Q = lam(Nat, lambda j: orb(isZ(j), dvdb(j, l))); L_ = natD(l)
    def f(j, s, hj, h1, h2):
        J_ = toNat(j); a = lebF(one, J_, leF(oneD, j, isN(j, hj), h1)); b = lebF(J_, m, leF(j, natD(m), rfl(Z), h2)); dv = nzE(J_, dvdb(J_, l), a, ascribe(allE(Q, m, ascribe(h, it(allU(Q, m))))(J_, b), it(orb(isZ(J_), dvdb(J_, l)))))
        return exE(dvdE(J_, l, dv), dvS(j, L_), lambda q, e: exIntro(lambda q: And(natP(q), eqv(times(q, j), L_)), natD(q), triv, conj(nT(q), natI(times(natD(q), j), L_, e))))
    return lamN(D, lambda j: SD(j), lambda j, s: natP(j), lambda j, s, hj: leS(oneD, j), lambda j, s, hj, h1: leS(j, natD(m)), f)
cmB = ThmN('cmB', Nat, Nat, lambda m, l: it(cmb(m, l)), lambda m, l, h: cm_(Sem, natD(m), natD(l)), _cmB)
def wit(f, n, p): return exIntro(lambda x: And(natP(x), f(x)), natD(n), triv, conj(nT(n), p))
def _Rb(m, h):
    M = natD(m); e = ad(m, mu(isq(m), mu(bl(m), bl(m)))); fv, rv = fact(ad(e, e)), rhsA(e, ad(e, e)); B_ = body_(m, fv, rv); goal = R_(Sem, M)
    def k(l, p):
        q = andE(leb(one, l), andb(cmb(m, l), leb(mu(fv, l), rv)), ascribe(pr2(p), it(andb(leb(one, l), andb(cmb(m, l), leb(mu(fv, l), rv)))))); q2 = andE(cmb(m, l), leb(mu(fv, l), rv), pr2(q))
        i, b, f, r, L_ = natD(isq(m)), natD(bl(m)), natD(fv), natD(rv), natD(l); E_ = eh(Sem, M, i, b); EE = plus(E_, E_)
        P1_ = lambda i: exn(lambda b: P2_(i, b)); P2_ = lambda i, b: exn(lambda f: P3_(i, b, f)); P3_ = lambda i, b, f: exn(lambda r: P4_(i, b, f, r)); P4_ = lambda i, b, f, r: exn(lambda l: psi_(Sem, M, i, b, f, r, l))
        ps = [isB(M, i, rfl(isq(m))), blB(M, b, rfl(bl(m))), facB(EE, f, rfl(fv)), rhsB(E_, EE, r, rfl(rv)), leB(oneD, L_, rfl(Z), pr1(q)), cmB(m, l, pr1(q2)), leB(times(f, L_), r, rfl(Z), pr2(q2))]
        ty = psi_(Sem, M, i, b, f, r, L_); tys = []; t = ty
        for _ in range(6): c, d = dec(t, 'And')[1]; tys.append(c); t = d
        tys.append(t); pf = ascribe(ps[6], tys[6])
        for n in range(5, -1, -1): pf = conj(ascribe(ps[n], tys[n]), pf)
        return wit(P1_, isq(m), wit(lambda b: P2_(i, b), bl(m), wit(lambda f: P3_(i, b, f), fv, wit(lambda r: P4_(i, b, f, r), rv, wit(lambda l: psi_(Sem, M, i, b, f, r, l), l, pf)))))
    return exE(anyE(B_, rv, ascribe(h, it(anyU(B_, rv)))), goal, k)
R_bwd = ThmN('R_bwd', Nat, lambda m: it(core(m)), lambda m, h: R_(Sem, natD(m)), _Rb)
def _conv(h):
    def f(x, s, hx, h1):
        n = toNat(x); a = lebF(one, n, leF(oneD, x, isN(x, hx), h1)); g = lambda n: arr(LE(one, n), it(Rpsi(n)), it(core(n)))
        c = natrec(g, lamN(LE(one, Z), it(Rpsi(Z)), lambda u, _: no1(u, it(core(Z)))), lambda k, _: lamN(LE(one, su(k)), it(Rpsi(su(k))), lambda _, w: ascribe(w, it(core(su(k))))), n)(a, h(n))
        return tr(nat_norm(x, isN(x, hx)), lambda w: R_(Sem, w), R_bwd(n, c))
    return lamN(D, lambda x: SD(x), lambda x, s: natP(x), lambda x, s, hx: leS(oneD, x), f)
conv = ThmN('conv', pi(Nat, lambda m: it(Rpsi(m))), lambda h: PhiS, _conv)
PHI_iff = Thm('PHI_iff', Iff(Sat(PHI, r0), pi(Nat, lambda m: it(Rpsi(m)))), iffI(Sat(PHI, r0), pi(Nat, lambda m: it(Rpsi(m))), lambda h: final(PHI_sat(h)), lambda h: ascribe(conv(h), Sat(PHI, r0))))
