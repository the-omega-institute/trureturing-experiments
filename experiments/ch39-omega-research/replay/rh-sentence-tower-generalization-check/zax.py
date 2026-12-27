"""ZT_𝔑 的公理 (Z1)–(Z7) 的代码、可靠性，以及定理 B 的内部形式（对一切公式）。"""
from zcalc import *

def nl(k): return Z if k == 0 else su(nl(k - 1))
def w_(k): return yv(nl(k))
z0 = ys(yo, zb)
def zS(t): return yu(yp(t, yp(t, t)))
z1 = zS(z0)
def zop(a, b): return yp(yp(a, a), yp(a, b))
def zff(a, b): return za(zi(a, b), zi(b, a))
def zA(k, a): return a if k == 0 else zq(zA(k - 1, a))
def Rn1(name, z, j): return Def(name, lam(Nat, lambda n: natrec(lambda _: Nat, z, lambda k, _: su(su(k)) if j == 2 else su(su(su(k))), n)))
def Rn2(name, j): return Def(name, lam(Nat, lambda n: natrec(lambda _: Nat, Z, lambda k, _: natrec(lambda _: Nat, one, lambda m, __: su(su(su(m))) if j == 3 else su(su(su(su(m)))), k), n)))
r13, rz2, r12 = Rn1('r13', Z, 3), Rn1('rz2', one, 2), Rn1('r12', Z, 2)       # 0,n+1 ↦ 0,n+3；1,n+2；0,n+2
r23, r24 = Rn2('r23', 3), Rn2('r24', 4)          # 0,1,n+2 ↦ 0,1,n+3；0,1,n+4
AXZ = {
 'Z1': zA(2, zi(zq(zff(zm(w_(0), w_(2)), zm(w_(0), w_(1)))), ze(w_(1), w_(0)))),
 'Z2p': zA(3, zff(zm(w_(2), yp(w_(1), w_(0))), zo(ze(w_(2), w_(1)), ze(w_(2), w_(0))))),
 'Z2u': zA(2, zff(zm(w_(1), yu(w_(0))), zx(za(zm(w_(0), w_(1)), zm(w_(2), w_(0)))))),
 'Z2w': zA(2, zff(zm(w_(1), yw(w_(0))), zq(zi(zm(w_(0), w_(2)), zm(w_(0), w_(1)))))),
 'Z3a': zm(z0, yo), 'Z3b': zq(zi(zm(w_(0), yo), zm(zS(w_(0)), yo))),
 'Z3c': zq(zi(zm(w_(0), yo), zo(ze(w_(0), z0), zx(za(zm(w_(0), yo), ze(w_(1), zS(w_(0))))))))}
def f2s(a): return zA(2, zff(zm(w_(1), ys(w_(0), ren(r13, a))), za(zm(w_(1), w_(0)), ren(rz2, a))))
def f2i(t): return zA(2, zff(zm(w_(1), yi(w_(0), ren(r13, t))), zx(za(zm(w_(0), w_(1)), ze(w_(2), ren(r13, t))))))
def f4(a): return zi(zq(zi(zq(zi(zm(w_(0), w_(1)), ren(r12, a))), a)), zq(a))
def tau(name, hd_): return Def(name, lamN(Sy, Nat, lambda t, n: natrec(lambda _: Sy, hd_(t), lambda k, _: yv(k), n)))      # 0 ↦ hd，1 ↦ v0，n+2 ↦ v(n+1)
t5 = tau('t5', lambda t: yi(w_(0), yr(ren(r24, t), w_(0))))
t7 = tau('t7', lambda t: yi(ys(yo, ze(y2(ltN, w_(0), w_(1)), z1)), zop(w_(0), yn(ren(r24, t), w_(0)))))
def f5(t): return zq(ze(yr(ren(r23, t), w_(0)), sub(t5(t), t)))
def f7(t): return zq(zi(zm(w_(0), yo), ze(yn(ren(r23, t), w_(0)), sub(t7(t), t))))
SCZ = {'Z2s': f2s, 'Z2i': f2i, 'Z4': f4, 'Z5': f5, 'Z7': f7}
def f6a(f): return zq(zi(zm(w_(0), yo), zm(y1(f, w_(0)), yo)))
def f6b(f): return zA(2, zi(zm(w_(1), yo), zi(zm(w_(0), yo), zm(y2(f, w_(1), w_(0)), yo))))
add_ind('AxZ', 0, 1, lambda: arr(FPz, Sy, Prop), [('a_ar', lambda: pi(FPz, lambda ar: pi(Sy, lambda a: arr(ar(a), C('AxZ')(ar, a)))))] +
    [('a_' + n, lambda n=n: pi(FPz, lambda ar: C('AxZ')(ar, AXZ[n]))) for n in AXZ] + [('a_' + n, lambda n=n: pi(FPz, lambda ar: pi(Sy, lambda a: C('AxZ')(ar, SCZ[n](a))))) for n in SCZ] +
    [('a_F1', lambda: pi(FPz, lambda ar: pi(F1T, lambda f: C('AxZ')(ar, f6a(f))))), ('a_F2', lambda: pi(FPz, lambda ar: pi(F2T, lambda f: C('AxZ')(ar, f6b(f)))))])
AxZ = C('AxZ')
# --- 可靠性 ---
def bic(i):                                      # Iff ⟹ 两个蕴含的合取
    _, (a, b) = dec(infer(i), 'Iff'); return conj(lam(a, lambda h: mp(i, h)), lam(b, lambda h: mpr(i, h)))
def nx(p, i):                                    # Iff a ¬¬∃p ⟹ Iff a (¬∀¬p)
    _, (a, b) = dec(infer(i), 'Iff'); E = Ex(Vt, p); n_ = pi(Vt, lambda x: Not(p(x)))
    return iffI(a, Not(n_), lambda h: lam(n_, lambda n: mp(i, h)(lam(E, lambda e: exE(e, F, lambda x, k: n(x)(k))))), lambda h: mpr(i, ascribe(lam(Not(E), lambda n: h(lamN(Vt, lambda x: p(x), lambda x, k: n(exI(Vt, p, x, k))))), b)))
def renR(a, p, r, q, pt):                        # Rel (sem (ren p a) ρ) (sem a q)，pt(n) : ρ(p n) ~ q n
    c = cmpE(r, p); return relT(sem(ren(p, a), r), sem(a, c), sem(a, q), REN(a, p, r), aB(AB(a), c, q, ascribe(lam(Nat, pt), EQ(c, q))))
def pts(c, q, zs, r, ks):                        # 按 0、（1、）其余分情形；每处两边归约后相同
    if ks == 1: return lambda n: natrec(lambda n: eqV(c(n), q(n)), v_refl(zs[0]), lambda k, _: v_refl(r(k)), n)
    return lambda n: natrec(lambda n: eqV(c(n), q(n)), v_refl(zs[0]), lambda k, _: natrec(lambda k: eqV(c(su(k)), q(su(k))), v_refl(zs[1]), lambda m, __: v_refl(r(m)), k), n)
def iV(a, r):                                    # x ↦ A(x::ρ) 与 x ↦ ⟦A⟧(x::ρ) 的替换
    return lamN(Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, e: P_(a, cv(x, r)), lambda x, y, e, h: mp(pr2(inv1(AB(a), r)(x, y, e)), h)), lam(Vt, lambda x: aS(AB(a), cv(x, r))), lamN(Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, e: pr1(inv1(AB(a), r)(x, y, e)))
def _z1(r):
    def f(x, y, h): return v_ext(x, y, lam(Vt, lambda z: pr1(h(z))), lam(Vt, lambda z: pr2(h(z))))
    return lamN(Vt, Vt, lambda x, y: P_(zq(zff(zm(w_(0), w_(2)), zm(w_(0), w_(1)))), cv(y, cv(x, r))), f)
FIX = {'Z1': _z1, 'Z2p': lambda r: lamN(Vt, Vt, Vt, lambda z, x, y: bic(mem_pair(z, x, y))), 'Z2u': lambda r: lamN(Vt, Vt, lambda z, x: bic(nx(lambda y: And(memV(y, x), memV(z, y)), mem_un(z, x)))),
    'Z2w': lambda r: lamN(Vt, Vt, lambda z, x: bic(mem_pow(z, x))), 'Z3a': lambda r: Z3a, 'Z3b': lambda r: Z3b, 'Z3c': lambda r: lamN(Vt, lambda x: memV(x, omV), lambda x, h: _z3(x, h))}
def _z3(x, h):
    p = lambda y: And(memV(y, omV), eqV(x, SV(y))); n_ = Not(pi(Vt, lambda y: Not(p(y)))); a = eqV(x, zeroV); i = nx(p, iff_rfl(nn(Ex(Vt, p))))
    return o2E(Z3c(x, h), o2(a, n_), lambda u: o2l(a, n_, u), lambda u: o2r(a, n_, mp(i, u)))
def _z2s(a, r):
    def f(z, x):
        e = cv(x, cv(z, r)); a1, a2 = ren(r13, a), ren(rz2, a); hi, hs, _ = iV(a1, e); p = lam(Vt, lambda y: P_(a1, cv(y, e))); q = cv(z, r)
        i1 = pr2(renR(a, r13, cv(z, e), q, pts(cmpE(cv(z, e), r13), q, [z], r, 1))); i2 = pr2(renR(a, rz2, e, q, pts(cmpE(e, rz2), q, [z], r, 1)))
        i3 = iff_trans(i1, iff_symm(i2)); m = mem_sep(p, hi, hs, z, x); A_, B_ = memV(z, sepV(x, p)), And(memV(z, x), P_(a2, e))
        return bic(iffI(A_, B_, lambda h: conj(pr1(mp(m, h)), mp(i3, pr2(mp(m, h)))), lambda h: mpr(m, conj(pr1(h), ascribe(mpr(i3, pr2(h)), p(z))))))
    return lamN(Vt, Vt, f)
def _z2i(t, r):
    def f(z, x):
        e = cv(x, cv(z, r)); t1 = ren(r13, t); _, __, hc = iV(t1, e); g = lam(Vt, lambda y: Vl(t1, cv(y, e)))
        return bic(nx(lambda y: And(memV(y, x), eqV(z, g(y))), mem_im(g, hc, z, x)))
    return lamN(Vt, Vt, f)
def _z4(a, r):
    a4 = ren(r12, a); H = pi(Vt, lambda x: arr(pi(Vt, lambda y: arr(memV(y, x), P_(a4, cv(y, cv(x, r))))), P_(a, cv(x, r)))); hi, hs, _ = iV(a, r); p = lam(Vt, lambda x: P_(a, cv(x, r)))
    def st(h, x, ih): return h(x, lamN(Vt, lambda y: memV(y, x), lambda y, m: mpr(pr2(renR(a, r12, cv(y, cv(x, r)), cv(y, r), pts(cmpE(cv(y, cv(x, r)), r12), cv(y, r), [y], r, 1))), ih(y, m))))
    return lam(H, lambda h: lam(Vt, lambda x: eps_ind(p, hi, hs, lamN(Vt, lambda x: pi(Vt, lambda y: arr(memV(y, x), p(y))), lambda x, ih: st(h, x, ih)), x)))
def rcd(t, p, e, r):                             # g y x := ⟦ren p t⟧(y::x::e)，G y x := ⟦t⟧(y::x::ρ)，e∘p 的尾部是 ρ：g、G、g 与 G 的同余、g ~ G
    t1 = ren(p, t); g, G = lamN(Vt, Vt, lambda y, x: Vl(t1, cv(y, cv(x, e)))), lamN(Vt, Vt, lambda y, x: Vl(t, cv(y, cv(x, r))))
    hh = lambda t, e: lamN(Vt, Vt, Vt, Vt, lambda y, y_, x, x2: eqV(y, y_), lambda y, y_, x, x2, h: eqV(x, x2), lambda y, y_, x, x2, h, k: pr1(inv2(AB(t), e)(y, y_, x, x2, h, k)))
    def pt(y, x): c, q = cmpE(cv(y, cv(x, e)), p), cv(y, cv(x, r)); return pr1(renR(t, p, cv(y, cv(x, e)), q, pts(c, q, [y, x], r, 2)))
    return g, G, hh(t1, e), hh(t, r), lamN(Vt, Vt, pt)
def subR(t, tt_, hd_, x, r):                     # ⟦sub τ t⟧(x::ρ) ~ ⟦t⟧(hd :: x :: ρ)；hd_ = (值, 证明 τ 0 的值与它相等)
    s = tt_(t); e = cv(x, r); hs = ascribe(lam(Nat, lambda n: natrec(lambda n: itm(s(n)), rfl(tt), lambda k, _: rfl(tt), n)), TMs(s)); c, q = EVz(s, e), cv(hd_[0], cv(x, r))
    pt = lambda n: natrec(lambda n: eqV(c(n), q(n)), hd_[1], lambda k, _: natrec(lambda k: eqV(c(su(k)), q(su(k))), v_refl(x), lambda m, __: v_refl(r(m)), k), n)
    return v_trans(Vl(sub(s, t), e), Vl(t, c), Vl(t, q), pr1(SUB(t, s, hs, e)), pr1(aB(AB(t), c, q, ascribe(lam(Nat, pt), EQ(c, q)))))
def _z5(t, r):
    def f(x):
        e = cv(x, r); g, G, hg, hG, H = rcd(t, r23, e, r); I_ = imV(x, recV(G)); b = yr(ren(r24, t), w_(0)); f2 = lam(Vt, lambda y: Vl(b, cv(y, e)))
        def each(y): g2_, G_, hg2, _, H2 = rcd(t, r24, cv(y, e), r); return rec_ext(g2_, G, hg2, H2, y)
        im = im_cong(f2, iV(b, e)[2], recV(G), rec_cong(G, hG), lam(Vt, each), x, x, v_refl(x))
        L_, R_ = Vl(yr(ren(r23, t), w_(0)), e), Vl(sub(t5(t), t), e); m = tr(rec_eq(G, x), lambda u: eqV(L_, u), rec_ext(g, G, hg, H, x))
        return v_trans(L_, G(I_, x), R_, m, v_symm(R_, G(I_, x), subR(t, t5, (I_, im), x, r)))
    return lam(Vt, f)
def _z7(t, r):
    def f(x, hx):
        e = cv(x, r); g, G, hg, hG, H = rcd(t, r23, e, r); B_ = sepV(omV, PREC(x)); I_ = imV(B_, GR(G)); b = zop(w_(0), yn(ren(r24, t), w_(0))); f2 = lam(Vt, lambda y: Vl(b, cv(y, e)))
        def each(y):
            g2_, G_, hg2, _, H2 = rcd(t, r24, cv(y, e), r); return op_cong(y, y, recN(g2_, y), recN(G, y), v_refl(y), lift_ext(FN(g2_), FN(G), FN_ext(g2_, G, hg2, H2), y))
        im = im_cong(f2, iV(b, e)[2], GR(G), gr_c(G), lam(Vt, each), B_, B_, v_refl(B_))
        L_, R_ = Vl(yn(ren(r23, t), w_(0)), e), Vl(sub(t7(t), t), e); m = v_trans(L_, recN(G, x), G(I_, x), lift_ext(FN(g), FN(G), FN_ext(g, G, hg, H), x), Z7(G, hG, x, hx))
        return v_trans(L_, G(I_, x), R_, m, v_symm(R_, G(I_, x), subR(t, t7, (I_, im), x, r)))
    return lamN(Vt, lambda x: memV(x, omV), f)
SOZ = {'Z2s': _z2s, 'Z2i': _z2i, 'Z4': _z4, 'Z5': _z5, 'Z7': _z7}
def _z6a(f): return lamN(Vt, lambda x: memV(x, omV), lambda x, h: bind(omE(h, x), memV(fhat(f, x), omV), lambda n, e: omI(fhat(f, x), f(n), v_trans(fhat(f, x), fhat(f, num(n)), num(f(n)), lift_cong(lam(Nat, lambda n: num(f(n))), x, num(n), e), Z6(f, n)))))
def _z6b(f):
    def g(x, y, h, k): return bind(omE(h, x), memV(fhat2(f, x, y), omV), lambda m, e: bind(omE(k, y), memV(fhat2(f, x, y), omV), lambda n, e2: omI(fhat2(f, x, y), f(m, n),
        v_trans(fhat2(f, x, y), fhat2(f, num(m), num(n)), num(f(m, n)), fhat2_cong(f, x, num(m), y, num(n), e, e2), Z6b(f, m, n)))))
    return lamN(Vt, Vt, lambda x, y: memV(x, omV), lambda x, y, h: memV(y, omV), g)
def ARZ(ar): return pi(Sy, lambda a: arr(ar(a), SND(a)))
def sz(a, f): return ascribe(lam(EnvV, f), SND(a))
axSZ = ThmN('axSZ', FPz, ARZ, Sy, lambda ar, har, a: AxZ(ar, a), lambda ar, har, a, h: SND(a), lambda ar, har, a, h: C('AxZ.rec', 0)(ar, lamN(Sy, lambda a: AxZ(ar, a), lambda a, _: SND(a)),
    lamN(Sy, lambda a: ar(a), lambda a, h: har(a, h)), *[sz(AXZ[n], FIX[n]) for n in AXZ], *[lam(Sy, lambda a, n=n: sz(SCZ[n](a), lambda r: SOZ[n](a, r))) for n in SCZ],
    lam(F1T, lambda f: sz(f6a(f), lambda r: _z6a(f))), lam(F2T, lambda f: sz(f6b(f), lambda r: _z6b(f))), a, h))
ThmB = ThmN('ThmB', FPz, ARZ, Sy, lambda ar, har, a: PfZ(AxZ(ar), a), lambda ar, har, a, h: SND(a), lambda ar, har, a, h: thmSZ(AxZ(ar), lam(Sy, lambda a: lam(AxZ(ar, a), lambda k: axSZ(ar, har, a, k))), a, h))
rz = lam(Nat, lambda _: omV)
ConZ = ThmN('ConZ', FPz, ARZ, lambda ar, har: Not(PfZ(AxZ(ar), zb)), lambda ar, har: lam(PfZ(AxZ(ar), zb), lambda h: ThmB(ar, har, zb, h, rz)))
def fPz(f): return zq(zi(zm(w_(0), yo), ze(y1(f, w_(0)), z1)))        # ∀x∈ω, f̂(x) = 1
ThmB2 = ThmN('ThmB2', FPz, ARZ, F1T, lambda ar, har, f: PfZ(AxZ(ar), fPz(f)), Nat, lambda ar, har, f, h, m: eq(f(m), one), lambda ar, har, f, h, m: num_inj(f(m), one, (lambda u: v_trans(num(f(m)), fhat(f, num(m)), num(one),
    v_symm(fhat(f, num(m)), num(f(m)), Z6(f, m)), v_trans(fhat(f, num(m)), oneV, num(one), u, one_num)))(ascribe(ThmB(ar, har, fPz(f), h, rz, num(m), omI(num(m), m, v_refl(num(m)))), eqV(fhat(f, num(m)), oneV)))))
