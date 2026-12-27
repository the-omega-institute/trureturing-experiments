"""第 5 节在 L0 内部的写法：项、公式、代入、语义，引理 A–D。变元用 de Bruijn 编号，环境是 Nat → D。"""
from axioms import *

F1T, F2T = arr(Nat, Nat), arr(Nat, Nat, Nat)
Tm, Fm = C('Tm'), C('Fm'); Env = arr(Nat, D)
add_ind('Tm', 0, 0, lambda: Type, [('tv', lambda: arr(Nat, Tm)), ('tc', lambda: arr(Nat, Tm)), ('t1', lambda: arr(F1T, Tm, Tm)),
    ('t2', lambda: arr(F2T, Tm, Tm, Tm)), ('ti', lambda: arr(Tm, Tm, Tm))])                # 变元、数、f̂(t)、f̂(t,u)、ι(t,u)
add_ind('Fm', 0, 0, lambda: Type, [('Fbot', lambda: Fm)] + [(c, lambda: arr(Tm, Tm, Fm)) for c in ('Feq', 'Fin', 'Flv')] +
    [(c, lambda: arr(Fm, Fm, Fm)) for c in ('Fand', 'For', 'Fimp')] + [(c, lambda: arr(Fm, Fm)) for c in ('Fall', 'Fex')])
tv, tc, t1, t2, ti = map(C, ('tv', 'tc', 't1', 't2', 'ti')); Fbot, Feq, Fin, Flv, Fand, For, Fimp, Fall, Fex = map(C, ('Fbot', 'Feq', 'Fin', 'Flv', 'Fand', 'For', 'Fimp', 'Fall', 'Fex'))
def trec(mot, v, c, g1, g2, io, t):
    M = lam(Tm, mot)
    return C('Tm.rec', sortof(M(tc(Z))))(M, lam(Nat, v), lam(Nat, c), lamN(F1T, Tm, lambda f, t: mot(t), g1), lamN(F2T, Tm, Tm, lambda f, t, u: mot(t), lambda f, t, u, i: mot(u), g2),
        lamN(Tm, Tm, lambda t, u: mot(t), lambda t, u, i: mot(u), io), t)
def frec(mot, bo, at, cn, qu, a):                # at[0..2](t, u)，cn[0..2](a, b, ia, ib)，qu[0..1](a, ia)
    M = lam(Fm, mot)
    return C('Fm.rec', sortof(M(Fbot)))(M, bo, *[lamN(Tm, Tm, f) for f in at], *[lamN(Fm, Fm, lambda a, b: mot(a), lambda a, b, i: mot(b), f) for f in cn], *[lamN(Fm, lambda a: mot(a), f) for f in qu], a)
val = Def('val', lamN(Tm, Env, lambda t, r: trec(lambda _: D, lambda n: r(n), lambda n: natD(n), lambda f, t, i: fD(f, i), lambda f, t, u, i, j: fD2(f, i, j), lambda t, u, i, j: iotaD(i, j), t)))
cns = Def('cns', lamN(D, Env, Nat, lambda x, r, n: natrec(lambda _: D, x, lambda k, _: r(k), n)))
def el(f): return lam(Env, f)
Sat = Def('Sat', lam(Fm, lambda a: frec(lambda _: arr(Env, Prop), el(lambda r: F),
    [lambda t, u: el(lambda r: eqv(val(t, r), val(u, r))), lambda t, u: el(lambda r: mem(val(t, r), val(u, r))), lambda t, u: el(lambda r: Lv(val(t, r), val(u, r)))],
    [lambda a, b, i, j: el(lambda r: And(i(r), j(r))), lambda a, b, i, j: el(lambda r: Not(And(Not(i(r)), Not(j(r))))), lambda a, b, i, j: el(lambda r: arr(i(r), j(r)))],
    [lambda a, i: el(lambda r: fa(lambda x: i(cns(x, r)))), lambda a, i: el(lambda r: ex(lambda x: i(cns(x, r))))], a)))
def OKe(r): return pi(Nat, lambda n: SD(r(n)))
def EQe(r, q): return pi(Nat, lambda n: eqv(r(n), q(n)))
ok_cns = ThmN('ok_cns', D, Env, lambda x, r: SD(x), lambda x, r, s: OKe(r), lambda x, r, s, h: OKe(cns(x, r)), lambda x, r, s, h: lam(Nat, lambda n: natrec(lambda n: SD(cns(x, r, n)), s, lambda k, _: h(k), n)))
eq_cns = ThmN('eq_cns', D, D, Env, Env, lambda x, y, r, q: eqv(x, y), lambda x, y, r, q, e: EQe(r, q), lambda x, y, r, q, e, h: EQe(cns(x, r), cns(y, q)),
    lambda x, y, r, q, e, h: lam(Nat, lambda n: natrec(lambda n: eqv(cns(x, r, n), cns(y, q, n)), e, lambda k, _: h(k), n)))
# --- 引理 D：项 ---
val_SD = ThmN('val_SD', Env, lambda r: OKe(r), Tm, lambda r, h, t: SD(val(t, r)), lambda r, h, t: trec(lambda t: SD(val(t, r)), lambda n: h(n), lambda n: triv, lambda f, t, i: triv, lambda f, t, u, i, j: triv,
    lambda t, u, i, j: SD_iot(toNat(val(t, r)), val(u, r), j), t))
def _vc(r, q, h, t):
    m = lambda t: eqv(val(t, r), val(t, q)); a, b = lambda t: val(t, r), lambda t: val(t, q)
    g1 = lambda f, t, i: natI(fD(f, a(t)), fD(f, b(t)), cong(lambda n: f(n), toNat_cong(a(t), b(t), i)))
    g2 = lambda f, t, u, i, j: natI(fD2(f, a(t), a(u)), fD2(f, b(t), b(u)), trans(cong(lambda n: f(n, toNat(a(u))), toNat_cong(a(t), b(t), i)), cong(lambda n: f(toNat(b(t)), n), toNat_cong(a(u), b(u), j))))
    return trec(m, lambda n: h(n), lambda n: eqv_refl(natD(n)), g1, g2, lambda t, u, i, j: iotaD_cong(a(t), b(t), a(u), b(u), i, j), t)
val_cong = ThmN('val_cong', Env, Env, lambda r, q: EQe(r, q), Tm, lambda r, q, h, t: eqv(val(t, r), val(t, q)), _vc)
# --- 引理 A：稳定 ---
def SATS(a): return pi(Env, lambda r: arr(OKe(r), nn(Sat(a, r)), Sat(a, r)))
def _A(a):
    w = lambda a, f: lamN(Env, lambda r: OKe(r), lambda r, o: nn(Sat(a, r)), f)
    neg = lambda t, h: ascribe(n3(whnf(t).a, h), t)          # ¬¬¬X → ¬X，t = ¬X
    at = [lambda t, u: w(Feq(t, u), lambda r, o, h: eqv_stab(val(t, r), val(u, r), val_SD(r, o, t), val_SD(r, o, u), h)),
          lambda t, u: w(Fin(t, u), lambda r, o, h: mem_stab(val(t, r), val(u, r), val_SD(r, o, t), val_SD(r, o, u), h)), lambda t, u: w(Flv(t, u), lambda r, o, h: Lv_stab(val(t, r), val(u, r), h))]
    cn = [lambda a, b, i, j: w(Fand(a, b), lambda r, o, h: conj(i(r, o, lam(Not(Sat(a, r)), lambda n: h(lam(And(Sat(a, r), Sat(b, r)), lambda p: n(pr1(p)))))), j(r, o, lam(Not(Sat(b, r)), lambda n: h(lam(And(Sat(a, r), Sat(b, r)), lambda p: n(pr2(p)))))))),
          lambda a, b, i, j: w(For(a, b), lambda r, o, h: neg(Not(And(Not(Sat(a, r)), Not(Sat(b, r)))), h)),
          lambda a, b, i, j: w(Fimp(a, b), lambda r, o, h: lam(Sat(a, r), lambda x: j(r, o, lam(Not(Sat(b, r)), lambda n: h(lam(arr(Sat(a, r), Sat(b, r)), lambda f: n(f(x))))))))]
    qu = [lambda a, i: w(Fall(a), lambda r, o, h: lamN(D, lambda x: SD(x), lambda x, s: i(cns(x, r), ok_cns(x, r, s, o), lam(Not(Sat(a, cns(x, r))), lambda n: h(lam(fa(lambda x: Sat(a, cns(x, r))), lambda f: n(f(x, s)))))))),
          lambda a, i: w(Fex(a), lambda r, o, h: neg(ex(lambda x: Sat(a, cns(x, r))), h))]
    return frec(SATS, w(Fbot, lambda r, o, h: h(lam(F, lambda x: x))), at, cn, qu, a)
sat_stab = ThmN('sat_stab', Fm, SATS, _A)
# --- 引理 B：替换 ---
def SATC(a): return piN(Env, Env, lambda r, q: arr(OKe(r), OKe(q), EQe(r, q), Sat(a, r), Sat(a, q)))
def symE(r, q, e): return lam(Nat, lambda n: eqv_symm(r(n), q(n), e(n)))
def _B(a):
    w = lambda a, f: lamN(Env, Env, lambda r, q: OKe(r), lambda r, q, o: OKe(q), lambda r, q, o, p: EQe(r, q), lambda r, q, o, p, e: Sat(a, r), f)
    def aeq(r, q, o, p, e, h, t, u): return eqv_trans(val(t, q), val(t, r), val(u, q), eqv_symm(val(t, r), val(t, q), val_cong(r, q, e, t)), eqv_trans(val(t, r), val(u, r), val(u, q), h, val_cong(r, q, e, u)))
    def ain(r, q, o, p, e, h, t, u):
        a1, a2, b1_, b2_ = val(t, r), val(t, q), val(u, r), val(u, q); s2 = val_SD(q, p, t)
        return mem_right(a2, b1_, b2_, s2, mem_left(a1, a2, b1_, val_SD(r, o, t), s2, val_SD(r, o, u), h, val_cong(r, q, e, t)), val_cong(r, q, e, u))
    def alv(r, q, o, p, e, h, t, u): return Lv_cong(val(t, r), val(t, q), val(u, r), val(u, q), val_cong(r, q, e, t), val_cong(r, q, e, u), h)
    at = [lambda t, u, c=c, f=f: w(c(t, u), lambda r, q, o, p, e, h: f(r, q, o, p, e, h, t, u)) for c, f in ((Feq, aeq), (Fin, ain), (Flv, alv))]
    cn = [lambda a, b, i, j: w(Fand(a, b), lambda r, q, o, p, e, h: conj(i(r, q, o, p, e, pr1(ascribe(h, And(Sat(a, r), Sat(b, r))))), j(r, q, o, p, e, pr2(ascribe(h, And(Sat(a, r), Sat(b, r))))))),
          lambda a, b, i, j: w(For(a, b), lambda r, q, o, p, e, h: lam(And(Not(Sat(a, q)), Not(Sat(b, q))), lambda n: h(conj(lam(Sat(a, r), lambda x: pr1(n)(i(r, q, o, p, e, x))), lam(Sat(b, r), lambda x: pr2(n)(j(r, q, o, p, e, x))))))),
          lambda a, b, i, j: w(Fimp(a, b), lambda r, q, o, p, e, h: lam(Sat(a, q), lambda x: j(r, q, o, p, e, h(i(q, r, p, o, symE(r, q, e), x)))))]
    def und(i, r, q, o, p, e, x, s, h): return i(cns(x, r), cns(x, q), ok_cns(x, r, s, o), ok_cns(x, q, s, p), eq_cns(x, x, r, q, eqv_refl(x), e), h)
    qu = [lambda a, i: w(Fall(a), lambda r, q, o, p, e, h: lamN(D, lambda x: SD(x), lambda x, s: und(i, r, q, o, p, e, x, s, h(x, s)))),
          lambda a, i: w(Fex(a), lambda r, q, o, p, e, h: lam(pi(D, lambda x: arr(SD(x), Not(Sat(a, cns(x, q))))), lambda n: h(lamN(D, lambda x: SD(x), lambda x, s: Sat(a, cns(x, r)), lambda x, s, k: n(x, s, und(i, r, q, o, p, e, x, s, k))))))]
    return frec(SATC, w(Fbot, lambda r, q, o, p, e, h: h), at, cn, qu, a)
sat_cong = ThmN('sat_cong', Fm, SATC, _B)
# --- 引理 C：代入 ---
Sb = arr(Nat, Tm)
tsb = Def('tsb', lamN(Sb, Tm, lambda s, t: trec(lambda _: Tm, lambda n: s(n), lambda n: tc(n), lambda f, t, i: t1(f, i), lambda f, t, u, i, j: t2(f, i, j), lambda t, u, i, j: ti(i, j), t)))
shf = Def('shf', lam(Nat, lambda n: tv(su(n))))
up_ = Def('ups', lamN(Sb, Nat, lambda s, n: natrec(lambda _: Tm, tv(Z), lambda k, _: tsb(shf, s(k)), n)))
fsb = Def('fsb', lam(Fm, lambda a: frec(lambda _: arr(Sb, Fm), lam(Sb, lambda s: Fbot), [lambda t, u, c=c: lam(Sb, lambda s: c(tsb(s, t), tsb(s, u))) for c in (Feq, Fin, Flv)],
    [lambda a, b, i, j, c=c: lam(Sb, lambda s: c(i(s), j(s))) for c in (Fand, For, Fimp)], [lambda a, i, c=c: lam(Sb, lambda s: c(i(up_(s)))) for c in (Fall, Fex)], a)))
def EV(s, r): return lam(Nat, lambda n: val(s(n), r))        # 环境 n ↦ ⟦σ n⟧ρ
def _vs(s, r, t):
    a, b = lambda t: val(tsb(s, t), r), lambda t: val(t, EV(s, r))
    return trec(lambda t: eq(a(t), b(t)), lambda n: rfl(val(s(n), r)), lambda n: rfl(natD(n)), lambda f, t, i: cong(lambda x: fD(f, x), i),
        lambda f, t, u, i, j: trans(cong(lambda x: fD2(f, x, a(u)), i), cong(lambda x: fD2(f, b(t), x), j)), lambda t, u, i, j: trans(cong(lambda x: iotaD(x, a(u)), i), cong(lambda x: iotaD(b(t), x), j)), t)
val_sb = ThmN('val_sb', Sb, Env, Tm, lambda s, r, t: eq(val(tsb(s, t), r), val(t, EV(s, r))), _vs)
def up_eq(s, x, r):                              # ⟦up σ n⟧(x::ρ) = (x :: ⟦σ ·⟧ρ) n，逐点 eqv
    q, q2 = EV(up_(s), cns(x, r)), cns(x, EV(s, r))
    return ascribe(lam(Nat, lambda n: natrec(lambda n: eqv(q(n), q2(n)), eqv_refl(x), lambda k, _: tr(val_sb(shf, cns(x, r), s(k)), lambda w: eqv(val(tsb(shf, s(k)), cns(x, r)), w), eqv_refl(val(tsb(shf, s(k)), cns(x, r)))), n)), EQe(q, q2))
def ok_ev(s, r, o): return ascribe(lam(Nat, lambda n: val_SD(r, o, s(n))), OKe(EV(s, r)))
def SATB(a): return piN(Sb, Env, lambda s, r: arr(OKe(r), Iff(Sat(fsb(a, s), r), Sat(a, EV(s, r)))))
def _C(a):
    w = lambda a, f: lamN(Sb, Env, lambda s, r: OKe(r), f)
    def atom(R_): return lambda s, r, t, u: tr(val_sb(s, r, u), lambda w: Iff(R_(val(tsb(s, t), r), val(tsb(s, u), r)), R_(val(t, EV(s, r)), w)), tr(val_sb(s, r, t), lambda w: Iff(R_(val(tsb(s, t), r), val(tsb(s, u), r)), R_(w, val(tsb(s, u), r))), iff_rfl(R_(val(tsb(s, t), r), val(tsb(s, u), r)))))
    at = [lambda t, u, c=c, R_=R_: w(c(t, u), lambda s, r, o: atom(R_)(s, r, t, u)) for c, R_ in ((Feq, eqv), (Fin, mem), (Flv, Lv))]
    L_ = lambda a, s, r: Sat(fsb(a, s), r); R2 = lambda a, s, r: Sat(a, EV(s, r))
    def cand(a, b, i, j, s, r, o): return iffI(And(L_(a, s, r), L_(b, s, r)), And(R2(a, s, r), R2(b, s, r)), lambda h: conj(mp(i(s, r, o), pr1(h)), mp(j(s, r, o), pr2(h))), lambda h: conj(mpr(i(s, r, o), pr1(h)), mpr(j(s, r, o), pr2(h))))
    def cor(a, b, i, j, s, r, o):
        l, r_ = And(Not(L_(a, s, r)), Not(L_(b, s, r))), And(Not(R2(a, s, r)), Not(R2(b, s, r))); ia, ib = i(s, r, o), j(s, r, o)
        return iffI(Not(l), Not(r_), lambda h: lam(r_, lambda n: h(conj(lam(L_(a, s, r), lambda x: pr1(n)(mp(ia, x))), lam(L_(b, s, r), lambda x: pr2(n)(mp(ib, x)))))), lambda h: lam(l, lambda n: h(conj(lam(R2(a, s, r), lambda x: pr1(n)(mpr(ia, x))), lam(R2(b, s, r), lambda x: pr2(n)(mpr(ib, x)))))))
    def cim(a, b, i, j, s, r, o): return iffI(arr(L_(a, s, r), L_(b, s, r)), arr(R2(a, s, r), R2(b, s, r)), lambda h: lam(R2(a, s, r), lambda x: mp(j(s, r, o), h(mpr(i(s, r, o), x)))), lambda h: lam(L_(a, s, r), lambda x: mpr(j(s, r, o), h(mp(i(s, r, o), x)))))
    cn = [lambda a, b, i, j, c=c, f=f: w(c(a, b), lambda s, r, o: f(a, b, i, j, s, r, o)) for c, f in ((Fand, cand), (For, cor), (Fimp, cim))]
    def und(a, i, s, r, o, x, sx):               # 量词下：Iff (Sat (fsb a (up σ)) (x::ρ)) (Sat a (x :: ⟦σ ·⟧ρ))
        ox = ok_cns(x, r, sx, o); u = up_(s); q, q2 = EV(u, cns(x, r)), cns(x, EV(s, r)); oq = ok_ev(u, cns(x, r), ox); oq2 = ok_cns(x, EV(s, r), sx, ok_ev(s, r, o)); e = up_eq(s, x, r); k = i(u, cns(x, r), ox)
        return iffI(Sat(fsb(a, u), cns(x, r)), Sat(a, q2), lambda h: sat_cong(a, q, q2, oq, oq2, e, mp(k, h)), lambda h: mpr(k, sat_cong(a, q2, q, oq2, oq, symE(q, q2, e), h)))
    def call(a, i, s, r, o):
        l, r_ = lambda x: Sat(fsb(a, up_(s)), cns(x, r)), lambda x: Sat(a, cns(x, EV(s, r)))
        return iffI(fa(l), fa(r_), lambda h: lamN(D, lambda x: SD(x), lambda x, sx: mp(und(a, i, s, r, o, x, sx), h(x, sx))), lambda h: lamN(D, lambda x: SD(x), lambda x, sx: mpr(und(a, i, s, r, o, x, sx), h(x, sx))))
    def cex(a, i, s, r, o):
        l, r_ = lambda x: Sat(fsb(a, up_(s)), cns(x, r)), lambda x: Sat(a, cns(x, EV(s, r))); ng = lambda f: pi(D, lambda x: arr(SD(x), Not(f(x))))
        return iffI(ex(l), ex(r_), lambda h: lam(ng(r_), lambda n: h(lamN(D, lambda x: SD(x), lambda x, sx: l(x), lambda x, sx, k: n(x, sx, mp(und(a, i, s, r, o, x, sx), k))))), lambda h: lam(ng(l), lambda n: h(lamN(D, lambda x: SD(x), lambda x, sx: r_(x), lambda x, sx, k: n(x, sx, mpr(und(a, i, s, r, o, x, sx), k))))))
    qu = [lambda a, i, c=c, f=f: w(c(a), lambda s, r, o: f(a, i, s, r, o)) for c, f in ((Fall, call), (Fex, cex))]
    return frec(SATB, w(Fbot, lambda s, r, o: iff_rfl(F)), at, cn, qu, a)
sat_sb = ThmN('sat_sb', Fm, SATB, _C)
def sat_re(a, s, r, o, q, oq, pt):               # pt(n) : eqv (⟦σ n⟧ρ) (q n)；给出 Iff (Sat (fsb a σ) ρ) (Sat a q)
    e = ascribe(lam(Nat, pt), EQe(EV(s, r), q)); oe = ok_ev(s, r, o); k = sat_sb(a, s, r, o)
    return iffI(Sat(fsb(a, s), r), Sat(a, q), lambda h: sat_cong(a, EV(s, r), q, oe, oq, e, mp(k, h)), lambda h: mpr(k, sat_cong(a, q, EV(s, r), oq, oe, symE(EV(s, r), q, e), h)))
