"""希尔伯特演算 Pf、理论 T_𝔑 的公理 AxT，定理 S，以及定理 A 的内部形式。"""
from logic import *

FP = arr(Fm, Prop)
def nneg(a): return Fimp(a, Fbot)
def inst1(t): return lam(Nat, lambda n: natrec(lambda _: Tm, t, lambda k, _: tv(k), n))      # A[t/0]
def shft(a): return fsb(a, shf)                  # 每个变元加 1：表示“x 不在 B 中自由出现”
def _ctors():
    X = lambda f: (lambda: pi(FP, lambda ax: f(C('Pf')(ax))))
    q = lambda *ts: piN(*ts)
    return [('p_ax', lambda: pi(FP, lambda ax: pi(Fm, lambda a: arr(ax(a), C('Pf')(ax, a))))),
      ('p_1', X(lambda p: q(Fm, Fm, lambda a, b: p(Fimp(a, Fimp(b, a)))))),
      ('p_2', X(lambda p: q(Fm, Fm, Fm, lambda a, b, c: p(Fimp(Fimp(a, Fimp(b, c)), Fimp(Fimp(a, b), Fimp(a, c))))))),
      ('p_3', X(lambda p: q(Fm, Fm, lambda a, b: p(Fimp(Fand(a, b), a))))), ('p_4', X(lambda p: q(Fm, Fm, lambda a, b: p(Fimp(Fand(a, b), b))))),
      ('p_5', X(lambda p: q(Fm, Fm, lambda a, b: p(Fimp(a, Fimp(b, Fand(a, b))))))),
      ('p_6', X(lambda p: q(Fm, Fm, lambda a, b: p(Fimp(a, For(a, b)))))), ('p_7', X(lambda p: q(Fm, Fm, lambda a, b: p(Fimp(b, For(a, b)))))),
      ('p_8', X(lambda p: q(Fm, Fm, Fm, lambda a, b, c: p(Fimp(Fimp(a, c), Fimp(Fimp(b, c), Fimp(For(a, b), c))))))),
      ('p_9', X(lambda p: q(Fm, lambda a: p(Fimp(Fbot, a))))), ('p_10', X(lambda p: q(Fm, lambda a: p(Fimp(nneg(nneg(a)), a))))),
      ('p_q1', X(lambda p: q(Fm, Tm, lambda a, t: p(Fimp(Fall(a), fsb(a, inst1(t))))))), ('p_q2', X(lambda p: q(Fm, Tm, lambda a, t: p(Fimp(fsb(a, inst1(t)), Fex(a)))))),
      ('p_e1', X(lambda p: q(Tm, lambda t: p(Feq(t, t))))),
      ('p_e2', X(lambda p: q(Fm, Tm, Tm, lambda a, s, t: p(Fimp(Feq(s, t), Fimp(fsb(a, inst1(s)), fsb(a, inst1(t)))))))),
      ('p_mp', X(lambda p: q(Fm, Fm, lambda a, b: arr(p(Fimp(a, b)), p(a), p(b))))),
      ('p_ga', X(lambda p: q(Fm, Fm, lambda a, b: arr(p(Fimp(shft(b), a)), p(Fimp(b, Fall(a))))))), ('p_ge', X(lambda p: q(Fm, Fm, lambda a, b: arr(p(Fimp(a, shft(b))), p(Fimp(Fex(a), b))))))]
add_ind('Pf', 0, 1, lambda: arr(FP, Fm, Prop), _ctors())
def SOUND(a): return pi(Env, lambda r: arr(OKe(r), Sat(a, r)))
def si(a, t, r, o):                              # Sat (A[t]) ρ ↔ Sat A (⟦t⟧ρ :: ρ)
    v = val(t, r); q = cns(v, r); return sat_re(a, inst1(t), r, o, q, ok_cns(v, r, val_SD(r, o, t), o), lambda n: natrec(lambda n: eqv(EV(inst1(t), r)(n), q(n)), eqv_refl(v), lambda k, _: eqv_refl(r(k)), n))
def sh_(b, x, r, sx, o): return sat_re(b, shf, cns(x, r), ok_cns(x, r, sx, o), r, o, lambda n: eqv_refl(r(n)))      # Sat (B↑) (x::ρ) ↔ Sat B ρ
def _S(ax, hax, a0, h0):
    w = lambda a, f: ascribe(lamN(Env, lambda r: OKe(r), f), SOUND(a))
    s = lambda a, r: Sat(a, r); imp = lambda a, b: arr(a, b)
    def m8(a, b, c, r, o): return lamN(imp(s(a, r), s(c, r)), imp(s(b, r), s(c, r)), s(For(a, b), r), lambda f, g, h: sat_stab(c, r, o, lam(Not(s(c, r)), lambda n: h(conj(lam(s(a, r), lambda x: n(f(x))), lam(s(b, r), lambda x: n(g(x))))))))
    def me2(a, t, u, r, o):
        def f(e, h): return mpr(si(a, u, r, o), sat_cong(a, cns(val(t, r), r), cns(val(u, r), r), ok_cns(val(t, r), r, val_SD(r, o, t), o), ok_cns(val(u, r), r, val_SD(r, o, u), o),
            eq_cns(val(t, r), val(u, r), r, r, e, lam(Nat, lambda n: eqv_refl(r(n)))), mp(si(a, t, r, o), h)))
        return lamN(eqv(val(t, r), val(u, r)), s(fsb(a, inst1(t)), r), f)
    def mga(a, b, i, r, o): return lam(s(b, r), lambda h: lamN(D, lambda x: SD(x), lambda x, sx: i(cns(x, r), ok_cns(x, r, sx, o), mpr(sh_(b, x, r, sx, o), h))))
    def mge(a, b, i, r, o): return lam(s(Fex(a), r), lambda h: sat_stab(b, r, o, lam(Not(s(b, r)), lambda n: h(lamN(D, lambda x: SD(x), lambda x, sx: s(a, cns(x, r)), lambda x, sx, k: n(mp(sh_(b, x, r, sx, o), i(cns(x, r), ok_cns(x, r, sx, o), k))))))))
    ms = [lamN(Fm, lambda a: ax(a), lambda a, h: hax(a, h)),
      lamN(Fm, Fm, lambda a, b: w(Fimp(a, Fimp(b, a)), lambda r, o: lamN(s(a, r), s(b, r), lambda x, y: x))),
      lamN(Fm, Fm, Fm, lambda a, b, c: w(Fimp(Fimp(a, Fimp(b, c)), Fimp(Fimp(a, b), Fimp(a, c))), lambda r, o: lamN(arr(s(a, r), s(b, r), s(c, r)), arr(s(a, r), s(b, r)), s(a, r), lambda f, g, x: f(x, g(x))))),
      lamN(Fm, Fm, lambda a, b: w(Fimp(Fand(a, b), a), lambda r, o: lam(And(s(a, r), s(b, r)), lambda h: pr1(h)))), lamN(Fm, Fm, lambda a, b: w(Fimp(Fand(a, b), b), lambda r, o: lam(And(s(a, r), s(b, r)), lambda h: pr2(h)))),
      lamN(Fm, Fm, lambda a, b: w(Fimp(a, Fimp(b, Fand(a, b))), lambda r, o: lamN(s(a, r), s(b, r), lambda x, y: conj(x, y)))),
      lamN(Fm, Fm, lambda a, b: w(Fimp(a, For(a, b)), lambda r, o: lam(s(a, r), lambda x: lam(And(Not(s(a, r)), Not(s(b, r))), lambda n: pr1(n)(x))))),
      lamN(Fm, Fm, lambda a, b: w(Fimp(b, For(a, b)), lambda r, o: lam(s(b, r), lambda x: lam(And(Not(s(a, r)), Not(s(b, r))), lambda n: pr2(n)(x))))),
      lamN(Fm, Fm, Fm, lambda a, b, c: w(Fimp(Fimp(a, c), Fimp(Fimp(b, c), Fimp(For(a, b), c))), lambda r, o: m8(a, b, c, r, o))),
      lam(Fm, lambda a: w(Fimp(Fbot, a), lambda r, o: lam(F, lambda h: bot(h, s(a, r))))), lam(Fm, lambda a: w(Fimp(nneg(nneg(a)), a), lambda r, o: sat_stab(a, r, o))),
      lamN(Fm, Tm, lambda a, t: w(Fimp(Fall(a), fsb(a, inst1(t))), lambda r, o: lam(s(Fall(a), r), lambda h: mpr(si(a, t, r, o), h(val(t, r), val_SD(r, o, t)))))),
      lamN(Fm, Tm, lambda a, t: w(Fimp(fsb(a, inst1(t)), Fex(a)), lambda r, o: lam(s(fsb(a, inst1(t)), r), lambda h: exIntro(lambda x: s(a, cns(x, r)), val(t, r), val_SD(r, o, t), mp(si(a, t, r, o), h))))),
      lam(Tm, lambda t: w(Feq(t, t), lambda r, o: eqv_refl(val(t, r)))), lamN(Fm, Tm, Tm, lambda a, t, u: w(Fimp(Feq(t, u), Fimp(fsb(a, inst1(t)), fsb(a, inst1(u)))), lambda r, o: me2(a, t, u, r, o))),
      lamN(Fm, Fm, lambda a, b: Pf(ax, Fimp(a, b)), lambda a, b, x: Pf(ax, a), lambda a, b, x, y: SOUND(Fimp(a, b)), lambda a, b, x, y, i: SOUND(a), lambda a, b, x, y, i, j: w(b, lambda r, o: i(r, o, j(r, o)))),
      lamN(Fm, Fm, lambda a, b: Pf(ax, Fimp(shft(b), a)), lambda a, b, x: SOUND(Fimp(shft(b), a)), lambda a, b, x, i: w(Fimp(b, Fall(a)), lambda r, o: mga(a, b, i, r, o))),
      lamN(Fm, Fm, lambda a, b: Pf(ax, Fimp(a, shft(b))), lambda a, b, x: SOUND(Fimp(a, shft(b))), lambda a, b, x, i: w(Fimp(Fex(a), b), lambda r, o: mge(a, b, i, r, o)))]
    return C('Pf.rec', 0)(ax, lamN(Fm, lambda a: Pf(ax, a), lambda a, _: SOUND(a)), *ms, a0, h0)
Pf = C('Pf')
thmS = ThmN('thmS', FP, lambda ax: pi(Fm, lambda a: arr(ax(a), SOUND(a))), Fm, lambda ax, hax, a: Pf(ax, a), lambda ax, hax, a, h: SOUND(a), _S)
