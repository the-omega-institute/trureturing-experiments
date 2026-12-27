"""ZT_𝔑 的希尔伯特演算 PfZ（与 logic2.py 同一组规则，(Q1)(Q2)(E2) 要求代入的是项）与定理 S。"""
from zsyn3 import *

FPz = arr(Sy, Prop)
def zneg(a): return zi(a, zb)
instY = Def('instY', lamN(Sy, Nat, lambda t, n: natrec(lambda _: Sy, t, lambda k, _: yv(k), n)))      # A[t/0]
def ins(a, t): return sub(instY(t), a)
def shY(a): return ren(SUCC, a)                  # 每个变元加 1
def _ctz():
    X = lambda f: (lambda: pi(FPz, lambda ax: f(C('PfZ')(ax)))); q = piN
    return [('q_ax', lambda: pi(FPz, lambda ax: pi(Sy, lambda a: arr(ax(a), C('PfZ')(ax, a))))),
      ('q_1', X(lambda p: q(Sy, Sy, lambda a, b: p(zi(a, zi(b, a)))))), ('q_2', X(lambda p: q(Sy, Sy, Sy, lambda a, b, c: p(zi(zi(a, zi(b, c)), zi(zi(a, b), zi(a, c))))))),
      ('q_3', X(lambda p: q(Sy, Sy, lambda a, b: p(zi(za(a, b), a))))), ('q_4', X(lambda p: q(Sy, Sy, lambda a, b: p(zi(za(a, b), b))))), ('q_5', X(lambda p: q(Sy, Sy, lambda a, b: p(zi(a, zi(b, za(a, b))))))),
      ('q_6', X(lambda p: q(Sy, Sy, lambda a, b: p(zi(a, zo(a, b)))))), ('q_7', X(lambda p: q(Sy, Sy, lambda a, b: p(zi(b, zo(a, b)))))), ('q_8', X(lambda p: q(Sy, Sy, Sy, lambda a, b, c: p(zi(zi(a, c), zi(zi(b, c), zi(zo(a, b), c))))))),
      ('q_9', X(lambda p: q(Sy, lambda a: p(zi(zb, a))))), ('q_10', X(lambda p: q(Sy, lambda a: p(zi(zneg(zneg(a)), a))))),
      ('q_q1', X(lambda p: q(Sy, Sy, lambda a, t: arr(itm(t), p(zi(zq(a), ins(a, t))))))), ('q_q2', X(lambda p: q(Sy, Sy, lambda a, t: arr(itm(t), p(zi(ins(a, t), zx(a))))))),
      ('q_e1', X(lambda p: q(Sy, lambda t: p(ze(t, t))))), ('q_e2', X(lambda p: q(Sy, Sy, Sy, lambda a, s, t: arr(itm(s), itm(t), p(zi(ze(s, t), zi(ins(a, s), ins(a, t)))))))),
      ('q_mp', X(lambda p: q(Sy, Sy, lambda a, b: arr(p(zi(a, b)), p(a), p(b))))),
      ('q_ga', X(lambda p: q(Sy, Sy, lambda a, b: arr(p(zi(shY(b), a)), p(zi(b, zq(a))))))), ('q_ge', X(lambda p: q(Sy, Sy, lambda a, b: arr(p(zi(a, shY(b))), p(zi(zx(a), b))))))]
add_ind('PfZ', 0, 1, lambda: arr(FPz, Sy, Prop), _ctz())
PfZ = C('PfZ')
def SND(a): return pi(EnvV, lambda r: P_(a, r))
def Pst(a, r): return aS(AB(a), r)               # ¬¬A → A
def Pcg(a, r, q, e): return pr2(aB(AB(a), r, q, e))       # ρ ~ ρ' ⟹ (A ρ ↔ A ρ')
def tm_inst(t, h): return ascribe(lam(Nat, lambda n: natrec(lambda n: itm(instY(t, n)), h, lambda k, _: rfl(tt), n)), TMs(instY(t)))
def siR(a, t, h, r):                             # Rel (sem A[t] ρ) (sem A (⟦t⟧ρ :: ρ))
    v_ = Vl(t, r); q = EVz(instY(t), r); w = cv(v_, r)
    return relT(sem(ins(a, t), r), sem(a, q), sem(a, w), SUB(a, instY(t), tm_inst(t, h), r), aB(AB(a), q, w, ascribe(lam(Nat, lambda n: natrec(lambda n: eqV(q(n), w(n)), v_refl(v_), lambda k, _: v_refl(r(k)), n)), EQ(q, w))))
def siP(a, t, h, r): return pr2(siR(a, t, h, r))
def shP(b, x, r): return ascribe(pr2(shE(b, x, r)), Iff(P_(shY(b), cv(x, r)), P_(b, r)))
def _SZ(ax, hax, a0, h0):
    w = lambda a, f: ascribe(lam(EnvV, f), SND(a)); s = P_
    def tw(n, f): return lamN(*[Sy] * n, f)
    ms = [lamN(Sy, lambda a: ax(a), lambda a, h: hax(a, h)),
      tw(2, lambda a, b: w(zi(a, zi(b, a)), lambda r: lamN(s(a, r), s(b, r), lambda x, y: x))),
      tw(3, lambda a, b, c: w(zi(zi(a, zi(b, c)), zi(zi(a, b), zi(a, c))), lambda r: lamN(arr(s(a, r), s(b, r), s(c, r)), arr(s(a, r), s(b, r)), s(a, r), lambda f, g, x: f(x, g(x))))),
      tw(2, lambda a, b: w(zi(za(a, b), a), lambda r: lam(And(s(a, r), s(b, r)), lambda h: pr1(h)))), tw(2, lambda a, b: w(zi(za(a, b), b), lambda r: lam(And(s(a, r), s(b, r)), lambda h: pr2(h)))),
      tw(2, lambda a, b: w(zi(a, zi(b, za(a, b))), lambda r: lamN(s(a, r), s(b, r), lambda x, y: conj(x, y)))),
      tw(2, lambda a, b: w(zi(a, zo(a, b)), lambda r: lam(s(a, r), lambda x: o2l(s(a, r), s(b, r), x)))), tw(2, lambda a, b: w(zi(b, zo(a, b)), lambda r: lam(s(b, r), lambda x: o2r(s(a, r), s(b, r), x)))),
      tw(3, lambda a, b, c: w(zi(zi(a, c), zi(zi(b, c), zi(zo(a, b), c))), lambda r: lamN(arr(s(a, r), s(c, r)), arr(s(b, r), s(c, r)), s(zo(a, b), r), lambda f, g, h: Pst(c, r)(lam(Not(s(c, r)), lambda n: h(conj(lam(s(a, r), lambda x: n(f(x))), lam(s(b, r), lambda x: n(g(x)))))))))),
      lam(Sy, lambda a: w(zi(zb, a), lambda r: lam(F, lambda h: bot(h, s(a, r))))), lam(Sy, lambda a: w(zi(zneg(zneg(a)), a), lambda r: Pst(a, r))),
      lamN(Sy, Sy, lambda a, t: itm(t), lambda a, t, ht: w(zi(zq(a), ins(a, t)), lambda r: lam(s(zq(a), r), lambda h: mpr(siP(a, t, ht, r), h(Vl(t, r)))))),
      lamN(Sy, Sy, lambda a, t: itm(t), lambda a, t, ht: w(zi(ins(a, t), zx(a)), lambda r: lam(s(ins(a, t), r), lambda h: lam(pi(Vt, lambda x: Not(s(a, cv(x, r)))), lambda n: n(Vl(t, r))(mp(siP(a, t, ht, r), h)))))),
      lam(Sy, lambda t: w(ze(t, t), lambda r: v_refl(Vl(t, r)))),
      lamN(Sy, Sy, Sy, lambda a, t, u: itm(t), lambda a, t, u, h1: itm(u), lambda a, t, u, h1, h2: w(zi(ze(t, u), zi(ins(a, t), ins(a, u))), lambda r: lamN(eqV(Vl(t, r), Vl(u, r)), s(ins(a, t), r), lambda e, h:
          mpr(siP(a, u, h2, r), mp(Pcg(a, cv(Vl(t, r), r), cv(Vl(u, r), r), eq_cv(Vl(t, r), Vl(u, r), r, r, e, eqR(r))), mp(siP(a, t, h1, r), h)))))),
      lamN(Sy, Sy, lambda a, b: PfZ(ax, zi(a, b)), lambda a, b, x: PfZ(ax, a), lambda a, b, x, y: SND(zi(a, b)), lambda a, b, x, y, i: SND(a), lambda a, b, x, y, i, j: w(b, lambda r: i(r, j(r)))),
      lamN(Sy, Sy, lambda a, b: PfZ(ax, zi(shY(b), a)), lambda a, b, x: SND(zi(shY(b), a)), lambda a, b, _, i: w(zi(b, zq(a)), lambda r: lamN(s(b, r), Vt, lambda h, x: i(cv(x, r), mpr(shP(b, x, r), h))))),
      lamN(Sy, Sy, lambda a, b: PfZ(ax, zi(a, shY(b))), lambda a, b, x: SND(zi(a, shY(b))), lambda a, b, _, i: w(zi(zx(a), b), lambda r: lam(s(zx(a), r), lambda h: Pst(b, r)(lam(Not(s(b, r)), lambda n: h(lamN(Vt, lambda x: s(a, cv(x, r)), lambda x, k: n(mp(shP(b, x, r), i(cv(x, r), k)))))))))) ]
    return C('PfZ.rec', 0)(ax, lamN(Sy, lambda a: PfZ(ax, a), lambda a, _: SND(a)), *ms, a0, h0)
thmSZ = ThmN('thmSZ', FPz, lambda ax: pi(Sy, lambda a: arr(ax(a), SND(a))), Sy, lambda ax, hax, a: PfZ(ax, a), lambda ax, hax, a, h: SND(a), _SZ)
