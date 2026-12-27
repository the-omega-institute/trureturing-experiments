"""理论 T_𝔑 的公理（de Bruijn 写法）、它们的可靠性，以及定理 A 的内部形式。"""
from logic2 import *

def nl(k): return Z if k == 0 else su(nl(k - 1))
def v(k): return tv(nl(k))
SUC = C('succ')
N1_ = t1(SUC, tc(Z)); N2_ = t1(SUC, N1_)      # 正文的 1 是 S0，2 是 SS0；公理里除 0 以外不用数字常元
def fNat(t): return Flv(t, tc(Z))
def fIx(k): return Feq(t1(ixN, k), N1_)
def fSuc(k): return Fand(fIx(k), Feq(t1(kd, k), N1_))
def fLim(k): return Fand(fIx(k), Feq(t1(kd, k), N2_))
def fpm(k): return t1(pd, k)
def fpr(q, p): return Feq(t2(ltN, q, p), N1_)
def fiff(a, b): return Fand(Fimp(a, b), Fimp(b, a))
def fcj(*xs):
    r = xs[-1]
    for x in reversed(xs[:-1]): r = Fand(x, r)
    return r
def fA(k, a): return a if k == 0 else Fall(fA(k - 1, a))
def fAn(a): return Fall(Fimp(fNat(v(0)), a))
def fEn(a): return Fex(Fand(fNat(v(0)), a))
AX = {   # 名称: (公式, 已证的译式)
 'T0': (fA(2, Fimp(Flv(v(1), v(0)), Fand(fNat(v(0)), fIx(v(0))))), T0),
 'T1a': (Fall(fEn(Flv(v(1), v(0)))), T1a),
 'T1b': (fA(3, Fimp(Fand(Flv(v(2), v(1)), Flv(v(2), v(0))), Feq(v(1), v(0)))), T1b),
 'T2a': (fcj(fNat(tc(Z)), fAn(fNat(t1(SUC, v(0)))), fAn(fAn(Fand(fNat(t2(addN, v(1), v(0))), fNat(t2(mulN, v(1), v(0))))))), T2a),
 'T2b': (Fand(fAn(nneg(Feq(tc(Z), t1(SUC, v(0))))), fAn(fAn(Fimp(Feq(t1(SUC, v(1)), t1(SUC, v(0))), Feq(v(1), v(0)))))), T2b),
 'T2c': (fAn(fcj(Feq(t2(addN, v(0), tc(Z)), v(0)), Feq(t2(mulN, v(0), tc(Z)), tc(Z)), fAn(Fand(Feq(t2(addN, v(1), t1(SUC, v(0))), t1(SUC, t2(addN, v(1), v(0)))),
        Feq(t2(mulN, v(1), t1(SUC, v(0))), t2(addN, t2(mulN, v(1), v(0)), v(1))))))), T2c),
 'T3': (fA(2, Fimp(Fin(v(1), v(0)), fEn(fcj(fSuc(v(0)), Flv(v(1), v(0)), Flv(v(2), fpm(v(0))))))), T3),
 'T4a': (fA(3, Fimp(fcj(fLim(v(2)), fNat(v(2)), Flv(v(1), v(0)), fpr(v(0), v(2))), Flv(ti(v(2), v(1)), v(2)))), T4a),
 'T4b': (fA(2, Fimp(Fand(fLim(v(1)), Flv(v(0), v(1))), fEn(Fex(fcj(fpr(v(1), v(3)), Flv(v(0), v(1)), Feq(v(2), ti(v(3), v(0)))))))), T4b),
 'T4c': (fA(5, Fimp(fcj(fLim(v(4)), fNat(v(4)), Flv(v(3), v(2)), fpr(v(2), v(4)), Flv(v(1), v(0)), fpr(v(0), v(4)), Feq(ti(v(4), v(3)), ti(v(4), v(1)))), Feq(v(3), v(1)))), T4c),
 'T6': (fA(3, Fimp(fcj(fSuc(v(2)), Flv(v(1), v(2)), Flv(v(0), v(2)), Fall(fiff(Fin(v(0), v(2)), Fin(v(0), v(1))))), Feq(v(1), v(0)))), T6)}
s5 = Def('s5', lam(Nat, lambda n: natrec(lambda _: Tm, v(0), lambda k, _: natrec(lambda _: Tm, v(2), lambda m, __: tv(su(su(su(m)))), k), n)))   # A 的变元 x, l, 参数 ↦ x, l, 参数，跳过 X
sS = Def('sS', lam(Nat, lambda n: natrec(lambda _: Tm, t1(SUC, v(0)), lambda k, _: tv(su(k)), n)))
s8 = Def('s8', lam(Nat, lambda n: natrec(lambda _: Tm, v(0), lambda k, _: tv(su(su(k))), n)))
def f5(a): return Fall(Fimp(fNat(v(0)), Fimp(fSuc(v(0)), Fex(Fand(Flv(v(0), v(1)), Fall(fiff(Fin(v(0), v(1)), Fand(Flv(v(0), fpm(v(2))), fsb(a, s5)))))))))
def f7(a): return Fimp(Fand(fsb(a, inst1(tc(Z))), fAn(Fimp(a, fsb(a, sS)))), fAn(a))
def f8(a): return Fimp(fAn(Fimp(fAn(Fimp(fpr(v(0), v(1)), fsb(a, s8))), a)), fAn(a))
SCH = {'T5': f5, 'T7': f7, 'T8': f8}
def fF1(f): return fAn(fNat(t1(f, v(0))))        # (T2a) 的后半：f̂ 把自然数送到自然数，对一切 f
def fF2(f): return fAn(fAn(fNat(t2(f, v(1), v(0)))))
add_ind('AxT', 0, 1, lambda: arr(FP, Fm, Prop), [('x_ar', lambda: pi(FP, lambda ar: pi(Fm, lambda a: arr(ar(a), C('AxT')(ar, a)))))] +
    [('x_' + n, lambda n=n: pi(FP, lambda ar: C('AxT')(ar, AX[n][0]))) for n in AX] + [('x_' + n, lambda n=n: pi(FP, lambda ar: pi(Fm, lambda a: C('AxT')(ar, SCH[n](a))))) for n in SCH] +
    [('x_F1', lambda: pi(FP, lambda ar: pi(F1T, lambda f: C('AxT')(ar, fF1(f))))), ('x_F2', lambda: pi(FP, lambda ar: pi(F2T, lambda f: C('AxT')(ar, fF2(f)))))])
AxT = C('AxT')
def snd(a, f): return ascribe(lamN(Env, lambda r: OKe(r), f), SOUND(a))
def sc(a, r): return lam(D, lambda x: Sat(a, cns(x, r)))      # x ↦ Sat A (x::ρ)
def stabS(a, r, o): return lamN(D, lambda x: SD(x), lambda x, s: nn(sc(a, r)(x)), lambda x, s, h: sat_stab(a, cns(x, r), ok_cns(x, r, s, o), h))
def repS(a, r, o): return lamN(D, D, lambda x, y: SD(x), lambda x, y, s: SD(y), lambda x, y, s, s2: eqv(x, y), lambda x, y, s, s2, e: sc(a, r)(x),
    lambda x, y, s, s2, e, h: sat_cong(a, cns(x, r), cns(y, r), ok_cns(x, r, s, o), ok_cns(y, r, s2, o), eq_cns(x, y, r, r, e, lam(Nat, lambda n: eqv_refl(r(n)))), h))
def _s5(a, r, o):
    def f(l, sl, hl, hs):
        rl = cns(l, r); ol = ok_cns(l, r, sl, o); G = sc(a, rl); h = T5(l, sl, G, stabS(a, rl, ol), repS(a, rl, ol), hl, hs)
        A5 = fsb(a, s5); body = lambda X: And(Lv(X, l), fa(lambda x: biimp(mem(x, X), And(Lv(x, pm(l)), Sat(A5, cns(x, cns(X, rl)))))))
        def k(X, sX, m):
            def each(x, sx):
                e = cns(x, cns(X, rl)); oe = ok_cns(x, cns(X, rl), sx, ok_cns(X, rl, sX, ol)); q = cns(x, rl); oq = ok_cns(x, rl, sx, ol)
                i = sat_re(a, s5, e, oe, q, oq, lambda n: natrec(lambda n: eqv(EV(s5, e)(n), q(n)), eqv_refl(x), lambda k, _: natrec(lambda k: eqv(EV(s5, e)(su(k)), q(su(k))), eqv_refl(l), lambda m, __: eqv_refl(r(m)), k), n))
                c = pr2(m)(x, sx)
                return conj(lam(mem(x, X), lambda u: (lambda w: conj(pr1(w), mpr(i, pr2(w))))(pr1(c)(u))), lam(And(Lv(x, pm(l)), Sat(A5, e)), lambda u: pr2(c)(conj(pr1(u), mp(i, pr2(u))))))
            return lambda H: H(X, sX, conj(pr1(m), lamN(D, lambda x: SD(x), each)))
        return lam(pi(D, lambda X: arr(SD(X), Not(body(X)))), lambda H: h(lamN(D, lambda X: SD(X), lambda X, s: T5G(l, G)(X), lambda X, sX, m: k(X, sX, m)(H))))
    return lamN(D, lambda l: SD(l), lambda l, s: natP(l), lambda l, s, h: Suc(l), f)
def _s7(a, r, o):
    Q = sc(a, r); A0, A1_ = fsb(a, inst1(tc(Z))), fsb(a, sS)
    def iS(n, sn):
        q = cns(succD(n), r); return sat_re(a, sS, cns(n, r), ok_cns(n, r, sn, o), q, ok_cns(succD(n), r, triv, o), lambda k: natrec(lambda k: eqv(EV(sS, cns(n, r))(k), q(k)), eqv_refl(succD(n)), lambda m, _: eqv_refl(r(m)), k))
    H = And(Sat(A0, r), fan(lambda n: arr(Q(n), Sat(A1_, cns(n, r)))))
    def f(h, n, sn, hn):
        st = lamN(D, lambda n: SD(n), lambda n, s: natP(n), lambda n, s, h2: Q(n), lambda n, s, h2, q: ascribe(mp(iS(n, s), pr2(h)(n, s, h2, q)), Q(succD(n))))
        return T7(Q, conj(ascribe(mp(si(a, tc(Z), r, o), pr1(h)), Q(zeroD)), st), n, sn, hn)
    return lamN(H, D, lambda h, n: SD(n), lambda h, n, s: natP(n), f)
def _s8(a, r, o):
    Q = sc(a, r); A8 = fsb(a, s8)
    def i8(q, sq, p, sp):
        e = cns(q, cns(p, r)); t = cns(q, r); return sat_re(a, s8, e, ok_cns(q, cns(p, r), sq, ok_cns(p, r, sp, o)), t, ok_cns(q, r, sq, o), lambda k: natrec(lambda k: eqv(EV(s8, e)(k), t(k)), eqv_refl(q), lambda m, _: eqv_refl(r(m)), k))
    H = fan(lambda p: arr(fan(lambda q: arr(prec(q, p), Sat(A8, cns(q, cns(p, r))))), Q(p)))
    def f(h, p, sp, hp):
        def st(p, s, h2, g): return h(p, s, h2, lamN(D, lambda q: SD(q), lambda q, sq: natP(q), lambda q, sq, hq: prec(q, p), lambda q, sq, hq, hl: mpr(i8(q, sq, p, s), g(q, sq, hq, hl))))
        return T8(Q, lamN(D, lambda p: SD(p), lambda p, s: natP(p), lambda p, s, h2: fan(lambda q: arr(prec(q, p), Q(q))), st), p, sp, hp)
    return lamN(H, D, lambda h, p: SD(p), lambda h, p, s: natP(p), f)
def ARS(ar): return pi(Fm, lambda a: arr(ar(a), SOUND(a)))
axS = ThmN('axS', FP, ARS, Fm, lambda ar, har, a: AxT(ar, a), lambda ar, har, a, h: SOUND(a), lambda ar, har, a, h: C('AxT.rec', 0)(ar, lamN(Fm, lambda a: AxT(ar, a), lambda a, _: SOUND(a)),
    lamN(Fm, lambda a: ar(a), lambda a, h: har(a, h)), *[snd(AX[n][0], lambda r, o, n=n: AX[n][1]) for n in AX], *[lam(Fm, lambda a, f=f, g=g: snd(f(a), lambda r, o: g(a, r, o))) for f, g in ((f5, _s5), (f7, _s7), (f8, _s8))],
    lam(F1T, lambda f: snd(fF1(f), lambda r, o: lamN(D, lambda n: SD(n), lambda n, s: natP(n), lambda n, s, h: natI1(fD(f, n), rfl(Z))))),
    lam(F2T, lambda f: snd(fF2(f), lambda r, o: lamN(D, lambda n: SD(n), lambda n, s: natP(n), D, lambda n, s, h, m: SD(m), lambda n, s, h, m, s2: natP(m), lambda n, s, h, m, s2, h2: natI1(fD2(f, n, m), rfl(Z))))), a, h))
# --- 定理 A 的内部形式 ---
ThmA = ThmN('ThmA', FP, ARS, Fm, lambda ar, har, a: Pf(AxT(ar), a), lambda ar, har, a, h: SOUND(a), lambda ar, har, a, h: thmS(AxT(ar), lam(Fm, lambda a: lam(AxT(ar, a), lambda k: axS(ar, har, a, k))), a, h))
r0 = lam(Nat, lambda _: zeroD); ok0 = lam(Nat, lambda _: triv)
Con = ThmN('Con', FP, ARS, lambda ar, har: Not(Pf(AxT(ar), Fbot)), lambda ar, har: lam(Pf(AxT(ar), Fbot), lambda h: ThmA(ar, har, Fbot, h, r0, ok0)))
def fP(f): return fAn(Feq(t1(f, v(0)), N1_))
ThmA2 = ThmN('ThmA2', FP, ARS, F1T, lambda ar, har, f: Pf(AxT(ar), fP(f)), Nat, lambda ar, har, f, h, m: eq(f(m), one), lambda ar, har, f, h, m: A2(f, ThmA(ar, har, fP(f), h, r0, ok0), m))
