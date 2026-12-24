#!/usr/bin/env python3
"""第 8 节（正方向可表示性）的证明项，用 minikernel.py 逐条检查。

与 interface-proof.md 第 8 节的 Lean 草图逐条对应；模式匹配在这里写成显式的 Nat.rec / Bool.rec。
末条是 final_ar : PhiArD -> (m : Nat) -> Rpsi m = true。
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from minikernel import *

N = lambda *a: NAT
Bo = lambda *a: BOOL


def rec1(T, z, s, n):
    return app(Const('Nat.rec1'), Lam(NAT, lambda _: T), z,
               Lam(NAT, lambda k: Lam(T, lambda r: s(k, r))), n)


def brec1(T, f, t, b):
    return app(Const('Bool.rec1'), Lam(BOOL, lambda _: T), f, t, b)


# ------------------------------------------------------------ 8.1 算术与布尔函数（原文 §9.1 的定义）
add = definition('add', [N, N], NAT, lambda n, m: rec1(NAT, n, lambda _, r: S(r), m))
mul = definition('mul', [N, N], NAT, lambda n, m: rec1(NAT, ZERO, lambda _, r: add(r, n), m))
pred = definition('pred', [N], NAT, lambda n: rec1(NAT, ZERO, lambda k, _: k, n))
cnd = definition('cnd', [Bo, N, N], NAT, lambda b, x, y: brec1(NAT, y, x, b))
band = definition('band', [Bo, Bo], BOOL, lambda a, b: brec1(BOOL, FF, b, a))
bor = definition('bor', [Bo, Bo], BOOL, lambda a, b: brec1(BOOL, b, TT, a))
isZero = definition('isZero', [N], BOOL, lambda n: rec1(BOOL, TT, lambda _, r: FF, n))
eqb = definition('eqb', [N, N], BOOL, lambda a, b: app(rec1(
    arrow(NAT, BOOL), Lam(NAT, lambda b: isZero(b)),
    lambda _, ih: Lam(NAT, lambda b: rec1(BOOL, FF, lambda b1, r: app(ih, b1), b)), a), b))
leb = definition('leb', [N, N], BOOL, lambda a, b: app(rec1(
    arrow(NAT, BOOL), Lam(NAT, lambda b: TT),
    lambda _, ih: Lam(NAT, lambda b: rec1(BOOL, FF, lambda b1, r: app(ih, b1), b)), a), b))
NB = arrow(NAT, BOOL)
anyUpTo = definition('anyUpTo', [lambda *a: NB, N], BOOL,
                     lambda P, n: rec1(BOOL, app(P, ZERO), lambda k, r: bor(r, app(P, S(k))), n))
allUpTo = definition('allUpTo', [lambda *a: NB, N], BOOL,
                     lambda P, n: rec1(BOOL, app(P, ZERO), lambda k, r: band(r, app(P, S(k))), n))
dvdb = definition('dvdb', [N, N], BOOL,
                  lambda j, l: anyUpTo(Lam(NAT, lambda q: eqb(mul(q, j), l)), l))
pw = definition('pw', [N, N], NAT, lambda a, k: rec1(NAT, ONE, lambda _, r: mul(r, a), k))
fact = definition('fact', [N], NAT, lambda k: rec1(NAT, ONE, lambda k, r: mul(r, S(k)), k))
rhsA = definition('rhsA', [N, N], NAT,
                  lambda e, n: rec1(NAT, ONE, lambda k, r: add(mul(S(k), r), pw(e, S(k))), n))
isq = definition('isq', [N], NAT, lambda k: rec1(
    NAT, ZERO, lambda k, r: cnd(leb(mul(S(r), S(r)), S(k)), S(r), r), k))
bl = definition('bl', [N], NAT, lambda k: rec1(
    NAT, ZERO, lambda k, r: cnd(leb(pw(TWO, r), S(k)), S(r), r), k))
cmb = definition('cmb', [N, N], BOOL,
                 lambda m, l: allUpTo(Lam(NAT, lambda j: bor(isZero(j), dvdb(j, l))), m))
def core_body(m, e):
    f = fact(add(e, e)); r = rhsA(e, add(e, e))
    return anyUpTo(Lam(NAT, lambda l: band(leb(ONE, l), band(
        allUpTo(Lam(NAT, lambda j: bor(isZero(j), dvdb(j, l))), m), leb(mul(f, l), r)))), r)
core = definition('core', [N], BOOL,
                  lambda m: core_body(m, add(m, mul(isq(m), mul(bl(m), bl(m))))))
Rpsi = definition('Rpsi', [N], BOOL, lambda m: rec1(BOOL, TT, lambda k, r: core(S(k)), m))

# ------------------------------------------------------------ L1（原文第 3 节）
isSucc = definition('isSucc', [N], PROP, lambda n: rec1(PROP, FALSE, lambda _, r: TRUE, n))
isTrue = definition('isTrue', [Bo], PROP, lambda b: brec1(PROP, FALSE, TRUE, b))
succ_ne_zero = theorem('succ_ne_zero', [N, lambda n: eq(S(n), ZERO)], lambda n, h: FALSE,
                       lambda n, h: subst(h, lambda x: isSucc(x), TRIV))
succ_inj = theorem('succ_inj', [N, N, lambda n, m: eq(S(n), S(m))], lambda n, m, h: eq(n, m),
                   lambda n, m, h: cong(lambda x: pred(x), h))
false_ne_true = theorem('false_ne_true', [lambda: eq(FF, TT)], lambda h: FALSE,
                        lambda h: subst(sym(h), lambda x: isTrue(x), TRIV))
def EM(P): return app(OR, P, Not(P))
def _natEM(n, m):
    C = lambda n: Pi(NAT, lambda m: EM(eq(n, m)))
    z = Lam(NAT, lambda m: natcases(lambda m: EM(eq(ZERO, m)),
            inl(rfl(ZERO), Not(eq(ZERO, ZERO))),
            lambda k: inr(eq(ZERO, S(k)), Lam(eq(ZERO, S(k)), lambda h: succ_ne_zero(k, sym(h)))), m))
    def s(n, ih):
        def ss(k):
            return orE(app(ih, k), EM(eq(S(n), S(k))),
                       lambda h: inl(cong(S, h), Not(eq(S(n), S(k)))),
                       lambda nh: inr(eq(S(n), S(k)), Lam(eq(S(n), S(k)), lambda h: app(nh, succ_inj(n, k, h)))))
        return Lam(NAT, lambda m: natcases(lambda m: EM(eq(S(n), m)),
                   inr(eq(S(n), ZERO), Lam(eq(S(n), ZERO), lambda h: succ_ne_zero(n, h))), ss, m))
    return app(natrec(C, z, s, n), m)
natEM = theorem('natEM', [N, N], lambda n, m: EM(eq(n, m)), _natEM)
boolEM = theorem('boolEM', [Bo, Bo], lambda a, b: EM(eq(a, b)), lambda a, b: app(boolcases(
    lambda a: Pi(BOOL, lambda b: EM(eq(a, b))),
    Lam(BOOL, lambda b: boolcases(lambda b: EM(eq(FF, b)), inl(rfl(FF), Not(eq(FF, FF))),
        inr(eq(FF, TT), Lam(eq(FF, TT), lambda h: false_ne_true(h))), b)),
    Lam(BOOL, lambda b: boolcases(lambda b: EM(eq(TT, b)),
        inr(eq(TT, FF), Lam(eq(TT, FF), lambda h: false_ne_true(sym(h)))), inl(rfl(TT), Not(eq(TT, TT))), b)),
    a), b))
stab_of_em = theorem('stab_of_em', [lambda: PROP, lambda P: EM(P), lambda P, h: Not(Not(P))],
                     lambda P, h, nn: P,
                     lambda P, h, nn: orE(h, P, lambda p: p, lambda np: absurd(P, app(nn, np))))

# ------------------------------------------------------------ N2-N12
zero_add = theorem('zero_add', [N], lambda n: eq(add(ZERO, n), n),
                   lambda n: natrec(lambda n: eq(add(ZERO, n), n), rfl(ZERO), lambda k, ih: cong(S, ih), n))
succ_add = theorem('succ_add', [N, N], lambda n, m: eq(add(S(n), m), S(add(n, m))),
                   lambda n, m: natrec(lambda m: eq(add(S(n), m), S(add(n, m))), rfl(S(n)),
                                       lambda k, ih: cong(S, ih), m))
add_comm = theorem('add_comm', [N, N], lambda n, m: eq(add(n, m), add(m, n)),
                   lambda n, m: natrec(lambda m: eq(add(n, m), add(m, n)), sym(zero_add(n)),
                                       lambda k, ih: trans(cong(S, ih), sym(succ_add(k, n))), m))
add_assoc = theorem('add_assoc', [N, N, N], lambda n, m, k: eq(add(add(n, m), k), add(n, add(m, k))),
                    lambda n, m, k: natrec(lambda k: eq(add(add(n, m), k), add(n, add(m, k))),
                                           rfl(add(n, m)), lambda k, ih: cong(S, ih), k))
add_left_cancel = theorem(
    'add_left_cancel', [N, N, N, lambda n, m, k: eq(add(n, m), add(n, k))], lambda n, m, k, h: eq(m, k),
    lambda n, m, k, h: app(natrec(
        lambda n: arrow(eq(add(n, m), add(n, k)), eq(m, k)),
        Lam(eq(add(ZERO, m), add(ZERO, k)), lambda h: trans(sym(zero_add(m)), h, zero_add(k))),
        lambda n, ih: Lam(eq(add(S(n), m), add(S(n), k)), lambda h: app(ih, succ_inj(
            add(n, m), add(n, k), trans(sym(succ_add(n, m)), h, succ_add(n, k))))), n), h))
add_eq_zero = theorem(
    'add_eq_zero', [N, N, lambda n, m: eq(add(n, m), ZERO)], lambda n, m, h: app(AND, eq(n, ZERO), eq(m, ZERO)),
    lambda n, m, h: app(natcases(
        lambda m: arrow(eq(add(n, m), ZERO), app(AND, eq(n, ZERO), eq(m, ZERO))),
        Lam(eq(add(n, ZERO), ZERO), lambda h: andI(h, rfl(ZERO))),
        lambda k: Lam(eq(add(n, S(k)), ZERO), lambda h: absurd(
            app(AND, eq(n, ZERO), eq(S(k), ZERO)), succ_ne_zero(add(n, k), h))), m), h))
zero_mul = theorem('zero_mul', [N], lambda n: eq(mul(ZERO, n), ZERO),
                   lambda n: natrec(lambda n: eq(mul(ZERO, n), ZERO), rfl(ZERO), lambda k, ih: ih, n))
succ_mul = theorem(
    'succ_mul', [N, N], lambda n, m: eq(mul(S(n), m), add(mul(n, m), m)),
    lambda n, m: natrec(
        lambda m: eq(mul(S(n), m), add(mul(n, m), m)), rfl(ZERO),
        lambda k, ih: trans(
            cong(lambda t: S(add(t, n)), ih),
            cong(S, trans(add_assoc(mul(n, k), k, n), cong(lambda t: add(mul(n, k), t), add_comm(k, n)),
                          sym(add_assoc(mul(n, k), n, k))))), m))
mul_comm = theorem('mul_comm', [N, N], lambda n, m: eq(mul(n, m), mul(m, n)),
                   lambda n, m: natrec(lambda m: eq(mul(n, m), mul(m, n)), sym(zero_mul(n)),
                                       lambda k, ih: trans(cong(lambda t: add(t, n), ih), sym(succ_mul(k, n))), m))
mul_add = theorem(
    'mul_add', [N, N, N], lambda n, m, k: eq(mul(n, add(m, k)), add(mul(n, m), mul(n, k))),
    lambda n, m, k: natrec(
        lambda k: eq(mul(n, add(m, k)), add(mul(n, m), mul(n, k))), rfl(mul(n, m)),
        lambda k, ih: trans(cong(lambda t: add(t, n), ih), add_assoc(mul(n, m), mul(n, k), n)), k))
add_mul = theorem(
    'add_mul', [N, N, N], lambda n, m, k: eq(mul(add(n, m), k), add(mul(n, k), mul(m, k))),
    lambda n, m, k: trans(mul_comm(add(n, m), k), mul_add(k, n, m),
                          cong(lambda t: add(t, mul(k, m)), mul_comm(k, n)),
                          cong(lambda t: add(mul(n, k), t), mul_comm(k, m))))

# ------------------------------------------------------------ 序 O1-O7, O10
le = definition('le', [N, N], PROP, lambda a, b: Ex(NAT, lambda d: eq(add(a, d), b)))
def leI(a, b, d, h): return exI(NAT, lambda d: eq(add(a, d), b), d, h)
le_refl = theorem('le_refl', [N], lambda a: le(a, a), lambda a: leI(a, a, ZERO, rfl(a)))
one_add = theorem('one_add', [N], lambda d: eq(add(ONE, d), S(d)),
                  lambda d: trans(succ_add(ZERO, d), cong(S, zero_add(d))))
one_le_succ = theorem('one_le_succ', [N], lambda j: le(ONE, S(j)), lambda j: leI(ONE, S(j), j, one_add(j)))
le_trans = theorem(
    'le_trans', [N, N, N, lambda a, b, c: le(a, b), lambda a, b, c, h: le(b, c)], lambda a, b, c, h1, h2: le(a, c),
    lambda a, b, c, h1, h2: exE(h1, le(a, c), lambda d1, e1: exE(h2, le(a, c), lambda d2, e2: leI(
        a, c, add(d1, d2), trans(sym(add_assoc(a, d1, d2)), cong(lambda t: add(t, d2), e1), e2)))))
le_succ_of_le = theorem('le_succ_of_le', [N, N, lambda a, b: le(a, b)], lambda a, b, h: le(a, S(b)),
                        lambda a, b, h: exE(h, le(a, S(b)), lambda d, e: leI(a, S(b), S(d), cong(S, e))))
le_of_succ_le = theorem(
    'le_of_succ_le', [N, N, lambda a, b: le(S(a), b)], lambda a, b, h: le(a, b),
    lambda a, b, h: exE(h, le(a, b), lambda d, e: leI(a, b, S(d), trans(sym(succ_add(a, d)), e))))
le_succ_cases = theorem(
    'le_succ_cases', [N, N, lambda a, b: le(a, S(b))], lambda a, b, h: app(OR, le(a, b), eq(a, S(b))),
    lambda a, b, h: exE(h, app(OR, le(a, b), eq(a, S(b))), lambda d, e: app(natcases(
        lambda d: arrow(eq(add(a, d), S(b)), app(OR, le(a, b), eq(a, S(b)))),
        Lam(eq(add(a, ZERO), S(b)), lambda e: inr(le(a, b), e)),
        lambda k: Lam(eq(add(a, S(k)), S(b)), lambda e: inl(
            leI(a, b, k, succ_inj(add(a, k), b, e)), eq(a, S(b)))), d), e)))
le_zero = theorem('le_zero', [N, lambda a: le(a, ZERO)], lambda a, h: eq(a, ZERO),
                  lambda a, h: exE(h, eq(a, ZERO), lambda d, e: andl(add_eq_zero(a, d, e))))
not_succ_le_self = theorem(
    'not_succ_le_self', [N, lambda n: le(S(n), n)], lambda n, h: FALSE,
    lambda n, h: exE(h, FALSE, lambda d, e: succ_ne_zero(d, add_left_cancel(
        n, S(d), ZERO, trans(sym(succ_add(n, d)), e)))))
def TRI(a, b): return app(OR, le(S(a), b), app(OR, eq(a, b), le(S(b), a)))
def _trich(a, b):
    z = Lam(NAT, lambda b: natcases(
        lambda b: TRI(ZERO, b),
        inr(le(ONE, ZERO), inl(rfl(ZERO), le(ONE, ZERO))),
        lambda k: inl(leI(ONE, S(k), k, one_add(k)), app(OR, eq(ZERO, S(k)), le(S(S(k)), ZERO))), b))
    def s(a, ih):
        def ss(b):
            C = TRI(S(a), S(b))
            rest = app(OR, eq(S(a), S(b)), le(S(S(b)), S(a)))
            return orE(app(ih, b), C,
                lambda h: exE(h, C, lambda d, e: inl(
                    leI(S(S(a)), S(b), d, trans(succ_add(S(a), d), cong(S, e))), rest)),
                lambda h: orE(h, C,
                    lambda h: inr(le(S(S(a)), S(b)), inl(cong(S, h), le(S(S(b)), S(a)))),
                    lambda h: exE(h, C, lambda d, e: inr(le(S(S(a)), S(b)), inr(eq(S(a), S(b)),
                        leI(S(S(b)), S(a), d, trans(succ_add(S(b), d), cong(S, e))))))))
        return Lam(NAT, lambda b: natcases(
            lambda b: TRI(S(a), b),
            inr(le(S(S(a)), ZERO), inr(eq(S(a), ZERO), leI(ONE, S(a), a, one_add(a)))), ss, b))
    return app(natrec(lambda a: Pi(NAT, lambda b: TRI(a, b)), z, s, a), b)
trich = theorem('trich', [N, N], TRI, _trich)
O10a = theorem(
    'O10a', [N, N, lambda f, l: le(ONE, f)], lambda f, l, h: le(l, mul(f, l)),
    lambda f, l, h: exE(h, le(l, mul(f, l)), lambda d, e: leI(l, mul(f, l), mul(d, l), trans(
        add_comm(l, mul(d, l)), sym(succ_mul(d, l)),
        cong(lambda t: mul(t, l), trans(sym(one_add(d)), e))))))
O10b = theorem(
    'O10b', [N, N, lambda q, j: le(ONE, j)], lambda q, j, h: le(q, mul(q, j)),
    lambda q, j, h: exE(h, le(q, mul(q, j)), lambda d, e: leI(q, mul(q, j), mul(q, d), trans(
        add_comm(q, mul(q, d)), cong(lambda t: mul(q, t), trans(sym(one_add(d)), e))))))

# ------------------------------------------------------------ B1 与 S1-S6（只写用到的方向）
B1_em = theorem('B1_em', [Bo], lambda b: app(OR, eq(b, TT), eq(b, FF)), lambda b: boolcases(
    lambda b: app(OR, eq(b, TT), eq(b, FF)), inr(eq(FF, TT), rfl(FF)), inl(rfl(TT), eq(TT, FF)), b))
cnd_true = theorem('cnd_true', [Bo, N, N, lambda c, x, y: eq(c, TT)], lambda c, x, y, h: eq(cnd(c, x, y), x),
                   lambda c, x, y, h: subst(sym(h), lambda t: eq(cnd(t, x, y), x), rfl(x)))
cnd_false = theorem('cnd_false', [Bo, N, N, lambda c, x, y: eq(c, FF)], lambda c, x, y, h: eq(cnd(c, x, y), y),
                    lambda c, x, y, h: subst(sym(h), lambda t: eq(cnd(t, x, y), y), rfl(y)))
band_intro = theorem('band_intro', [Bo, Bo, lambda x, y: eq(x, TT), lambda x, y, h: eq(y, TT)],
                     lambda x, y, hx, hy: eq(band(x, y), TT),
                     lambda x, y, hx, hy: subst(sym(hx), lambda t: eq(band(t, y), TT), hy))
bor_left = theorem('bor_left', [Bo, Bo, lambda x, y: eq(x, TT)], lambda x, y, h: eq(bor(x, y), TT),
                   lambda x, y, h: subst(sym(h), lambda t: eq(bor(t, y), TT), rfl(TT)))
bor_right = theorem('bor_right', [Bo, Bo, lambda x, y: eq(y, TT)], lambda x, y, h: eq(bor(x, y), TT),
                    lambda x, y, h: boolcases(lambda x: eq(bor(x, y), TT), h, rfl(TT), x))
leb_sound = theorem(
    'leb_sound', [N, N, lambda a, b: eq(leb(a, b), TT)], lambda a, b, h: le(a, b),
    lambda a, b, h: app(natrec(
        lambda a: Pi(NAT, lambda b: arrow(eq(leb(a, b), TT), le(a, b))),
        Lam(NAT, lambda b: Lam(eq(leb(ZERO, b), TT), lambda h: leI(ZERO, b, b, zero_add(b)))),
        lambda a, ih: Lam(NAT, lambda b: natcases(
            lambda b: arrow(eq(leb(S(a), b), TT), le(S(a), b)),
            Lam(eq(leb(S(a), ZERO), TT), lambda h: absurd(le(S(a), ZERO), false_ne_true(h))),
            lambda k: Lam(eq(leb(S(a), S(k)), TT), lambda h: exE(app(ih, k, h), le(S(a), S(k)),
                lambda d, e: leI(S(a), S(k), d, trans(succ_add(a, d), cong(S, e))))), b)), a), b, h))
leb_complete = theorem(
    'leb_complete', [N, N, lambda a, b: le(a, b)], lambda a, b, h: eq(leb(a, b), TT),
    lambda a, b, h: app(natrec(
        lambda a: Pi(NAT, lambda b: arrow(le(a, b), eq(leb(a, b), TT))),
        Lam(NAT, lambda b: Lam(le(ZERO, b), lambda h: rfl(TT))),
        lambda a, ih: Lam(NAT, lambda b: natcases(
            lambda b: arrow(le(S(a), b), eq(leb(S(a), b), TT)),
            Lam(le(S(a), ZERO), lambda h: exE(h, eq(leb(S(a), ZERO), TT), lambda d, e: absurd(
                eq(leb(S(a), ZERO), TT), succ_ne_zero(add(a, d), trans(sym(succ_add(a, d)), e))))),
            lambda k: Lam(le(S(a), S(k)), lambda h: exE(h, eq(leb(S(a), S(k)), TT), lambda d, e: app(
                ih, k, leI(a, k, d, succ_inj(add(a, d), k, trans(sym(succ_add(a, d)), e)))))), b)), a), b, h))
eqb_sound = theorem(
    'eqb_sound', [N, N, lambda a, b: eq(eqb(a, b), TT)], lambda a, b, h: eq(a, b),
    lambda a, b, h: app(natrec(
        lambda a: Pi(NAT, lambda b: arrow(eq(eqb(a, b), TT), eq(a, b))),
        Lam(NAT, lambda b: natcases(
            lambda b: arrow(eq(eqb(ZERO, b), TT), eq(ZERO, b)),
            Lam(eq(eqb(ZERO, ZERO), TT), lambda h: rfl(ZERO)),
            lambda k: Lam(eq(eqb(ZERO, S(k)), TT), lambda h: absurd(eq(ZERO, S(k)), false_ne_true(h))), b)),
        lambda a, ih: Lam(NAT, lambda b: natcases(
            lambda b: arrow(eq(eqb(S(a), b), TT), eq(S(a), b)),
            Lam(eq(eqb(S(a), ZERO), TT), lambda h: absurd(eq(S(a), ZERO), false_ne_true(h))),
            lambda k: Lam(eq(eqb(S(a), S(k)), TT), lambda h: cong(S, app(ih, k, h))), b)), a), b, h))
eqb_refl = theorem('eqb_refl', [N], lambda a: eq(eqb(a, a), TT),
                   lambda a: natrec(lambda a: eq(eqb(a, a), TT), rfl(TT), lambda k, ih: ih, a))
eqb_complete = theorem('eqb_complete', [N, N, lambda a, b: eq(a, b)], lambda a, b, h: eq(eqb(a, b), TT),
                       lambda a, b, h: subst(h, lambda t: eq(eqb(a, t), TT), eqb_refl(a)))
any_intro = theorem(
    'any_intro', [lambda: NB, N, lambda P, l: eq(app(P, l), TT), N, lambda P, l, hl, n: le(l, n)],
    lambda P, l, hl, n, h: eq(anyUpTo(P, n), TT),
    lambda P, l, hl, n, h: app(natrec(
        lambda n: arrow(le(l, n), eq(anyUpTo(P, n), TT)),
        Lam(le(l, ZERO), lambda h: subst(le_zero(l, h), lambda t: eq(app(P, t), TT), hl)),
        lambda n, ih: Lam(le(l, S(n)), lambda h: orE(
            le_succ_cases(l, n, h), eq(anyUpTo(P, S(n)), TT),
            lambda h1: bor_left(anyUpTo(P, n), app(P, S(n)), app(ih, h1)),
            lambda e: bor_right(anyUpTo(P, n), app(P, S(n)), subst(e, lambda t: eq(app(P, t), TT), hl)))),
        n), h))
all_intro = theorem(
    'all_intro', [lambda: NB, N, lambda P, n: Pi(NAT, lambda j: arrow(le(j, n), eq(app(P, j), TT)))],
    lambda P, n, h: eq(allUpTo(P, n), TT),
    lambda P, n, h: app(natrec(
        lambda n: arrow(Pi(NAT, lambda j: arrow(le(j, n), eq(app(P, j), TT))), eq(allUpTo(P, n), TT)),
        Lam(Pi(NAT, lambda j: arrow(le(j, ZERO), eq(app(P, j), TT))), lambda h: app(h, ZERO, le_refl(ZERO))),
        lambda n, ih: Lam(Pi(NAT, lambda j: arrow(le(j, S(n)), eq(app(P, j), TT))), lambda h: band_intro(
            allUpTo(P, n), app(P, S(n)),
            app(ih, Lam(NAT, lambda j: Lam(le(j, n), lambda hj: app(h, j, le_succ_of_le(j, n, hj))))),
            app(h, S(n), le_refl(S(n))))), n), h))
dvdb_intro = theorem(
    'dvdb_intro', [N, N, N, lambda j, l, q: le(ONE, j), lambda j, l, q, h: eq(mul(q, j), l)],
    lambda j, l, q, hj, h: eq(dvdb(j, l), TT),
    lambda j, l, q, hj, h: any_intro(Lam(NAT, lambda q: eqb(mul(q, j), l)), q, eqb_complete(mul(q, j), l, h), l,
                                     subst(h, lambda t: le(q, t), O10b(q, j, hj))))
one_le_fact = theorem(
    'one_le_fact', [N], lambda n: le(ONE, fact(n)),
    lambda n: natrec(lambda n: le(ONE, fact(n)), le_refl(ONE), lambda n, ih: le_trans(
        ONE, fact(n), fact(S(n)), ih,
        leI(fact(n), fact(S(n)), mul(fact(n), n), add_comm(fact(n), mul(fact(n), n)))), n))

# ------------------------------------------------------------ 8.2 带余除法
md = definition('md', [N, N], NAT, lambda m, c: rec1(
    NAT, ZERO, lambda _, r: cnd(eqb(S(r), m), ZERO, S(r)), c))
def _md_lt(m, hm, c):
    def s(c, ih):
        r = md(m, c); b = eqb(S(r), m); goal = le(S(md(m, S(c))), m)
        def case_true(hb):
            return subst(sym(cnd_true(b, ZERO, S(r), hb)), lambda t: le(S(t), m), hm)
        def case_false(hb):
            G = le(S(S(r)), m)
            inner = exE(ih, G, lambda e, he: app(natcases(
                lambda e: arrow(eq(add(S(r), e), m), G),
                Lam(eq(add(S(r), ZERO), m), lambda he: absurd(G, false_ne_true(
                    trans(sym(hb), eqb_complete(S(r), m, he))))),
                lambda e1: Lam(eq(add(S(r), S(e1)), m), lambda he: leI(
                    S(S(r)), m, e1, trans(succ_add(S(r), e1), he))), e), he))
            return subst(sym(cnd_false(b, ZERO, S(r), hb)), lambda t: le(S(t), m), inner)
        return orE(B1_em(b), goal, case_true, case_false)
    return natrec(lambda c: le(S(md(m, c)), m), hm, s, c)
md_lt = theorem('md_lt', [N, lambda m: le(ONE, m), N], lambda m, hm, c: le(S(md(m, c)), m), _md_lt)
def DM(m, c): return Ex(NAT, lambda q: eq(add(mul(q, m), md(m, c)), c))
def _md_dm(m, c):
    def s(c, ih):
        r = md(m, c); b = eqb(S(r), m); goal = DM(m, S(c))
        P = lambda q: eq(add(mul(q, m), md(m, S(c))), S(c))
        return exE(ih, goal, lambda q, hq: orE(
            B1_em(b), goal,
            lambda hb: exI(NAT, P, S(q), trans(
                cong(lambda t: add(mul(S(q), m), t), cnd_true(b, ZERO, S(r), hb)),
                succ_mul(q, m),
                cong(lambda t: add(mul(q, m), t), sym(eqb_sound(S(r), m, hb))),
                cong(S, hq))),
            lambda hb: exI(NAT, P, q, trans(
                cong(lambda t: add(mul(q, m), t), cnd_false(b, ZERO, S(r), hb)), cong(S, hq)))))
    return natrec(lambda c: DM(m, c), exI(NAT, lambda q: eq(add(mul(q, m), md(m, ZERO)), ZERO), ZERO, zero_mul(m)), s, c)
md_dm = theorem('md_dm', [N, N], DM, _md_dm)
def _rem_lt_absurd(q, q1, m, w, w1, c, hq, hq1, hw, h):
    def f(e, he):   # he : succ q + e = q1
        h1 = trans(cong(lambda t: mul(t, m), sym(he)), add_mul(S(q), e, m),
                   cong(lambda t: add(t, mul(e, m)), succ_mul(q, m)), add_assoc(mul(q, m), m, mul(e, m)))
        h2 = trans(hq, sym(hq1), cong(lambda t: add(t, w1), h1),
                   add_assoc(mul(q, m), add(m, mul(e, m)), w1))
        h3 = add_left_cancel(mul(q, m), w, add(add(m, mul(e, m)), w1), h2)
        h4 = leI(m, w, add(mul(e, m), w1), trans(sym(add_assoc(m, mul(e, m), w1)), sym(h3)))
        return not_succ_le_self(w, le_trans(S(w), m, w, hw, h4))
    return exE(h, FALSE, f)
rem_lt_absurd = theorem(
    'rem_lt_absurd', [N, N, N, N, N, N,
        lambda q, q1, m, w, w1, c: eq(add(mul(q, m), w), c),
        lambda q, q1, m, w, w1, c, a: eq(add(mul(q1, m), w1), c),
        lambda q, q1, m, w, w1, c, a, b: le(S(w), m),
        lambda q, q1, m, w, w1, c, a, b, d: le(S(q), q1)], lambda *a: FALSE, _rem_lt_absurd)
rem_unique = theorem(
    'rem_unique', [N, N, N, N, N, N,
        lambda q, q1, m, w, w1, c: eq(add(mul(q, m), w), c),
        lambda q, q1, m, w, w1, c, a: eq(add(mul(q1, m), w1), c),
        lambda q, q1, m, w, w1, c, a, b: le(S(w), m),
        lambda q, q1, m, w, w1, c, a, b, d: le(S(w1), m)],
    lambda q, q1, m, w, w1, c, *r: eq(w, w1),
    lambda q, q1, m, w, w1, c, hq, hq1, hw, hw1: orE(
        trich(q, q1), eq(w, w1),
        lambda h: absurd(eq(w, w1), rem_lt_absurd(q, q1, m, w, w1, c, hq, hq1, hw, h)),
        lambda h: orE(h, eq(w, w1),
            lambda h: add_left_cancel(mul(q, m), w, w1, trans(
                hq, sym(hq1), cong(lambda t: add(mul(t, m), w1), sym(h)))),
            lambda h: absurd(eq(w, w1), rem_lt_absurd(q1, q, m, w1, w, c, hq1, hq, hw1, h)))))

# ------------------------------------------------------------ 8.3 翻译后的谓词
Leq = definition('LeD', [N, N], PROP, lambda x, y: Not(Pi(NAT, lambda d: Not(eq(add(x, d), y)))))
Dvd = definition('DvdD', [N, N], PROP, lambda z, x: Not(Pi(NAT, lambda q: Not(eq(mul(q, z), x)))))
mu = definition('mu', [N, N], NAT, lambda d, i: S(mul(S(i), d)))
Bt = definition('BtD', [N, N, N, N], PROP, lambda c, d, i, w: app(
    AND, Leq(S(w), mu(d, i)), Not(Pi(NAT, lambda q: Not(eq(add(mul(q, mu(d, i)), w), c))))))
N3P = arrow(NAT, NAT, NAT, PROP)
def STEPS(St, c, d, k):
    return Pi(NAT, lambda u: arrow(Leq(S(u), k), Pi(NAT, lambda w: Pi(NAT, lambda w1: arrow(
        Bt(c, d, u, w), Bt(c, d, S(u), w1), app(St, u, w, w1))))))
def CODE(g0, St, k, y, c, d):
    return app(AND, Bt(c, d, ZERO, g0), app(AND, Bt(c, d, k, y), STEPS(St, c, d, k)))
GrAr = definition('GrArD', [N, lambda g: N3P, N, N], PROP, lambda g0, St, k, y: Not(Pi(NAT, lambda c: Not(
    Not(Pi(NAT, lambda d: Not(CODE(g0, St, k, y, c, d))))))))
le_fwd = theorem('leD_fwd', [N, N, lambda x, y: Leq(x, y)], lambda x, y, h: eq(leb(x, y), TT),
                 lambda x, y, h: stab_of_em(eq(leb(x, y), TT), boolEM(leb(x, y), TT), Lam(
                     Not(eq(leb(x, y), TT)), lambda nb: app(h, Lam(NAT, lambda d: Lam(
                         eq(add(x, d), y), lambda hd: app(nb, leb_complete(x, y, leI(x, y, d, hd)))))))))
le_bwd = theorem('leD_bwd', [N, N, lambda x, y: eq(leb(x, y), TT)], lambda x, y, h: Leq(x, y),
                 lambda x, y, h: Lam(Pi(NAT, lambda d: Not(eq(add(x, d), y))), lambda f: exE(
                     leb_sound(x, y, h), FALSE, lambda d, hd: app(f, d, hd))))
dvd_fwd = theorem('dvdD_fwd', [N, N, lambda j, l: le(ONE, j), lambda j, l, hj: Dvd(j, l)],
                  lambda j, l, hj, h: eq(dvdb(j, l), TT),
                  lambda j, l, hj, h: stab_of_em(eq(dvdb(j, l), TT), boolEM(dvdb(j, l), TT), Lam(
                      Not(eq(dvdb(j, l), TT)), lambda nb: app(h, Lam(NAT, lambda q: Lam(
                          eq(mul(q, j), l), lambda hq: app(nb, dvdb_intro(j, l, q, hj, hq))))))))

# ------------------------------------------------------------ 8.4 β 函数的值
bt = definition('bt', [N, N, N], NAT, lambda c, d, i: md(mu(d, i), c))
one_le_mu = theorem('one_le_mu', [N, N], lambda d, i: le(ONE, mu(d, i)), lambda d, i: one_le_succ(mul(S(i), d)))
def _bt_fwd(c, d, i, w, h):
    G = eq(w, bt(c, d, i)); m = mu(d, i)
    def body(nb):
        return app(andl(h), Lam(NAT, lambda e: Lam(eq(add(S(w), e), m), lambda he: app(
            andr(h), Lam(NAT, lambda q: Lam(eq(add(mul(q, m), w), c), lambda hq: exE(
                md_dm(m, c), FALSE, lambda q0, hq0: app(nb, rem_unique(
                    q, q0, m, w, md(m, c), c, hq, hq0, leI(S(w), m, e, he),
                    md_lt(m, one_le_mu(d, i), c))))))))))
    return stab_of_em(G, natEM(w, bt(c, d, i)), Lam(Not(G), body))
bt_fwd = theorem('bt_fwd', [N, N, N, N, lambda c, d, i, w: Bt(c, d, i, w)],
                 lambda c, d, i, w, h: eq(w, bt(c, d, i)), _bt_fwd)
def _bt_bwd(c, d, i):
    m = mu(d, i); w = bt(c, d, i)
    A = Lam(Pi(NAT, lambda e: Not(eq(add(S(w), e), m))), lambda n: exE(
        md_lt(m, one_le_mu(d, i), c), FALSE, lambda e, he: app(n, e, he)))
    B = Lam(Pi(NAT, lambda q: Not(eq(add(mul(q, m), w), c))), lambda n: exE(
        md_dm(m, c), FALSE, lambda q, hq: app(n, q, hq)))
    return app(ANDI, Leq(S(w), m), Not(Pi(NAT, lambda q: Not(eq(add(mul(q, m), w), c)))), A, B)
bt_bwd = theorem('bt_bwd', [N, N, N], lambda c, d, i: Bt(c, d, i, bt(c, d, i)), _bt_bwd)

# ------------------------------------------------------------ 8.5 沿码归纳与模板
NN = arrow(NAT, NAT)
def HST(G, St):
    return Pi(NAT, lambda u: Pi(NAT, lambda w1: arrow(app(St, u, app(G, u), w1), eq(w1, app(G, S(u))))))
def _code_key(G, St, hst, c, d, k, h0, hs, u, hu):
    def s(u, ih):
        def f(hu):
            ihu = app(ih, le_of_succ_le(u, k, hu))
            st = app(hs, u, le_bwd(S(u), k, leb_complete(S(u), k, hu)), bt(c, d, u), bt(c, d, S(u)),
                     bt_bwd(c, d, u), bt_bwd(c, d, S(u)))
            return app(hst, u, bt(c, d, S(u)), subst(ihu, lambda t: app(St, u, t, bt(c, d, S(u))), st))
        return Lam(le(S(u), k), f)
    return app(natrec(lambda u: arrow(le(u, k), eq(bt(c, d, u), app(G, u))),
                      Lam(le(ZERO, k), lambda _: sym(bt_fwd(c, d, ZERO, app(G, ZERO), h0))), s, u), hu)
code_key = theorem(
    'code_key', [lambda: NN, lambda G: N3P, HST, N, N, N,
                 lambda G, St, hst, c, d, k: Bt(c, d, ZERO, app(G, ZERO)),
                 lambda G, St, hst, c, d, k, h0: STEPS(St, c, d, k), N,
                 lambda G, St, hst, c, d, k, h0, hs, u: le(u, k)],
    lambda G, St, hst, c, d, k, h0, hs, u, hu: eq(bt(c, d, u), app(G, u)), _code_key)
def _ar_template(G, St, hst, k, y, h):
    goal = eq(y, app(G, k))
    def body(nb):
        def fc(c):
            X = Pi(NAT, lambda d: Not(CODE(app(G, ZERO), St, k, y, c, d)))
            def fnd(nd):
                def fd(d):
                    def fp(p):
                        hk = andl(andr(p)); hs = andr(andr(p))
                        return app(nb, trans(bt_fwd(c, d, k, y, hk),
                                             code_key(G, St, hst, c, d, k, andl(p), hs, k, le_refl(k))))
                    return Lam(CODE(app(G, ZERO), St, k, y, c, d), fp)
                return app(nd, Lam(NAT, fd))
            return Lam(Not(X), fnd)
        return app(h, Lam(NAT, fc))
    return stab_of_em(goal, natEM(y, app(G, k)), Lam(Not(goal), body))
ar_template = theorem(
    'ar_template', [lambda: NN, lambda G: N3P, HST, N, N, lambda G, St, hst, k, y: GrAr(app(G, ZERO), St, k, y)],
    lambda G, St, hst, k, y, h: eq(y, app(G, k)), _ar_template)

# ------------------------------------------------------------ 8.6 五个实例
def lam3(f): return Lam(NAT, lambda u: Lam(NAT, lambda w: Lam(NAT, lambda w1: f(u, w, w1))))
def eta(f): return Lam(NAT, lambda k: f(k))
StPw = definition('StPw', [N], N3P, lambda a: lam3(lambda u, w, w1: eq(w1, mul(w, a))))
StFact = define('StFact', N3P, lam3(lambda u, w, w1: eq(w1, mul(w, S(u)))))
StA = definition('StA', [N], N3P, lambda e: lam3(lambda u, w, w1: Not(Pi(NAT, lambda z: Not(app(
    AND, GrAr(ONE, StPw(e), S(u), z), eq(w1, add(mul(S(u), w), z))))))))
def COND(C, w, w1): return app(AND, arrow(C, eq(w1, S(w))), arrow(Not(C), eq(w1, w)))
StIsq = define('StIsq', N3P, lam3(lambda u, w, w1: COND(Leq(mul(S(w), S(w)), S(u)), w, w1)))
StBl = define('StBl', N3P, lam3(lambda u, w, w1: Not(Pi(NAT, lambda z: Not(app(
    AND, GrAr(ONE, StPw(TWO), w, z), COND(Leq(z, S(u)), w, w1)))))))

pw_ar = theorem(
    'pw_ar', [N, N, N, lambda a, k, y: GrAr(ONE, StPw(a), k, y)], lambda a, k, y, h: eq(y, pw(a, k)),
    lambda a, k, y, h: ar_template(eta(lambda k: pw(a, k)), StPw(a), Lam(NAT, lambda u: Lam(NAT, lambda w1: Lam(
        app(StPw(a), u, pw(a, u), w1), lambda e: e))), k, y, h))
fact_ar = theorem(
    'fact_ar', [N, N, lambda k, y: GrAr(ONE, StFact, k, y)], lambda k, y, h: eq(y, fact(k)),
    lambda k, y, h: ar_template(eta(fact), StFact, Lam(NAT, lambda u: Lam(NAT, lambda w1: Lam(
        app(StFact, u, fact(u), w1), lambda e: e))), k, y, h))
def _rhsA_hst(e):
    def f(u, w1, hs):
        G = eq(w1, rhsA(e, S(u)))
        return stab_of_em(G, natEM(w1, rhsA(e, S(u))), Lam(Not(G), lambda nb: app(hs, Lam(NAT, lambda z: Lam(
            app(AND, GrAr(ONE, StPw(e), S(u), z), eq(w1, add(mul(S(u), rhsA(e, u)), z))),
            lambda p: app(nb, trans(andr(p), cong(lambda t: add(mul(S(u), rhsA(e, u)), t),
                                                  pw_ar(e, S(u), z, andl(p))))))))))
    return Lam(NAT, lambda u: Lam(NAT, lambda w1: Lam(app(StA(e), u, rhsA(e, u), w1), lambda hs: f(u, w1, hs))))
rhsA_ar = theorem(
    'rhsA_ar', [N, N, N, lambda e, k, y: GrAr(ONE, StA(e), k, y)], lambda e, k, y, h: eq(y, rhsA(e, k)),
    lambda e, k, y, h: ar_template(eta(lambda k: rhsA(e, k)), StA(e), _rhsA_hst(e), k, y, h))
def cond_case(c, x, y, w1, goal, C, hC_bwd, hC_fwd, hc):
    """c 是布尔值；C <-> c = true；hc : (C -> w1 = x) and (not C -> w1 = y)；goal : w1 = cnd c x y"""
    return orE(B1_em(c), goal,
               lambda hb: trans(app(andl(hc), hC_bwd(hb)), sym(cnd_true(c, x, y, hb))),
               lambda hb: trans(app(andr(hc), Lam(C, lambda hl: false_ne_true(trans(sym(hb), hC_fwd(hl))))),
                                sym(cnd_false(c, x, y, hb))))
def _isq_hst():
    def f(u, w1, hs):
        r = isq(u); a = mul(S(r), S(r)); c = leb(a, S(u))
        return cond_case(c, S(r), r, w1, eq(w1, isq(S(u))), Leq(a, S(u)),
                         lambda hb: le_bwd(a, S(u), hb), lambda hl: le_fwd(a, S(u), hl), hs)
    return Lam(NAT, lambda u: Lam(NAT, lambda w1: Lam(app(StIsq, u, isq(u), w1), lambda hs: f(u, w1, hs))))
isq_ar = theorem('isq_ar', [N, N, lambda k, y: GrAr(ZERO, StIsq, k, y)], lambda k, y, h: eq(y, isq(k)),
                 lambda k, y, h: ar_template(eta(isq), StIsq, _isq_hst(), k, y, h))
def _bl_hst():
    def f(u, w1, hs):
        r = bl(u); P = pw(TWO, r); c = leb(P, S(u)); G = eq(w1, bl(S(u)))
        def body(z, p):
            hz = pw_ar(TWO, r, z, andl(p))         # z = pw 2 (bl u)
            return cond_case(c, S(r), r, w1, G, Leq(z, S(u)),
                             lambda hb: le_bwd(z, S(u), subst(sym(hz), lambda t: eq(leb(t, S(u)), TT), hb)),
                             lambda hl: subst(hz, lambda t: eq(leb(t, S(u)), TT), le_fwd(z, S(u), hl)), andr(p))
        return stab_of_em(G, natEM(w1, bl(S(u))), Lam(Not(G), lambda nb: app(hs, Lam(NAT, lambda z: Lam(
            app(AND, GrAr(ONE, StPw(TWO), r, z), COND(Leq(z, S(u)), r, w1)), lambda p: app(nb, body(z, p)))))))
    return Lam(NAT, lambda u: Lam(NAT, lambda w1: Lam(app(StBl, u, bl(u), w1), lambda hs: f(u, w1, hs))))
bl_ar = theorem('bl_ar', [N, N, lambda k, y: GrAr(ZERO, StBl, k, y)], lambda k, y, h: eq(y, bl(k)),
                lambda k, y, h: ar_template(eta(bl), StBl, _bl_hst(), k, y, h))

# ------------------------------------------------------------ 8.7 公倍数、R 与末步
CMD = definition('CMD', [N, N], PROP, lambda m, l: Pi(NAT, lambda j: arrow(Leq(ONE, j), Leq(j, m), Dvd(j, l))))
def _cm_fwd(m, l, h):
    P = Lam(NAT, lambda j: bor(isZero(j), dvdb(j, l)))
    f = Lam(NAT, lambda j: natcases(
        lambda j: arrow(le(j, m), eq(app(P, j), TT)),
        Lam(le(ZERO, m), lambda _: rfl(TT)),
        lambda j: Lam(le(S(j), m), lambda hj: dvd_fwd(S(j), l, one_le_succ(j), app(
            h, S(j), le_bwd(ONE, S(j), rfl(TT)), le_bwd(S(j), m, leb_complete(S(j), m, hj))))), j))
    return all_intro(P, m, f)
cm_fwd = theorem('cm_fwd', [N, N, lambda m, l: CMD(m, l)], lambda m, l, h: eq(cmb(m, l), TT), _cm_fwd)
ehat = definition('ehat', [N, N, N], NAT, lambda m, i, b: add(m, mul(i, mul(b, b))))
def psi_parts(m, i, b, f, r, l):
    e = ehat(m, i, b); ee = add(e, e)
    return [GrAr(ZERO, StIsq, m, i), GrAr(ZERO, StBl, m, b), GrAr(ONE, StFact, ee, f),
            GrAr(ONE, StA(e), ee, r), Leq(ONE, l), CMD(m, l), Leq(mul(f, l), r)]
def conj(ps):
    r = ps[-1]
    for p in reversed(ps[:-1]):
        r = app(AND, p, r)
    return r
Psi = definition('PsiD', [N] * 6, PROP, lambda *a: conj(psi_parts(*a)))
def _psi_core(m, i, b, f, r, l, p):
    parts = []
    q = p
    for _ in range(6):
        parts.append(andl(q)); q = andr(q)
    parts.append(q)
    goal = eq(core(m), TT)
    hi = isq_ar(m, i, parts[0]); hb = bl_ar(m, b, parts[1])
    e0 = ehat(m, i, b); e = ehat(m, isq(m), bl(m)); ee = add(e, e)
    he = trans(cong(lambda t: ehat(m, t, b), hi), cong(lambda t: ehat(m, isq(m), t), hb))   # e0 = e
    hf = fact_ar(ee, f, subst(he, lambda t: GrAr(ONE, StFact, add(t, t), f), parts[2]))       # f = fact ee
    hr = rhsA_ar(e, ee, r, subst(he, lambda t: GrAr(ONE, StA(t), add(t, t), r), parts[3]))    # r = rhsA e ee
    h1 = le_fwd(ONE, l, parts[4])
    h2 = cm_fwd(m, l, parts[5])
    h3a = le_fwd(mul(f, l), r, parts[6])
    F, R = fact(ee), rhsA(e, ee)
    h3b = subst(hf, lambda t: eq(leb(mul(t, l), r), TT), h3a)
    h3 = subst(hr, lambda t: eq(leb(mul(F, l), t), TT), h3b)
    hl = le_trans(l, mul(F, l), R, O10a(F, l, one_le_fact(ee)), leb_sound(mul(F, l), R, h3))
    P = Lam(NAT, lambda l: band(leb(ONE, l), band(cmb(m, l), leb(mul(F, l), R))))
    return any_intro(P, l, band_intro(leb(ONE, l), band(cmb(m, l), leb(mul(F, l), R)), h1,
                                      band_intro(cmb(m, l), leb(mul(F, l), R), h2, h3)), R, hl)
psi_core = theorem('psi_core', [N] * 6 + [lambda *a: Psi(*a)], lambda m, *r: eq(core(m), TT), _psi_core)
def nested(m, vs, n):
    """¬∀x1,¬¬∀x2,...,¬Psi 的内层 ∀"""
    if n == 1:
        return Pi(NAT, lambda x: Not(Psi(m, *vs, x)))
    return Pi(NAT, lambda x: Not(Not(nested(m, vs + [x], n - 1))))
RAr = definition('RArD', [N], PROP, lambda m: Not(nested(m, [], 5)))
PhiAr = define('PhiArD', PROP, Pi(NAT, lambda m: arrow(Leq(ONE, m), RAr(m))))
def _RAr_fwd(m, h):
    goal = eq(core(m), TT)
    def build(nb, vs, n):
        if n == 1:
            return Lam(NAT, lambda x: Lam(Psi(m, *vs, x), lambda p: app(nb, psi_core(m, *vs, x, p))))
        return Lam(NAT, lambda x: Lam(Not(nested(m, vs + [x], n - 1)),
                                      lambda hh: app(hh, build(nb, vs + [x], n - 1))))
    return stab_of_em(goal, boolEM(core(m), TT), Lam(Not(goal), lambda nb: app(h, build(nb, [], 5))))
RAr_fwd = theorem('RAr_fwd', [N, lambda m: RAr(m)], lambda m, h: eq(core(m), TT), _RAr_fwd)
final_ar = theorem(
    'final_ar', [lambda: PhiAr, N], lambda h, m: eq(Rpsi(m), TT),
    lambda h, m: natcases(lambda m: eq(Rpsi(m), TT), rfl(TT),
                          lambda k: RAr_fwd(S(k), app(h, S(k), le_bwd(ONE, S(k), rfl(TT)))), m))

if __name__ == '__main__':
    print('base constants :', len(BASE), BASE)
    print('declarations   :', len(DECLS), 'accepted')
    print('final_ar       :', show(ENV['final_ar'][0]))
    # 反例试验：错误的声明必须被拒绝
    bad = 0
    tests = [
        ('succ_ne_zero wrong', lambda: theorem('bad1', [N], lambda n: eq(S(n), ZERO), lambda n: rfl(ZERO))),
        ('1+d = succ d by rfl', lambda: theorem('bad2', [N], lambda d: eq(add(ONE, d), S(d)), lambda d: rfl(S(d)))),
        ('final without hypothesis', lambda: theorem('bad3', [N], lambda m: eq(Rpsi(m), TT), lambda m: natcases(
            lambda m: eq(Rpsi(m), TT), rfl(TT), lambda k: rfl(TT), m))),
        ('remainder unique, bound dropped', lambda: theorem('bad4', [N, N], lambda a, b: eq(a, b), lambda a, b: rfl(a))),
        ('free variable', lambda: define('bad5', NAT, fvar(NAT))),
    ]
    for name, f in tests:
        try:
            f(); print('NOT REJECTED:', name)
        except KernelError as e:
            bad += 1; print('rejected       :', name)
    print('negative tests :', bad, 'of', len(tests), 'rejected')
