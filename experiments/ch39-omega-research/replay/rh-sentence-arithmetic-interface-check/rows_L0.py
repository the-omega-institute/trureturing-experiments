#!/usr/bin/env python3
"""第 6.3 节表格：希尔伯特演算每条公理、每条规则的译式，对任意（稳定的）命题一次性写成闭项并检查。
第 7 节：模型 D 上的译式与 Nat 上的译式互相搬运的组合子，对任意满足四条性质的 (D, SD, lv, natD, toNat, eqv) 检查。"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sound_L0 import *
from minikernel import TYPE, andI, andl, andr, eq, rfl, subst, sym, S

n0 = len(K.DECLS)
Pr = lambda *a: PROP
def OrD(A, B): return Not(app(AND, Not(A), Not(B)))
def ExD(F): return Not(Pi(NAT, lambda x: Not(app(F, x))))
def lam(T, f): return Lam(T, f)
# ---- 命题公理
theorem('A1', [Pr, Pr], lambda A, B: arrow(A, B, A), lambda A, B: lam(A, lambda a: lam(B, lambda b: a)))
theorem('A2', [Pr, Pr, Pr], lambda A, B, C: arrow(arrow(A, B, C), arrow(A, B), A, C),
        lambda A, B, C: lam(arrow(A, B, C), lambda f: lam(arrow(A, B), lambda g: lam(A, lambda a: app(f, a, app(g, a))))))
theorem('A3', [Pr, Pr], lambda A, B: arrow(app(AND, A, B), A), lambda A, B: lam(app(AND, A, B), lambda h: andl(h)))
theorem('A4', [Pr, Pr], lambda A, B: arrow(app(AND, A, B), B), lambda A, B: lam(app(AND, A, B), lambda h: andr(h)))
theorem('A5', [Pr, Pr], lambda A, B: arrow(A, B, app(AND, A, B)), lambda A, B: lam(A, lambda a: lam(B, lambda b: app(ANDI, A, B, a, b))))
theorem('A6', [Pr, Pr], lambda A, B: arrow(A, OrD(A, B)), lambda A, B: lam(A, lambda a: lam(app(AND, Not(A), Not(B)), lambda n: app(andl(n), a))))
theorem('A7', [Pr, Pr], lambda A, B: arrow(B, OrD(A, B)), lambda A, B: lam(B, lambda b: lam(app(AND, Not(A), Not(B)), lambda n: app(andr(n), b))))
theorem('A8', [Pr, Pr, Pr, lambda A, B, C: ST(C)], lambda A, B, C, s: arrow(arrow(A, C), arrow(B, C), OrD(A, B), C),
        lambda A, B, C, s: lam(arrow(A, C), lambda f: lam(arrow(B, C), lambda g: lam(OrD(A, B), lambda d: app(s, lam(Not(C), lambda nc: app(
            d, app(ANDI, Not(A), Not(B), lam(A, lambda a: app(nc, app(f, a))), lam(B, lambda b: app(nc, app(g, b)))))))))))
theorem('A9', [Pr], lambda A: arrow(FALSE, A), lambda A: lam(FALSE, lambda h: K.absurd(A, h)))
theorem('A10', [Pr, lambda A: ST(A)], lambda A, s: arrow(Not(Not(A)), A), lambda A, s: lam(Not(Not(A)), lambda h: app(s, h)))
# ---- 量词与等词。F : Nat → Prop 是 fun x => A†（其余变元固定）；t 是任意 Nat 项
NPr = lambda *a: NP
N_ = lambda *a: NAT
theorem('Q1', [NPr, N_], lambda F, t: arrow(Pi(NAT, lambda x: app(F, x)), app(F, t)), lambda F, t: lam(Pi(NAT, lambda x: app(F, x)), lambda f: app(f, t)))
theorem('Q2', [NPr, N_], lambda F, t: arrow(app(F, t), ExD(F)), lambda F, t: lam(app(F, t), lambda a: lam(Pi(NAT, lambda x: Not(app(F, x))), lambda f: app(f, t, a))))
theorem('E1', [N_], lambda x: eq(x, x), lambda x: rfl(x))
theorem('E2', [NPr, N_, N_], lambda F, s, t: arrow(eq(s, t), app(F, s), app(F, t)),
        lambda F, s, t: lam(eq(s, t), lambda e: lam(app(F, s), lambda a: subst(e, lambda x: app(F, x), a))))
# ---- 规则
theorem('MP', [Pr, Pr, lambda A, B: A, lambda A, B, a: arrow(A, B)], lambda A, B, a, f: B, lambda A, B, a, f: app(f, a))
theorem('Gall', [Pr, NPr, lambda B, F: Pi(NAT, lambda x: arrow(B, app(F, x)))], lambda B, F, p: arrow(B, Pi(NAT, lambda x: app(F, x))),
        lambda B, F, p: lam(B, lambda b: lam(NAT, lambda x: app(p, x, b))))
theorem('Gex', [NPr, Pr, lambda F, B: ST(B), lambda F, B, s: Pi(NAT, lambda x: arrow(app(F, x), B))], lambda F, B, s, p: arrow(ExD(F), B),
        lambda F, B, s, p: lam(ExD(F), lambda h: app(s, lam(Not(B), lambda nb: app(h, lam(NAT, lambda x: lam(app(F, x), lambda a: app(nb, app(p, x, a)))))))))
# ---- PA 的公理
theorem('rPA1', [N_], lambda n: Not(eq(ZERO, S(n))), lambda n: lam(eq(ZERO, S(n)), lambda e: L.succ_ne_zero(n, sym(e))))
theorem('rPA2', [N_, N_], lambda n, m: arrow(eq(S(n), S(m)), eq(n, m)), lambda n, m: lam(eq(S(n), S(m)), lambda e: L.succ_inj(n, m, e)))
theorem('rPA3', [N_], lambda n: eq(L.add(n, ZERO), n), lambda n: rfl(n))
theorem('rPA4', [N_, N_], lambda n, m: eq(L.add(n, S(m)), S(L.add(n, m))), lambda n, m: rfl(S(L.add(n, m))))
theorem('rPA5', [N_], lambda n: eq(L.mul(n, ZERO), ZERO), lambda n: rfl(ZERO))
theorem('rPA6', [N_, N_], lambda n, m: eq(L.mul(n, S(m)), L.add(L.mul(n, m), n)), lambda n, m: rfl(L.add(L.mul(n, m), n)))
IND = lambda F: app(AND, app(F, ZERO), Pi(NAT, lambda n: arrow(app(F, n), app(F, S(n)))))
theorem('rPA7', [NPr], lambda F: arrow(IND(F), Pi(NAT, lambda n: app(F, n))),
        lambda F: lam(IND(F), lambda h: app(Const('Nat.rec0'), F, andl(h), andr(h))))
rows = len(K.DECLS) - n0
print('rows of the table in section 6.3 accepted:', rows)

# ================================================================ 第 7 节：搬运
n1 = len(K.DECLS)
def abstract(f):
    """对抽象的模型数据给出命题与证明：f(D,SD,lv,natD,toNat,eqv,h1,h2,h3,h4) -> (陈述, 证明)"""
    D = fvar(TYPE, 'D')
    SD, lv = fvar(arrow(D, PROP), 'SD'), fvar(arrow(D, PROP), 'lv')
    nd, tn = fvar(arrow(NAT, D), 'natD'), fvar(arrow(D, NAT), 'toNat')
    ev = fvar(arrow(D, D, PROP), 'eqv')
    h1 = fvar(Pi(NAT, lambda n: app(SD, app(nd, n))), 'h1')
    h2 = fvar(Pi(NAT, lambda n: app(lv, app(nd, n))), 'h2')
    h3 = fvar(Pi(D, lambda x: arrow(app(lv, x), app(K.EQ, D, app(nd, app(tn, x)), x))), 'h3')       # nat_norm
    h4 = fvar(Pi(NAT, lambda n: Pi(NAT, lambda m: app(AND, arrow(app(ev, app(nd, n), app(nd, m)), eq(n, m)), arrow(eq(n, m), app(ev, app(nd, n), app(nd, m)))))), 'h4')
    ctx = [D, SD, lv, nd, tn, ev, h1, h2, h3, h4]
    T, p = f(*ctx)
    for x in reversed(ctx):
        ty = K.FV[x.x][0]
        T, p = mk('p', ty, abstr(T, x)), mk('l', ty, abstr(p, x))
    return T, p
def Iff(A, B): return app(AND, arrow(A, B), arrow(B, A))
def iffI(A, B, f, g): return app(ANDI, arrow(A, B), arrow(B, A), lam(A, f), lam(B, g))
def tr_all(D, SD, lv, nd, tn, ev, h1, h2, h3, h4):
    A, B = fvar(arrow(D, PROP), 'A'), fvar(NP, 'B')
    h = fvar(Pi(NAT, lambda n: Iff(app(A, app(nd, n)), app(B, n))), 'h')
    X = Pi(D, lambda x: arrow(app(SD, x), app(lv, x), app(A, x))); Y = Pi(NAT, lambda n: app(B, n))
    T = Iff(X, Y)
    p = iffI(X, Y, lambda f: lam(NAT, lambda n: app(andl(app(h, n)), app(f, app(nd, n), app(h1, n), app(h2, n)))),
             lambda g: lam(D, lambda x: lam(app(SD, x), lambda _: lam(app(lv, x), lambda hx: subst(
                 app(h3, x, hx), lambda y: app(A, y), app(andr(app(h, app(tn, x))), app(g, app(tn, x))))))))
    for v in (h, B, A):
        ty = K.FV[v.x][0]; T, p = mk('p', ty, abstr(T, v)), mk('l', ty, abstr(p, v))
    return T, p
def tr_ex(D, SD, lv, nd, tn, ev, h1, h2, h3, h4):
    A, B = fvar(arrow(D, PROP), 'A'), fvar(NP, 'B')
    h = fvar(Pi(NAT, lambda n: Iff(app(A, app(nd, n)), app(B, n))), 'h')
    Xi = Pi(D, lambda x: arrow(app(SD, x), Not(app(AND, app(lv, x), app(A, x))))); Yi = Pi(NAT, lambda n: Not(app(B, n)))
    X, Y = Not(Xi), Not(Yi)
    T = Iff(X, Y)
    p = iffI(X, Y, lambda p: lam(Yi, lambda q: app(p, lam(D, lambda x: lam(app(SD, x), lambda _: lam(app(AND, app(lv, x), app(A, x)), lambda hx: app(
                 q, app(tn, x), app(andl(app(h, app(tn, x))), subst(sym(app(h3, x, andl(hx))), lambda y: app(A, y), andr(hx))))))))),
             lambda p: lam(Xi, lambda q: app(p, lam(NAT, lambda n: lam(app(B, n), lambda b: app(
                 q, app(nd, n), app(h1, n), app(ANDI, app(lv, app(nd, n)), app(A, app(nd, n)), app(h2, n), app(andr(app(h, n)), b))))))))
    for v in (h, B, A):
        ty = K.FV[v.x][0]; T, p = mk('p', ty, abstr(T, v)), mk('l', ty, abstr(p, v))
    return T, p
for nm, f in (('tr_all', tr_all), ('tr_ex', tr_ex)):
    T, p = abstract(f); define(nm, T, p)
IFFS = [Pr, Pr, Pr, Pr, lambda A, A1, B, B1: Iff(A, A1), lambda A, A1, B, B1, ha: Iff(B, B1)]
theorem('tr_and', IFFS, lambda A, A1, B, B1, ha, hb: Iff(app(AND, A, B), app(AND, A1, B1)), lambda A, A1, B, B1, ha, hb: iffI(
    app(AND, A, B), app(AND, A1, B1), lambda h: app(ANDI, A1, B1, app(andl(ha), andl(h)), app(andl(hb), andr(h))),
    lambda h: app(ANDI, A, B, app(andr(ha), andl(h)), app(andr(hb), andr(h)))))
theorem('tr_imp', IFFS, lambda A, A1, B, B1, ha, hb: Iff(arrow(A, B), arrow(A1, B1)), lambda A, A1, B, B1, ha, hb: iffI(
    arrow(A, B), arrow(A1, B1), lambda f: lam(A1, lambda a: app(andl(hb), app(f, app(andr(ha), a)))),
    lambda f: lam(A, lambda a: app(andr(hb), app(f, app(andl(ha), a))))))
theorem('tr_not', [Pr, Pr, lambda A, A1: Iff(A, A1)], lambda A, A1, h: Iff(Not(A), Not(A1)), lambda A, A1, h: iffI(
    Not(A), Not(A1), lambda n: lam(A1, lambda a: app(n, app(andr(h), a))), lambda n: lam(A, lambda a: app(n, app(andl(h), a)))))
print('transfer combinators accepted:', len(K.DECLS) - n1)
print('no axiom constants beyond the inductive types:', [n for n in ENV if ENV[n][1] is None] == K.BASE)
