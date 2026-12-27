"""引理 C：改名 ren 与代入 sub。代入要求 σ 的值都是项（isTm），否则变元的真值与代入后的真值不一致。"""
from zsyn2 import *
from zsyn2 import _mix

SbY = arr(Nat, Sy)
upr = Def('upr', lamN(NN, Nat, lambda r, n: natrec(lambda _: Nat, Z, lambda k, _: su(r(k)), n)))
def uprk(r, b): return r if b == 0 else upr(uprk(r, b - 1))
ren = Def('ren', lamN(NN, Sy, lambda r, s: syrec(lambda _: arr(NN, Sy), lambda c, d, a, ih: lam(NN, lambda r: yv(r(d[0])) if c == 'yv' else C(c)(*_mix(c, d, [i(uprk(r, b)) for i, b in zip(ih, bds(c))]))), s)(r)))
SUCC = C('succ')
upsY = Def('upsY', lamN(SbY, Nat, lambda s, n: natrec(lambda _: Sy, yv(Z), lambda k, _: ren(SUCC, s(k)), n)))
def upk(s, b): return s if b == 0 else upsY(upk(s, b - 1))
sub = Def('sub', lamN(SbY, Sy, lambda r, s: syrec(lambda _: arr(SbY, Sy), lambda c, d, a, ih: lam(SbY, lambda r: r(d[0]) if c == 'yv' else C(c)(*_mix(c, d, [i(upk(r, b)) for i, b in zip(ih, bds(c))]))), s)(r)))
isTm = Def('isTm', lam(Sy, lambda s: syrec(lambda _: Bool, lambda c, d, a, ih: tt if c[0] == 'y' else ff, s)))
def itm(s): return eq(isTm(s), tt)
isTm_ren = ThmN('isTm_ren', NN, Sy, lambda r, s: arr(itm(s), itm(ren(r, s))), lambda r, s: syrec(lambda s: arr(itm(s), itm(ren(r, s))), lambda c, d, a, ih: lam(itm(C(c)(*_mix(c, d, a))), lambda h: h), s))
tmF = ThmN('tmF', Sy, EnvV, lambda s, r: arr(itm(s), Iff(P_(s, r), F)), lambda s, r: syrec(lambda s: arr(itm(s), Iff(P_(s, r), F)), lambda c, d, a, ih: (lambda t: lam(itm(t), lambda h: ascribe(iff_rfl(F), Iff(P_(t, r), F)) if c[0] == 'y'
    else bot(tf(sym(ascribe(h, eq(ff, tt)))), Iff(P_(t, r), F))))(C(c)(*_mix(c, d, a))), s))
def ext_(b, r, zs):                              # zs = [x] 或 [y, x]：环境 y::x::ρ
    for z in reversed(zs[:b]): r = cv(z, r)
    return r
# --- 改名 ---
def cmpE(r, p): return lam(Nat, lambda n: r(p(n)))        # 环境 n ↦ ρ(p n)
def ren_eq(p, r, zs):                            # (z̄ :: ρ) ∘ upr^b p ~ z̄ :: (ρ ∘ p)，逐点相同
    b = len(zs)
    if b == 0: return eqR(cmpE(r, p))
    q, w = cmpE(ext_(b, r, zs), uprk(p, b)), ext_(b, cmpE(r, p), zs)
    if b == 1: f = lambda n: natrec(lambda n: eqV(q(n), w(n)), v_refl(zs[0]), lambda k, _: v_refl(r(p(k))), n)
    else: f = lambda n: natrec(lambda n: eqV(q(n), w(n)), v_refl(zs[0]), lambda k, _: natrec(lambda k: eqV(q(su(k)), w(su(k))), v_refl(zs[1]), lambda m, __: v_refl(r(p(m))), k), n)
    return ascribe(lam(Nat, f), EQ(q, w))
def _ind(c, d, a, ih, tL, rL, rR, relf, lhs, rhs):        # 改名与代入共用：左边是 tL[j] 在 rL 上，右边是 a[j] 在 rR 上
    co = []
    for j, (x, b) in enumerate(zip(a, bds(c))):
        L_, R_ = den(sem(tL[j]), b, rL), den(sem(x), b, rR)
        if b == 0: co.append(Co(0, L_, R_, relf(j, [])))
        elif b == 1: co.append(Co(1, L_, R_, lambda z, j=j: relf(j, [z]), inv1(AB(tL[j]), rL), inv1(AB(x), rR), lambda z, j=j: aS(AB(tL[j]), cv(z, rL)), lambda z, x=x: aS(AB(x), cv(z, rR))))
        else: co.append(Co(2, L_, R_, lambda y, z, j=j: relf(j, [y, z]), inv2(AB(tL[j]), rL), inv2(AB(x), rR)))
    return ascribe(cong_(c, d, co), Rel(lhs, rhs))
def RENt(s): return pi(NN, lambda p: pi(EnvV, lambda r: Rel(sem(ren(p, s), r), sem(s, cmpE(r, p)))))
def _REN(c, d, a, ih):
    if c == 'yv': return lamN(NN, EnvV, lambda p, r: relR(wk(r(p(d[0])), F)))
    s = C(c)(*_mix(c, d, a)); B = bds(c)
    def f(p, r):
        def relf(j, zs):
            b = B[j]; p2, r2 = uprk(p, b), ext_(b, r, zs); q = cmpE(r2, p2); w = ext_(b, cmpE(r, p), zs)
            return relT(sem(ren(p2, a[j]), r2), sem(a[j], q), sem(a[j], w), ih[j](p2, r2), aB(AB(a[j]), q, w, ren_eq(p, r, zs)))
        return _ind(c, d, a, ih, [ren(uprk(p, b), x) for x, b in zip(a, B)], r, cmpE(r, p), relf, sem(ren(p, s), r), sem(s, cmpE(r, p)))
    return lamN(NN, EnvV, f)
REN = ThmN('REN', Sy, RENt, lambda s: syrec(RENt, _REN, s))
# --- 代入 ---
def EVz(s, r): return lam(Nat, lambda n: Vl(s(n), r))
def TMs(s): return pi(Nat, lambda n: itm(s(n)))
tm_up = ThmN('tm_up', SbY, TMs, lambda s, h: TMs(upsY(s)), lambda s, h: lam(Nat, lambda n: natrec(lambda n: itm(upsY(s, n)), rfl(tt), lambda k, _: isTm_ren(SUCC, s(k), h(k)), n)))
def tm_upk(s, h, b): return h if b == 0 else tm_up(upk(s, b - 1), tm_upk(s, h, b - 1))
def shE(t, x, r): return REN(t, SUCC, cv(x, r))  # Rel (sem (t↑) (x::ρ)) (sem t ρ)
ups_eq = ThmN('ups_eq', SbY, EnvV, Vt, lambda s, r, x: EQ(EVz(upsY(s), cv(x, r)), cv(x, EVz(s, r))), lambda s, r, x: lam(Nat, lambda n: natrec(lambda n: eqV(EVz(upsY(s), cv(x, r))(n), cv(x, EVz(s, r))(n)), v_refl(x),
    lambda k, _: ascribe(pr1(shE(s(k), x, r)), eqV(EVz(upsY(s), cv(x, r))(su(k)), cv(x, EVz(s, r))(su(k)))), n)))
def SUBt(s): return pi(SbY, lambda p: arr(TMs(p), pi(EnvV, lambda r: Rel(sem(sub(p, s), r), sem(s, EVz(p, r))))))
def _SUB(c, d, a, ih):
    if c == 'yv': return lamN(SbY, TMs, EnvV, lambda p, h, r: ascribe(conj(v_refl(Vl(p(d[0]), r)), tmF(p(d[0]), r, h(d[0]))), Rel(sem(p(d[0]), r), sem(yv(d[0]), EVz(p, r)))))
    s = C(c)(*_mix(c, d, a)); B = bds(c)
    def f(p, h, r):
        def eqs(zs):                             # EVz (up^b σ) (z̄::ρ) ~ z̄ :: EVz σ ρ
            if len(zs) == 0: return eqR(EVz(p, r))
            if len(zs) == 1: return ups_eq(p, r, zs[0])
            y, x = zs; return eqT(EVz(upk(p, 2), cv(y, cv(x, r))), cv(y, EVz(upsY(p), cv(x, r))), cv(y, cv(x, EVz(p, r))), ups_eq(upsY(p), cv(x, r), y), rr(y, EVz(upsY(p), cv(x, r)), cv(x, EVz(p, r)), ups_eq(p, r, x)))
        def relf(j, zs):
            b = B[j]; p2, r2 = upk(p, b), ext_(b, r, zs); q = EVz(p2, r2); w = ext_(b, EVz(p, r), zs)
            return relT(sem(sub(p2, a[j]), r2), sem(a[j], q), sem(a[j], w), ih[j](p2, tm_upk(p, h, b), r2), aB(AB(a[j]), q, w, eqs(zs)))
        return _ind(c, d, a, ih, [sub(upk(p, b), x) for x, b in zip(a, B)], r, EVz(p, r), relf, sem(sub(p, s), r), sem(s, EVz(p, r)))
    return lamN(SbY, TMs, EnvV, f)
SUB = ThmN('SUB', Sy, SUBt, lambda s: syrec(SUBt, _SUB, s))
