"""第 3.3–3.5 节：抽象的层记号系统，Acc 递归，展开等式，读写接口 K1–K3、J1–J3。"""
from layers import *

# --- 记号系统作为抽象参数 ---
import os
def Acc(p): return C('Acc', 1)(Nat, Rn, p)
_RN = lambda: Def('Rn', lam(Nat, lambda q: lam(Nat, lambda p: eq(lt(q, p), tt))))
SYS = {   # 具体系统：模块，ix、lt、kd、pd，(N0a)(N0b)(N1)(N2)(N3a)(N3b)(N3c) 的证明。代入之后没有任何假设
    'omega': ('omega', 'ixo lto kdo pdo', 'O0a O0b O1 O2 O3a O3b O3c'),              # 自然数的 <
    'eps0': ('eps0b', 'ixE ltE kdE pdE', 'E0a E0b E1 E2 E3a E3b E3c'),               # 第 2.5 节，ε₀
    'eps1': ('epsx2', 'ixx ltx kdx pdx', 'X0a X0b X1 X2 X3a X3b X3c'),               # 第 2.6 节，ε_{ε₀}
    'gam0': ('gam4', 'ixg ltg kdg pdg', 'G0a G0b G1 G2 G3a G3b G3c')}                # 第 2.7 节，Γ_{ε₀}
_sys = os.environ.get('NOTATION')
if _sys:
    _m, _f, _n = SYS[_sys]; E = __import__(_m); _f, _n = [getattr(E, x) for x in _f.split()], [getattr(E, x) for x in _n.split()]
    ix, lt, kd, pd = Def('ix', _f[0]), Def('lt', _f[1]), Def('kd', _f[2]), Def('pd', _f[3]); Rn = _RN()
    N0a = Thm('N0a', eq(ix(Z), tt), _n[0]); N0b = Thm('N0b', eq(kd(Z), Z), _n[1]); N1 = Thm('N1', pi(Nat, Acc), _n[2])
    N2 = Thm('N2', pi(Nat, lambda p: arr(eq(ix(p), tt), eq(kd(p), one), eq(lt(pd(p), p), tt))), _n[3])
    N3a = Thm('N3a', eq(ix(one), tt), _n[4]); N3b = Thm('N3b', eq(kd(one), one), _n[5]); N3c = Thm('N3c', eq(pd(one), Z), _n[6])
else:                                            # 任意层记号系统
    ix = assume('ix', arr(Nat, Bool)); lt = assume('lt', arr(Nat, Nat, Bool))
    kd = assume('kd', arr(Nat, Nat)); pd = assume('pd', arr(Nat, Nat)); Rn = _RN()
    N0a = assume('N0a', eq(ix(Z), tt)); N0b = assume('N0b', eq(kd(Z), Z)); N1 = assume('N1', pi(Nat, Acc))
    N2 = assume('N2', pi(Nat, lambda p: arr(eq(ix(p), tt), eq(kd(p), one), eq(lt(pd(p), p), tt))))
    N3a = assume('N3a', eq(ix(one), tt)); N3b = assume('N3b', eq(kd(one), one)); N3c = assume('N3c', eq(pd(one), Z))

IH = lambda p: pi(Nat, lambda q: arr(Rn(q, p), SEL))
def extb(p, ih, q, b, e):
    M = lam(Bool, lambda b: arr(eq(lt(q, p), b), SEL))
    return C('Bool.rec', 2)(M, lam(eq(lt(q, p), ff), lambda _: emptyL), lam(eq(lt(q, p), tt), lambda h: ih(q, h)), b, e)
ext = Def('ext', lam(Nat, lambda p: lam(IH(p), lambda ih: lam(Nat, lambda q: extb(p, ih, q, lt(q, p), rfl(lt(q, p)))))))
def allpq(k): return pi(Nat, lambda p: pi(IH(p), lambda ih: pi(Nat, lambda q: k(p, ih, q))))
def lampq(k): return lam(Nat, lambda p: lam(IH(p), lambda ih: lam(Nat, lambda q: k(p, ih, q))))
def _extp(p, ih, q, h):
    m = lambda b: pi(eq(lt(q, p), b), lambda e: eq(extb(p, ih, q, b, e), ih(q, h)))
    return boolrec(m, lam(eq(lt(q, p), ff), lambda e: bot(tf(trans(sym(h), e)), eq(extb(p, ih, q, ff, e), ih(q, h)))),
                   lam(eq(lt(q, p), tt), lambda e: rfl(ih(q, h))), lt(q, p))(rfl(lt(q, p)))
ext_pos = Thm('ext_pos', allpq(lambda p, ih, q: pi(eq(lt(q, p), tt), lambda h: eq(ext(p, ih, q), ih(q, h)))),
              lampq(lambda p, ih, q: lam(eq(lt(q, p), tt), lambda h: _extp(p, ih, q, h))))
def _extn(p, ih, q, h):
    m = lambda b: pi(eq(lt(q, p), b), lambda e: eq(extb(p, ih, q, b, e), emptyL))
    return boolrec(m, lam(eq(lt(q, p), ff), lambda e: rfl(emptyL)),
                   lam(eq(lt(q, p), tt), lambda e: bot(tf(trans(sym(e), h)), eq(extb(p, ih, q, tt, e), emptyL))), lt(q, p))(rfl(lt(q, p)))
ext_neg = Thm('ext_neg', allpq(lambda p, ih, q: arr(eq(lt(q, p), ff), eq(ext(p, ih, q), emptyL))),
              lampq(lambda p, ih, q: lam(eq(lt(q, p), ff), lambda h: _extn(p, ih, q, h))))
pick = Def('pick', lam(Nat, lambda k: lam(SEL, lambda a: lam(SEL, lambda b: lam(SEL, lambda c:
    natrec(lambda _: SEL, a, lambda k1, _: natrec(lambda _: SEL, b, lambda k2, _: natrec(lambda _: SEL, c, lambda k3, _: emptyL, k2), k1), k))))))
def stepb(p, ih, b, k): return boolrec(lambda _: SEL, emptyL, pick(k, natL, powL(ext(p, ih, pd(p))), sumN(ext(p, ih))), b)
step = Def('step', lam(Nat, lambda p: lam(IH(p), lambda ih: stepb(p, ih, ix(p), kd(p)))))
def layM(): return lam(Nat, lambda p: lam(Acc(p), lambda _: SEL))
def accrec(M, minor, p, h, v):                   # minor(x, h', ih)
    return C('Acc.rec', v, 1)(Nat, Rn, M, lam(Nat, lambda x: lam(pi(Nat, lambda y: arr(Rn(y, x), Acc(y))), lambda h1:
        lam(pi(Nat, lambda y: pi(Rn(y, x), lambda r: whcore(M(y, h1(y, r))))), lambda ih: minor(x, h1, ih)))), p, h)
layA = Def('layA', lam(Nat, lambda p: lam(Acc(p), lambda h: accrec(layM(), lambda x, h1, ih: step(x, ih), p, h, 2))))
lay = Def('lay', lam(Nat, lambda p: layA(p, N1(p))))
def LAY(p): return lam(Nat, lambda q: lam(Rn(q, p), lambda _: lay(q)))
WFT = pi(Nat, Acc)                               # 层方程先对变元 wf（任意一族可达性证明）陈述，再代入 N1。直接对具体系统用自反性，内核在归约主前提时若展开定理就可能拒绝
LAYg = lambda wf, p: lam(Nat, lambda q: lam(Rn(q, p), lambda _: layA(q, wf(q))))
lay_eqg = Thm('lay_eqg', pi(WFT, lambda wf: piN(Nat, lambda p: Acc(p), lambda p, h: eq(layA(p, h), step(p, LAYg(wf, p))))), lam(WFT, lambda wf: lam(Nat, lambda p: lam(Acc(p), lambda h:
    accrec(lam(Nat, lambda p: lam(Acc(p), lambda h: eq(layA(p, h), step(p, LAYg(wf, p))))),
           lambda x, h1, ih: ascribe(rfl(step(x, LAYg(wf, x))), eq(layA(x, C('Acc.intro', 1)(Nat, Rn, x, h1)), step(x, LAYg(wf, x)))), p, h, 0)))))
lay_eq = Thm('lay_eq', pi(Nat, lambda p: eq(lay(p), step(p, LAY(p)))), lam(Nat, lambda p: lay_eqg(lam(Nat, lambda q: N1(q)), p, N1(p))))
Ly = Def('Ly', lam(Nat, lambda p: natrec(lambda _: SEL, natL, lambda k, _: lay(su(k)), p)))
def stepval(p, ih, hb, b, k0=None, hk=None):     # step p ih 在 ix p = b、kd p = k0 处的值
    e1 = cong(lambda c: stepb(p, ih, c, kd(p)), hb)
    return e1 if hk is None else trans(e1, cong(lambda k: stepb(p, ih, b, k), hk))
Ly_eq = Thm('Ly_eq', pi(Nat, lambda p: eq(Ly(p), lay(p))), lam(Nat, lambda p: natrec(lambda p: eq(Ly(p), lay(p)),
    ascribe(sym(trans(lay_eq(Z), stepval(Z, LAY(Z), N0a, tt, Z, N0b))), eq(Ly(Z), lay(Z))), lambda k, _: rfl(lay(su(k))), p)))
Sc = Def('Sc', lam(Nat, lambda p: And(eq(ix(p), tt), eq(kd(p), one))))
Lm = Def('Lm', lam(Nat, lambda p: And(eq(ix(p), tt), eq(kd(p), two))))
blw = Def('blw', lam(Nat, lambda p: ext(p, LAY(p))))
U1 = Thm('U1', pi(Nat, lambda p: arr(Sc(p), eq(Ly(p), powL(Ly(pd(p)))))), lam(Nat, lambda p: lam(Sc(p), lambda h:
    trans(trans(Ly_eq(p), lay_eq(p)), trans(ascribe(stepval(p, LAY(p), pr1(h), tt, one, pr2(h)), eq(step(p, LAY(p)), powL(ext(p, LAY(p), pd(p))))),
        cong(lambda s: powL(s), trans(ext_pos(p, LAY(p), pd(p), N2(p, pr1(h), pr2(h))), sym(Ly_eq(pd(p))))))))))
U2 = Thm('U2', pi(Nat, lambda p: arr(Lm(p), eq(Ly(p), sumN(blw(p))))), lam(Nat, lambda p: lam(Lm(p), lambda h:
    trans(trans(Ly_eq(p), lay_eq(p)), ascribe(stepval(p, LAY(p), pr1(h), tt, two, pr2(h)), eq(step(p, LAY(p)), sumN(blw(p))))))))
U3 = Thm('U3', pi(Nat, lambda p: arr(eq(ix(p), ff), eq(Ly(p), emptyL))), lam(Nat, lambda p: lam(eq(ix(p), ff), lambda h:
    trans(trans(Ly_eq(p), lay_eq(p)), ascribe(stepval(p, LAY(p), h, ff), eq(step(p, LAY(p)), emptyL))))))
def pq(k): return pi(Nat, lambda p: pi(Nat, lambda q: k(p, q)))
def pql(k): return lam(Nat, lambda p: lam(Nat, lambda q: k(p, q)))
blw_pos = Thm('blw_pos', pq(lambda p, q: arr(eq(lt(q, p), tt), eq(blw(p, q), Ly(q)))), pql(lambda p, q: lam(eq(lt(q, p), tt), lambda h:
    trans(ext_pos(p, LAY(p), q, h), sym(Ly_eq(q))))))
blw_neg = Thm('blw_neg', pq(lambda p, q: arr(eq(lt(q, p), ff), eq(blw(p, q), emptyL))), pql(lambda p, q: lam(eq(lt(q, p), ff), lambda h:
    ext_neg(p, LAY(p), q, h))))

# --- 搬运互逆（不用证明无关性）---
def ci1(A, B, h): return pi(cC(A), lambda x: eq(cst(B, A, sym(h), cst(A, B, h, x)), x))
cst_inv = Thm('cst_inv', ALL2(ci1), LAM2(lambda A, B, h: J(h, lambda B, h: ci1(A, B, h), lam(cC(A), lambda x: rfl(x)))))
def ci2(A, B, h): return pi(cC(B), lambda y: eq(cst(A, B, h, cst(B, A, sym(h), y)), y))
cst_inv2 = Thm('cst_inv2', ALL2(ci2), LAM2(lambda A, B, h: J(h, lambda B, h: ci2(A, B, h), lam(cC(A), lambda x: rfl(x)))))
def CST(h, x):
    _, (al, A, B) = dec(infer(h), 'Eq'); return cst(A, B, h, x)

# --- 后继层的读写 ---
dn = Def('dn', lam(Nat, lambda p: lam(Sc(p), lambda hp: lam(cC(Ly(p)), lambda X: CST(U1(p, hp), X)))),
         pi(Nat, lambda p: arr(Sc(p), cC(Ly(p)), cC(Ly(pd(p))), Prop)))
up = Def('up', lam(Nat, lambda p: lam(Sc(p), lambda hp: lam(arr(cC(Ly(pd(p))), Prop), lambda X: CST(sym(U1(p, hp)), X)))),
         pi(Nat, lambda p: arr(Sc(p), arr(cC(Ly(pd(p))), Prop), cC(Ly(p)))))
def psc(k): return pi(Nat, lambda p: pi(Sc(p), lambda hp: k(p, hp)))
def lsc(k): return lam(Nat, lambda p: lam(Sc(p), lambda hp: k(p, hp)))
K1 = Thm('K1', psc(lambda p, hp: pi(cC(Ly(p)), lambda X: Iff(cS(Ly(p), X), cS(powL(Ly(pd(p))), dn(p, hp, X))))),
         lsc(lambda p, hp: lam(cC(Ly(p)), lambda X: cst_S(Ly(p), powL(Ly(pd(p))), U1(p, hp), X))))
K2 = Thm('K2', psc(lambda p, hp: pi(cC(Ly(p)), lambda X: pi(cC(Ly(p)), lambda Y: Iff(cE(Ly(p), X, Y),
            pi(cC(Ly(pd(p))), lambda x: arr(cS(Ly(pd(p)), x), Iff(dn(p, hp, X, x), dn(p, hp, Y, x)))))))),
         lsc(lambda p, hp: lam(cC(Ly(p)), lambda X: lam(cC(Ly(p)), lambda Y: cst_E(Ly(p), powL(Ly(pd(p))), U1(p, hp), X, Y)))))
K3 = Thm('K3', psc(lambda p, hp: pi(arr(cC(Ly(pd(p))), Prop), lambda X: eq(dn(p, hp, up(p, hp, X)), X))),
         lsc(lambda p, hp: lam(arr(cC(Ly(pd(p))), Prop), lambda X: cst_inv2(Ly(p), powL(Ly(pd(p))), U1(p, hp), X))))

# --- 极限层的读写 ---
def INJ(p, hp, q, hq, v): return CST(sym(U2(p, hp)), pair(blw(p), q, CST(sym(blw_pos(p, q, hq)), v)))
inj = Def('inj', lam(Nat, lambda p: lam(Lm(p), lambda hp: lam(Nat, lambda q: lam(eq(lt(q, p), tt), lambda hq: lam(cC(Ly(q)), lambda v: INJ(p, hp, q, hq, v)))))))
def plm(k): return pi(Nat, lambda p: pi(Lm(p), lambda hp: k(p, hp)))
def llm(k): return lam(Nat, lambda p: lam(Lm(p), lambda hp: k(p, hp)))
def J1st(p, hp, y): return Ex(Nat, lambda q: Ex(eq(lt(q, p), tt), lambda hq: Ex(cC(Ly(q)), lambda v: eq(y, inj(p, hp, q, hq, v)))))
def _J1(p, hp):
    f = blw(p); s = sym(U2(p, hp))
    def on(q, u):
        z = CST(s, pair(f, q, u)); goal = J1st(p, hp, z)
        def pos(hq):
            b = blw_pos(p, q, hq); v = CST(b, u)
            e = cong(lambda w: CST(s, pair(f, q, w)), sym(cst_inv(f(q), Ly(q), b, u)))
            return exI(Nat, lambda q: Ex(eq(lt(q, p), tt), lambda hq: Ex(cC(Ly(q)), lambda v: eq(z, inj(p, hp, q, hq, v)))), q,
                exI(eq(lt(q, p), tt), lambda hq: Ex(cC(Ly(q)), lambda v: eq(z, inj(p, hp, q, hq, v))), hq,
                    exI(cC(Ly(q)), lambda v: eq(z, inj(p, hp, q, hq, v)), v, e)))
        def neg(h): return C('Empty.rec', 0)(lam(Empty, lambda _: goal), ascribe(CST(blw_neg(p, q, h), u), Empty))
        return orE(bool_cases(lt(q, p)), goal, pos, neg)
    def body(y):
        z = CST(U2(p, hp), y)
        r = sigrec(f, 0, lambda z: J1st(p, hp, CST(s, z)), on, z)
        return tr(cst_inv(Ly(p), sumN(f), U2(p, hp), y), lambda w: J1st(p, hp, w), r)
    return lam(cC(Ly(p)), body)
J1 = Thm('J1', plm(lambda p, hp: pi(cC(Ly(p)), lambda y: J1st(p, hp, y))), llm(_J1))
def jq(k): return plm(lambda p, hp: pi(Nat, lambda q: pi(eq(lt(q, p), tt), lambda hq: pi(cC(Ly(q)), lambda v: k(p, hp, q, hq, v)))))
def jql(k): return llm(lambda p, hp: lam(Nat, lambda q: lam(eq(lt(q, p), tt), lambda hq: lam(cC(Ly(q)), lambda v: k(p, hp, q, hq, v)))))
def _J2(p, hp, q, hq, v):
    f = blw(p); b = blw_pos(p, q, hq); w = CST(sym(b), v)
    a1 = cst_S(sumN(f), Ly(p), sym(U2(p, hp)), pair(f, q, w)); a2 = cst_S(Ly(q), f(q), sym(b), v)
    return iff_trans(iff_symm(ascribe(a1, Iff(cS(f(q), w), cS(Ly(p), inj(p, hp, q, hq, v))))), iff_symm(a2))
J2 = Thm('J2', jq(lambda p, hp, q, hq, v: Iff(cS(Ly(p), inj(p, hp, q, hq, v)), cS(Ly(q), v))), jql(_J2))
def _J3(p, hp, q, hq, v):
    f = blw(p); w = CST(sym(blw_pos(p, q, hq)), v)
    def rest(q2, hq2, v2):
        w2 = CST(sym(blw_pos(p, q2, hq2)), v2)
        X = sumE(f, pair(f, q, w), pair(f, q2, w2)); Y = sumE(Ly, pair(Ly, q, v), pair(Ly, q2, v2))
        a1 = ascribe(cst_E(sumN(f), Ly(p), sym(U2(p, hp)), pair(f, q, w), pair(f, q2, w2)),
                     Iff(X, cE(Ly(p), inj(p, hp, q, hq, v), inj(p, hp, q2, hq2, v2))))
        def fwd(e, h):
            Q = lambda q2, e: pi(eq(lt(q2, p), tt), lambda hq2: pi(cC(Ly(q2)), lambda v2: arr(
                cE(f(q2), trF(f, q, q2, e, w), CST(sym(blw_pos(p, q2, hq2)), v2)), sumE(Ly, pair(Ly, q, v), pair(Ly, q2, v2)))))
            base = lam(eq(lt(q, p), tt), lambda hq2: lam(cC(Ly(q)), lambda v2: lam(cE(f(q), w, CST(sym(blw_pos(p, q, hq2)), v2)), lambda h:
                same(Ly, q, v, v2, mpr(cst_E(Ly(q), f(q), sym(blw_pos(p, q, hq)), v, v2), h)))))
            return J(e, Q, base)(hq2, v2, h)
        def bwd(e, h):
            Q = lambda q2, e: pi(eq(lt(q2, p), tt), lambda hq2: pi(cC(Ly(q2)), lambda v2: arr(
                cE(Ly(q2), trF(Ly, q, q2, e, v), v2), sumE(f, pair(f, q, w), pair(f, q2, CST(sym(blw_pos(p, q2, hq2)), v2))))))
            base = lam(eq(lt(q, p), tt), lambda hq2: lam(cC(Ly(q)), lambda v2: lam(cE(Ly(q), v, v2), lambda h:
                same(f, q, w, CST(sym(blw_pos(p, q, hq2)), v2), mp(cst_E(Ly(q), f(q), sym(blw_pos(p, q, hq)), v, v2), h)))))
            return J(e, Q, base)(hq2, v2, h)
        a2 = iffI(X, Y, lambda h: exE(h, Y, fwd), lambda h: exE(h, X, bwd))
        return iff_trans(iff_symm(a1), a2)
    return lam(Nat, lambda q2: lam(eq(lt(q2, p), tt), lambda hq2: lam(cC(Ly(q2)), lambda v2: rest(q2, hq2, v2))))
J3 = Thm('J3', jq(lambda p, hp, q, hq, v: pi(Nat, lambda q2: pi(eq(lt(q2, p), tt), lambda hq2: pi(cC(Ly(q2)), lambda v2:
    Iff(cE(Ly(p), inj(p, hp, q, hq, v), inj(p, hp, q2, hq2, v2)), sumE(Ly, pair(Ly, q, v), pair(Ly, q2, v2))))))), jql(_J3))
