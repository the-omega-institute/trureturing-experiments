"""第 9.2 节（再续）：沿记号的递归 (Z7)；末步：χ^set 与 Nat 上的 χ 逐步相同所需的四条。"""
from vsets2 import *

def AccR(p): return C('Acc', 1)(Nat, Rn, p)
if 'lt' in ENV: from axioms import lt, Rn, N1, bn, ltN, bn1      # 与第 3–7 节的塔一起加载时，用同一个记号系统
else:                                            # 单独检查时，记号系统只剩 lt 与 (N1) 两个假设
    lt = assume('lt', arr(Nat, Nat, Bool)); Rn = Def('Rn', lamN(Nat, Nat, lambda q, p: eq(lt(q, p), tt))); N1 = assume('N1', pi(Nat, AccR))
    bn = Def('bn', lam(Bool, lambda b: boolrec(lambda _: Nat, Z, one, b))); ltN = Def('ltN', lamN(Nat, Nat, lambda q, p: bn(lt(q, p))))
    bn1 = ThmN('bn1', Bool, lambda b: arr(eq(bn(b), one), eq(b, tt)), lambda b: boolrec(lambda b: arr(eq(bn(b), one), eq(b, tt)), lam(eq(bn(ff), one), lambda h: bot(succ_ne_zero(Z, sym(h)), eq(ff, tt))), lam(eq(bn(tt), one), lambda h: rfl(tt)), b))
opV = Def('opV', lamN(Vt, Vt, lambda a, b: pairV(pairV(a, a), pairV(a, b))))
op_cong = ThmN('op_cong', Vt, Vt, Vt, Vt, lambda a, b, c, d: eqV(a, b), lambda a, b, c, d, h: eqV(c, d), lambda a, b, c, d, h, k: eqV(opV(a, c), opV(b, d)),
    lambda a, b, c, d, h, k: pair_cong(pairV(a, a), pairV(b, b), pairV(a, c), pairV(b, d), pair_cong(a, b, a, b, h, h), pair_cong(a, b, c, d, h, k)))
def Low(p): return lam(Nat, lambda q: Rn(q, p))
IHv = lambda p: pi(Nat, lambda q: arr(Rn(q, p), Vt))
graph = Def('graph', lamN(Nat, IHv, lambda p, ih: vm(Sub(Nat, Low(p)), lam(Sub(Nat, Low(p)), lambda s: opV(num(val(Nat, Low(p), s)), ih(val(Nat, Low(p), s), prop(Nat, Low(p), s)))))))
FA = Def('FA', lamN(G2, Nat, lambda t, p: AccR(p), lambda t, p, h: C('Acc.rec', 2, 1)(Nat, Rn, lam(Nat, lambda p: lam(AccR(p), lambda _: Vt)),
    lamN(Nat, lambda x: pi(Nat, lambda y: arr(Rn(y, x), AccR(y))), lambda x, _: IHv(x), lambda x, _, ih: t(graph(x, ih), num(x))), p, h)))
FN = Def('FN', lamN(G2, Nat, lambda t, p: FA(t, p, N1(p))))
def REC(t, p): return lamN(Nat, lambda q: Rn(q, p), lambda q, _: FN(t, q))
WFv = pi(Nat, AccR)                              # 同 tower.py 的 lay_eqg：先对变元 wf 陈述
def RECg(wf, t, p): return lamN(Nat, lambda q: Rn(q, p), lambda q, _: FA(t, q, wf(q)))
F_eqg = Thm('F_eqg', pi(WFv, lambda wf: piN(G2, Nat, lambda t, p: AccR(p), lambda t, p, h: eq(FA(t, p, h), t(graph(p, RECg(wf, t, p)), num(p))))), lam(WFv, lambda wf: lamN(G2, Nat, lambda t, p: AccR(p), lambda t, p, h:
    C('Acc.rec', 0, 1)(Nat, Rn, lam(Nat, lambda p: lam(AccR(p), lambda h: eq(FA(t, p, h), t(graph(p, RECg(wf, t, p)), num(p))))),
        lamN(Nat, lambda x: pi(Nat, lambda y: arr(Rn(y, x), AccR(y))), lambda x, h1: pi(Nat, lambda y: pi(Rn(y, x), lambda r: eq(FA(t, y, h1(y, r)), t(graph(y, RECg(wf, t, y)), num(y))))),
            lambda x, h1, _: ascribe(rfl(t(graph(x, RECg(wf, t, x)), num(x))), eq(FA(t, x, C('Acc.intro', 1)(Nat, Rn, x, h1)), t(graph(x, RECg(wf, t, x)), num(x))))), p, h))))
F_eq = ThmN('F_eq', G2, Nat, lambda t, p: eq(FN(t, p), t(graph(p, REC(t, p)), num(p))), lambda t, p: F_eqg(lam(Nat, lambda q: N1(q)), t, p, N1(p)))
recN = Def('recN', lamN(G2, Vt, lambda t, x: liftV(FN(t), x)))
recN_cong = ThmN('recN_cong', G2, Vt, Vt, lambda t, x, y: eqV(x, y), lambda t, x, y, h: eqV(recN(t, x), recN(t, y)), lambda t, x, y, h: lift_cong(FN(t), x, y, h))
oneV = SV(zeroV); one_num = Thm('one_num', eqV(oneV, num(one)), S_cong(zeroV, num(Z), zero_num))
def PREC(x): return lam(Vt, lambda q: eqV(fhat2(ltN, q, x), oneV))
def pr_inv(x): return lamN(Vt, Vt, lambda a, b: eqV(a, b), lambda a, b, e: PREC(x)(a), lambda a, b, e, h: v_trans(fhat2(ltN, b, x), fhat2(ltN, a, x), oneV, fhat2_cong(ltN, b, a, x, x, v_symm(a, b, e), v_refl(x)), h))
def pr_stb(x): return lamN(Vt, lambda a: nn(PREC(x)(a)), lambda a, h: v_stab(fhat2(ltN, a, x), oneV, h))
def GR(t): return lam(Vt, lambda q: opV(q, recN(t, q)))
def gr_c(t): return lamN(Vt, Vt, lambda a, b: eqV(a, b), lambda a, b, h: op_cong(a, b, recN(t, a), recN(t, b), h, recN_cong(t, a, b, h)))
def _Z7(t, ht, x, hx):
    B_ = sepV(omV, PREC(x)); I_ = imV(B_, GR(t)); goal = eqV(recN(t, x), t(I_, x))
    def k(p, e):
        G_ = graph(p, REC(t, p))
        def fwd(z, m):                           # z ∈ {⟨q, Rec q⟩ : q ≺ x} ⟹ z ∈ graph p
            def f(y, h):
                m2 = mp(mem_sep(PREC(x), pr_inv(x), pr_stb(x), y, omV), pr1(h))
                def g(q, eq_):
                    lt1 = v_trans(num(ltN(q, p)), fhat2(ltN, num(q), num(p)), num(one), v_symm(fhat2(ltN, num(q), num(p)), num(ltN(q, p)), Z6b(ltN, q, p)),
                        v_trans(fhat2(ltN, num(q), num(p)), fhat2(ltN, y, x), num(one), fhat2_cong(ltN, num(q), y, num(p), x, v_symm(y, num(q), eq_), v_symm(x, num(p), e)), v_trans(fhat2(ltN, y, x), oneV, num(one), pr2(m2), one_num)))
                    r = ascribe(bn1(lt(q, p), num_inj(ltN(q, p), one, lt1)), Low(p)(q)); s = C('Sub.mk')(Nat, Low(p), q, r)
                    e2 = op_cong(y, num(q), recN(t, y), FN(t, q), eq_, v_trans(recN(t, y), recN(t, num(q)), FN(t, q), recN_cong(t, y, num(q), eq_), lift_num(FN(t), q)))
                    return mI(z, G_, s, v_trans(z, GR(t)(y), opV(num(q), FN(t, q)), pr2(h), e2))
                return bind(omE(pr1(m2), y), memV(z, G_), g)
            return bind(mp(mem_im(GR(t), gr_c(t), z, B_), m), memV(z, G_), f)
        def bwd(z, m):
            def f(s, e2):
                q, r = val(Nat, Low(p), s), prop(Nat, Low(p), s); P_ = lambda y: And(memV(y, B_), eqV(z, GR(t)(y)))
                a1 = v_trans(fhat2(ltN, num(q), x), fhat2(ltN, num(q), num(p)), oneV, fhat2_cong(ltN, num(q), num(q), x, num(p), v_refl(num(q)), e), v_trans(fhat2(ltN, num(q), num(p)), num(ltN(q, p)), oneV, Z6b(ltN, q, p),
                    tr(sym(ascribe(cong(lambda b: bn(b), ascribe(r, eq(lt(q, p), tt))), eq(ltN(q, p), one))), lambda n: eqV(num(n), oneV), v_symm(oneV, num(one), one_num))))
                a2 = mpr(mem_sep(PREC(x), pr_inv(x), pr_stb(x), num(q), omV), conj(omI(num(q), q, v_refl(num(q))), a1))
                e3 = op_cong(num(q), num(q), FN(t, q), recN(t, num(q)), v_refl(num(q)), v_symm(recN(t, num(q)), FN(t, q), lift_num(FN(t), q)))
                return mpr(mem_im(GR(t), gr_c(t), z, B_), nnI(exI(Vt, P_, num(q), conj(a2, v_trans(z, opV(num(q), FN(t, q)), GR(t)(num(q)), e2, e3)))))
            return bind(open_(m, z, G_), memV(z, I_), f)
        e1 = v_trans(recN(t, x), recN(t, num(p)), FN(t, p), recN_cong(t, x, num(p), e), lift_num(FN(t), p))
        e2 = tr(F_eq(t, p), lambda w: eqV(recN(t, x), w), e1)
        return v_trans(recN(t, x), t(G_, num(p)), t(I_, x), e2, ht(G_, I_, num(p), x, v_symm(I_, G_, ext_iff(I_, G_, fwd, bwd)), v_symm(x, num(p), e)))
    return v_stab(recN(t, x), t(I_, x), bind(omE(hx, x), nn(goal), lambda p, e: nnI(k(p, e))))
Z7 = ThmN('Z7', G2, CNG2, Vt, lambda t, ht, x: memV(x, omV), lambda t, ht, x, hx: eqV(recN(t, x), t(imV(sepV(omV, PREC(x)), GR(t)), x)), _Z7)

# --- 末步：集合论一侧的归约 ---
NP = arr(Nat, Prop)
def STN(P_): return pi(Nat, lambda k: arr(nn(P_(k)), P_(k)))
setOf = Def('setOf', lam(NP, lambda P_: vm(Sub(Nat, P_), lam(Sub(Nat, P_), lambda s: num(val(Nat, P_, s))))))
Q_eq = ThmN('Q_eq', Nat, Nat, lambda m, n: Iff(eqV(num(m), num(n)), eq(m, n)), lambda m, n: iffI(eqV(num(m), num(n)), eq(m, n), lambda h: num_inj(m, n, h), lambda h: tr(h, lambda n: eqV(num(m), num(n)), v_refl(num(m)))))
Q_mem = ThmN('Q_mem', NP, lambda P_: STN(P_), Nat, lambda P_, hs, k: Iff(memV(num(k), setOf(P_)), P_(k)), lambda P_, hs, k: iffI(memV(num(k), setOf(P_)), P_(k),
    lambda h: hs(k, bind(open_(h, num(k), setOf(P_)), nn(P_(k)), lambda s, e: nnI(tr(sym(num_inj(k, val(Nat, P_, s), e)), lambda k: P_(k), prop(Nat, P_, s))))), lambda h: mI(num(k), setOf(P_), C('Sub.mk')(Nat, P_, k, h), v_refl(num(k)))))
Q_num = ThmN('Q_num', PV, INV, lambda A_, hi: STB(A_), lambda A_, hi, hs: Iff(pi(Vt, lambda x: arr(memV(x, omV), A_(x))), pi(Nat, lambda n: A_(num(n)))), lambda A_, hi, hs: iffI(pi(Vt, lambda x: arr(memV(x, omV), A_(x))), pi(Nat, lambda n: A_(num(n))),
    lambda h: lam(Nat, lambda n: h(num(n), omI(num(n), n, v_refl(num(n))))), lambda h: lamN(Vt, lambda x: memV(x, omV), lambda x, m: hs(x, bind(omE(m, x), nn(A_(x)), lambda n, e: nnI(hi(num(n), x, v_symm(x, num(n), e), h(n))))))))
def _Qset(B_, hi):
    l, r = pi(Vt, lambda x: arr(memV(x, powV(omV)), B_(x))), pi(NP, lambda P_: arr(STN(P_), B_(setOf(P_))))
    f = lambda h: lamN(NP, lambda P_: STN(P_), lambda P_, hs: h(setOf(P_), mpr(mem_pow(setOf(P_), omV), lamN(Vt, lambda w: memV(w, setOf(P_)), lambda w, m: bind(open_(m, w, setOf(P_)), memV(w, omV), lambda s, e: omI(w, val(Nat, P_, s), e))))))
    def g(h):
        def body(x, m):
            P_ = lam(Nat, lambda k: memV(num(k), x)); hs = lam(Nat, lambda k: m_stab(num(k), x)); sub = mp(mem_pow(x, omV), m)
            a = lambda z, m: bind(open_(m, z, setOf(P_)), memV(z, x), lambda s, e: m_left(num(val(Nat, P_, s)), z, x, v_symm(z, num(val(Nat, P_, s)), e), prop(Nat, P_, s)))
            b = lambda z, m: bind(omE(sub(z, m), z), memV(z, setOf(P_)), lambda n, e: mI(z, setOf(P_), C('Sub.mk')(Nat, P_, n, m_left(z, num(n), x, e, m)), e))
            return hi(setOf(P_), x, ext_iff(setOf(P_), x, a, b), h(P_, hs))
        return lamN(Vt, lambda x: memV(x, powV(omV)), body)
    return iffI(l, r, f, g)
Q_set = ThmN('Q_set', PV, INV, lambda B_, hi: Iff(pi(Vt, lambda x: arr(memV(x, powV(omV)), B_(x))), pi(NP, lambda P_: arr(STN(P_), B_(setOf(P_))))), _Qset)
