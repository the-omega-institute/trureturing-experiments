"""第 2.7 节（续）：编码（v 用标签 0，原子用标签 1），四条输出性质，(N0)–(N3)。"""
from gam3 import *

cdG = Def('cdG', lam(Gx, lambda a: grec(lambda _: Nat, Z, lambda a, b, n, r, x, y, z: su(cpair(Z, cpair(x, cpair(y, cpair(n, z))))), lambda x: su(cpair(one_, kX(x))), a)))
def dbody(ih, p):                                # p = unp m
    q = unp(ps(p)); s = unp(ps(q)); t = unp(ps(s))
    return natrec(lambda _: Gx, Vg(ih(pf(q)), ih(pf(s)), pf(t), ih(ps(t))), lambda _, __: Ag(dX(ps(p))), pf(p))
dcFG = Def('dcFG', lam(Nat, lambda k: natrec(lambda _: arr(Nat, Gx), lam(Nat, lambda _: Og), lambda k, ih: lam(Nat, lambda m: natrec(lambda _: Gx, Og, lambda m2, _: dbody(ih, unp(m2)), m)), k)))
dcG = Def('dcG', lam(Nat, lambda n: dcFG(n, n)))
DCP = lambda a: pi(Nat, lambda k: arr(LE(cdG(a), k), eq(dcFG(k, cdG(a)), a)))
def _dcG(a):
    def v(a, b, n, r, ha, hb, hr):
        X3 = cpair(n, cdG(r)); X2_ = cpair(cdG(b), X3); X1_ = cpair(cdG(a), X2_); M = cpair(Z, X1_)
        def body(k, l):
            D_ = lambda x: dcFG(k, x); l1 = le_trans(X1_, M, k, le_cp2(Z, X1_), l); l2 = le_trans(X2_, X1_, k, le_cp2(cdG(a), X2_), l1); l3 = le_trans(X3, X2_, k, le_cp2(cdG(b), X3), l2)
            s0 = cong(lambda p: dbody(dcFG(k), p), unp_cp(Z, X1_))
            s1 = cong(lambda q: Vg(D_(pf(q)), D_(pf(unp(ps(q)))), pf(unp(ps(unp(ps(q))))), D_(ps(unp(ps(unp(ps(q))))))), unp_cp(cdG(a), X2_))
            s2 = cong(lambda s: Vg(D_(cdG(a)), D_(pf(s)), pf(unp(ps(s))), D_(ps(unp(ps(s))))), unp_cp(cdG(b), X3))
            s3_ = cong(lambda t: Vg(D_(cdG(a)), D_(cdG(b)), pf(t), D_(ps(t))), unp_cp(n, cdG(r)))
            s4 = cong(lambda x: Vg(x, D_(cdG(b)), n, D_(cdG(r))), ha(k, le_trans(cdG(a), X1_, k, le_cp1(cdG(a), X2_), l1)))
            s5 = cong(lambda x: Vg(a, x, n, D_(cdG(r))), hb(k, le_trans(cdG(b), X2_, k, le_cp1(cdG(b), X3), l2)))
            s6 = cong(lambda x: Vg(a, b, n, x), hr(k, le_trans(cdG(r), X3, k, le_cp2(n, cdG(r)), l3)))
            return trans(s0, trans(s1, trans(s2, trans(s3_, trans(s4, trans(s5, s6))))))
        return withk(M, lambda k: eq(dcFG(k, cdG(Vg(a, b, n, r))), Vg(a, b, n, r)), body)
    at = lambda x: withk(cpair(one_, kX(x)), lambda k: eq(dcFG(k, cdG(Ag(x))), Ag(x)), lambda k, l: trans(cong(lambda p: dbody(dcFG(k), p), unp_cp(one_, kX(x))), cong(lambda y: Ag(y), hX3(x))))
    return grec(DCP, lamN(Nat, lambda k: LE(cdG(Og), k), lambda k, _: natrec(lambda k: eq(dcFG(k, Z), Og), rfl(Og), lambda k, _: rfl(Og), k)), v, at, a)
dcG_cd = ThmN('dcG_cd', Gx, DCP, _dcG)

# --- 输出性质，与输入性质同一形式 ---
OUTG = props(Gx, cmpG, cdG, dcG, Rg)
GY1 = Thm('GY1', OUTG[0], lamN(Gx, Gx, lambda x, y: geq(add(szg(x), szg(y)), x, y)))
GY2 = Thm('GY2', OUTG[1], lam(Gx, lambda a: grefl(a, add(szg(a), szg(a)), leI(szg(a), add(szg(a), szg(a)), szg(a), rfl(add(szg(a), szg(a)))))))
GY3 = Thm('GY3', OUTG[2], lam(Gx, lambda a: dcG_cd(a, cdG(a), leI(cdG(a), cdG(a), Z, rfl(cdG(a))))))
def toRk(y, a, h): return mkRk(y, a, pr1(h), pr1(pr2(h)), add(szg(y), szg(a)), pr2(pr2(h)))
GY4 = Thm('GY4', OUTG[3], lam(Gx, lambda a: accE(Gx, Rk, lambda a: AccT(Gx, Rg, a), lambda a, ih: accI(Gx, Rg, a, lambda y, h: ih(y, toRk(y, a, h))), a, gAll(a))))

# --- 层记号系统 ---
ixg = Def('ixg', lam(Nat, lambda n: band(eqb(cdG(dcG(n)), n), png(dcG(n)))))
ltg = Def('ltg', lamN(Nat, Nat, lambda m, n: band(ixg(m), band(ixg(n), isLt(cmpG(dcG(m), dcG(n)))))))
# 类别：先由 kdG 看末项；算得 1 而 pdg n ≺ n 不成立时改成 3（空层）。于是 (N2) 直接来自类别的定义，写法同命题 11.2。
gk = Def('gk', lam(Nat, lambda k: natrec(lambda _: Nat, Z, lambda j, _: natrec(lambda _: Nat, su(su(su(Z))), lambda i, _: su(su(i)), j), k)))      # 0 ↦ 0，1 ↦ 3，其余不变
kf = Def('kf', lamN(Bool, Nat, lambda b, k: boolrec(lambda _: Nat, gk(k), k, b)))
gk_ne = ThmN('gk_ne', Nat, lambda k: eq(gk(k), one_), lambda k, h: F, lambda k, h: natrec(lambda k: arr(eq(gk(k), one_), F), lam(eq(gk(Z), one_), lambda h: succ_ne_zero(Z, sym(h))),
    lambda j, _: natrec(lambda j: arr(eq(gk(su(j)), one_), F), lam(eq(gk(one_), one_), lambda h: succ_ne_zero(one_, cong(lambda x: pred(x), h))), lambda i, _: lam(eq(gk(su(su(i))), one_), lambda h: succ_ne_zero(i, cong(lambda x: pred(x), h))), j), k)(h))
kfix = ThmN('kfix', Bool, Nat, lambda b, k: eq(kf(b, k), one_), lambda b, k, h: eq(b, tt), lambda b, k, h: boolrec(lambda b: arr(eq(kf(b, k), one_), eq(b, tt)),
    lam(eq(kf(ff, k), one_), lambda h: bot(gk_ne(k, h), eq(ff, tt))), lam(eq(kf(tt, k), one_), lambda h: rfl(tt)), b)(h))
pdg = Def('pdg', lam(Nat, lambda n: cdG(pdG(dcG(n))))); kdg = Def('kdg', lam(Nat, lambda n: kf(ltg(pdg(n), n), kdG(dcG(n)))))
ixg_cd = ThmN('ixg_cd', Gx, lambda a: arr(pT(a), eq(ixg(cdG(a)), tt)), lambda a: lam(pT(a), lambda h:
    ascribe(tr(sym(GY3(a)), lambda x: eq(band(eqb(cdG(x), cdG(a)), png(x)), tt), bnd(eqb_refl(cdG(a)), h)), eq(ixg(cdG(a)), tt))))
G0a = Thm('G0a', eq(ixg(Z), tt), rfl(tt)); G0b = Thm('G0b', eq(kdg(Z), Z), rfl(Z))
RnG = lam(Nat, lambda q: lam(Nat, lambda p: eq(ltg(q, p), tt)))
def _G1(p):
    M = lambda a: pi(Nat, lambda p: arr(eq(dcG(p), a), C('Acc', 1)(Nat, RnG, p)))
    def minor(a, ih):
        def f(p, e):
            def g(q, h):
                c = isLt(cmpG(dcG(q), dcG(p))); h = ascribe(h, eq(ltg(q, p), tt)); h1 = b1(ixg(q), band(ixg(p), c), h); h2 = b2(ixg(q), band(ixg(p), c), h)
                Rq = ascribe(conj(b2(eqb(cdG(dcG(q)), q), png(dcG(q)), h1), conj(b2(eqb(cdG(dcG(p)), p), png(dcG(p)), b1(ixg(p), c, h2)), isLt1(cmpG(dcG(q), dcG(p)), b2(ixg(p), c, h2)))), Rg(dcG(q), dcG(p)))
                return ih(dcG(q), tr(e, lambda a: Rg(dcG(q), a), Rq))(q, rfl(dcG(q)))
            return accI(Nat, RnG, p, g)
        return lamN(Nat, lambda p: eq(dcG(p), a), f)
    return accE(Gx, Rg, M, minor, dcG(p), GY4(dcG(p)))(p, rfl(dcG(p)))
G1 = ThmN('G1', Nat, lambda p: C('Acc', 1)(Nat, RnG, p), _G1)
def _G2(p, h, k): return kfix(ltg(pdg(p), p), kdG(dcG(p)), k)
G2 = ThmN('G2', Nat, lambda p: eq(ixg(p), tt), lambda p, h: eq(kdg(p), one_), lambda p, h, k: eq(ltg(pdg(p), p), tt), _G2)
G3a = Thm('G3a', eq(ixg(one_), tt), rfl(tt)); G3b = Thm('G3b', eq(kdg(one_), one_), rfl(one_)); G3c = Thm('G3c', eq(pdg(one_), Z), rfl(Z))
