"""第 4 节：论域、eqv、mem、Lv、toNat、标签函数，以及它们的稳定与替换。"""
from tower import *

DL = Def('DL', sumN(Ly)); D = Def('D', cC(DL))
SD = Def('SD', lam(D, lambda a: cS(DL, a))); eqv = Def('eqv', lam(D, lambda a: lam(D, lambda b: cE(DL, a, b))))
f1 = Def('f1', lam(D, lambda a: fst(Ly, a))); f2 = Def('f2', lam(D, lambda a: snd(Ly, a)), pi(D, lambda a: cC(Ly(f1(a)))))
def dp(n, v): return pair(Ly, n, v)
def dcase(mot, k, a): return sigrec(Ly, 0, mot, k, a)
eqv_refl = Thm('eqv_refl', pi(D, lambda a: eqv(a, a)), lam(D, lambda a: rE(DL, a)))
eqv_symm = Thm('eqv_symm', pi(D, lambda a: pi(D, lambda b: arr(eqv(a, b), eqv(b, a)))), lam(D, lambda a: lam(D, lambda b: sE(DL, a, b))))
eqv_trans = Thm('eqv_trans', pi(D, lambda a: pi(D, lambda b: pi(D, lambda c: arr(eqv(a, b), eqv(b, c), eqv(a, c))))),
                lam(D, lambda a: lam(D, lambda b: lam(D, lambda c: tE(DL, a, b, c)))))
eqv_stab = Thm('eqv_stab', pi(D, lambda a: pi(D, lambda b: arr(SD(a), SD(b), nn(eqv(a, b)), eqv(a, b)))), lam(D, lambda a: lam(D, lambda b: stE(DL, a, b))))
def eqvE(mot, k): return sume_elim(Ly, mot, k)
eqv_fst = Thm('eqv_fst', pi(D, lambda a: pi(D, lambda b: arr(eqv(a, b), eq(f1(a), f1(b))))), lam(D, lambda a: lam(D, lambda b: lam(eqv(a, b), lambda h:
    exE(h, eq(f1(a), f1(b)), lambda e, _: e)))))

# --- 属于 ---
def memT(a, b, hp, h): return dn(f1(b), hp, f2(b), trF(Ly, f1(a), pd(f1(b)), h, f2(a)))
def MEM(a, b): return Ex(Sc(f1(b)), lambda hp: Ex(eq(f1(a), pd(f1(b))), lambda h: memT(a, b, hp, h)))
mem = Def('mem', lam(D, lambda a: lam(D, lambda b: MEM(a, b))))
def memI(a, b, hp, h, m):
    return ascribe(exI(Sc(f1(b)), lambda hp: Ex(eq(f1(a), pd(f1(b))), lambda h: memT(a, b, hp, h)), hp,
                       exI(eq(f1(a), pd(f1(b))), lambda h: memT(a, b, hp, h), h, m)), mem(a, b))
def memE(h, goal, k): return exE(h, goal, lambda hp, r: exE(r, goal, lambda e, m: k(hp, e, m)))
M0 = Thm('M0', psc(lambda p, hp: pi(cC(Ly(p)), lambda X: pi(cC(Ly(pd(p))), lambda v: Iff(mem(dp(pd(p), v), dp(p, X)), dn(p, hp, X, v))))),
    lsc(lambda p, hp: lam(cC(Ly(p)), lambda X: lam(cC(Ly(pd(p))), lambda v: iffI(mem(dp(pd(p), v), dp(p, X)), dn(p, hp, X, v),
        lambda h: memE(h, dn(p, hp, X, v), lambda hp2, e, m: tr(trF_self(Ly, pd(p), e, v), lambda w: dn(p, hp, X, w), m)),
        lambda m: memI(dp(pd(p), v), dp(p, X), hp, rfl(pd(p)), m))))))
S_tr = Thm('S_tr', pi(Nat, lambda m: pi(Nat, lambda n: pi(eq(m, n), lambda h: pi(cC(Ly(m)), lambda x: arr(cS(Ly(m), x), cS(Ly(n), trF(Ly, m, n, h, x))))))),
    lam(Nat, lambda m: lam(Nat, lambda n: lam(eq(m, n), lambda h: lam(cC(Ly(m)), lambda x: lam(cS(Ly(m), x), lambda s:
        J(h, lambda n, h: cS(Ly(n), trF(Ly, m, n, h, x)), s)))))))
def clauses(p, hp, X, s): return ascribe(mp(K1(p, hp, X), s), cS(powL(Ly(pd(p))), dn(p, hp, X)))
def c3(p, hp, X, s): return ascribe(clauses(p, hp, X, s), And(cl1(Ly(pd(p)), dn(p, hp, X)), And(cl2(Ly(pd(p)), dn(p, hp, X)), cl3(Ly(pd(p)), dn(p, hp, X)))))
def scEM(p):                                     # Sc p ∨ ¬ Sc p
    g = Or(Sc(p), Not(Sc(p)))
    A1, A2 = eq(ix(p), tt), eq(kd(p), one)
    no = lambda f: inr(Sc(p), Not(Sc(p)), lam(Sc(p), f))
    return orE(bem(ix(p)), g, lambda h1: orE(natEM(kd(p), one), g, lambda h2: inl(Sc(p), Not(Sc(p)), ascribe(conj(h1, h2), Sc(p))),
        lambda n2: no(lambda s: n2(pr2(s)))), lambda n1: no(lambda s: n1(pr1(s))))
def _mstab(a, b, sa, sb, h):
    g = mem(a, b)
    def yes(hp):
        def yes2(e):
            x = trF(Ly, f1(a), pd(f1(b)), e, f2(a)); q = dn(f1(b), hp, f2(b), x)
            s = S_tr(f1(a), pd(f1(b)), e, f2(a), sa)
            m = pr1(pr2(c3(f1(b), hp, f2(b), sb)))(x, s, lam(Not(q), lambda nx: h(lam(g, lambda k: memE(k, F, lambda hp2, e2, m2: nx(m2))))))
            return memI(a, b, hp, e, m)
        return orE(natEM(f1(a), pd(f1(b))), g, yes2, lambda ne: bot(h(lam(g, lambda k: memE(k, F, lambda hp2, e2, m2: ne(e2)))), g))
    return orE(scEM(f1(b)), g, yes, lambda ns: bot(h(lam(g, lambda k: memE(k, F, lambda hp2, e2, m2: ns(hp2)))), g))
mem_stab = Thm('mem_stab', pi(D, lambda a: pi(D, lambda b: arr(SD(a), SD(b), nn(mem(a, b)), mem(a, b)))),
    lam(D, lambda a: lam(D, lambda b: lam(SD(a), lambda sa: lam(SD(b), lambda sb: lam(nn(mem(a, b)), lambda h: _mstab(a, b, sa, sb, h)))))))
def _mright(a):
    def k(n, X, Y, e):
        g = mem(a, dp(n, Y))
        return lam(SD(a), lambda sa: lam(mem(a, dp(n, X)), lambda h: memE(h, g, lambda hp, e1, m:
            memI(a, dp(n, Y), hp, e1, mp(mp(K2(n, hp, X, Y), e)(trF(Ly, f1(a), pd(n), e1, f2(a)), S_tr(f1(a), pd(n), e1, f2(a), sa)), m)))))
    return k
mem_right = Thm('mem_right', pi(D, lambda a: pi(D, lambda b: pi(D, lambda b2: arr(SD(a), mem(a, b), eqv(b, b2), mem(a, b2))))),
    lam(D, lambda a: lam(D, lambda b: lam(D, lambda b2: lam(SD(a), lambda sa: lam(mem(a, b), lambda h: lam(eqv(b, b2), lambda e:
        eqvE(lambda b, b2: arr(SD(a), mem(a, b), mem(a, b2)), _mright(a))(b, b2, e)(sa, h))))))))
def _mleft(b):
    def k(n, x, y, e):                           # 同一层 n 上的 x、y
        A, B = dp(n, x), dp(n, y); g = mem(B, b)
        def body(sx, sy, sb, h):
            def go(hp, e1, m):                   # e1 : n = pd (f1 b)
                w = lambda z: trF(Ly, n, pd(f1(b)), e1, z)
                R = J(e1, lambda n2, e1: cE(Ly(n2), trF(Ly, n, n2, e1, x), trF(Ly, n, n2, e1, y)), e)
                m2 = pr2(pr2(c3(f1(b), hp, f2(b), sb)))(w(x), w(y), S_tr(n, pd(f1(b)), e1, x, sx), S_tr(n, pd(f1(b)), e1, y, sy), R, m)
                return memI(B, b, hp, e1, m2)
            return memE(h, g, go)
        return lam(SD(A), lambda sx: lam(SD(B), lambda sy: lam(SD(b), lambda sb: lam(mem(A, b), lambda h: body(sx, sy, sb, h)))))
    return k
mem_left = Thm('mem_left', pi(D, lambda a: pi(D, lambda a2: pi(D, lambda b: arr(SD(a), SD(a2), SD(b), mem(a, b), eqv(a, a2), mem(a2, b))))),
    lam(D, lambda a: lam(D, lambda a2: lam(D, lambda b: lam(SD(a), lambda s1: lam(SD(a2), lambda s2: lam(SD(b), lambda sb: lam(mem(a, b), lambda h: lam(eqv(a, a2), lambda e:
        eqvE(lambda a, a2: arr(SD(a), SD(a2), SD(b), mem(a, b), mem(a2, b)), _mleft(b))(a, a2, e)(s1, s2, sb, h))))))))))

# --- 自然数 ---
toNatTy = Def('toNatTy', lam(Nat, lambda p: natrec(lambda p: arr(cC(Ly(p)), Nat), lam(Nat, lambda n: n), lambda k, _: lam(cC(Ly(su(k))), lambda _: Z), p)))
toNat = Def('toNat', lam(D, lambda a: toNatTy(f1(a), f2(a))))
natD = Def('natD', lam(Nat, lambda n: dp(Z, n)), arr(Nat, D)); zeroD = Def('zeroD', natD(Z))
succD = Def('succD', lam(D, lambda a: natD(su(toNat(a)))))
IsNat = Def('IsNat', lam(D, lambda a: eq(f1(a), Z)))
Thm('DF5', pi(Nat, lambda n: eq(toNat(natD(n)), n)), lam(Nat, lambda n: rfl(n)))
Thm('DF_SD', pi(Nat, lambda n: SD(natD(n))), lam(Nat, lambda n: triv))
toNat_cong = Thm('toNat_cong', pi(D, lambda a: pi(D, lambda b: arr(eqv(a, b), eq(toNat(a), toNat(b))))), lam(D, lambda a: lam(D, lambda b: lam(eqv(a, b), lambda h:
    eqvE(lambda a, b: eq(toNat(a), toNat(b)), lambda n, x, y, e: natrec(lambda n: pi(cC(Ly(n)), lambda x: pi(cC(Ly(n)), lambda y: arr(cE(Ly(n), x, y), eq(toNat(dp(n, x)), toNat(dp(n, y)))))),
        lam(cC(Ly(Z)), lambda x: lam(cC(Ly(Z)), lambda y: lam(cE(Ly(Z), x, y), lambda e: ascribe(e, eq(toNat(dp(Z, x)), toNat(dp(Z, y))))))),
        lambda k, _: lam(cC(Ly(su(k))), lambda x: lam(cC(Ly(su(k))), lambda y: lam(cE(Ly(su(k)), x, y), lambda e: rfl(Z)))), n)(x, y, e))(a, b, h)))))
nat_norm = Thm('nat_norm', pi(D, lambda a: arr(IsNat(a), eq(natD(toNat(a)), a))), lam(D, lambda a: dcase(lambda a: arr(IsNat(a), eq(natD(toNat(a)), a)),
    lambda n, x: lam(IsNat(dp(n, x)), lambda h: J(sym(h), lambda n, e: pi(cC(Ly(n)), lambda x: eq(natD(toNat(dp(n, x))), dp(n, x))), lam(cC(Ly(Z)), lambda x: rfl(dp(Z, x))))(x)), a)))
def natE(a, b): return Iff(eq(toNat(a), toNat(b)), eqv(a, b))
eqv_nat_iff = Thm('eqv_nat_iff', pi(D, lambda a: pi(D, lambda b: arr(IsNat(a), IsNat(b), natE(a, b)))), lam(D, lambda a: lam(D, lambda b: lam(IsNat(a), lambda ha: lam(IsNat(b), lambda hb:
    iffI(eq(toNat(a), toNat(b)), eqv(a, b), lambda h: tr(nat_norm(a, ha), lambda w: eqv(w, b), tr(nat_norm(b, hb), lambda w: eqv(natD(toNat(a)), w),
        tr(h, lambda m: eqv(natD(toNat(a)), natD(m)), eqv_refl(natD(toNat(a)))))), lambda h: toNat_cong(a, b, h)))))))
Lv = Def('Lv', lam(D, lambda a: lam(D, lambda k: And(IsNat(k), eq(f1(a), toNat(k))))))
Lv_stab = Thm('Lv_stab', pi(D, lambda a: pi(D, lambda k: arr(nn(Lv(a, k)), Lv(a, k)))), lam(D, lambda a: lam(D, lambda k: lam(nn(Lv(a, k)), lambda h: ascribe(conj(
    stab_em(natEM(f1(k), Z), eq(f1(k), Z), lam(Not(eq(f1(k), Z)), lambda n: h(lam(Lv(a, k), lambda l: n(pr1(l)))))),
    stab_em(natEM(f1(a), toNat(k)), eq(f1(a), toNat(k)), lam(Not(eq(f1(a), toNat(k))), lambda n: h(lam(Lv(a, k), lambda l: n(pr2(l))))))), Lv(a, k))))))
Lv_cong = Thm('Lv_cong', pi(D, lambda a: pi(D, lambda a2: pi(D, lambda k: pi(D, lambda k2: arr(eqv(a, a2), eqv(k, k2), Lv(a, k), Lv(a2, k2)))))),
    lam(D, lambda a: lam(D, lambda a2: lam(D, lambda k: lam(D, lambda k2: lam(eqv(a, a2), lambda ea: lam(eqv(k, k2), lambda ek: lam(Lv(a, k), lambda h:
        ascribe(conj(trans(sym(eqv_fst(k, k2, ek)), pr1(h)), trans(sym(eqv_fst(a, a2, ea)), trans(pr2(h), toNat_cong(k, k2, ek)))), Lv(a2, k2))))))))))

# --- 标签函数 ---
is2 = Def('is2', lam(Nat, lambda k: natrec(lambda _: Bool, ff, lambda a, _: natrec(lambda _: Bool, ff, lambda b, _: natrec(lambda _: Bool, tt, lambda c, _: ff, b), a), k)))
band = C('band') if 'band' in ENV else Def('band', lam(Bool, lambda a: lam(Bool, lambda b: boolrec(lambda _: Bool, ff, b, a))))
band1 = Thm('band1', pi(Bool, lambda a: pi(Bool, lambda b: arr(eq(band(a, b), tt), eq(a, tt)))), lam(Bool, lambda a: lam(Bool, lambda b:
    boolrec(lambda a: arr(eq(band(a, b), tt), eq(a, tt)), lam(eq(band(ff, b), tt), lambda h: h), lam(eq(band(tt, b), tt), lambda h: rfl(tt)), a))))
band2 = Thm('band2', pi(Bool, lambda a: pi(Bool, lambda b: arr(eq(band(a, b), tt), eq(b, tt)))), lam(Bool, lambda a: lam(Bool, lambda b:
    boolrec(lambda a: arr(eq(band(a, b), tt), eq(b, tt)), lam(eq(band(ff, b), tt), lambda h: bot(tf(sym(h)), eq(b, tt))), lam(eq(band(tt, b), tt), lambda h: h), a))))
band3 = Thm('band3', pi(Bool, lambda a: pi(Bool, lambda b: arr(eq(a, tt), eq(b, tt), eq(band(a, b), tt)))), lam(Bool, lambda a: lam(Bool, lambda b: lam(eq(a, tt), lambda h: lam(eq(b, tt), lambda k:
    trans(cong(lambda a: band(a, b), h), k))))))
def _is2(k):
    bad = lambda t: lam(eq(ff, tt), lambda h: bot(tf(sym(h)), eq(t, two)))
    m = lambda k: arr(eq(is2(k), tt), eq(k, two))
    return natrec(m, bad(Z), lambda a, _: natrec(lambda a: m(su(a)), bad(one), lambda b, _: natrec(lambda b: m(su(su(b))), lam(eq(tt, tt), lambda _: rfl(two)), lambda c, _: bad(su(su(su(c)))), b), a), k)
is2_1 = Thm('is2_1', pi(Nat, lambda k: arr(eq(is2(k), tt), eq(k, two))), lam(Nat, _is2))
cnd = Def('cnd', lam(Nat, lambda n: lam(Nat, lambda q: band(ix(n), band(is2(kd(n)), lt(q, n))))))
def cn1(n, q, h): return ascribe(conj(band1(ix(n), band(is2(kd(n)), lt(q, n)), h), is2_1(kd(n), band1(is2(kd(n)), lt(q, n), band2(ix(n), band(is2(kd(n)), lt(q, n)), h)))), Lm(n))
def cn2(n, q, h): return band2(is2(kd(n)), lt(q, n), band2(ix(n), band(is2(kd(n)), lt(q, n)), h))
def cn3(n, q, hp, hq): return ascribe(band3(ix(n), band(is2(kd(n)), lt(q, n)), pr1(hp), band3(is2(kd(n)), lt(q, n), cong(lambda k: is2(k), pr2(hp)), hq)), eq(cnd(n, q), tt))
def IOT(n, a, b, e):
    c = cnd(n, f1(a)); M = lam(Bool, lambda b: arr(eq(c, b), D))
    return C('Bool.rec', 1)(M, lam(eq(c, ff), lambda _: zeroD), lam(eq(c, tt), lambda h: dp(n, inj(n, cn1(n, f1(a), h), f1(a), cn2(n, f1(a), h), f2(a)))), b, e)
iot = Def('iot', lam(Nat, lambda n: lam(D, lambda a: IOT(n, a, cnd(n, f1(a)), rfl(cnd(n, f1(a)))))))
I1 = Thm('I1', plm(lambda n, hp: pi(Nat, lambda q: pi(eq(lt(q, n), tt), lambda hq: pi(cC(Ly(q)), lambda v: eq(iot(n, dp(q, v)), dp(n, inj(n, hp, q, hq, v))))))),
    llm(lambda n, hp: lam(Nat, lambda q: lam(eq(lt(q, n), tt), lambda hq: lam(cC(Ly(q)), lambda v:
        boolrec(lambda b: pi(eq(cnd(n, q), b), lambda e: eq(IOT(n, dp(q, v), b, e), dp(n, inj(n, hp, q, hq, v)))),
            lam(eq(cnd(n, q), ff), lambda e: bot(tf(trans(sym(cn3(n, q, hp, hq)), e)), eq(IOT(n, dp(q, v), ff, e), dp(n, inj(n, hp, q, hq, v))))),
            lam(eq(cnd(n, q), tt), lambda e: rfl(dp(n, inj(n, hp, q, hq, v)))), cnd(n, q))(rfl(cnd(n, q))))))))
I0 = Thm('I0', pi(Nat, lambda n: pi(Nat, lambda q: pi(cC(Ly(q)), lambda v: arr(eq(cnd(n, q), ff), eq(iot(n, dp(q, v)), zeroD))))),
    lam(Nat, lambda n: lam(Nat, lambda q: lam(cC(Ly(q)), lambda v: lam(eq(cnd(n, q), ff), lambda h:
        boolrec(lambda b: pi(eq(cnd(n, q), b), lambda e: eq(IOT(n, dp(q, v), b, e), zeroD)), lam(eq(cnd(n, q), ff), lambda e: rfl(zeroD)),
            lam(eq(cnd(n, q), tt), lambda e: bot(tf(trans(sym(e), h)), eq(IOT(n, dp(q, v), tt, e), zeroD))), cnd(n, q))(rfl(cnd(n, q))))))))
iotaD = Def('iotaD', lam(D, lambda l: lam(D, lambda a: iot(toNat(l), a))))
def _sdiot(n):
    def on(q, v):
        g = lambda w: SD(w); A = dp(q, v)
        def body(s): return orE(bool_cases(cnd(n, q)), SD(iot(n, A)),
            lambda h: tr(sym(I1(n, cn1(n, q, h), q, cn2(n, q, h), v)), g, mpr(J2(n, cn1(n, q, h), q, cn2(n, q, h), v), s)),
            lambda h: tr(sym(I0(n, q, v, h)), g, triv))
        return lam(SD(A), body)
    return on
SD_iot = Thm('SD_iot', pi(Nat, lambda n: pi(D, lambda a: arr(SD(a), SD(iot(n, a))))), lam(Nat, lambda n: lam(D, lambda a: dcase(lambda a: arr(SD(a), SD(iot(n, a))), _sdiot(n), a))))
def _iotc(n):
    def k(q, x, y, e):
        g = eqv(iot(n, dp(q, x)), iot(n, dp(q, y)))
        def yes(h):
            hp, hq = cn1(n, q, h), cn2(n, q, h)
            r = same(Ly, n, inj(n, hp, q, hq, x), inj(n, hp, q, hq, y), mpr(J3(n, hp, q, hq, x, q, hq, y), same(Ly, q, x, y, e)))
            return tr(sym(I1(n, hp, q, hq, x)), lambda w: eqv(w, iot(n, dp(q, y))), tr(sym(I1(n, hp, q, hq, y)), lambda w: eqv(dp(n, inj(n, hp, q, hq, x)), w), r))
        def no(h): return tr(sym(I0(n, q, x, h)), lambda w: eqv(w, iot(n, dp(q, y))), tr(sym(I0(n, q, y, h)), lambda w: eqv(zeroD, w), eqv_refl(zeroD)))
        return orE(bool_cases(cnd(n, q)), g, yes, no)
    return k
iot_cong = Thm('iot_cong', pi(Nat, lambda n: pi(D, lambda a: pi(D, lambda b: arr(eqv(a, b), eqv(iot(n, a), iot(n, b)))))), lam(Nat, lambda n: lam(D, lambda a: lam(D, lambda b: lam(eqv(a, b), lambda h:
    eqvE(lambda a, b: eqv(iot(n, a), iot(n, b)), _iotc(n))(a, b, h))))))
iotaD_cong = Thm('iotaD_cong', pi(D, lambda l: pi(D, lambda l2: pi(D, lambda a: pi(D, lambda b: arr(eqv(l, l2), eqv(a, b), eqv(iotaD(l, a), iotaD(l2, b))))))),
    lam(D, lambda l: lam(D, lambda l2: lam(D, lambda a: lam(D, lambda b: lam(eqv(l, l2), lambda el: lam(eqv(a, b), lambda e:
        tr(toNat_cong(l, l2, el), lambda n: eqv(iotaD(l, a), iot(n, b)), iot_cong(toNat(l), a, b, e)))))))))
