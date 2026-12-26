"""第 2 节：ε₀ 记号的比较、范式、可达性、类别与前驱、编码，以及 (N0)–(N3)。"""
from lib import *

add_ind('Cp', 0, 0, lambda: Type, [(c, lambda: C('Cp')) for c in ('cl', 'ce', 'cg')])
Cp, cl, ce, cg = C('Cp'), C('cl'), C('ce'), C('cg')
Cn = C('Cn')
add_ind('Cn', 0, 0, lambda: Type, [('Cn.o', lambda: Cn), ('Cn.w', lambda: arr(Cn, Nat, Cn, Cn))])
O, W = C('Cn.o'), C('Cn.w')
def cprec(mot, l, e, g, x):
    M = lam(Cp, mot); return C('Cp.rec', sortof(M(ce)))(M, l, e, g, x)
def cnrec(mot, o, w, a):                         # w(e, n, r, ihe, ihr)
    M = lam(Cn, mot); return C('Cn.rec', sortof(M(O)))(M, o, lamN(Cn, Nat, Cn, lambda e, n, r: mot(e), lambda e, n, r, h: mot(r), w), a)
def cncase(mot, o, w, a): return cnrec(mot, o, lambda e, n, r, h1, h2: w(e, n, r), a)
thn = Def('thn', lamN(Cp, Cp, lambda x, y: cprec(lambda _: Cp, cl, y, cg, x)))
cmpN = Def('cmpN', lam(Nat, lambda a: natrec(lambda _: arr(Nat, Cp), lam(Nat, lambda b: natrec(lambda _: Cp, ce, lambda k, _: cl, b)),
    lambda a, ih: lam(Nat, lambda b: natrec(lambda _: Cp, cg, lambda k, _: ih(k), b)), a)))
cmp = Def('cmp', lam(Cn, lambda a: cnrec(lambda _: arr(Cn, Cp), lam(Cn, lambda b: cncase(lambda _: Cp, ce, lambda e, n, r: cl, b)),
    lambda e, n, r, he, hr: lam(Cn, lambda b: cncase(lambda _: Cp, cg, lambda e2, n2, r2: thn(he(e2), thn(cmpN(n, n2), hr(r2))), b)), a)))
isLt = Def('isLt', lam(Cp, lambda x: cprec(lambda _: Bool, tt, ff, ff, x)))
isEq = Def('isEq', lam(Cp, lambda x: cprec(lambda _: Bool, ff, tt, ff, x)))
band = ENV.get('band') and C('band') or Def('band', lam(Bool, lambda a: lam(Bool, lambda b: boolrec(lambda _: Bool, ff, b, a))))
hd = Def('hd', lamN(Cn, Cn, lambda r, e: cncase(lambda _: Bool, tt, lambda e2, n, r2: isLt(cmp(e2, e)), r)))
nf = Def('nf', lam(Cn, lambda a: cnrec(lambda _: Bool, tt, lambda e, n, r, he, hr: band(he, band(hr, hd(r, e))), a)))
R = Def('R', lamN(Cn, Cn, lambda a, b: And(eq(nf(a), tt), And(eq(nf(b), tt), eq(cmp(a, b), cl)))))

# --- 布尔与 Cp 的小引理 ---
b1 = ThmN('b1', Bool, Bool, lambda a, b: eq(band(a, b), tt), lambda a, b, h: eq(a, tt), lambda a, b, h:
    boolrec(lambda a: arr(eq(band(a, b), tt), eq(a, tt)), lam(eq(ff, tt), lambda h: h), lam(eq(band(tt, b), tt), lambda h: rfl(tt)), a)(h))
b2 = ThmN('b2', Bool, Bool, lambda a, b: eq(band(a, b), tt), lambda a, b, h: eq(b, tt), lambda a, b, h:
    boolrec(lambda a: arr(eq(band(a, b), tt), eq(b, tt)), lam(eq(ff, tt), lambda h: bot(tf(sym(h)), eq(b, tt))), lam(eq(band(tt, b), tt), lambda h: h), a)(h))
b3 = ThmN('b3', Bool, Bool, lambda a, b: eq(a, tt), lambda a, b, h: eq(b, tt), lambda a, b, h, k: eq(band(a, b), tt), lambda a, b, h, k: trans(cong(lambda a: band(a, b), h), k))
def bnd(h1, h2):
    _, (_, a, _) = dec(infer(h1), 'Eq'); _, (_, b, _) = dec(infer(h2), 'Eq'); return b3(a, b, h1, h2)
def btr(f, h): return ascribe(tf(trans(sym(cong(f, h)), rfl(ff))), F)
def cpne(f, h, goal):                            # h : x = y，f x = tt，f y = ff
    _, (_, x, y) = dec(infer(h), 'Eq'); return bot(tf(ascribe(cong(lambda z: f(z), h), eq(tt, ff))), goal)
def lt_ne_eq(h, g): return cpne(isLt, sym(h), g) # h : ce = cl
def gt_ne(f, h, g): return cpne(f, sym(h), g)    # h : cg = cl (f=isLt) 或 cg = ce (f=isEq)
thn_eq = ThmN('thn_eq', Cp, Cp, lambda x, y: eq(thn(x, y), ce), lambda x, y, h: And(eq(x, ce), eq(y, ce)), lambda x, y, h:
    cprec(lambda x: arr(eq(thn(x, y), ce), And(eq(x, ce), eq(y, ce))), lam(eq(cl, ce), lambda h: cpne(isLt, h, And(eq(cl, ce), eq(y, ce)))),
          lam(eq(thn(ce, y), ce), lambda h: conj(rfl(ce), ascribe(h, eq(y, ce)))), lam(eq(cg, ce), lambda h: gt_ne(isEq, h, And(eq(cg, ce), eq(y, ce)))), x)(h))
def TL(x, y): return Or(eq(x, cl), And(eq(x, ce), eq(y, cl)))
thn_lt = ThmN('thn_lt', Cp, Cp, lambda x, y: eq(thn(x, y), cl), lambda x, y, h: TL(x, y), lambda x, y, h:
    cprec(lambda x: arr(eq(thn(x, y), cl), TL(x, y)), lam(eq(cl, cl), lambda h: inl(eq(cl, cl), And(eq(cl, ce), eq(y, cl)), h)),
          lam(eq(thn(ce, y), cl), lambda h: inr(eq(ce, cl), And(eq(ce, ce), eq(y, cl)), conj(rfl(ce), ascribe(h, eq(y, cl))))),
          lam(eq(cg, cl), lambda h: gt_ne(isLt, h, TL(cg, y))), x)(h))
isLt1 = ThmN('isLt1', Cp, lambda x: eq(isLt(x), tt), lambda x, h: eq(x, cl), lambda x, h: cprec(lambda x: arr(eq(isLt(x), tt), eq(x, cl)),
    lam(eq(tt, tt), lambda h: rfl(cl)), lam(eq(ff, tt), lambda h: bot(tf(sym(h)), eq(ce, cl))), lam(eq(ff, tt), lambda h: bot(tf(sym(h)), eq(cg, cl))), x)(h))

# --- (C1)(C2)(C3) ---
def _cNe(a):
    m = lambda a: pi(Nat, lambda b: arr(eq(cmpN(a, b), ce), eq(a, b)))
    return natrec(m, lam(Nat, lambda b: natrec(lambda b: arr(eq(cmpN(Z, b), ce), eq(Z, b)), lam(eq(ce, ce), lambda h: rfl(Z)),
            lambda k, _: lam(eq(cl, ce), lambda h: cpne(isLt, h, eq(Z, su(k)))), b)),
        lambda a, ih: lam(Nat, lambda b: natrec(lambda b: arr(eq(cmpN(su(a), b), ce), eq(su(a), b)), lam(eq(cg, ce), lambda h: gt_ne(isEq, h, eq(su(a), Z))),
            lambda k, _: lam(eq(cmpN(su(a), su(k)), ce), lambda h: cong(lambda x: su(x), ih(k, ascribe(h, eq(cmpN(a, k), ce))))), b)), a)
cmpN_eq = ThmN('cmpN_eq', Nat, lambda a: pi(Nat, lambda b: arr(eq(cmpN(a, b), ce), eq(a, b))), _cNe)
cmpN_refl = ThmN('cmpN_refl', Nat, lambda a: eq(cmpN(a, a), ce), lambda a: natrec(lambda a: eq(cmpN(a, a), ce), rfl(ce), lambda k, ih: ascribe(ih, eq(cmpN(su(k), su(k)), ce)), a))
cmpN_succ = ThmN('cmpN_succ', Nat, lambda a: eq(cmpN(a, su(a)), cl), lambda a: natrec(lambda a: eq(cmpN(a, su(a)), cl), rfl(cl), lambda k, ih: ascribe(ih, eq(cmpN(su(k), su(su(k))), cl)), a))
def _ceq(a):
    m = lambda a: pi(Cn, lambda b: arr(eq(cmp(a, b), ce), eq(a, b)))
    def w(e, n, r, he, hr):
        def ww(e2, n2, r2):
            def f(h):
                h1 = thn_eq(cmp(e, e2), thn(cmpN(n, n2), cmp(r, r2)), h); h2 = thn_eq(cmpN(n, n2), cmp(r, r2), pr2(h1))
                return trans(cong(lambda e: W(e, n, r), he(e2, pr1(h1))), trans(cong(lambda n: W(e2, n, r), cmpN_eq(n, n2, pr1(h2))), cong(lambda r: W(e2, n2, r), hr(r2, pr2(h2)))))
            return lam(eq(cmp(W(e, n, r), W(e2, n2, r2)), ce), f)
        return lam(Cn, lambda b: cncase(lambda b: arr(eq(cmp(W(e, n, r), b), ce), eq(W(e, n, r), b)), lam(eq(cg, ce), lambda h: gt_ne(isEq, h, eq(W(e, n, r), O))), ww, b))
    return cnrec(m, lam(Cn, lambda b: cncase(lambda b: arr(eq(cmp(O, b), ce), eq(O, b)), lam(eq(ce, ce), lambda h: rfl(O)),
        lambda e, n, r: lam(eq(cl, ce), lambda h: cpne(isLt, h, eq(O, W(e, n, r)))), b)), w, a)
cmp_eq = ThmN('cmp_eq', Cn, lambda a: pi(Cn, lambda b: arr(eq(cmp(a, b), ce), eq(a, b))), _ceq)
def thn2(x, y, z, h1, h2, h3): return trans(cong(lambda x: thn(x, thn(y, z)), h1), trans(cong(lambda y: thn(ce, thn(y, z)), h2), cong(lambda z: thn(ce, thn(ce, z)), h3)))
cmp_refl = ThmN('cmp_refl', Cn, lambda a: eq(cmp(a, a), ce), lambda a: cnrec(lambda a: eq(cmp(a, a), ce), rfl(ce),
    lambda e, n, r, he, hr: ascribe(thn2(cmp(e, e), cmpN(n, n), cmp(r, r), he, cmpN_refl(n), hr), eq(cmp(W(e, n, r), W(e, n, r)), ce)), a))
CnEM = ThmN('CnEM', Cn, Cn, lambda a, b: Or(eq(a, b), Not(eq(a, b))), lambda a, b: (lambda ne: cprec(lambda x: arr(eq(cmp(a, b), x), Or(eq(a, b), Not(eq(a, b)))),
    lam(eq(cmp(a, b), cl), lambda h: ne(lambda k: cpne(isLt, trans(sym(h), k), F))), lam(eq(cmp(a, b), ce), lambda h: inl(eq(a, b), Not(eq(a, b)), cmp_eq(a, b, h))),
    lam(eq(cmp(a, b), cg), lambda h: ne(lambda k: gt_ne(isEq, trans(sym(h), k), F))), cmp(a, b))(rfl(cmp(a, b))))(
        lambda f: inr(eq(a, b), Not(eq(a, b)), lam(eq(a, b), lambda e: f(tr(e, lambda b: eq(cmp(a, b), ce), cmp_refl(a)))))))

# --- 可达性（定理 2.3）---
def AccT(A, r, x): return C('Acc', 1)(A, r, x)
def accI(A, r, x, f): return C('Acc.intro', 1)(A, r, x, lamN(A, lambda y: r(y, x), f))
def accE(A, r, mot, minor, x, h):                # minor(x, ih)，目标是命题
    return C('Acc.rec', 0, 1)(A, r, lam(A, lambda x: lam(AccT(A, r, x), lambda _: mot(x))),
        lamN(A, lambda x: pi(A, lambda y: arr(r(y, x), AccT(A, r, y))), lambda x, _: pi(A, lambda y: arr(r(y, x), mot(y))), lambda x, _, ih: minor(x, ih)), x, h)
LN = Def('LN', lamN(Nat, Nat, lambda a, b: eq(cmpN(a, b), cl)))
def _tl():                                       # m < n < N+1 ⟹ m < N
    st = lambda m, n, N_: arr(eq(cmpN(m, n), cl), eq(cmpN(n, su(N_)), cl), eq(cmpN(m, N_), cl))
    n0 = lambda n, h, g: natrec(lambda n: arr(eq(cmpN(n, Z), cl), g), lam(eq(ce, cl), lambda h: lt_ne_eq(h, g)), lambda k, _: lam(eq(cg, cl), lambda h: gt_ne(isLt, h, g)), n)(h)
    def zero(n, N_):
        return natrec(lambda n: st(Z, n, N_), lamN(eq(ce, cl), eq(cmpN(Z, su(N_)), cl), lambda h, k: lt_ne_eq(h, eq(cmpN(Z, N_), cl))),
            lambda n, _: natrec(lambda N_: st(Z, su(n), N_), lamN(eq(cl, cl), eq(cmpN(su(n), one), cl), lambda h, k: n0(n, k, eq(cmpN(Z, Z), cl))),
                lambda N2, _: lamN(eq(cl, cl), eq(cmpN(su(n), su(su(N2))), cl), lambda h, k: rfl(cl)), N_), n)
    def suc(m, ih, n, N_):
        return natrec(lambda n: st(su(m), n, N_), lamN(eq(cg, cl), eq(cmpN(Z, su(N_)), cl), lambda h, k: gt_ne(isLt, h, eq(cmpN(su(m), N_), cl))),
            lambda n, _: natrec(lambda N_: st(su(m), su(n), N_), lamN(eq(cmpN(su(m), su(n)), cl), eq(cmpN(su(n), one), cl), lambda h, k: n0(n, k, eq(cmpN(su(m), Z), cl))),
                lambda N2, _: lamN(eq(cmpN(su(m), su(n)), cl), eq(cmpN(su(n), su(su(N2))), cl), lambda h, k: ascribe(ih(n, N2, h, k), eq(cmpN(su(m), su(N2)), cl))), N_), n)
    return ThmN('tl', Nat, lambda m: piN(Nat, Nat, lambda n, N_: st(m, n, N_)), lambda m: natrec(lambda m: piN(Nat, Nat, lambda n, N_: st(m, n, N_)),
        lamN(Nat, Nat, zero), lambda m, ih: lamN(Nat, Nat, lambda n, N_: suc(m, ih, n, N_)), m)), n0
tl, _n0 = _tl()
accN_ = ThmN('accN_', Nat, lambda b: pi(Nat, lambda n: arr(eq(cmpN(n, b), cl), AccT(Nat, LN, n))), lambda b: natrec(lambda b: pi(Nat, lambda n: arr(eq(cmpN(n, b), cl), AccT(Nat, LN, n))),
    lamN(Nat, lambda n: eq(cmpN(n, Z), cl), lambda n, h: _n0(n, h, AccT(Nat, LN, n))),
    lambda b, ih: lamN(Nat, lambda n: eq(cmpN(n, su(b)), cl), lambda n, h: accI(Nat, LN, n, lambda m, hm: ih(m, tl(m, n, b, hm, h)))), b))
accN = ThmN('accN', Nat, lambda n: AccT(Nat, LN, n), lambda n: accN_(su(n), n, cmpN_succ(n)))
ACC = lambda a: AccT(Cn, R, a)
def Rr(h): return ascribe(h, And(infer(pr1(h)), infer(pr2(h)))) if False else h
def r3(h): return pr2(pr2(h))
accO = Thm('accO', ACC(O), accI(Cn, R, O, lambda y, h: cncase(lambda y: arr(R(y, O), ACC(y)), lam(R(O, O), lambda h: lt_ne_eq(ascribe(r3(h), eq(ce, cl)), ACC(O))),
    lambda e, n, r: lam(R(W(e, n, r), O), lambda h: gt_ne(isLt, ascribe(r3(h), eq(cg, cl)), ACC(W(e, n, r)))), y)(h)))
def nfT(a): return eq(nf(a), tt)
def nf_e(e, n, r, h): return b1(nf(e), band(nf(r), hd(r, e)), h)
def nf_r(e, n, r, h): return b1(nf(r), hd(r, e), b2(nf(e), band(nf(r), hd(r, e)), h))
def nf_h(e, n, r, h): return b2(nf(r), hd(r, e), b2(nf(e), band(nf(r), hd(r, e)), h))
def mkR(a, b, h1, h2, h3): return ascribe(conj(h1, conj(h2, h3)), R(a, b))
def _A1(e, he):
    Pe = lambda e: arr(nfT(e), piN(Nat, Cn, lambda n, r: arr(nfT(W(e, n, r)), ACC(W(e, n, r)))))
    def me(e, IHe):
        def with_ne(ne):
            Qn = lambda n: pi(Cn, lambda r: arr(nfT(W(e, n, r)), ACC(W(e, n, r))))
            def mn(n, IHn):
                Q3 = lambda r: arr(nfT(W(e, n, r)), ACC(W(e, n, r)))
                def mr(r, IHr):
                    def low(hr):
                        A = W(e, n, r)
                        def y_w(e1, n1, r1):
                            y = W(e1, n1, r1); g = ACC(y)
                            def f(hy):
                                ny = pr1(hy); ne1 = nf_e(e1, n1, r1, ny); t2 = thn(cmpN(n1, n), cmp(r1, r))
                                def c1(h): return IHe(e1, mkR(e1, e, ne1, ne, h), ne1, n1, r1, ny)
                                def c2(h):
                                    q = sym(cmp_eq(e1, e, pr1(h))); ny2 = tr(sym(q), lambda e: nfT(W(e, n1, r1)), ny)
                                    G = ACC(W(e, n1, r1))
                                    def cB(k):
                                        q2 = sym(cmpN_eq(n1, n, pr1(k))); ny3 = tr(sym(q2), lambda n: nfT(W(e, n, r1)), ny2)
                                        return tr(q2, lambda n: ACC(W(e, n, r1)), IHr(r1, mkR(r1, r, nf_r(e, n, r1, ny3), nf_r(e, n, r, hr), pr2(k)), ny3))
                                    s = orE(thn_lt(cmpN(n1, n), cmp(r1, r), pr2(h)), G, lambda k: IHn(n1, ascribe(k, LN(n1, n)), r1, ny2), cB)
                                    return tr(q, lambda e: ACC(W(e, n1, r1)), s)
                                return orE(thn_lt(cmp(e1, e), t2, ascribe(r3(hy), eq(thn(cmp(e1, e), t2), cl))), g, c1, c2)
                            return lam(R(y, A), f)
                        return accI(Cn, R, A, lambda y, hy: cncase(lambda y: arr(R(y, A), ACC(y)), lam(R(O, A), lambda _: accO), y_w, y)(hy))
                    return lam(nfT(W(e, n, r)), low)
                def go(r, hr):
                    def rw(e2, n2, r2):
                        r = W(e2, n2, r2)
                        return lam(nfT(W(e, n, r)), lambda hr: (lambda nr: IHe(e2, mkR(e2, e, nf_e(e2, n2, r2, nr), ne, isLt1(cmp(e2, e), nf_h(e, n, r, hr))), nf_e(e2, n2, r2, nr), n2, r2, nr))(nf_r(e, n, r, hr)))
                    ar = cncase(lambda r: arr(nfT(W(e, n, r)), ACC(r)), lam(nfT(W(e, n, O)), lambda _: accO), rw, r)(hr)
                    return accE(Cn, R, Q3, mr, r, ar)(hr)
                return lamN(Cn, lambda r: nfT(W(e, n, r)), go)
            return lam(Nat, lambda n: accE(Nat, LN, Qn, mn, n, accN(n)))
        return lam(nfT(e), with_ne)
    return accE(Cn, R, Pe, me, e, he)
A1 = ThmN('A1', Cn, ACC, lambda e, _: arr(nfT(e), piN(Nat, Cn, lambda n, r: arr(nfT(W(e, n, r)), ACC(W(e, n, r))))), _A1)
accNF = ThmN('accNF', Cn, lambda a: arr(nfT(a), ACC(a)), lambda a: cnrec(lambda a: arr(nfT(a), ACC(a)), lam(nfT(O), lambda _: accO),
    lambda e, n, r, he, hr: lam(nfT(W(e, n, r)), lambda h: A1(e, he(nf_e(e, n, r, h)), nf_e(e, n, r, h), n, r, h)), a))
accR = ThmN('accR', Cn, ACC, lambda a: orE(bool_cases(nf(a)), ACC(a), lambda h: accNF(a, h), lambda h: accI(Cn, R, a, lambda y, k: bot(tf(trans(sym(pr1(pr2(k))), h)), ACC(y)))))
