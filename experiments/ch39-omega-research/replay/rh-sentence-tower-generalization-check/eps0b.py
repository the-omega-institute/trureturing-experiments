"""第 2.4、2.5 节：类别、前驱、编码，得到 ε₀ 的层记号系统 (N0)–(N3)。"""
from eps0 import *

one_ = su(Z); two_ = su(one_)
kdC = Def('kdC', lam(Cn, lambda a: cnrec(lambda _: Nat, Z, lambda e, n, r, he, hr:
    cncase(lambda _: Nat, cncase(lambda _: Nat, one_, lambda e2, n2, r2: two_, e), lambda e2, n2, r2: hr, r), a)))
pdC = Def('pdC', lam(Cn, lambda a: cnrec(lambda _: Cn, O, lambda e, n, r, he, hr:
    cncase(lambda _: Cn, cncase(lambda _: Cn, natrec(lambda _: Cn, O, lambda m, _: W(O, m, O), n), lambda e2, n2, r2: O, e), lambda e2, n2, r2: W(e, n, hr), r), a)))
def L24c(a): return And(nfT(pdC(a)), And(eq(cmp(pdC(a), a), cl), pi(Cn, lambda e: arr(eq(hd(a, e), tt), eq(hd(pdC(a), e), tt)))))
def _L24(a):
    m = lambda a: arr(nfT(a), eq(kdC(a), one_), L24c(a))
    def w(e, n, r, he, hr):
        def ro():                                # r = o
            def eo(n):                           # e = o
                def n0(): return lamN(nfT(W(O, Z, O)), eq(kdC(W(O, Z, O)), one_), lambda h, k: ascribe(conj(ascribe(rfl(tt), nfT(O)), conj(ascribe(rfl(cl), eq(cmp(O, W(O, Z, O)), cl)),
                    lamN(Cn, lambda e: eq(hd(W(O, Z, O), e), tt), lambda e, h: ascribe(rfl(tt), eq(hd(O, e), tt))))), L24c(W(O, Z, O))))
                def nS(m):
                    a, b = W(O, su(m), O), W(O, m, O)
                    return lamN(nfT(a), eq(kdC(a), one_), lambda h, k: ascribe(conj(ascribe(rfl(tt), nfT(b)), conj(
                        ascribe(cong(lambda x: thn(x, ce), cmpN_succ(m)), eq(cmp(b, a), cl)), lamN(Cn, lambda e: eq(hd(a, e), tt), lambda e, h: ascribe(h, eq(hd(b, e), tt))))), L24c(a)))
                return natrec(lambda n: arr(nfT(W(O, n, O)), eq(kdC(W(O, n, O)), one_), L24c(W(O, n, O))), n0(), lambda k, _: nS(k), n)
            return cncase(lambda e: arr(nfT(W(e, n, O)), eq(kdC(W(e, n, O)), one_), L24c(W(e, n, O))), eo(n), lambda e2, n2, r2:
                lamN(nfT(W(W(e2, n2, r2), n, O)), eq(two_, one_), lambda h, k: bot(succ_ne_zero(Z, cong(lambda x: pred(x), k)), L24c(W(W(e2, n2, r2), n, O)))), e)
        def rw(e2, n2, r2):
            r = W(e2, n2, r2); a = W(e, n, r); b = W(e, n, pdC(r))
            def f(ih, h, k):
                i = ih(nf_r(e, n, r, h), ascribe(k, eq(kdC(r), one_)))
                nb = bnd(nf_e(e, n, r, h), bnd(pr1(i), pr2(pr2(i))(e, nf_h(e, n, r, h))))
                cb = thn2(cmp(e, e), cmpN(n, n), cmp(pdC(r), r), cmp_refl(e), cmpN_refl(n), pr1(pr2(i)))
                return ascribe(conj(ascribe(nb, nfT(b)), conj(ascribe(cb, eq(cmp(b, a), cl)), lamN(Cn, lambda e: eq(hd(a, e), tt), lambda e, h: ascribe(h, eq(hd(b, e), tt))))), L24c(a))
            return lamN(m(r), nfT(a), eq(kdC(a), one_), f)
        return cncase(lambda r: arr(m(r), nfT(W(e, n, r)), eq(kdC(W(e, n, r)), one_), L24c(W(e, n, r))), lam(m(O), lambda _: ro()), rw, r)(hr)
    return cnrec(m, lamN(nfT(O), eq(Z, one_), lambda h, k: bot(succ_ne_zero(Z, sym(k)), L24c(O))), w, a)
L24 = ThmN('L24', Cn, lambda a: arr(nfT(a), eq(kdC(a), one_), L24c(a)), _L24)

# --- 加法与配对 ---
add = Def('add', lamN(Nat, Nat, lambda a, b: natrec(lambda _: Nat, a, lambda k, ih: su(ih), b)))
z_add = ThmN('z_add', Nat, lambda b: eq(add(Z, b), b), lambda b: natrec(lambda b: eq(add(Z, b), b), rfl(Z), lambda k, ih: cong(lambda x: su(x), ih), b))
s_add = ThmN('s_add', Nat, Nat, lambda a, b: eq(add(su(a), b), su(add(a, b))), lambda a, b: natrec(lambda b: eq(add(su(a), b), su(add(a, b))), rfl(su(a)), lambda k, ih: cong(lambda x: su(x), ih), b))
comm = ThmN('comm', Nat, Nat, lambda a, b: eq(add(a, b), add(b, a)), lambda a, b: natrec(lambda b: eq(add(a, b), add(b, a)), sym(z_add(a)),
    lambda k, ih: trans(cong(lambda x: su(x), ih), sym(s_add(k, a))), b))
assoc = ThmN('assoc', Nat, Nat, Nat, lambda a, b, c: eq(add(add(a, b), c), add(a, add(b, c))), lambda a, b, c: natrec(lambda c: eq(add(add(a, b), c), add(a, add(b, c))), rfl(add(a, b)), lambda k, ih: cong(lambda x: su(x), ih), c))
def LE(a, b): return Ex(Nat, lambda d: eq(add(a, d), b))
def leI(a, b, d, h): return exI(Nat, lambda d: eq(add(a, d), b), d, h)
le_trans = ThmN('le_trans', Nat, Nat, Nat, lambda a, b, c: LE(a, b), lambda a, b, c, h: LE(b, c), lambda a, b, c, h, k: LE(a, c), lambda a, b, c, h, k:
    exE(h, LE(a, c), lambda d, e: exE(k, LE(a, c), lambda d2, e2: leI(a, c, add(d, d2), trans(sym(assoc(a, d, d2)), trans(cong(lambda x: add(x, d2), e), e2))))))
tri = Def('tri', lam(Nat, lambda s: natrec(lambda _: Nat, Z, lambda s, ih: su(add(ih, s)), s)))
cpair = Def('cpair', lamN(Nat, Nat, lambda a, b: add(tri(add(a, b)), b)))
add_ind('PP', 0, 0, lambda: Type, [('PP.mk', lambda: arr(Nat, Nat, C('PP')))])
PP, pmk = C('PP'), C('PP.mk')
def pprec(k, p): return C('PP.rec', 1)(lam(PP, lambda _: infer(k(Z, Z))), lamN(Nat, Nat, k), p)
pf, ps = Def('pf', lam(PP, lambda p: pprec(lambda a, b: a, p))), Def('ps', lam(PP, lambda p: pprec(lambda a, b: b, p)))
nxt = Def('nxt', lam(PP, lambda p: pprec(lambda a, b: natrec(lambda _: PP, pmk(su(b), Z), lambda a2, _: pmk(a2, su(b)), a), p)))
unp = Def('unp', lam(Nat, lambda n: natrec(lambda _: PP, pmk(Z, Z), lambda k, ih: nxt(ih), n)))
def _line(s, h0, b):
    m = lambda b: pi(Nat, lambda a: arr(eq(add(a, b), s), eq(unp(add(tri(s), b)), pmk(a, b))))
    return natrec(m, lamN(Nat, lambda a: eq(add(a, Z), s), lambda a, h: tr(sym(ascribe(h, eq(a, s))), lambda x: eq(unp(add(tri(s), Z)), pmk(x, Z)), h0)),
        lambda b, ih: lamN(Nat, lambda a: eq(add(a, su(b)), s), lambda a, h: ascribe(cong(lambda p: nxt(p), ih(su(a), trans(s_add(a, b), h))), eq(unp(add(tri(s), su(b))), pmk(a, su(b))))), b)
line = ThmN('line', Nat, lambda s: eq(unp(tri(s)), pmk(s, Z)), Nat, lambda s, h0, b: pi(Nat, lambda a: arr(eq(add(a, b), s), eq(unp(add(tri(s), b)), pmk(a, b)))), _line)
unp_tri = ThmN('unp_tri', Nat, lambda s: eq(unp(tri(s)), pmk(s, Z)), lambda s: natrec(lambda s: eq(unp(tri(s)), pmk(s, Z)), rfl(pmk(Z, Z)),
    lambda s, ih: ascribe(cong(lambda p: nxt(p), line(s, ih, s, Z, z_add(s))), eq(unp(tri(su(s))), pmk(su(s), Z))), s))
unp_cp = ThmN('unp_cp', Nat, Nat, lambda a, b: eq(unp(cpair(a, b)), pmk(a, b)), lambda a, b: line(add(a, b), unp_tri(add(a, b)), b, a, rfl(add(a, b))))
le_tri = ThmN('le_tri', Nat, lambda s: LE(s, tri(s)), lambda s: natrec(lambda s: LE(s, tri(s)), leI(Z, tri(Z), Z, rfl(Z)),
    lambda s, _: leI(su(s), tri(su(s)), tri(s), trans(s_add(s, tri(s)), cong(lambda x: su(x), comm(s, tri(s))))), s))
le_cp1 = ThmN('le_cp1', Nat, Nat, lambda a, b: LE(a, cpair(a, b)), lambda a, b: (lambda s: le_trans(a, s, cpair(a, b), leI(a, s, b, rfl(s)),
    le_trans(s, tri(s), cpair(a, b), le_tri(s), leI(tri(s), cpair(a, b), b, rfl(cpair(a, b))))))(add(a, b)))
le_cp2 = ThmN('le_cp2', Nat, Nat, lambda a, b: LE(b, cpair(a, b)), lambda a, b: leI(b, cpair(a, b), tri(add(a, b)), comm(b, tri(add(a, b)))))

# --- 编码 ---
cd = Def('cd', lam(Cn, lambda a: cnrec(lambda _: Nat, Z, lambda e, n, r, ce_, cr: su(cpair(ce_, cpair(n, cr))), a)))
dcF = Def('dcF', lam(Nat, lambda k: natrec(lambda _: arr(Nat, Cn), lam(Nat, lambda _: O), lambda k, ih: lam(Nat, lambda m:
    natrec(lambda _: Cn, O, lambda m2, _: W(ih(pf(unp(m2))), pf(unp(ps(unp(m2)))), ih(ps(unp(ps(unp(m2)))))), m)), k)))
dc = Def('dc', lam(Nat, lambda n: dcF(n, n)))
def _dcF(a):
    m = lambda a: pi(Nat, lambda k: arr(LE(cd(a), k), eq(dcF(k, cd(a)), a)))
    def w(e, n, r, he, hr):
        X = cpair(n, cd(r)); M = cpair(cd(e), X); A = W(e, n, r)
        def go(k, h):
            def wd(d, hd_):
                k2 = add(M, d); lM = leI(M, k2, d, rfl(k2)); Y = lambda x, y, z: W(dcF(k2, x), y, dcF(k2, z))
                u1, u2 = unp_cp(cd(e), X), unp_cp(n, cd(r))
                s1 = cong(lambda p: Y(pf(p), pf(unp(ps(p))), ps(unp(ps(p)))), u1); s2 = cong(lambda p: Y(cd(e), pf(p), ps(p)), u2)
                s3 = cong(lambda x: W(x, n, dcF(k2, cd(r))), he(k2, le_trans(cd(e), M, k2, le_cp1(cd(e), X), lM)))
                s4 = cong(lambda x: W(e, n, x), hr(k2, le_trans(cd(r), M, k2, le_trans(cd(r), X, M, le_cp2(n, cd(r)), le_cp2(cd(e), X)), lM)))
                r_ = ascribe(trans(s1, trans(s2, trans(s3, s4))), eq(dcF(su(k2), cd(A)), A))
                return tr(trans(sym(s_add(M, d)), hd_), lambda k: eq(dcF(k, cd(A)), A), r_)
            return exE(h, eq(dcF(k, cd(A)), A), wd)
        return lamN(Nat, lambda k: LE(cd(A), k), go)
    return cnrec(m, lamN(Nat, lambda k: LE(cd(O), k), lambda k, _: natrec(lambda k: eq(dcF(k, Z), O), rfl(O), lambda k, _: rfl(O), k)), w, a)
dcF_cd = ThmN('dcF_cd', Cn, lambda a: pi(Nat, lambda k: arr(LE(cd(a), k), eq(dcF(k, cd(a)), a))), _dcF)
dc_cd = ThmN('dc_cd', Cn, lambda a: eq(dc(cd(a)), a), lambda a: dcF_cd(a, cd(a), leI(cd(a), cd(a), Z, rfl(cd(a)))))
eqb = Def('eqb', lam(Nat, lambda a: natrec(lambda _: arr(Nat, Bool), lam(Nat, lambda b: natrec(lambda _: Bool, tt, lambda k, _: ff, b)), lambda a, ih: lam(Nat, lambda b: natrec(lambda _: Bool, ff, lambda k, _: ih(k), b)), a)))
eqb_refl = ThmN('eqb_refl', Nat, lambda a: eq(eqb(a, a), tt), lambda a: natrec(lambda a: eq(eqb(a, a), tt), rfl(tt), lambda k, ih: ascribe(ih, eq(eqb(su(k), su(k)), tt)), a))
ixE = Def('ixE', lam(Nat, lambda n: band(eqb(cd(dc(n)), n), nf(dc(n)))))
ltE = Def('ltE', lamN(Nat, Nat, lambda m, n: band(ixE(m), band(ixE(n), isLt(cmp(dc(m), dc(n)))))))
kdE = Def('kdE', lam(Nat, lambda n: kdC(dc(n)))); pdE = Def('pdE', lam(Nat, lambda n: cd(pdC(dc(n)))))
ixE_cd = ThmN('ixE_cd', Cn, lambda a: arr(nfT(a), eq(ixE(cd(a)), tt)), lambda a: lam(nfT(a), lambda h:
    ascribe(tr(sym(dc_cd(a)), lambda x: eq(band(eqb(cd(x), cd(a)), nf(x)), tt), bnd(eqb_refl(cd(a)), h)), eq(ixE(cd(a)), tt))))
E0a = Thm('E0a', eq(ixE(Z), tt), rfl(tt)); E0b = Thm('E0b', eq(kdE(Z), Z), rfl(Z))
RnE = lam(Nat, lambda q: lam(Nat, lambda p: eq(ltE(q, p), tt)))
def _E1(p):
    M = lambda a: pi(Nat, lambda p: arr(eq(dc(p), a), C('Acc', 1)(Nat, RnE, p)))
    def minor(a, ih):
        def f(p, e):
            def g(q, h):
                h = ascribe(h, eq(ltE(q, p), tt)); h1 = b1(ixE(q), band(ixE(p), isLt(cmp(dc(q), dc(p)))), h); h2 = b2(ixE(q), band(ixE(p), isLt(cmp(dc(q), dc(p)))), h)
                h3 = b1(ixE(p), isLt(cmp(dc(q), dc(p))), h2); h4 = isLt1(cmp(dc(q), dc(p)), b2(ixE(p), isLt(cmp(dc(q), dc(p))), h2))
                Rq = mkR(dc(q), dc(p), b2(eqb(cd(dc(q)), q), nf(dc(q)), h1), b2(eqb(cd(dc(p)), p), nf(dc(p)), h3), h4)
                return ih(dc(q), tr(e, lambda a: R(dc(q), a), Rq))(q, rfl(dc(q)))
            return accI(Nat, RnE, p, g)
        return lamN(Nat, lambda p: eq(dc(p), a), f)
    return accE(Cn, R, M, minor, dc(p), accR(dc(p)))(p, rfl(dc(p)))
E1 = ThmN('E1', Nat, lambda p: C('Acc', 1)(Nat, RnE, p), _E1)
def _E2(p, h, k):
    a = dc(p); na = b2(eqb(cd(a), p), nf(a), h); r = L24(a, na, k); x = ixE_cd(pdC(a), pr1(r)); q = pdE(p)
    c = tr(sym(dc_cd(pdC(a))), lambda x: eq(isLt(cmp(x, a)), tt), cong(lambda x: isLt(x), pr1(pr2(r))))
    return ascribe(bnd(ascribe(x, eq(ixE(q), tt)), bnd(h, ascribe(c, eq(isLt(cmp(dc(q), dc(p))), tt)))), eq(ltE(q, p), tt))
E2 = ThmN('E2', Nat, lambda p: eq(ixE(p), tt), lambda p, h: eq(kdE(p), one_), lambda p, h, k: eq(ltE(pdE(p), p), tt), _E2)
E3a = Thm('E3a', eq(ixE(one_), tt), rfl(tt)); E3b = Thm('E3b', eq(kdE(one_), one_), rfl(one_)); E3c = Thm('E3c', eq(pdE(one_), Z), rfl(Z))
