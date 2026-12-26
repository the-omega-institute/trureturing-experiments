"""第 2.6 节（续）：类别、前驱、编码，(N0)–(N3)，以及四条输出性质。"""
from epsx import *

wN = Def('wN', lamN(Cx, Nat, Cx, lambda e, n, r: xcase(lambda _: Cx, Wx(Ox, n, r), lambda e2, n2, r2: Wx(Wx(e2, n2, r2), n, r),
    lambda x: natrec(lambda _: Cx, xcase(lambda _: Cx, Ax(x), lambda e2, n2, r2: Wx(Ax(x), Z, Wx(e2, n2, r2)), lambda y: Wx(Ax(x), Z, Ax(y)), r), lambda k, _: Wx(Ax(x), su(k), r), n), e)))
kdX_ = Def('kdCx', lam(Cx, lambda a: xrec(lambda _: Nat, Z, lambda e, n, r, he, hr:
    xcase(lambda _: Nat, xcase(lambda _: Nat, one_, lambda *_: two_, lambda _: two_, e), lambda *_: hr, lambda _: two_, r), lambda _: two_, a)))
pdX_ = Def('pdCx', lam(Cx, lambda a: xrec(lambda _: Cx, Ox, lambda e, n, r, he, hr:
    xcase(lambda _: Cx, xcase(lambda _: Cx, natrec(lambda _: Cx, Ox, lambda m, _: Wx(Ox, m, Ox), n), lambda *_: Ox, lambda _: Ox, e), lambda *_: wN(e, n, hr), lambda _: Ox, r), lambda _: Ox, a)))
def HDT(a, b): return pi(Cx, lambda e: arr(eq(hdx(a, e), tt), eq(hdx(b, e), tt)))
def LC(a, p): return And(nxT(p), And(eq(cmpx(p, a), cl), HDT(a, p)))
def bnd3(h1, h2, h3, h4): return bnd(h1, bnd(h2, bnd(h3, h4)))
def _WN(e, n, r, r2, ne, nr2, h2, hc):           # nf e、nf r2、hd r2 e、cmp r2 r = lt ⟹ LC (w e n r) (wN e n r2)
    def plain(e, n, r2, ok):                     # okx e n r2 ≡ true 的情形，p = w e n r2
        a, p = Wx(e, n, r), Wx(e, n, r2)
        def f(ne, nr2, h2, hc):
            nb = ascribe(bnd3(ne, nr2, h2, ascribe(rfl(tt), eq(okx(e, n, r2), tt))), nxT(p))
            cb = ascribe(thn2(cmpx(e, e), cmpN(n, n), cmpx(r2, r), Y2(e), cmpN_refl(n), hc), eq(cmpx(p, a), cl))
            return ascribe(conj(nb, conj(cb, lamN(Cx, lambda e2: eq(hdx(a, e2), tt), lambda e2, h: ascribe(h, eq(hdx(p, e2), tt))))), LC(a, wN(e, n, r2)))
        return f
    G = lambda e, n, r2: arr(nxT(e), nxT(r2), eq(hdx(r2, e), tt), eq(cmpx(r2, r), cl), LC(Wx(e, n, r), wN(e, n, r2)))
    P_ = lambda e, n, r2: lamN(nxT(e), nxT(r2), eq(hdx(r2, e), tt), eq(cmpx(r2, r), cl), plain(e, n, r2, None))
    def ax(x):
        def zero():
            def fix():                           # w (a x) 0 r 的前驱是 a x 本身
                a, p = Wx(Ax(x), Z, r), Ax(x)
                def f(ne, nr2, h2, hc):
                    cb = ascribe(cong(lambda c: f2x(c), hX2(x)), eq(cmpx(p, a), cl))
                    return ascribe(conj(ne, conj(cb, lamN(Cx, lambda e2: eq(hdx(a, e2), tt), lambda e2, h: ascribe(h, eq(hdx(p, e2), tt))))), LC(a, wN(Ax(x), Z, Ox)))
                return lamN(nxT(Ax(x)), nxT(Ox), eq(hdx(Ox, Ax(x)), tt), eq(cmpx(Ox, r), cl), f)
            return xcase(lambda r2: G(Ax(x), Z, r2), fix(), lambda e2, n2, r3: P_(Ax(x), Z, Wx(e2, n2, r3)), lambda y: P_(Ax(x), Z, Ax(y)), r2)
        return natrec(lambda n: G(Ax(x), n, r2), zero(), lambda k, _: P_(Ax(x), su(k), r2), n)
    return xcase(lambda e: G(e, n, r2), P_(Ox, n, r2), lambda e2, n2, r3: P_(Wx(e2, n2, r3), n, r2), ax, e)(ne, nr2, h2, hc)
WN = ThmN('WN', Cx, Nat, Cx, Cx, lambda e, n, r, r2: nxT(e), lambda e, n, r, r2, *_: nxT(r2), lambda e, n, r, r2, *_: eq(hdx(r2, e), tt), lambda e, n, r, r2, *_: eq(cmpx(r2, r), cl),
    lambda e, n, r, r2, *_: LC(Wx(e, n, r), wN(e, n, r2)), _WN)
def _L24x(a):
    m = lambda a: arr(nxT(a), eq(kdX_(a), one_), LC(a, pdX_(a)))
    no2 = lambda a: lamN(nxT(a), eq(two_, one_), lambda h, k: bot(succ_ne_zero(Z, cong(lambda x: pred(x), k)), LC(a, pdX_(a))))
    def w(e, n, r, he, hr):
        def eo(n):
            def n0():
                a = Wx(Ox, Z, Ox)
                return lamN(nxT(a), eq(kdX_(a), one_), lambda h, k: ascribe(conj(ascribe(rfl(tt), nxT(Ox)), conj(ascribe(rfl(cl), eq(cmpx(Ox, a), cl)),
                    lamN(Cx, lambda e: eq(hdx(a, e), tt), lambda e, h: ascribe(rfl(tt), eq(hdx(Ox, e), tt))))), LC(a, pdX_(a))))
            def nS(m):
                a, b = Wx(Ox, su(m), Ox), Wx(Ox, m, Ox)
                return lamN(nxT(a), eq(kdX_(a), one_), lambda h, k: ascribe(conj(ascribe(rfl(tt), nxT(b)), conj(ascribe(cong(lambda x: thn(x, ce), cmpN_succ(m)), eq(cmpx(b, a), cl)),
                    lamN(Cx, lambda e: eq(hdx(a, e), tt), lambda e, h: ascribe(h, eq(hdx(b, e), tt))))), LC(a, pdX_(a))))
            return natrec(lambda n: arr(nxT(Wx(Ox, n, Ox)), eq(kdX_(Wx(Ox, n, Ox)), one_), LC(Wx(Ox, n, Ox), pdX_(Wx(Ox, n, Ox)))), n0(), lambda k, _: nS(k), n)
        ro = xcase(lambda e: m(Wx(e, n, Ox)), eo(n), lambda e2, n2, r2: no2(Wx(Wx(e2, n2, r2), n, Ox)), lambda x: no2(Wx(Ax(x), n, Ox)), e)
        def rw(e2, n2, r2):
            r = Wx(e2, n2, r2); a = Wx(e, n, r)
            def f(ih, h, k):
                ne, nr, hh, _ = x_parts(e, n, r, h); i = ih(nr, ascribe(k, eq(kdX_(r), one_)))
                return ascribe(WN(e, n, r, pdX_(r), ne, pr1(i), pr2(pr2(i))(e, hh), pr1(pr2(i))), LC(a, pdX_(a)))
            return lamN(m(r), nxT(a), eq(kdX_(a), one_), f)
        return xcase(lambda r: arr(m(r), m(Wx(e, n, r))), lam(m(Ox), lambda _: ro), rw, lambda y: lam(m(Ax(y)), lambda _: no2(Wx(e, n, Ax(y)))), r)(hr)
    return xrec(m, lamN(nxT(Ox), eq(Z, one_), lambda h, k: bot(succ_ne_zero(Z, sym(k)), LC(Ox, pdX_(Ox)))), w, lambda x: no2(Ax(x)), a)
L24x = ThmN('L24x', Cx, lambda a: arr(nxT(a), eq(kdX_(a), one_), LC(a, pdX_(a))), _L24x)

# --- 编码：w 用标签 0，a 用标签 1 ---
cdx = Def('cdx', lam(Cx, lambda a: xrec(lambda _: Nat, Z, lambda e, n, r, x, y: su(cpair(Z, cpair(x, cpair(n, y)))), lambda x: su(cpair(one_, kX(x))), a)))
def dstep(k, ih, m):
    p = unp(m); q = unp(ps(p)); s = unp(ps(q))
    return natrec(lambda _: Cx, Wx(ih(pf(q)), pf(s), ih(ps(s))), lambda _, __: Ax(dX(ps(p))), pf(p))
dcFx = Def('dcFx', lam(Nat, lambda k: natrec(lambda _: arr(Nat, Cx), lam(Nat, lambda _: Ox), lambda k, ih: lam(Nat, lambda m: natrec(lambda _: Cx, Ox, lambda m2, _: dstep(k, ih, m2), m)), k)))
dcx = Def('dcx', lam(Nat, lambda n: dcFx(n, n)))
def _dcFx(a):
    m = lambda a: pi(Nat, lambda k: arr(LE(cdx(a), k), eq(dcFx(k, cdx(a)), a)))
    def withk(A_, M, body):                      # cd A = succ M；body(k2, M ≤ k2) : dcF (succ k2) (succ M) = A
        def go(k, h):
            def wd(d, hd_):
                k2 = add(M, d); r = body(k2, leI(M, k2, d, rfl(k2)))
                return tr(trans(sym(s_add(M, d)), hd_), lambda k: eq(dcFx(k, cdx(A_)), A_), ascribe(r, eq(dcFx(su(k2), cdx(A_)), A_)))
            return exE(h, eq(dcFx(k, cdx(A_)), A_), wd)
        return lamN(Nat, lambda k: LE(cdx(A_), k), go)
    def w(e, n, r, he, hr):
        X2 = cpair(n, cdx(r)); X1 = cpair(cdx(e), X2); M = cpair(Z, X1); A_ = Wx(e, n, r)
        def body(k2, lM):
            D3 = lambda s, q: Wx(dcFx(k2, pf(q)), pf(s), dcFx(k2, ps(s)))
            f0 = lambda p: natrec(lambda _: Cx, Wx(dcFx(k2, pf(unp(ps(p)))), pf(unp(ps(unp(ps(p))))), dcFx(k2, ps(unp(ps(unp(ps(p))))))), lambda _, __: Ax(dX(ps(p))), pf(p))
            s0 = cong(f0, unp_cp(Z, X1)); s1 = cong(lambda q: Wx(dcFx(k2, pf(q)), pf(unp(ps(q))), dcFx(k2, ps(unp(ps(q))))), unp_cp(cdx(e), X2))
            s2 = cong(lambda s: Wx(dcFx(k2, cdx(e)), pf(s), dcFx(k2, ps(s))), unp_cp(n, cdx(r)))
            l1 = le_trans(X1, M, k2, le_cp2(Z, X1), lM); l2 = le_trans(X2, X1, k2, le_cp2(cdx(e), X2), l1)
            s3 = cong(lambda x: Wx(x, n, dcFx(k2, cdx(r))), he(k2, le_trans(cdx(e), X1, k2, le_cp1(cdx(e), X2), l1)))
            s4 = cong(lambda x: Wx(e, n, x), hr(k2, le_trans(cdx(r), X2, k2, le_cp2(n, cdx(r)), l2)))
            return trans(s0, trans(s1, trans(s2, trans(s3, s4))))
        return withk(A_, M, body)
    def ax(x):
        M = cpair(one_, kX(x))
        def body(k2, lM):
            f0 = lambda p: natrec(lambda _: Cx, Wx(dcFx(k2, pf(unp(ps(p)))), pf(unp(ps(unp(ps(p))))), dcFx(k2, ps(unp(ps(unp(ps(p))))))), lambda _, __: Ax(dX(ps(p))), pf(p))
            return trans(cong(f0, unp_cp(one_, kX(x))), cong(lambda y: Ax(y), hX3(x)))
        return withk(Ax(x), M, body)
    return xrec(m, lamN(Nat, lambda k: LE(cdx(Ox), k), lambda k, _: natrec(lambda k: eq(dcFx(k, Z), Ox), rfl(Ox), lambda k, _: rfl(Ox), k)), w, ax, a)
dcFx_cd = ThmN('dcFx_cd', Cx, lambda a: pi(Nat, lambda k: arr(LE(cdx(a), k), eq(dcFx(k, cdx(a)), a))), _dcFx)
OUT = props(Cx, cmpx, cdx, dcx, Rx)
Y3 = Thm('Y3', OUT[2], lam(Cx, lambda a: dcFx_cd(a, cdx(a), leI(cdx(a), cdx(a), Z, rfl(cdx(a))))))
for _ty, _h in zip(OUT, [Y1, Y2, Y3, Y4]):    # 输出性质与输入性质同一形式
    if not defeq(infer(_h), _ty): raise Err("output shape")
ixx = Def('ixx', lam(Nat, lambda n: band(eqb(cdx(dcx(n)), n), nfx(dcx(n)))))
ltx = Def('ltx', lamN(Nat, Nat, lambda m, n: band(ixx(m), band(ixx(n), isLt(cmpx(dcx(m), dcx(n)))))))
kdx = Def('kdx', lam(Nat, lambda n: kdX_(dcx(n)))); pdx = Def('pdx', lam(Nat, lambda n: cdx(pdX_(dcx(n)))))
ixx_cd = ThmN('ixx_cd', Cx, lambda a: arr(nxT(a), eq(ixx(cdx(a)), tt)), lambda a: lam(nxT(a), lambda h:
    ascribe(tr(sym(Y3(a)), lambda x: eq(band(eqb(cdx(x), cdx(a)), nfx(x)), tt), bnd(eqb_refl(cdx(a)), h)), eq(ixx(cdx(a)), tt))))
X0a = Thm('X0a', eq(ixx(Z), tt), rfl(tt)); X0b = Thm('X0b', eq(kdx(Z), Z), rfl(Z))
RnX = lam(Nat, lambda q: lam(Nat, lambda p: eq(ltx(q, p), tt)))
def _X1(p):
    M = lambda a: pi(Nat, lambda p: arr(eq(dcx(p), a), C('Acc', 1)(Nat, RnX, p)))
    def minor(a, ih):
        def f(p, e):
            def g(q, h):
                c = isLt(cmpx(dcx(q), dcx(p))); h = ascribe(h, eq(ltx(q, p), tt)); h1 = b1(ixx(q), band(ixx(p), c), h); h2 = b2(ixx(q), band(ixx(p), c), h)
                Rq = xmkR(dcx(q), dcx(p), b2(eqb(cdx(dcx(q)), q), nfx(dcx(q)), h1), b2(eqb(cdx(dcx(p)), p), nfx(dcx(p)), b1(ixx(p), c, h2)), isLt1(cmpx(dcx(q), dcx(p)), b2(ixx(p), c, h2)))
                return ih(dcx(q), tr(e, lambda a: Rx(dcx(q), a), Rq))(q, rfl(dcx(q)))
            return accI(Nat, RnX, p, g)
        return lamN(Nat, lambda p: eq(dcx(p), a), f)
    return accE(Cx, Rx, M, minor, dcx(p), Y4(dcx(p)))(p, rfl(dcx(p)))
X1 = ThmN('X1', Nat, lambda p: C('Acc', 1)(Nat, RnX, p), _X1)
def _X2(p, h, k):
    a = dcx(p); na = b2(eqb(cdx(a), p), nfx(a), h); r = L24x(a, na, k); x = ixx_cd(pdX_(a), pr1(r)); q = pdx(p)
    c = tr(sym(Y3(pdX_(a))), lambda x: eq(isLt(cmpx(x, a)), tt), cong(lambda x: isLt(x), pr1(pr2(r))))
    return ascribe(bnd(ascribe(x, eq(ixx(q), tt)), bnd(h, ascribe(c, eq(isLt(cmpx(dcx(q), dcx(p))), tt)))), eq(ltx(q, p), tt))
X2 = ThmN('X2', Nat, lambda p: eq(ixx(p), tt), lambda p, h: eq(kdx(p), one_), lambda p, h, k: eq(ltx(pdx(p), p), tt), _X2)
X3a = Thm('X3a', eq(ixx(one_), tt), rfl(tt)); X3b = Thm('X3b', eq(kdx(one_), one_), rfl(one_)); X3c = Thm('X3c', eq(pdx(one_), Z), rfl(Z))
