"""第 2.6 节：X ↦ ε_X。输入：类型 X 带比较、范式、编码，满足四条性质；输出：记号类型 Cx 满足同样四条，并给出层记号系统 (N0)–(N3)。"""
from eps0b import *

def RELN(name, T_, cm, nr): return Def(name, lamN(T_, T_, lambda x, y: And(eq(nr(x), tt), And(eq(nr(y), tt), eq(cm(x, y), cl)))))
def props(T_, cm, cd_, dc_, r):                  # 输入与输出共用的四条性质
    return [piN(T_, T_, lambda x, y: arr(eq(cm(x, y), ce), eq(x, y))), pi(T_, lambda x: eq(cm(x, x), ce)),
            pi(T_, lambda x: eq(dc_(cd_(x)), x)), pi(T_, lambda x: AccT(T_, r, x))]
import os
if os.environ.get('NOTATION') in ('eps1', 'gam0'):         # X := ε₀ 的记号，得到 ε_{ε₀}（第 2.6 节）、Γ_{ε₀}（第 2.7 节），没有任何假设
    X = Def('X', Cn); cX = Def('cmpX', cmp); nX = Def('nfX', nf); kX = Def('cdX', cd); dX = Def('dcX', dc)
    RX = RELN('RX', X, cX, nX)
    hX1, hX2, hX3, hX4 = [Thm('hX%d' % (i + 1), _y, _h) for i, (_y, _h) in enumerate(zip(props(X, cX, kX, dX, RX), [cmp_eq, cmp_refl, dc_cd, accR]))]
else:                                            # 任意 X
    X = assume('X', Type); cX = assume('cmpX', arr(X, X, Cp)); nX = assume('nfX', arr(X, Bool)); kX = assume('cdX', arr(X, Nat)); dX = assume('dcX', arr(Nat, X))
    RX = RELN('RX', X, cX, nX)
    hX1, hX2, hX3, hX4 = [assume('hX%d' % (i + 1), _y) for i, _y in enumerate(props(X, cX, kX, dX, RX))]

Cx = C('Cx')
add_ind('Cx', 0, 0, lambda: Type, [('Cx.o', lambda: Cx), ('Cx.w', lambda: arr(Cx, Nat, Cx, Cx)), ('Cx.a', lambda: arr(X, Cx))])
Ox, Wx, Ax = C('Cx.o'), C('Cx.w'), C('Cx.a')
def xrec(mot, o, w, a, c):                       # w(e, n, r, ihe, ihr)
    M = lam(Cx, mot); return C('Cx.rec', sortof(M(Ox)))(M, o, lamN(Cx, Nat, Cx, lambda e, n, r: mot(e), lambda e, n, r, h: mot(r), w), lam(X, a), c)
def xcase(mot, o, w, a, c): return xrec(mot, o, lambda e, n, r, h1, h2: w(e, n, r), a, c)
f1x = Def('f1x', lam(Cp, lambda x: cprec(lambda _: Cp, cl, cg, cg, x))); f2x = Def('f2x', lam(Cp, lambda x: cprec(lambda _: Cp, cl, cl, cg, x)))
cmpA = Def('cmpA', lamN(X, Cx, lambda x, b: xrec(lambda _: Cp, cg, lambda e, n, r, he, hr: f2x(he), lambda y: cX(x, y), b)))
cmpx = Def('cmpx', lam(Cx, lambda a: xrec(lambda _: arr(Cx, Cp), lam(Cx, lambda b: xcase(lambda _: Cp, ce, lambda e, n, r: cl, lambda y: cl, b)),
    lambda e, n, r, he, hr: lam(Cx, lambda b: xcase(lambda _: Cp, cg, lambda e2, n2, r2: thn(he(e2), thn(cmpN(n, n2), hr(r2))), lambda y: f1x(he(Ax(y))), b)), lambda x: cmpA(x), a)))
hdx = Def('hdx', lamN(Cx, Cx, lambda r, e: xcase(lambda _: Bool, tt, lambda e2, n, r2: isLt(cmpx(e2, e)), lambda x: isLt(cmpx(Ax(x), e)), r)))
okx = Def('okx', lamN(Cx, Nat, Cx, lambda e, n, r: xcase(lambda _: Bool, tt, lambda *_: tt, lambda x: natrec(lambda _: Bool, xcase(lambda _: Bool, ff, lambda *_: tt, lambda _: tt, r), lambda k, _: tt, n), e)))   # 排除 w (a x) 0 o
nfx = Def('nfx', lam(Cx, lambda a: xrec(lambda _: Bool, tt, lambda e, n, r, he, hr: band(he, band(hr, band(hdx(r, e), okx(e, n, r)))), lambda x: nX(x), a)))
Rx = RELN('Rx', Cx, cmpx, nfx)

f1eq = ThmN('f1eq', Cp, lambda x: eq(f1x(x), ce), lambda x, h: F, lambda x, h: cprec(lambda x: arr(eq(f1x(x), ce), F), lam(eq(cl, ce), lambda h: cpne(isLt, h, F)), lam(eq(cg, ce), lambda h: gt_ne(isEq, h, F)), lam(eq(cg, ce), lambda h: gt_ne(isEq, h, F)), x)(h))
f2eq = ThmN('f2eq', Cp, lambda x: eq(f2x(x), ce), lambda x, h: F, lambda x, h: cprec(lambda x: arr(eq(f2x(x), ce), F), lam(eq(cl, ce), lambda h: cpne(isLt, h, F)), lam(eq(cl, ce), lambda h: cpne(isLt, h, F)), lam(eq(cg, ce), lambda h: gt_ne(isEq, h, F)), x)(h))
f1lt = ThmN('f1lt', Cp, lambda x: eq(f1x(x), cl), lambda x, h: eq(x, cl), lambda x, h: cprec(lambda x: arr(eq(f1x(x), cl), eq(x, cl)), lam(eq(cl, cl), lambda h: h), lam(eq(cg, cl), lambda h: gt_ne(isLt, h, eq(ce, cl))), lam(eq(cg, cl), lambda h: h), x)(h))
f2lt = ThmN('f2lt', Cp, lambda x: eq(f2x(x), cl), lambda x, h: Or(eq(x, cl), eq(x, ce)), lambda x, h: cprec(lambda x: arr(eq(f2x(x), cl), Or(eq(x, cl), eq(x, ce))), lam(eq(cl, cl), lambda h: inl(eq(cl, cl), eq(cl, ce), h)),
    lam(eq(cl, cl), lambda h: inr(eq(ce, cl), eq(ce, ce), rfl(ce))), lam(eq(cg, cl), lambda h: inl(eq(cg, cl), eq(cg, ce), h)), x)(h))
def _xeq(a):
    m = lambda a: pi(Cx, lambda b: arr(eq(cmpx(a, b), ce), eq(a, b))); bad = lambda a, b, k: lam(eq(cmpx(a, b), ce), lambda h: bot(k(h), eq(a, b)))
    def w(e, n, r, he, hr):
        def ww(e2, n2, r2):
            def f(h):
                h1 = thn_eq(cmpx(e, e2), thn(cmpN(n, n2), cmpx(r, r2)), h); h2 = thn_eq(cmpN(n, n2), cmpx(r, r2), pr2(h1))
                return trans(cong(lambda e: Wx(e, n, r), he(e2, pr1(h1))), trans(cong(lambda n: Wx(e2, n, r), cmpN_eq(n, n2, pr1(h2))), cong(lambda r: Wx(e2, n2, r), hr(r2, pr2(h2)))))
            return lam(eq(cmpx(Wx(e, n, r), Wx(e2, n2, r2)), ce), f)
        a = Wx(e, n, r)
        return lam(Cx, lambda b: xcase(lambda b: arr(eq(cmpx(a, b), ce), eq(a, b)), bad(a, Ox, lambda h: gt_ne(isEq, ascribe(h, eq(cg, ce)), F)), ww, lambda y: bad(a, Ax(y), lambda h: f1eq(cmpx(e, Ax(y)), h)), b))
    o = lam(Cx, lambda b: xcase(lambda b: arr(eq(cmpx(Ox, b), ce), eq(Ox, b)), lam(eq(ce, ce), lambda h: rfl(Ox)), lambda e, n, r: bad(Ox, Wx(e, n, r), lambda h: cpne(isLt, ascribe(h, eq(cl, ce)), F)), lambda y: bad(Ox, Ax(y), lambda h: cpne(isLt, ascribe(h, eq(cl, ce)), F)), b))
    ax = lambda x: lam(Cx, lambda b: xcase(lambda b: arr(eq(cmpx(Ax(x), b), ce), eq(Ax(x), b)), bad(Ax(x), Ox, lambda h: gt_ne(isEq, ascribe(h, eq(cg, ce)), F)),
        lambda e, n, r: bad(Ax(x), Wx(e, n, r), lambda h: f2eq(cmpx(Ax(x), e), h)), lambda y: lam(eq(cmpx(Ax(x), Ax(y)), ce), lambda h: cong(lambda z: Ax(z), hX1(x, y, h))), b))
    return xrec(m, o, w, ax, a)
PO = props(Cx, cmpx, lam(Cx, lambda _: Z), lam(Nat, lambda _: Ox), Rx)
Y1 = Thm('Y1', PO[0], lam(Cx, _xeq))
Y2 = Thm('Y2', PO[1], lam(Cx, lambda a: xrec(lambda a: eq(cmpx(a, a), ce), rfl(ce), lambda e, n, r, he, hr: ascribe(thn2(cmpx(e, e), cmpN(n, n), cmpx(r, r), he, cmpN_refl(n), hr), eq(cmpx(Wx(e, n, r), Wx(e, n, r)), ce)), lambda x: hX2(x), a)))

# --- 可达性 ---
XA = lambda a: AccT(Cx, Rx, a)
def nxT(a): return eq(nfx(a), tt)
def x_parts(e, n, r, h):                         # nf (w e n r) 的四个分量
    q3 = band(hdx(r, e), okx(e, n, r)); q2 = band(nfx(r), q3); h = ascribe(h, eq(band(nfx(e), q2), tt)); k = b2(nfx(e), q2, h); l = b2(nfx(r), q3, k)
    return b1(nfx(e), q2, h), b1(nfx(r), q3, k), b1(hdx(r, e), okx(e, n, r), l), b2(hdx(r, e), okx(e, n, r), l)
def xmkR(a, b, h1, h2, h3): return ascribe(conj(h1, conj(h2, h3)), Rx(a, b))
def accE2(A, r, mot, minor, x, h):               # minor(x, h1, ih)，h1 给出前驱的可达性
    return C('Acc.rec', 0, 1)(A, r, lam(A, lambda x: lam(AccT(A, r, x), lambda _: mot(x))),
        lamN(A, lambda x: pi(A, lambda y: arr(r(y, x), AccT(A, r, y))), lambda x, _: pi(A, lambda y: arr(r(y, x), mot(y))), lambda x, h1, ih: minor(x, h1, ih)), x, h)
def r3x(h): return pr2(pr2(h))
xO = Thm('xO', XA(Ox), accI(Cx, Rx, Ox, lambda y, h: xcase(lambda y: arr(Rx(y, Ox), XA(y)), lam(Rx(Ox, Ox), lambda h: lt_ne_eq(ascribe(r3x(h), eq(ce, cl)), XA(Ox))),
    lambda e, n, r: lam(Rx(Wx(e, n, r), Ox), lambda h: gt_ne(isLt, ascribe(r3x(h), eq(cg, cl)), XA(Wx(e, n, r)))), lambda x: lam(Rx(Ax(x), Ox), lambda h: gt_ne(isLt, ascribe(r3x(h), eq(cg, cl)), XA(Ax(x)))), y)(h)))
def _xA1(e, he):
    Pe = lambda e: arr(nxT(e), piN(Nat, Cx, lambda n, r: arr(nxT(Wx(e, n, r)), XA(Wx(e, n, r)))))
    def me(e, H1, IHe):
        acce = C('Acc.intro', 1)(Cx, Rx, e, H1)
        def with_ne(ne):
            Qn = lambda n: pi(Cx, lambda r: arr(nxT(Wx(e, n, r)), XA(Wx(e, n, r))))
            def mn(n, IHn):
                Q3 = lambda r: arr(nxT(Wx(e, n, r)), XA(Wx(e, n, r)))
                def mr(r, IHr):
                    def low(hr):
                        A_ = Wx(e, n, r)
                        def y_w(e1, n1, r1):
                            y = Wx(e1, n1, r1); g = XA(y)
                            def f(hy):
                                ny = pr1(hy); ne1 = x_parts(e1, n1, r1, ny)[0]; t2 = thn(cmpN(n1, n), cmpx(r1, r))
                                def c1(h): return IHe(e1, xmkR(e1, e, ne1, ne, h), ne1, n1, r1, ny)
                                def c2(h):
                                    q = sym(Y1(e1, e, pr1(h))); ny2 = tr(sym(q), lambda e: nxT(Wx(e, n1, r1)), ny); G = XA(Wx(e, n1, r1))
                                    def cB(k):
                                        q2 = sym(cmpN_eq(n1, n, pr1(k))); ny3 = tr(sym(q2), lambda n: nxT(Wx(e, n, r1)), ny2)
                                        return tr(q2, lambda n: XA(Wx(e, n, r1)), IHr(r1, xmkR(r1, r, x_parts(e, n, r1, ny3)[1], x_parts(e, n, r, hr)[1], pr2(k)), ny3))
                                    s = orE(thn_lt(cmpN(n1, n), cmpx(r1, r), pr2(h)), G, lambda k: IHn(n1, ascribe(k, LN(n1, n)), r1, ny2), cB)
                                    return tr(q, lambda e: XA(Wx(e, n1, r1)), s)
                                return orE(thn_lt(cmpx(e1, e), t2, ascribe(r3x(hy), eq(thn(cmpx(e1, e), t2), cl))), g, c1, c2)
                            return lam(Rx(y, A_), f)
                        def y_a(x):              # y = a x，新情形
                            y = Ax(x)
                            return lam(Rx(y, A_), lambda hy: orE(f2lt(cmpx(y, e), ascribe(r3x(hy), eq(f2x(cmpx(y, e)), cl))), XA(y), lambda h: H1(y, xmkR(y, e, pr1(hy), ne, h)), lambda h: tr(sym(Y1(y, e, h)), lambda e: XA(e), acce)))
                        return accI(Cx, Rx, A_, lambda y, hy: xcase(lambda y: arr(Rx(y, A_), XA(y)), lam(Rx(Ox, A_), lambda _: xO), y_w, y_a, y)(hy))
                    return lam(nxT(Wx(e, n, r)), low)
                def go(r, hr):
                    def rw(e2, n2, r2):
                        r = Wx(e2, n2, r2)
                        def g(hr):
                            _, nr, hh, _ = x_parts(e, n, r, hr); ne2 = x_parts(e2, n2, r2, nr)[0]; return IHe(e2, xmkR(e2, e, ne2, ne, isLt1(cmpx(e2, e), hh)), ne2, n2, r2, nr)
                        return lam(nxT(Wx(e, n, r)), g)
                    def ra(x):                   # r = a x，新情形
                        def g(hr):
                            _, nr, hh, _ = x_parts(e, n, Ax(x), hr); return H1(Ax(x), xmkR(Ax(x), e, nr, ne, isLt1(cmpx(Ax(x), e), hh)))
                        return lam(nxT(Wx(e, n, Ax(x))), g)
                    ar = xcase(lambda r: arr(nxT(Wx(e, n, r)), XA(r)), lam(nxT(Wx(e, n, Ox)), lambda _: xO), rw, ra, r)(hr)
                    return accE(Cx, Rx, Q3, mr, r, ar)(hr)
                return lamN(Cx, lambda r: nxT(Wx(e, n, r)), go)
            return lam(Nat, lambda n: accE(Nat, LN, Qn, mn, n, accN(n)))
        return lam(nxT(e), with_ne)
    return accE2(Cx, Rx, Pe, me, e, he)
xA1 = ThmN('xA1', Cx, XA, lambda e, _: arr(nxT(e), piN(Nat, Cx, lambda n, r: arr(nxT(Wx(e, n, r)), XA(Wx(e, n, r))))), _xA1)
def _xAx(x):                                     # a x 可达：对 x 的可达性归纳，对 y 结构归纳
    def minor(x, ih):
        def f(y, h):
            Q = lambda y: arr(Rx(y, Ax(x)), XA(y))
            def w(e, n, r, he, hr):
                y = Wx(e, n, r)
                def g(h):
                    ny = pr1(h); ne = x_parts(e, n, r, ny)[0]; c = f1lt(cmpx(e, Ax(x)), ascribe(r3x(h), eq(f1x(cmpx(e, Ax(x))), cl)))
                    return xA1(e, he(xmkR(e, Ax(x), ne, pr1(pr2(h)), c)), ne, n, r, ny)
                return lam(Rx(y, Ax(x)), g)
            a = lambda x2: lam(Rx(Ax(x2), Ax(x)), lambda h: ih(x2, ascribe(h, RX(x2, x))))
            return xrec(Q, lam(Rx(Ox, Ax(x)), lambda _: xO), w, a, y)(h)
        return accI(Cx, Rx, Ax(x), f)
    return accE(X, RX, lambda x: XA(Ax(x)), minor, x, hX4(x))
xAx = ThmN('xAx', X, lambda x: XA(Ax(x)), _xAx)
xNF = ThmN('xNF', Cx, lambda a: arr(nxT(a), XA(a)), lambda a: xrec(lambda a: arr(nxT(a), XA(a)), lam(nxT(Ox), lambda _: xO),
    lambda e, n, r, he, hr: lam(nxT(Wx(e, n, r)), lambda h: (lambda ne: xA1(e, he(ne), ne, n, r, h))(x_parts(e, n, r, h)[0])), lambda x: lam(nxT(Ax(x)), lambda _: xAx(x)), a))
Y4 = Thm('Y4', PO[3], lam(Cx, lambda a: orE(bool_cases(nfx(a)), XA(a), lambda h: xNF(a, h), lambda h: accI(Cx, Rx, a, lambda y, k: bot(tf(trans(sym(pr1(pr2(k))), h)), XA(y))))))
