"""第 2.7 节（续）：可达性。关系 Rk 只说“对某个燃料，比较值是 lt”，所以不需要燃料足够的引理。"""
from gam import *
from eps0 import _n0

GA = lambda a: AccT(Gx, Rk, a)
def pT(a): return eq(png(a), tt)
def g_parts(a, b, n, r, h):                      # pn (v a b n r) 的四个分量
    q3 = band(png(r), hdg(r, a, b)); q2 = band(png(b), q3); h = ascribe(h, eq(band(png(a), q2), tt)); k = b2(png(a), q2, h); l = b2(png(b), q3, k)
    return b1(png(a), q2, h), b1(png(b), q3, k), b1(png(r), hdg(r, a, b), l), b2(png(r), hdg(r, a, b), l)
def pnP(a, b, pa, pb): return ascribe(bnd(pa, bnd(pb, ascribe(rfl(tt), eq(band(png(Og), hdg(Og, a, b)), tt)))), pT(Pg(a, b)))
def mkRk(x, y, h1, h2, k, e): return ascribe(conj(h1, conj(h2, exI(Nat, lambda k: eq(cmpF(k, x, y), cl), k, ascribe(e, eq(cmpF(k, x, y), cl))))), Rk(x, y))
def kcase(h, x, y, goal, f):                     # 从 Rk x y 取出燃料，它不是 0；f(k, e)，e : cmpF (succ k) x y = lt
    return exE(pr2(pr2(h)), goal, lambda k, e: natrec(lambda k: arr(eq(cmpF(k, x, y), cl), goal), lam(eq(cmpF(Z, x, y), cl), lambda e: gt_ne(isLt, e, goal)), lambda k, _: lam(eq(cmpF(su(k), x, y), cl), lambda e: f(k, e)), k)(e))
def lowG(x, a, b, p1, pP, hd_): return mkRk(x, Pg(a, b), p1, pP, add(szg(x), szg(Pg(a, b))), isLt1(cmpG(x, Pg(a, b)), ascribe(hd_, eq(isLt(cmpG(x, Pg(a, b))), tt))))      # 首项条件给出 Rk
gO = Thm('gO', GA(Og), accI(Gx, Rk, Og, lambda y, h: exE(pr2(pr2(h)), GA(y), lambda k, e: bot(nolt(k, y, e), GA(y)))))
def _gA1(w, hw):                                 # φ_a(b) 可达 ⟹ 一切 φ_a(b)·(n+1) + r 可达
    M = lambda w: piN(Gx, Gx, lambda a, b: arr(eq(w, Pg(a, b)), pT(a), pT(b), piN(Nat, Gx, lambda n, r: arr(pT(Vg(a, b, n, r)), GA(Vg(a, b, n, r))))))
    def me(w, H1, IH):
        def f(a, b, e, pa, pb):
            P0 = Pg(a, b); pP = pnP(a, b, pa, pb); I = lambda k: (lambda x, y: cmpF(k, x, y))
            H1_ = lambda y, h: H1(y, tr(sym(e), lambda w: Rk(y, w), h))
            IH_ = lambda a1, b1, h, p1, p2: IH(Pg(a1, b1), tr(sym(e), lambda w: Rk(Pg(a1, b1), w), h), a1, b1, rfl(Pg(a1, b1)), p1, p2)
            Q3 = lambda n: (lambda r: arr(pT(Vg(a, b, n, r)), GA(Vg(a, b, n, r)))); Qn = lambda n: pi(Gx, Q3(n))
            def mn(n, IHn):
                def mr(r, IHr):
                    def low(hr):
                        A_ = Vg(a, b, n, r)
                        def y_v(a1, b1, n1, r1):
                            y = Vg(a1, b1, n1, r1); g = GA(y)
                            def f(hy):
                                py = pr1(hy); p1, p2, _, _ = g_parts(a1, b1, n1, r1, py)
                                def body(k, e_):
                                    i = I(k); cp = cP(i, a1, b1, a, b); t2 = thn(cmpN(n1, n), i(r1, r))
                                    c1 = lambda h: IH_(a1, b1, mkRk(Pg(a1, b1), P0, pnP(a1, b1, p1, p2), pP, su(k), cong(lambda x: thn(x, thn(cmpN(Z, Z), i(Og, Og))), h)), p1, p2)(n1, r1, py)
                                    def c2(h):
                                        hp = cPc_eq(i(a1, a), i(b1, P0), i(b1, b), i(Pg(a1, b1), b), pr1(h)); q1 = sym(geq(k, a1, a, pr1(hp))); q2 = sym(geq(k, b1, b, pr2(hp)))
                                        py2 = tr(sym(q2), lambda b: pT(Vg(a, b, n1, r1)), tr(sym(q1), lambda a: pT(Vg(a, b1, n1, r1)), py)); G = GA(Vg(a, b, n1, r1))
                                        def cB(k2):
                                            q3 = sym(cmpN_eq(n1, n, pr1(k2))); py3 = tr(sym(q3), lambda n: pT(Vg(a, b, n, r1)), py2)
                                            return tr(q3, lambda n: GA(Vg(a, b, n, r1)), IHr(r1, mkRk(r1, r, g_parts(a, b, n, r1, py3)[2], g_parts(a, b, n, r, hr)[2], k, pr2(k2)), py3))
                                        s = orE(thn_lt(cmpN(n1, n), i(r1, r), pr2(h)), G, lambda k2: IHn(n1, ascribe(k2, LN(n1, n)), r1, py2), cB)
                                        return tr(q2, lambda b: GA(Vg(a1, b, n1, r1)), tr(q1, lambda a: GA(Vg(a, b, n1, r1)), s))
                                    return orE(thn_lt(cp, t2, ascribe(e_, eq(thn(cp, t2), cl))), g, c1, c2)
                                return kcase(hy, y, A_, g, body)
                            return lam(Rk(y, A_), f)
                        def y_a(x): y = Ag(x); return lam(Rk(y, A_), lambda hy: kcase(hy, y, A_, GA(y), lambda k, e_: H1_(y, mkRk(y, P0, pr1(hy), pP, su(k), e_))))
                        return accI(Gx, Rk, A_, lambda y, hy: gcase(lambda y: arr(Rk(y, A_), GA(y)), lam(Rk(Og, A_), lambda _: gO), y_v, y_a, y)(hy))
                    return lam(pT(Vg(a, b, n, r)), low)
                def go(r, hr):
                    def rv(a2, b2_, n2, r2):
                        r = Vg(a2, b2_, n2, r2)
                        def g(hr):
                            _, _, nr, hh = g_parts(a, b, n, r, hr); p1, p2, _, _ = g_parts(a2, b2_, n2, r2, nr); return IH_(a2, b2_, lowG(Pg(a2, b2_), a, b, pnP(a2, b2_, p1, p2), pP, hh), p1, p2)(n2, r2, nr)
                        return lam(pT(Vg(a, b, n, r)), g)
                    def ra(x): return lam(pT(Vg(a, b, n, Ag(x))), lambda hr: (lambda q: H1_(Ag(x), lowG(Ag(x), a, b, q[2], pP, q[3])))(g_parts(a, b, n, Ag(x), hr)))
                    ar = gcase(lambda r: arr(pT(Vg(a, b, n, r)), GA(r)), lam(pT(Vg(a, b, n, Og)), lambda _: gO), rv, ra, r)(hr)
                    return accE(Gx, Rk, Q3(n), mr, r, ar)(hr)
                return lamN(Gx, lambda r: pT(Vg(a, b, n, r)), go)
            return lam(Nat, lambda n: accE(Nat, LN, Qn, mn, n, accN(n)))
        return lamN(Gx, Gx, lambda a, b: eq(w, Pg(a, b)), lambda a, b, e: pT(a), lambda a, b, e, h: pT(b), f)
    return accE2(Gx, Rk, M, me, w, hw)
gA1 = ThmN('gA1', Gx, GA, lambda w, _: piN(Gx, Gx, lambda a, b: arr(eq(w, Pg(a, b)), pT(a), pT(b), piN(Nat, Gx, lambda n, r: arr(pT(Vg(a, b, n, r)), GA(Vg(a, b, n, r)))))), _gA1)
def upA(a, b, n, r, p, h): q = g_parts(a, b, n, r, p); return gA1(Pg(a, b), h, a, b, rfl(Pg(a, b)), q[0], q[1], n, r, p)
def _gP(a, ha):                                  # a、b 可达 ⟹ φ_a(b) 可达
    def ma(a, H1a, IHa):
        acca = C('Acc.intro', 1)(Gx, Rk, a, H1a)
        def mb(pa, b, H1b, IHb):
            accb = C('Acc.intro', 1)(Gx, Rk, b, H1b)
            def fb(pb):
                P0 = Pg(a, b); pP = pnP(a, b, pa, pb); Q = lambda y: arr(Rk(y, P0), GA(y))
                def y_v(a1, b1, n1, r1, _1, h2, _3):
                    y = Vg(a1, b1, n1, r1); g = GA(y)
                    def f(hy):
                        py = pr1(hy); p1, p2, _, _ = g_parts(a1, b1, n1, r1, py); up = lambda h: upA(a1, b1, n1, r1, py, h)
                        def body(k, e_):
                            i = lambda x, y: cmpF(k, x, y); u = [i(a1, a), i(b1, P0), i(b1, b), i(Pg(a1, b1), b)]; cp = cPc(*u); t2 = thn(cmpN(n1, Z), i(r1, Og))
                            z1 = lambda z: up(IHa(a1, mkRk(a1, a, p1, pa, k, pr1(z)), p1, b1, h2(mkRk(b1, P0, p2, pP, k, pr2(z))), p2))
                            z2 = lambda z: up(tr(sym(geq(k, a1, a, pr1(z))), lambda a: GA(Pg(a, b1)), IHb(b1, mkRk(b1, b, p2, pb, k, pr2(z)), p2)))
                            z3 = lambda z: up(H1b(Pg(a1, b1), mkRk(Pg(a1, b1), b, pnP(a1, b1, p1, p2), pb, k, z)))
                            z4 = lambda z: up(tr(sym(geq(k, Pg(a1, b1), b, z)), lambda b: GA(b), accb))
                            c1 = lambda h: orE(cPc_lt(*u, h), g, z1, lambda z: orE(z, g, z2, lambda z: orE(z, g, z3, z4)))
                            c2 = lambda h: orE(thn_lt(cmpN(n1, Z), i(r1, Og), pr2(h)), g, lambda z: _n0(n1, z, g), lambda z: bot(nolt(k, r1, pr2(z)), g))
                            return orE(thn_lt(cp, t2, ascribe(e_, eq(thn(cp, t2), cl))), g, c1, c2)
                        return kcase(hy, y, P0, g, body)
                    return lam(Rk(y, P0), f)
                def y_a(x):
                    y = Ag(x); g = GA(y)
                    def f(hy):
                        py = pr1(hy); s = lambda c, pc, H, acc, k, z: orE(z, g, lambda h: H(y, mkRk(y, c, py, pc, k, h)), lambda h: tr(sym(geq(k, y, c, h)), lambda c: GA(c), acc))
                        return kcase(hy, y, P0, g, lambda k, e_: orE(f4lt(cmpF(k, y, a), cmpF(k, y, b), ascribe(e_, eq(f4g(cmpF(k, y, a), cmpF(k, y, b)), cl))), g, lambda z: s(a, pa, H1a, acca, k, z), lambda z: s(b, pb, H1b, accb, k, z)))
                    return lam(Rk(y, P0), f)
                return accI(Gx, Rk, P0, lambda y, hy: grec(Q, lam(Rk(Og, P0), lambda _: gO), y_v, y_a, y)(hy))
            return lam(pT(b), fb)
        return lamN(pT(a), Gx, lambda pa, b: GA(b), lambda pa, b, hb: accE2(Gx, Rk, lambda b: arr(pT(b), GA(Pg(a, b))), lambda b, H, IH: mb(pa, b, H, IH), b, hb))
    return accE2(Gx, Rk, lambda a: arr(pT(a), pi(Gx, lambda b: arr(GA(b), pT(b), GA(Pg(a, b))))), ma, a, ha)
gP = ThmN('gP', Gx, GA, lambda a, _: arr(pT(a), pi(Gx, lambda b: arr(GA(b), pT(b), GA(Pg(a, b))))), _gP)
def _gAx(x):                                     # Γ_x 可达
    def minor(x, ih):
        def f(y, h):
            A_ = Ag(x); Q = lambda y: arr(Rk(y, A_), GA(y))
            def v(a, b, n, r, ha, hb, hr):
                y = Vg(a, b, n, r); g = GA(y)
                def f2(h):
                    py = pr1(h); pA = pr1(pr2(h)); p1, p2, _, _ = g_parts(a, b, n, r, py)
                    def body(k, e_):
                        l = f3lt(cmpF(k, a, A_), cmpF(k, b, A_), ascribe(e_, eq(f3g(cmpF(k, a, A_), cmpF(k, b, A_)), cl)))
                        return upA(a, b, n, r, py, gP(a, ha(mkRk(a, A_, p1, pA, k, pr1(l))), p1, b, hb(mkRk(b, A_, p2, pA, k, pr2(l))), p2))
                    return kcase(h, y, A_, g, body)
                return lam(Rk(y, A_), f2)
            at = lambda x2: lam(Rk(Ag(x2), A_), lambda h: kcase(h, Ag(x2), A_, GA(Ag(x2)), lambda k, e_: ih(x2, ascribe(conj(ascribe(pr1(h), eq(nX(x2), tt)), conj(ascribe(pr1(pr2(h)), eq(nX(x), tt)), ascribe(e_, eq(cX(x2, x), cl)))), RX(x2, x)))))
            return grec(Q, lam(Rk(Og, A_), lambda _: gO), v, at, y)(h)
        return accI(Gx, Rk, Ag(x), f)
    return accE(X, RX, lambda x: GA(Ag(x)), minor, x, hX4(x))
gAx = ThmN('gAx', X, lambda x: GA(Ag(x)), _gAx)
gNF = ThmN('gNF', Gx, lambda a: arr(pT(a), GA(a)), lambda a: grec(lambda a: arr(pT(a), GA(a)), lam(pT(Og), lambda _: gO),
    lambda a, b, n, r, ha, hb, hr: lam(pT(Vg(a, b, n, r)), lambda h: (lambda q: upA(a, b, n, r, h, gP(a, ha(q[0]), q[0], b, hb(q[1]), q[1])))(g_parts(a, b, n, r, h))), lambda x: lam(pT(Ag(x)), lambda _: gAx(x)), a))
gAll = ThmN('gAll', Gx, GA, lambda a: orE(bool_cases(png(a)), GA(a), lambda h: gNF(a, h), lambda h: accI(Gx, Rk, a, lambda y, k: bot(tf(trans(sym(pr1(pr2(k))), h)), GA(y)))))
