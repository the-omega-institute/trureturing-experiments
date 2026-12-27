"""第 2.7 节：X ↦ Γ_X。记号由 0、加法、二元 Veblen 函数（跳过不动点的写法）和原子 a x（表示 Γ_x）组成。
输入与输出的形式同 epsx.py。比较用燃料递归；可达性的证明不依赖燃料是否足够。"""
from epsx import *

Gx = C('Gx')
add_ind('Gx', 0, 0, lambda: Type, [('Gx.o', lambda: Gx), ('Gx.v', lambda: arr(Gx, Gx, Nat, Gx, Gx)), ('Gx.a', lambda: arr(X, Gx))])
Og, Vg, Ag = C('Gx.o'), C('Gx.v'), C('Gx.a')     # v a b n r 表示 φ_a(b)·(n+1) + r
def grec(mot, o, v, a, c):                       # v(a, b, n, r, iha, ihb, ihr)
    M = lam(Gx, mot); return C('Gx.rec', sortof(M(Og)))(M, o, lamN(Gx, Gx, Nat, Gx, lambda a, b, n, r: mot(a), lambda a, b, n, r, h: mot(b), lambda a, b, n, r, h, k: mot(r), v), lam(X, a), c)
def gcase(mot, o, v, a, c): return grec(mot, o, lambda a, b, n, r, h1, h2, h3: v(a, b, n, r), a, c)
def Pg(a, b): return Vg(a, b, Z, Og)
cPc = Def('cPc', lamN(Cp, Cp, Cp, Cp, lambda x, u, v, w: cprec(lambda _: Cp, f1x(u), v, f2x(w), x)))      # 看 a 与 a' 的大小
f3g = Def('f3g', lamN(Cp, Cp, lambda x, y: cprec(lambda _: Cp, f1x(y), cg, cg, x)))        # 都小才小
f4g = Def('f4g', lamN(Cp, Cp, lambda x, y: cprec(lambda _: Cp, cl, cl, f2x(y), x)))        # 都大才大
def cP(ih, a, b, c, d): return cPc(ih(a, c), ih(b, Pg(c, d)), ih(b, d), ih(Pg(a, b), d))
def cbody(ih, x, y):
    return gcase(lambda _: Cp, gcase(lambda _: Cp, ce, lambda *_: cl, lambda _: cl, y),
        lambda a, b, n, r: gcase(lambda _: Cp, cg, lambda c, d, m, s: thn(cP(ih, a, b, c, d), thn(cmpN(n, m), ih(r, s))), lambda y: f3g(ih(a, Ag(y)), ih(b, Ag(y))), y),
        lambda x: gcase(lambda _: Cp, cg, lambda c, d, m, s: f4g(ih(Ag(x), c), ih(Ag(x), d)), lambda y: cX(x, y), y), x)
cmpF = Def('cmpF', lam(Nat, lambda k: natrec(lambda _: arr(Gx, Gx, Cp), lamN(Gx, Gx, lambda a, b: cg), lambda k, ih: lamN(Gx, Gx, lambda x, y: cbody(ih, x, y)), k)))
szg = Def('szg', lam(Gx, lambda a: grec(lambda _: Nat, one, lambda a, b, n, r, ha, hb, hr: su(add(add(ha, hb), hr)), lambda _: one, a)))
cmpG = Def('cmpG', lamN(Gx, Gx, lambda a, b: cmpF(add(szg(a), szg(b)), a, b)))
hdg = Def('hdg', lamN(Gx, Gx, Gx, lambda r, a, b: gcase(lambda _: Bool, tt, lambda c, d, n, s: isLt(cmpG(Pg(c, d), Pg(a, b))), lambda x: isLt(cmpG(Ag(x), Pg(a, b))), r)))
png = Def('png', lam(Gx, lambda a: grec(lambda _: Bool, tt, lambda a, b, n, r, ha, hb, hr: band(ha, band(hb, band(hr, hdg(r, a, b)))), lambda x: nX(x), a)))
Rk = Def('Rk', lamN(Gx, Gx, lambda x, y: And(eq(png(x), tt), And(eq(png(y), tt), Ex(Nat, lambda k: eq(cmpF(k, x, y), cl))))))

# --- Cp 上的小引理 ---
def cthm(name, f, val, concl, l, e, g):          # 对第一个 Cp 分情形
    n = 3 if f is cPc else 1; ts = [Cp] * n
    return ThmN(name, Cp, *ts, lambda x, *u: eq(f(x, *u), val), lambda x, *a: concl(x, *a[:n]), lambda x, *a: (lambda u, h: cprec(lambda x: arr(eq(f(x, *u), val), concl(x, *u)),
        lam(eq(f(cl, *u), val), lambda h: l(u, h)), lam(eq(f(ce, *u), val), lambda h: e(u, h)), lam(eq(f(cg, *u), val), lambda h: g(u, h)), x)(h))(a[:n], a[n]))
def GL(x, u, v, w): return Or(And(eq(x, cl), eq(u, cl)), Or(And(eq(x, ce), eq(v, cl)), Or(eq(w, cl), eq(w, ce))))
def tri_(x, u, v, w, i, h):
    a, b, c = And(eq(x, cl), eq(u, cl)), And(eq(x, ce), eq(v, cl)), Or(eq(w, cl), eq(w, ce))
    return inl(a, Or(b, c), h) if i == 0 else inr(a, Or(b, c), inl(b, c, h) if i == 1 else inr(b, c, h))
cPc_eq = cthm('cPc_eq', cPc, ce, lambda x, u, v, w: And(eq(x, ce), eq(v, ce)), lambda u, h: bot(f1eq(u[0], h), And(eq(cl, ce), eq(u[1], ce))),
    lambda u, h: conj(rfl(ce), ascribe(h, eq(u[1], ce))), lambda u, h: bot(f2eq(u[2], h), And(eq(cg, ce), eq(u[1], ce))))
cPc_lt = cthm('cPc_lt', cPc, cl, GL, lambda u, h: tri_(cl, *u, 0, conj(rfl(cl), f1lt(u[0], h))), lambda u, h: tri_(ce, *u, 1, conj(rfl(ce), ascribe(h, eq(u[1], cl)))), lambda u, h: tri_(cg, *u, 2, f2lt(u[2], h)))
f3eq = cthm('f3eq', f3g, ce, lambda x, y: F, lambda u, h: f1eq(u[0], h), lambda u, h: gt_ne(isEq, h, F), lambda u, h: gt_ne(isEq, h, F))
f3lt = cthm('f3lt', f3g, cl, lambda x, y: And(eq(x, cl), eq(y, cl)), lambda u, h: conj(rfl(cl), f1lt(u[0], h)), lambda u, h: gt_ne(isLt, h, And(eq(ce, cl), eq(u[0], cl))), lambda u, h: gt_ne(isLt, h, And(eq(cg, cl), eq(u[0], cl))))
f4eq = cthm('f4eq', f4g, ce, lambda x, y: F, lambda u, h: cpne(isLt, h, F), lambda u, h: cpne(isLt, h, F), lambda u, h: f2eq(u[0], h))
def LEQ(x): return Or(eq(x, cl), eq(x, ce))
f4lt = cthm('f4lt', f4g, cl, lambda x, y: Or(LEQ(x), LEQ(y)), lambda u, h: inl(LEQ(cl), LEQ(u[0]), inl(eq(cl, cl), eq(cl, ce), rfl(cl))), lambda u, h: inl(LEQ(ce), LEQ(u[0]), inr(eq(ce, cl), eq(ce, ce), rfl(ce))),
    lambda u, h: inr(LEQ(cg), LEQ(u[0]), f2lt(u[0], h)))

# --- 比较值为 eq 推出相等；没有东西小于 o ---
def _geq(k):
    m = lambda k: piN(Gx, Gx, lambda a, b: arr(eq(cmpF(k, a, b), ce), eq(a, b)))
    def st(k, ih):
        c = lambda a, b, f: lam(eq(cmpF(su(k), a, b), ce), f); q = lambda a: (lambda b: arr(eq(cmpF(su(k), a, b), ce), eq(a, b))); I = lambda x, y: cmpF(k, x, y)
        def v(a, b, n, r):
            x = Vg(a, b, n, r)
            def vv(c_, d, m, s):
                def f(h):
                    h1 = thn_eq(cP(I, a, b, c_, d), thn(cmpN(n, m), I(r, s)), h); hp = cPc_eq(I(a, c_), I(b, Pg(c_, d)), I(b, d), I(Pg(a, b), d), pr1(h1)); h2 = thn_eq(cmpN(n, m), I(r, s), pr2(h1))
                    return trans(cong(lambda z: Vg(z, b, n, r), ih(a, c_, pr1(hp))), trans(cong(lambda z: Vg(c_, z, n, r), ih(b, d, pr2(hp))),
                        trans(cong(lambda z: Vg(c_, d, z, r), cmpN_eq(n, m, pr1(h2))), cong(lambda z: Vg(c_, d, m, z), ih(r, s, pr2(h2))))))
                return c(x, Vg(c_, d, m, s), f)
            return lam(Gx, lambda b_: gcase(q(x), c(x, Og, lambda h: gt_ne(isEq, h, eq(x, Og))), vv, lambda y: c(x, Ag(y), lambda h: bot(f3eq(I(a, Ag(y)), I(b, Ag(y)), h), eq(x, Ag(y)))), b_))
        o = lam(Gx, lambda b: gcase(q(Og), c(Og, Og, lambda h: rfl(Og)), lambda a, b, n, r: c(Og, Vg(a, b, n, r), lambda h: cpne(isLt, h, eq(Og, Vg(a, b, n, r)))), lambda y: c(Og, Ag(y), lambda h: cpne(isLt, h, eq(Og, Ag(y)))), b))
        at = lambda x: lam(Gx, lambda b: gcase(q(Ag(x)), c(Ag(x), Og, lambda h: gt_ne(isEq, h, eq(Ag(x), Og))), lambda a, b, n, r: c(Ag(x), Vg(a, b, n, r), lambda h: bot(f4eq(I(Ag(x), a), I(Ag(x), b), h), eq(Ag(x), Vg(a, b, n, r)))),
            lambda y: c(Ag(x), Ag(y), lambda h: cong(lambda z: Ag(z), hX1(x, y, h))), b))
        return lam(Gx, lambda a: gcase(lambda a: pi(Gx, q(a)), o, v, at, a))
    return natrec(m, lamN(Gx, Gx, lambda a, b: eq(cmpF(Z, a, b), ce), lambda a, b, h: gt_ne(isEq, h, eq(a, b))), st, k)
geq = ThmN('geq', Nat, lambda k: piN(Gx, Gx, lambda a, b: arr(eq(cmpF(k, a, b), ce), eq(a, b))), _geq)
nolt = ThmN('nolt', Nat, Gx, lambda k, r: eq(cmpF(k, r, Og), cl), lambda k, r, h: F, lambda k, r, h: natrec(lambda k: arr(eq(cmpF(k, r, Og), cl), F), lam(eq(cmpF(Z, r, Og), cl), lambda h: gt_ne(isLt, h, F)),
    lambda k, _: gcase(lambda r: arr(eq(cmpF(su(k), r, Og), cl), F), lam(eq(ce, cl), lambda h: lt_ne_eq(h, F)), lambda a, b, n, r: lam(eq(cg, cl), lambda h: gt_ne(isLt, h, F)), lambda x: lam(eq(cg, cl), lambda h: gt_ne(isLt, h, F)), r), k)(h))
