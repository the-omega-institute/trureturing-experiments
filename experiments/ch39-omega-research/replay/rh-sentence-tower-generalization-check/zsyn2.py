"""引理 A、B（稳定、替换）与 C（改名、代入）。每个构造子的同余只写一次（函数 cong），三次归纳都用它。"""
from zsyn import *

class Co:                                        # 一个语法参数的左右两个指称：b 是绑定的变元个数
    def __init__(s, b, L_, R_, rel, invL=None, invR=None, stL=None, stR=None): s.b, s.L, s.R, s.rel, s.invL, s.invR, s.stL, s.stR = b, L_, R_, rel, invL, invR, stL, stR
def cong_(c, d, co):                             # 各参数对应相关 ⟹ 整个构造子相关
    A_, B_ = op(c, d, [x.L for x in co]), op(c, d, [x.R for x in co])
    def e(i): return pr1(co[i].rel)              # eqV 部分
    def q(i): return pr2(co[i].rel)              # 真值部分
    def l(i): return wv(co[i].L)
    def r(i): return wv(co[i].R)
    def term(pf): return ascribe(conj(pf, iff_rfl(F)), Rel(A_, B_))
    def form(pf): return ascribe(conj(v_refl(omV), pf), Rel(A_, B_))
    if c in ('yo', 'zb'): return relR(A_)
    if c == 'yp': return term(pair_cong(l(0), r(0), l(1), r(1), e(0), e(1)))
    if c == 'yu': return term(un_cong(l(0), r(0), e(0)))
    if c == 'yw': return term(pow_cong(l(0), r(0), e(0)))
    if c == 'y1': return term(lift_cong(lam(Nat, lambda n: num(d[0](n))), l(0), r(0), e(0)))
    if c == 'y2': return term(fhat2_cong(d[0], l(0), r(0), l(1), r(1), e(0), e(1)))
    if c == 'ys':
        x_ = co[1]; p, p2 = lam(Vt, lambda x: wp(x_.L(x))), lam(Vt, lambda x: wp(x_.R(x)))
        iv = lambda f, p: lamN(Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, h: p(x), lambda x, y, h, k: ascribe(mp(pr2(f(x, y, h)), k), p(y))); sb = lambda f, p: lamN(Vt, lambda x: nn(p(x)), lambda x, h: f(x)(h))
        return term(sep_cong(p, iv(x_.invL, p), sb(x_.stL, p), p2, iv(x_.invR, p2), sb(x_.stR, p2), lam(Vt, lambda z: ascribe(pr2(x_.rel(z)), Iff(p(z), p2(z)))), l(0), r(0), e(0)))
    if c == 'yi':
        x_ = co[1]; f, g = lam(Vt, lambda x: wv(x_.L(x))), lam(Vt, lambda x: wv(x_.R(x))); cg_ = lambda k: lamN(Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, h: pr1(k(x, y, h)))
        return term(im_cong(f, cg_(x_.invL), g, cg_(x_.invR), lam(Vt, lambda z: pr1(x_.rel(z))), l(0), r(0), e(0)))
    if c in ('yr', 'yn'):
        x_ = co[0]; f, g = [lamN(Vt, Vt, lambda y, x, k=k: wv(k(y, x))) for k in (x_.L, x_.R)]
        hf = lamN(Vt, Vt, Vt, Vt, lambda y, y_, x, x2: eqV(y, y_), lambda y, y_, x, x2, h: eqV(x, x2), lambda y, y_, x, x2, h, k: pr1(x_.invL(y, y_, x, x2, h, k))); H = lamN(Vt, Vt, lambda y, x: pr1(x_.rel(y, x)))
        if c == 'yr': return term(v_trans(recV(f, l(1)), recV(f, r(1)), recV(g, r(1)), rec_cong(f, hf, l(1), r(1), e(1)), rec_ext(f, g, hf, H, r(1))))
        return term(v_trans(recN(f, l(1)), recN(f, r(1)), recN(g, r(1)), recN_cong(f, l(1), r(1), e(1)), lift_ext(FN(f), FN(g), FN_ext(f, g, hf, H), r(1))))
    if c == 'ze': return form(iffI(eqV(l(0), l(1)), eqV(r(0), r(1)), lambda h: v_trans(r(0), l(0), r(1), v_symm(l(0), r(0), e(0)), v_trans(l(0), l(1), r(1), h, e(1))), lambda h: v_trans(l(0), r(0), l(1), e(0), v_trans(r(0), r(1), l(1), h, v_symm(l(1), r(1), e(1))))))
    if c == 'zm': return form(iffI(memV(l(0), l(1)), memV(r(0), r(1)), lambda h: m_right(r(0), l(1), r(1), e(1), m_left(l(0), r(0), l(1), e(0), h)), lambda h: m_right(l(0), r(1), l(1), v_symm(l(1), r(1), e(1)), m_left(r(0), l(0), r(1), v_symm(l(0), r(0), e(0)), h))))
    if c in ('za', 'zo', 'zi'):
        a, b, a2, b2 = [wp(w) for w in (co[0].L, co[1].L, co[0].R, co[1].R)]
        if c == 'za': return form(iffI(And(a, b), And(a2, b2), lambda h: conj(mp(q(0), pr1(h)), mp(q(1), pr2(h))), lambda h: conj(mpr(q(0), pr1(h)), mpr(q(1), pr2(h)))))
        if c == 'zi': return form(iffI(arr(a, b), arr(a2, b2), lambda h: lam(a2, lambda x: mp(q(1), h(mpr(q(0), x)))), lambda h: lam(a, lambda x: mpr(q(1), h(mp(q(0), x))))))
        return form(iffI(o2(a, b), o2(a2, b2), lambda h: lam(And(Not(a2), Not(b2)), lambda n: h(conj(lam(a, lambda x: pr1(n)(mp(q(0), x))), lam(b, lambda x: pr2(n)(mp(q(1), x)))))),
            lambda h: lam(And(Not(a), Not(b)), lambda n: h(conj(lam(a2, lambda x: pr1(n)(mpr(q(0), x))), lam(b2, lambda x: pr2(n)(mpr(q(1), x))))))))
    p, p2, k = (lambda x: wp(co[0].L(x))), (lambda x: wp(co[0].R(x))), (lambda x: pr2(co[0].rel(x)))
    if c == 'zq': return form(iffI(pi(Vt, p), pi(Vt, p2), lambda h: lam(Vt, lambda x: mp(k(x), h(x))), lambda h: lam(Vt, lambda x: mpr(k(x), h(x)))))
    n = lambda p: pi(Vt, lambda x: Not(p(x)))
    if c == 'zx': return form(iffI(Not(n(p)), Not(n(p2)), lambda h: lam(n(p2), lambda m: h(lamN(Vt, lambda x: p(x), lambda x, y: m(x)(mp(k(x), y))))), lambda h: lam(n(p), lambda m: h(lamN(Vt, lambda x: p2(x), lambda x, y: m(x)(mpr(k(x), y)))))))
    raise Err(c)
def stab_(c, d, a, st):                          # 各构造子的真值稳定；st[i] 是参数的稳定
    t = Stb(op(c, d, a)); X = whnf(op(c, d, a)); p = spine(X)[1][1]
    def neg(q): return lam(nn(q), lambda h: ascribe(n3(whnf(q).a, h), q))
    if c[0] == 'y' or c == 'zb': f = lam(nn(F), lambda h: h(lam(F, lambda x: x)))
    elif c == 'ze': f = v_stab(wv(a[0]), wv(a[1]))
    elif c == 'zm': f = m_stab(wv(a[0]), wv(a[1]))
    elif c == 'za':
        x, y = wp(a[0]), wp(a[1]); f = lam(nn(And(x, y)), lambda h: conj(st[0](lam(Not(x), lambda n: h(lam(And(x, y), lambda p: n(pr1(p)))))), st[1](lam(Not(y), lambda n: h(lam(And(x, y), lambda p: n(pr2(p))))))))
    elif c == 'zi':
        x, y = wp(a[0]), wp(a[1]); f = lam(nn(arr(x, y)), lambda h: lam(x, lambda u: st[1](lam(Not(y), lambda n: h(lam(arr(x, y), lambda g: n(g(u))))))))
    elif c == 'zq':
        p = lambda x: wp(a[0](x)); f = lamN(nn(pi(Vt, p)), Vt, lambda h, x: st[0](x)(lam(Not(p(x)), lambda n: h(lam(pi(Vt, p), lambda g: n(g(x)))))))
    else: f = neg(p)                             # zo、zx 是否定
    return ascribe(f, t)
# --- 引理 A、B ---
def ABt(s): return And(pi(EnvV, lambda r: Stb(sem(s, r))), pi(EnvV, lambda r: pi(EnvV, lambda q: arr(EQ(r, q), Rel(sem(s, r), sem(s, q))))))
def aS(ab, r): return pr1(ab)(r)                 # ab : ABt s
def aB(ab, r, q, e): return pr2(ab)(r, q, e)
def rr(x, r, q, e): return eq_cv(x, x, r, q, v_refl(x), e)
def inv1(ab, r): return lambda x, y, h: aB(ab, cv(x, r), cv(y, r), eq_cv(x, y, r, r, h, eqR(r)))
def inv2(ab, r): return lambda y, y_, x, x2, h, k: aB(ab, cv(y, cv(x, r)), cv(y_, cv(x2, r)), eq_cv(y, y_, cv(x, r), cv(x2, r), h, eq_cv(x, x2, r, r, k, eqR(r))))
def _AB(c, d, a, ih):
    if c == 'yv': return ascribe(conj(lam(EnvV, lambda r: stab_('zb', [], [], [])), lamN(EnvV, EnvV, lambda r, q: EQ(r, q), lambda r, q, e: ascribe(conj(e(d[0]), iff_rfl(F)), Rel(sem(yv(d[0]), r), sem(yv(d[0]), q))))), ABt(yv(d[0])))
    s = C(c)(*_mix(c, d, a)); B = bds(c); D_ = lambda r: [den(sem(x), b, r) for x, b in zip(a, B)]
    def st(r): return ascribe(stab_(c, d, D_(r), [aS(i, r) if b == 0 else (lambda x, i=i: aS(i, cv(x, r))) for i, b in zip(ih, B)]), Stb(sem(s, r)))
    def cg_(r, q, e):
        co = []
        for x, i, b, l, m in zip(a, ih, B, D_(r), D_(q)):
            if b == 0: co.append(Co(0, l, m, aB(i, r, q, e)))
            elif b == 1: co.append(Co(1, l, m, lambda x, i=i: aB(i, cv(x, r), cv(x, q), rr(x, r, q, e)), inv1(i, r), inv1(i, q), lambda x, i=i: aS(i, cv(x, r)), lambda x, i=i: aS(i, cv(x, q))))
            else: co.append(Co(2, l, m, lambda y, x, i=i: aB(i, cv(y, cv(x, r)), cv(y, cv(x, q)), rr(y, cv(x, r), cv(x, q), rr(x, r, q, e))), inv2(i, r), inv2(i, q)))
        return ascribe(cong_(c, d, co), Rel(sem(s, r), sem(s, q)))
    return ascribe(conj(lam(EnvV, st), lamN(EnvV, EnvV, lambda r, q: EQ(r, q), cg_)), ABt(s))
def _mix(c, d, a):                               # 把两类参数按原来的次序拼回去
    d, a = list(d), list(a); return [a.pop(0) if x in '012' else d.pop(0) for x in KIND[c]]
AB = ThmN('AB', Sy, ABt, lambda s: syrec(ABt, _AB, s))
