"""第 9.2 节（续）：类项的同余，数，ω，lift，沿记号的递归，(Z3)(Z6)(Z7)，以及末步的四个归约。"""
from vsets import *
from eps0 import cmpN, cmpN_eq, cmpN_succ, cl, ce, cg, Cp, cprec, cpne, gt_ne, lt_ne_eq, isLt, isEq, accI

def ext_iff(x, y, f, g): return v_ext(x, y, lamN(Vt, lambda z: memV(z, x), f), lamN(Vt, lambda z: memV(z, y), g))
def o2l(a, b, h): return lam(And(Not(a), Not(b)), lambda n: pr1(n)(h))
def o2r(a, b, h): return lam(And(Not(a), Not(b)), lambda n: pr2(n)(h))
def o2E(h, goal, f, g):                          # h : ¬(¬a ∧ ¬b)，goal = ¬G
    _, (na, nb) = dec(whnf(infer(h)).a, 'And'); a, b = whnf(na).a, whnf(nb).a; G = whnf(goal).a
    return lam(G, lambda x: h(conj(lam(a, lambda u: f(u)(x)), lam(b, lambda u: g(u)(x)))))
def nneg(t, h): return ascribe(h, t)             # t 展开后是否定
# --- 类项的同余 ---
pair_cong = ThmN('pair_cong', Vt, Vt, Vt, Vt, lambda a, b, c, d: eqV(a, b), lambda a, b, c, d, h: eqV(c, d), lambda a, b, c, d, h, k: eqV(pairV(a, c), pairV(b, d)),
    lambda a, b, c, d, h, k: ext_iff(pairV(a, c), pairV(b, d),
        lambda z, m: mpr(mem_pair(z, b, d), o2E(mp(mem_pair(z, a, c), m), o2(eqV(z, b), eqV(z, d)), lambda u: o2l(eqV(z, b), eqV(z, d), v_trans(z, a, b, u, h)), lambda u: o2r(eqV(z, b), eqV(z, d), v_trans(z, c, d, u, k)))),
        lambda z, m: mpr(mem_pair(z, a, c), o2E(mp(mem_pair(z, b, d), m), o2(eqV(z, a), eqV(z, c)), lambda u: o2l(eqV(z, a), eqV(z, c), v_trans(z, b, a, u, v_symm(a, b, h))), lambda u: o2r(eqV(z, a), eqV(z, c), v_trans(z, d, c, u, v_symm(c, d, k)))))))
def _unc(x, y, h):
    P_ = lambda x, z: lambda w: And(memV(w, x), memV(z, w))
    def half(x, y, h): return lambda z, m: mpr(mem_un(z, y), bind(mp(mem_un(z, x), m), nn(Ex(Vt, P_(y, z))), lambda w, k: nnI(exI(Vt, P_(y, z), w, conj(m_right(w, x, y, h, pr1(k)), pr2(k))))))
    return ext_iff(unV(x), unV(y), half(x, y, h), half(y, x, v_symm(x, y, h)))
un_cong = ThmN('un_cong', Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, h: eqV(unV(x), unV(y)), _unc)
pow_cong = ThmN('pow_cong', Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, h: eqV(powV(x), powV(y)), lambda x, y, h: ext_iff(powV(x), powV(y),
    lambda z, m: mpr(mem_pow(z, y), lamN(Vt, lambda w: memV(w, z), lambda w, k: m_right(w, x, y, h, mp(mem_pow(z, x), m)(w, k)))),
    lambda z, m: mpr(mem_pow(z, x), lamN(Vt, lambda w: memV(w, z), lambda w, k: m_right(w, y, x, v_symm(x, y, h), mp(mem_pow(z, y), m)(w, k))))))
sep_cong = ThmN('sep_cong', PV, INV, lambda p, h: STB(p), PV, lambda p, h, h2, q: INV(q), lambda p, h, h2, q, h3: STB(q), lambda p, h, h2, q, h3, h4: pi(Vt, lambda z: Iff(p(z), q(z))),
    Vt, Vt, lambda *a: eqV(a[7], a[8]), lambda *a: eqV(sepV(a[7], a[0]), sepV(a[8], a[3])), lambda p, hi, hs, q, hi2, hs2, H, x, y, e: ext_iff(sepV(x, p), sepV(y, q),
        lambda z, m: (lambda k: mpr(mem_sep(q, hi2, hs2, z, y), conj(m_right(z, x, y, e, pr1(k)), mp(H(z), pr2(k)))))(mp(mem_sep(p, hi, hs, z, x), m)),
        lambda z, m: (lambda k: mpr(mem_sep(p, hi, hs, z, x), conj(m_right(z, y, x, v_symm(x, y, e), pr1(k)), mpr(H(z), pr2(k)))))(mp(mem_sep(q, hi2, hs2, z, y), m))))
im_cong = ThmN('im_cong', FV_, CNG, FV_, lambda f, h, g: CNG(g), lambda f, h, g, h2: pi(Vt, lambda z: eqV(f(z), g(z))), Vt, Vt, lambda *a: eqV(a[5], a[6]), lambda *a: eqV(imV(a[5], a[0]), imV(a[6], a[2])),
    lambda f, hf, g, hg, H, x, y, e: (lambda half: ext_iff(imV(x, f), imV(y, g), half(f, hf, g, hg, H, x, y, e), half(g, hg, f, hf, lam(Vt, lambda z: v_symm(f(z), g(z), H(z))), y, x, v_symm(x, y, e))))(
        lambda f, hf, g, hg, H, x, y, e: lambda z, m: mpr(mem_im(g, hg, z, y), bind(mp(mem_im(f, hf, z, x), m), nn(Ex(Vt, lambda w: And(memV(w, y), eqV(z, g(w))))),
            lambda w, k: nnI(exI(Vt, lambda w: And(memV(w, y), eqV(z, g(w))), w, conj(m_right(w, x, y, e, pr1(k)), v_trans(z, f(w), g(w), pr2(k), H(w)))))))))
# --- 后继与数 ---
SV = Def('SV', lam(Vt, lambda x: unV(pairV(x, pairV(x, x)))))
def _mS(z, x):
    a, b = memV(z, x), eqV(z, x); X2 = pairV(x, x); PR = pairV(x, X2); G = o2(a, b)
    def fwd(m):
        def k(y, h):
            c1 = lambda u: o2l(a, b, m_right(z, y, x, u, pr2(h)))
            c2 = lambda u: o2E(mp(mem_pair(z, x, x), m_right(z, y, X2, u, pr2(h))), G, lambda v: o2r(a, b, v), lambda v: o2r(a, b, v))
            return o2E(mp(mem_pair(y, x, X2), pr1(h)), G, c1, c2)
        return bind(mp(mem_un(z, PR), m), G, k)
    def bwd(h):
        P_ = lambda y: And(memV(y, PR), memV(z, y)); g = nn(Ex(Vt, P_))
        f = lambda u: nnI(exI(Vt, P_, x, conj(mpr(mem_pair(x, x, X2), o2l(eqV(x, x), eqV(x, X2), v_refl(x))), u)))
        f2 = lambda u: nnI(exI(Vt, P_, X2, conj(mpr(mem_pair(X2, x, X2), o2r(eqV(X2, x), eqV(X2, X2), v_refl(X2))), mpr(mem_pair(z, x, x), o2l(eqV(z, x), eqV(z, x), u)))))
        return mpr(mem_un(z, PR), o2E(h, g, f, f2))
    return iffI(memV(z, SV(x)), G, fwd, bwd)
mem_S = ThmN('mem_S', Vt, Vt, lambda z, x: Iff(memV(z, SV(x)), o2(memV(z, x), eqV(z, x))), _mS)
S_cong = ThmN('S_cong', Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, h: eqV(SV(x), SV(y)), lambda x, y, h: un_cong(pairV(x, pairV(x, x)), pairV(y, pairV(y, y)), pair_cong(x, y, pairV(x, x), pairV(y, y), h, pair_cong(x, y, x, y, h, h))))
num = Def('num', lam(Nat, lambda n: natrec(lambda _: Vt, vm(Empty, lam(Empty, lambda e: C('Empty.rec', 2)(lam(Empty, lambda _: Vt), e))), lambda k, ih: SV(ih), n)))
mem0 = ThmN('mem0', Vt, lambda z: Not(memV(z, num(Z))), lambda z: lam(memV(z, num(Z)), lambda h: open_(h, z, num(Z))(lam(Ex(Empty, lambda i: eqV(z, elt(num(Z), i))), lambda e: exE(e, F, lambda i, _: C('Empty.rec', 0)(lam(Empty, lambda _: F), i))))))
irr = ThmN('irr', Vt, lambda x: Not(memV(x, x)), lambda x: eps_ind(lam(Vt, lambda x: Not(memV(x, x))), lamN(Vt, Vt, lambda x, y: eqV(x, y), lambda x, y, e: Not(memV(x, x)), lambda x, y, e, n: lam(memV(y, y), lambda h: n(m_left(y, x, x, v_symm(x, y, e), m_right(y, y, x, v_symm(x, y, e), h))))),
    lamN(Vt, lambda x: nn(Not(memV(x, x))), lambda x, h: n3(memV(x, x), h)), lamN(Vt, lambda x: pi(Vt, lambda y: arr(memV(y, x), Not(memV(y, y)))), lambda x, H: lam(memV(x, x), lambda h: H(x, h, h))), x))
def LTn(a, b): return eq(cmpN(a, b), cl)
def _ltS(a):                                     # k < n+1 ⟹ k < n ∨ k = n
    m = lambda a: pi(Nat, lambda b: arr(LTn(a, su(b)), Or(LTn(a, b), eq(a, b))))
    z = lam(Nat, lambda b: natrec(lambda b: arr(LTn(Z, su(b)), Or(LTn(Z, b), eq(Z, b))), lam(LTn(Z, one), lambda _: inr(LTn(Z, Z), eq(Z, Z), rfl(Z))), lambda k, _: lam(LTn(Z, su(su(k))), lambda _: inl(LTn(Z, su(k)), eq(Z, su(k)), rfl(cl))), b))
    def s(a, ih): return lam(Nat, lambda b: natrec(lambda b: arr(LTn(su(a), su(b)), Or(LTn(su(a), b), eq(su(a), b))),
        lam(LTn(su(a), one), lambda h: bot(natrec(lambda a: arr(eq(cmpN(a, Z), cl), F), lam(eq(ce, cl), lambda h: lt_ne_eq(h, F)), lambda k, _: lam(eq(cg, cl), lambda h: gt_ne(isLt, h, F)), a)(h), Or(LTn(su(a), Z), eq(su(a), Z)))),
        lambda k, _: lam(LTn(su(a), su(su(k))), lambda h: orE(ih(k, ascribe(h, LTn(a, su(k)))), Or(LTn(su(a), su(k)), eq(su(a), su(k))), lambda u: inl(LTn(su(a), su(k)), eq(su(a), su(k)), u), lambda u: inr(LTn(su(a), su(k)), eq(su(a), su(k)), cong(lambda x: su(x), u)))), b))
    return natrec(m, z, s, a)
ltS = ThmN('ltS', Nat, lambda a: pi(Nat, lambda b: arr(LTn(a, su(b)), Or(LTn(a, b), eq(a, b)))), _ltS)
lt_mem = ThmN('lt_mem', Nat, lambda n: pi(Nat, lambda k: arr(LTn(k, n), memV(num(k), num(n)))), lambda n: natrec(lambda n: pi(Nat, lambda k: arr(LTn(k, n), memV(num(k), num(n)))),
    lam(Nat, lambda k: natrec(lambda k: arr(LTn(k, Z), memV(num(k), num(Z))), lam(LTn(Z, Z), lambda h: lt_ne_eq(h, memV(num(Z), num(Z)))), lambda k, _: lam(LTn(su(k), Z), lambda h: gt_ne(isLt, h, memV(num(su(k)), num(Z)))), k)),
    lambda n, ih: lamN(Nat, lambda k: LTn(k, su(n)), lambda k, h: mpr(mem_S(num(k), num(n)), orE(ltS(k, n, h), o2(memV(num(k), num(n)), eqV(num(k), num(n))),
        lambda u: o2l(memV(num(k), num(n)), eqV(num(k), num(n)), ih(k, u)), lambda u: o2r(memV(num(k), num(n)), eqV(num(k), num(n)), tr(u, lambda n: eqV(num(k), num(n)), v_refl(num(k))))))), n))
def _gt(a):                                      # cmpN a b = gt ⟹ cmpN b a = lt
    m = lambda a: pi(Nat, lambda b: arr(eq(cmpN(a, b), cg), LTn(b, a)))
    z = lam(Nat, lambda b: natrec(lambda b: arr(eq(cmpN(Z, b), cg), LTn(b, Z)), lam(eq(ce, cg), lambda h: cpne(isEq, h, LTn(Z, Z))), lambda k, _: lam(eq(cl, cg), lambda h: cpne(isLt, h, LTn(su(k), Z))), b))
    s = lambda a, ih: lam(Nat, lambda b: natrec(lambda b: arr(eq(cmpN(su(a), b), cg), LTn(b, su(a))), lam(eq(cg, cg), lambda _: rfl(cl)), lambda k, _: lam(eq(cmpN(su(a), su(k)), cg), lambda h: ascribe(ih(k, h), LTn(su(k), su(a)))), b))
    return natrec(m, z, s, a)
gt_lt = ThmN('gt_lt', Nat, lambda a: pi(Nat, lambda b: arr(eq(cmpN(a, b), cg), LTn(b, a))), _gt)
def _inj(m, n, e):
    g = eq(m, n); c = cmpN(m, n)
    return cprec(lambda x: arr(eq(c, x), g), lam(eq(c, cl), lambda h: bot(irr(num(m), m_right(num(m), num(n), num(m), v_symm(num(m), num(n), e), lt_mem(n, m, h))), g)), lam(eq(c, ce), lambda h: cmpN_eq(m, n, h)),
        lam(eq(c, cg), lambda h: bot(irr(num(n), m_right(num(n), num(m), num(n), e, lt_mem(m, n, gt_lt(m, n, h)))), g)), c)(rfl(c))
num_inj = ThmN('num_inj', Nat, Nat, lambda m, n: eqV(num(m), num(n)), lambda m, n, e: eq(m, n), _inj)
omV = Def('omV', vm(Nat, num))
def inom(z): return ascribe                       # memV z omV 展开就是 ¬¬∃ n, eqV z (num n)
def OM(z): return nn(Ex(Nat, lambda n: eqV(z, num(n))))
def omE(h, z): return ascribe(h, OM(z))
def omI(z, n, e): return ascribe(nnI(exI(Nat, lambda n: eqV(z, num(n)), n, e)), memV(z, omV))
bt = lam(Vt, lambda _: F)
zeroV = Def('zeroV', sepV(omV, bt))
bt_i = lamN(Vt, Vt, lambda x, y: eqV(x, y), F, lambda x, y, e, h: h); bt_s = lamN(Vt, nn(F), lambda x, h: h(lam(F, lambda x: x)))
zero_num = Thm('zero_num', eqV(zeroV, num(Z)), ext_iff(zeroV, num(Z), lambda z, m: bot(pr2(mp(mem_sep(bt, bt_i, bt_s, z, omV), m)), memV(z, num(Z))), lambda z, m: bot(mem0(z, m), memV(z, zeroV))))
Z3a = Thm('Z3a', memV(zeroV, omV), omI(zeroV, Z, zero_num))
Z3b = ThmN('Z3b', Vt, lambda x: memV(x, omV), lambda x, h: memV(SV(x), omV), lambda x, h: bind(omE(h, x), memV(SV(x), omV), lambda n, e: omI(SV(x), su(n), S_cong(x, num(n), e))))
def _Z3c(x, h):
    Py = lambda y: And(memV(y, omV), eqV(x, SV(y))); a, b = eqV(x, zeroV), nn(Ex(Vt, Py)); G = o2(a, b)
    return bind(omE(h, x), G, lambda n, e: natrec(lambda n: arr(eqV(x, num(n)), G), lam(eqV(x, num(Z)), lambda e: o2l(a, b, v_trans(x, num(Z), zeroV, e, v_symm(zeroV, num(Z), zero_num)))),
        lambda k, _: lam(eqV(x, num(su(k))), lambda e: o2r(a, b, nnI(exI(Vt, Py, num(k), conj(omI(num(k), k, v_refl(num(k))), e))))), n)(e))
Z3c = ThmN('Z3c', Vt, lambda x: memV(x, omV), lambda x, h: o2(eqV(x, zeroV), nn(Ex(Vt, lambda y: And(memV(y, omV), eqV(x, SV(y)))))), _Z3c)
# --- lift ---
NV = arr(Nat, Vt)
def LP(x): return lam(Nat, lambda n: eqV(x, num(n)))
def LK(g, x): return vm(Sub(Nat, LP(x)), lam(Sub(Nat, LP(x)), lambda s: g(val(Nat, LP(x), s))))
liftV = Def('liftV', lamN(NV, Vt, lambda g, x: unV(LK(g, x))))
def _lkc(g, x, y, h):
    def half(x, y, h): return lambda z, m: bind(open_(m, z, LK(g, x)), memV(z, LK(g, y)), lambda s, e: (lambda n, p: mI(z, LK(g, y), C('Sub.mk')(Nat, LP(y), n, v_trans(y, x, num(n), v_symm(x, y, h), p)), e))(val(Nat, LP(x), s), prop(Nat, LP(x), s)))
    return ext_iff(LK(g, x), LK(g, y), half(x, y, h), half(y, x, v_symm(x, y, h)))
lift_cong = ThmN('lift_cong', NV, Vt, Vt, lambda g, x, y: eqV(x, y), lambda g, x, y, h: eqV(liftV(g, x), liftV(g, y)), lambda g, x, y, h: un_cong(LK(g, x), LK(g, y), _lkc(g, x, y, h)))
def _ln(g, m):
    K_ = LK(g, num(m)); P_ = lambda z: lambda y: And(memV(y, K_), memV(z, y))
    def fwd(z, h):
        def k(y, u): return bind(open_(pr1(u), y, K_), memV(z, g(m)), lambda s, e: (lambda n, p: m_right(z, y, g(m), tr(sym(num_inj(m, n, p)), lambda n: eqV(y, g(n)), e), pr2(u)))(val(Nat, LP(num(m)), s), prop(Nat, LP(num(m)), s)))
        return bind(mp(mem_un(z, K_), h), memV(z, g(m)), k)
    def bwd(z, h): return mpr(mem_un(z, K_), nnI(exI(Vt, P_(z), g(m), conj(mI(g(m), K_, C('Sub.mk')(Nat, LP(num(m)), m, v_refl(num(m))), v_refl(g(m))), h))))
    return ext_iff(liftV(g, num(m)), g(m), fwd, bwd)
lift_num = ThmN('lift_num', NV, Nat, lambda g, m: eqV(liftV(g, num(m)), g(m)), _ln)
fhat = Def('fhat', lamN(arr(Nat, Nat), Vt, lambda f, x: liftV(lam(Nat, lambda n: num(f(n))), x)))
fhat2 = Def('fhat2', lamN(arr(Nat, Nat, Nat), Vt, Vt, lambda f, x, y: liftV(lam(Nat, lambda m: liftV(lam(Nat, lambda n: num(f(m, n))), y)), x)))
Z6 = ThmN('Z6', arr(Nat, Nat), Nat, lambda f, m: eqV(fhat(f, num(m)), num(f(m))), lambda f, m: lift_num(lam(Nat, lambda n: num(f(n))), m))
Z6b = ThmN('Z6b', arr(Nat, Nat, Nat), Nat, Nat, lambda f, m, n: eqV(fhat2(f, num(m), num(n)), num(f(m, n))), lambda f, m, n: v_trans(fhat2(f, num(m), num(n)), liftV(lam(Nat, lambda n: num(f(m, n))), num(n)), num(f(m, n)),
    lift_num(lam(Nat, lambda m: liftV(lam(Nat, lambda k: num(f(m, k))), num(n))), m), lift_num(lam(Nat, lambda k: num(f(m, k))), n)))
def _f2c(f, x, x2, y, y2, h, k):
    g = lambda y: lam(Nat, lambda m: liftV(lam(Nat, lambda n: num(f(m, n))), y))
    K1_, K2_ = LK(g(y), x2), LK(g(y2), x2)
    def half(y, y2, k): return lambda z, m: bind(open_(m, z, LK(g(y), x2)), memV(z, LK(g(y2), x2)), lambda s, e: mI(z, LK(g(y2), x2), s, v_trans(z, g(y)(val(Nat, LP(x2), s)), g(y2)(val(Nat, LP(x2), s)), e, lift_cong(lam(Nat, lambda n: num(f(val(Nat, LP(x2), s), n))), y, y2, k))))
    return v_trans(liftV(g(y), x), liftV(g(y), x2), liftV(g(y2), x2), lift_cong(g(y), x, x2, h), un_cong(K1_, K2_, ext_iff(K1_, K2_, half(y, y2, k), half(y2, y, v_symm(y, y2, k)))))
fhat2_cong = ThmN('fhat2_cong', arr(Nat, Nat, Nat), Vt, Vt, Vt, Vt, lambda f, x, x2, y, y2: eqV(x, x2), lambda f, x, x2, y, y2, h: eqV(y, y2), lambda f, x, x2, y, y2, h, k: eqV(fhat2(f, x, y), fhat2(f, x2, y2)), _f2c)
