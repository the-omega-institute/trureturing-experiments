"""第 9.2 节：小良基树 V : Type 1，等词、属于、各类项的成员条件、∈-归纳、数。"""
from lib import *

Vt = C('V')
add_ind('V', 0, 0, lambda: Type1, [('V.mk', lambda: pi(Type, lambda A_: arr(arr(A_, Vt), Vt)))])
vm = C('V.mk')
def vrec(mot, k, x):                             # k(A, f, ih)
    M = lam(Vt, mot); return C('V.rec', sortof(M(fresh(Vt))))(M, lamN(Type, lambda A_: arr(A_, Vt), lambda A_, f: pi(A_, lambda a: mot(f(a))), k), x)
def vcase(mot, k, x): return vrec(mot, lambda A_, f, ih: k(A_, f), x)
dom = Def('dom', lam(Vt, lambda x: vrec(lambda _: Type, lambda A_, f, ih: A_, x)))
elt = Def('elt', lam(Vt, lambda x: vrec(lambda x: arr(dom(x), Vt), lambda A_, f, ih: f, x)))
eqV = Def('eqV', lam(Vt, lambda x: vrec(lambda _: arr(Vt, Prop), lambda A_, f, ih: lam(Vt, lambda y: vrec(lambda _: Prop, lambda B, g, _: And(
    pi(A_, lambda a: nn(Ex(B, lambda b: ih(a, g(b))))), pi(B, lambda b: nn(Ex(A_, lambda a: ih(a, g(b)))))), y)), x)))
memV = Def('memV', lamN(Vt, Vt, lambda z, x: nn(Ex(dom(x), lambda i: eqV(z, elt(x, i))))))
def nnI(h): return lam(Not(infer(h)), lambda n: n(h))
def bind(h, goal, k):                            # h : ¬¬∃…，goal = ¬G
    G = whnf(goal).a; E = whnf(whnf(infer(h)).a).a
    return lam(G, lambda g: h(lam(E, lambda e: exE(e, F, lambda w, hw: k(w, hw)(g)))))
def mI(z, x, i, e): return ascribe(nnI(exI(dom(x), lambda i: eqV(z, elt(x, i)), i, e)), memV(z, x))
def open_(h, z, x): return ascribe(h, nn(Ex(dom(x), lambda i: eqV(z, elt(x, i)))))
v_refl = ThmN('v_refl', Vt, lambda x: eqV(x, x), lambda x: vrec(lambda x: eqV(x, x), lambda A_, f, ih: ascribe(conj(
    lam(A_, lambda a: nnI(exI(A_, lambda b: eqV(f(a), f(b)), a, ih(a)))), lam(A_, lambda b: nnI(exI(A_, lambda a: eqV(f(a), f(b)), b, ih(b))))), eqV(vm(A_, f), vm(A_, f))), x))
def two_(x, mot, k):                             # 对 x 归纳、对 y 分情形；mot(x, y)
    return vrec(lambda x: pi(Vt, lambda y: mot(x, y)), lambda A_, f, ih: lam(Vt, lambda y: vcase(lambda y: mot(vm(A_, f), y), lambda B, g: k(A_, f, ih, B, g), y)), x)
def _sy(A_, f, ih, B, g):
    X, Y = vm(A_, f), vm(B, g); r1 = lambda b: nn(Ex(A_, lambda a: eqV(g(b), f(a)))); r2 = lambda a: nn(Ex(B, lambda b: eqV(g(b), f(a))))
    return lam(eqV(X, Y), lambda h: ascribe(conj(lam(B, lambda b: bind(pr2(h)(b), r1(b), lambda a, e: nnI(exI(A_, lambda a: eqV(g(b), f(a)), a, ih(a, g(b), e))))),
        lam(A_, lambda a: bind(pr1(h)(a), r2(a), lambda b, e: nnI(exI(B, lambda b: eqV(g(b), f(a)), b, ih(a, g(b), e)))))), eqV(Y, X)))
v_symm = ThmN('v_symm', Vt, lambda x: pi(Vt, lambda y: arr(eqV(x, y), eqV(y, x))), lambda x: two_(x, lambda x, y: arr(eqV(x, y), eqV(y, x)), _sy))
def _tr(A_, f, ih, B, g):
    X, Y = vm(A_, f), vm(B, g)
    def z(C_, k):
        Z_ = vm(C_, k); r1 = lambda a: nn(Ex(C_, lambda c: eqV(f(a), k(c)))); r2 = lambda c: nn(Ex(A_, lambda a: eqV(f(a), k(c))))
        def body(h, m):
            p = lam(A_, lambda a: bind(pr1(h)(a), r1(a), lambda b, e: bind(pr1(m)(b), r1(a), lambda c, e2: nnI(exI(C_, lambda c: eqV(f(a), k(c)), c, ih(a, g(b), k(c), e, e2))))))
            q = lam(C_, lambda c: bind(pr2(m)(c), r2(c), lambda b, e2: bind(pr2(h)(b), r2(c), lambda a, e: nnI(exI(A_, lambda a: eqV(f(a), k(c)), a, ih(a, g(b), k(c), e, e2))))))
            return ascribe(conj(p, q), eqV(X, Z_))
        return lamN(eqV(X, Y), eqV(Y, Z_), body)
    return lam(Vt, lambda w: vcase(lambda w: arr(eqV(X, Y), eqV(Y, w), eqV(X, w)), z, w))
v_trans = ThmN('v_trans', Vt, lambda x: pi(Vt, lambda y: pi(Vt, lambda z: arr(eqV(x, y), eqV(y, z), eqV(x, z)))), lambda x: two_(x, lambda x, y: pi(Vt, lambda z: arr(eqV(x, y), eqV(y, z), eqV(x, z))), _tr))
def _st(A_, f, ih, B, g):
    X, Y = vm(A_, f), vm(B, g)
    p = lambda a: Ex(B, lambda b: eqV(f(a), g(b))); q = lambda b: Ex(A_, lambda a: eqV(f(a), g(b)))
    return lam(nn(eqV(X, Y)), lambda h: ascribe(conj(lam(A_, lambda a: lam(Not(p(a)), lambda n: h(lam(eqV(X, Y), lambda k: pr1(k)(a)(n))))), lam(B, lambda b: lam(Not(q(b)), lambda n: h(lam(eqV(X, Y), lambda k: pr2(k)(b)(n)))))), eqV(X, Y)))
v_stab = ThmN('v_stab', Vt, lambda x: pi(Vt, lambda y: arr(nn(eqV(x, y)), eqV(x, y))), lambda x: two_(x, lambda x, y: arr(nn(eqV(x, y)), eqV(x, y)), _st))
def n3(t, h): return lam(t, lambda x: h(lam(Not(t), lambda n: n(x))))
m_stab = ThmN('m_stab', Vt, Vt, lambda z, x: nn(memV(z, x)), lambda z, x, h: memV(z, x), lambda z, x, h: ascribe(n3(Not(Ex(dom(x), lambda i: eqV(z, elt(x, i)))), h), memV(z, x)))
m_left = ThmN('m_left', Vt, Vt, Vt, lambda z, w, x: eqV(z, w), lambda z, w, x, e: memV(z, x), lambda z, w, x, e, h: memV(w, x), lambda z, w, x, e, h:
    ascribe(bind(open_(h, z, x), nn(Ex(dom(x), lambda i: eqV(w, elt(x, i)))), lambda i, k: nnI(exI(dom(x), lambda i: eqV(w, elt(x, i)), i, v_trans(w, z, elt(x, i), v_symm(z, w, e), k)))), memV(w, x)))
v_sub = ThmN('v_sub', Vt, lambda x: pi(Vt, lambda y: arr(eqV(x, y), pi(dom(x), lambda i: memV(elt(x, i), y)))), lambda x: two_(x, lambda x, y: arr(eqV(x, y), pi(dom(x), lambda i: memV(elt(x, i), y))),
    lambda A_, f, ih, B, g: lam(eqV(vm(A_, f), vm(B, g)), lambda h: ascribe(pr1(h), pi(A_, lambda i: memV(f(i), vm(B, g)))))))
m_right = ThmN('m_right', Vt, Vt, Vt, lambda z, x, y: eqV(x, y), lambda z, x, y, e: memV(z, x), lambda z, x, y, e, h: memV(z, y), lambda z, x, y, e, h:
    ascribe(bind(open_(h, z, x), nn(Ex(dom(y), lambda i: eqV(z, elt(y, i)))), lambda i, k: ascribe(m_left(elt(x, i), z, y, v_symm(z, elt(x, i), k), v_sub(x, y, e, i)), nn(Ex(dom(y), lambda i: eqV(z, elt(y, i)))))), memV(z, y)))
def _ext(A_, f, ih, B, g):
    X, Y = vm(A_, f), vm(B, g); s = lambda x, y: pi(Vt, lambda z: arr(memV(z, x), memV(z, y)))
    return lamN(s(X, Y), s(Y, X), lambda h, k: ascribe(conj(lam(A_, lambda a: open_(h(f(a), mI(f(a), X, a, v_refl(f(a)))), f(a), Y)),
        lam(B, lambda b: bind(open_(k(g(b), mI(g(b), Y, b, v_refl(g(b)))), g(b), X), nn(Ex(A_, lambda a: eqV(f(a), g(b)))), lambda a, e: nnI(exI(A_, lambda a: eqV(f(a), g(b)), a, v_symm(g(b), f(a), e)))))), eqV(X, Y)))
def subV(x, y): return pi(Vt, lambda z: arr(memV(z, x), memV(z, y)))
v_ext = ThmN('v_ext', Vt, lambda x: pi(Vt, lambda y: arr(subV(x, y), subV(y, x), eqV(x, y))), lambda x: two_(x, lambda x, y: arr(subV(x, y), subV(y, x), eqV(x, y)), _ext))

# --- 类项 ---
add_ind('Sub', 0, 2, lambda: pi(Type, lambda A_: arr(arr(A_, Prop), Type)), [('Sub.mk', lambda: pi(Type, lambda A_: pi(arr(A_, Prop), lambda p: pi(A_, lambda a: arr(p(a), C('Sub')(A_, p))))))])
def Sub(A_, p): return C('Sub')(A_, p)
val = Def('Sub.val', lamN(Type, lambda A_: arr(A_, Prop), lambda A_, p: Sub(A_, p), lambda A_, p, s: C('Sub.rec', 1)(A_, p, lam(Sub(A_, p), lambda _: A_), lamN(A_, lambda a: p(a), lambda a, h: a), s)))
prop = ThmN('Sub.prop', Type, lambda A_: arr(A_, Prop), lambda A_, p: Sub(A_, p), lambda A_, p, s: p(val(A_, p, s)), lambda A_, p, s: C('Sub.rec', 0)(A_, p, lam(Sub(A_, p), lambda s: p(val(A_, p, s))), lamN(A_, lambda a: p(a), lambda a, h: h), s))
pairV = Def('pairV', lamN(Vt, Vt, lambda x, y: vm(Bool, lam(Bool, lambda b: boolrec(lambda _: Vt, y, x, b)))))
def o2(a, b): return Not(And(Not(a), Not(b)))    # 否定翻译的析取
mem_pair = ThmN('mem_pair', Vt, Vt, Vt, lambda z, x, y: Iff(memV(z, pairV(x, y)), o2(eqV(z, x), eqV(z, y))), lambda z, x, y: (lambda P_, a, b: iffI(memV(z, P_), o2(a, b),
    lambda h: bind(open_(h, z, P_), o2(a, b), lambda i, e: boolrec(lambda i: arr(eqV(z, elt(P_, i)), o2(a, b)), lam(b, lambda e: lam(And(Not(a), Not(b)), lambda n: pr2(n)(e))), lam(a, lambda e: lam(And(Not(a), Not(b)), lambda n: pr1(n)(e))), i)(e)),
    lambda h: ascribe(lam(Not(Ex(Bool, lambda i: eqV(z, elt(P_, i)))), lambda n: h(conj(lam(a, lambda e: n(exI(Bool, lambda i: eqV(z, elt(P_, i)), tt, e))), lam(b, lambda e: n(exI(Bool, lambda i: eqV(z, elt(P_, i)), ff, e)))))), memV(z, P_))))(pairV(x, y), eqV(z, x), eqV(z, y)))
def SG(x): return C('Sigma', 1, 1)(dom(x), lam(dom(x), lambda i: dom(elt(x, i))))
def sgrec(x, v, mot, k, p): return C('Sigma.rec', v, 1, 1)(dom(x), lam(dom(x), lambda i: dom(elt(x, i))), lam(SG(x), mot), lamN(dom(x), lambda i: dom(elt(x, i)), k), p)
unV = Def('unV', lam(Vt, lambda x: vm(SG(x), lam(SG(x), lambda p: sgrec(x, 2, lambda _: Vt, lambda i, j: elt(elt(x, i), j), p)))))
mem_un = ThmN('mem_un', Vt, Vt, lambda z, x: Iff(memV(z, unV(x)), nn(Ex(Vt, lambda y: And(memV(y, x), memV(z, y))))), lambda z, x: (lambda G: iffI(memV(z, unV(x)), nn(G),
    lambda h: bind(open_(h, z, unV(x)), nn(G), lambda p, e: sgrec(x, 0, lambda p: arr(eqV(z, elt(unV(x), p)), nn(G)), lambda i, j: lam(eqV(z, elt(elt(x, i), j)), lambda e:
        nnI(exI(Vt, lambda y: And(memV(y, x), memV(z, y)), elt(x, i), conj(mI(elt(x, i), x, i, v_refl(elt(x, i))), mI(z, elt(x, i), j, e))))), p)(e)),
    lambda h: bind(h, memV(z, unV(x)), lambda y, k: bind(open_(pr1(k), y, x), memV(z, unV(x)), lambda i, e: bind(open_(m_right(z, y, elt(x, i), e, pr2(k)), z, elt(x, i)), memV(z, unV(x)), lambda j, e2:
        mI(z, unV(x), C('Sigma.mk', 1, 1)(dom(x), lam(dom(x), lambda i: dom(elt(x, i))), i, j), e2))))))(Ex(Vt, lambda y: And(memV(y, x), memV(z, y)))))
def subset(x, Q): return vm(Sub(dom(x), Q), lam(Sub(dom(x), Q), lambda i: elt(x, val(dom(x), Q, i))))
powV = Def('powV', lam(Vt, lambda x: vm(arr(dom(x), Prop), lam(arr(dom(x), Prop), lambda Q: subset(x, Q)))))
def _mp(z, x):
    c = lambda Q: Sub(dom(x), Q)
    def fwd(h):                                  # z ~ subset x Q ⟹ z ⊆ x
        return lamN(Vt, lambda w: memV(w, z), lambda w, m: bind(open_(h, z, powV(x)), memV(w, x), lambda Q, e: bind(open_(m_right(w, z, subset(x, Q), ascribe(e, eqV(z, subset(x, Q))), m), w, subset(x, Q)), memV(w, x), lambda i, e2: mI(w, x, val(dom(x), Q, i), e2))))
    def bwd(h):
        Q = lam(dom(x), lambda i: memV(elt(x, i), z)); s = subset(x, Q)
        p = lamN(Vt, lambda w: memV(w, z), lambda w, m: bind(open_(h(w, m), w, x), memV(w, s), lambda i, e: mI(w, s, C('Sub.mk')(dom(x), Q, i, m_left(w, elt(x, i), z, e, m)), e)))
        q = lamN(Vt, lambda w: memV(w, s), lambda w, m: bind(open_(m, w, s), memV(w, z), lambda i, e: m_left(elt(x, val(dom(x), Q, i)), w, z, v_symm(w, elt(x, val(dom(x), Q, i)), e), prop(dom(x), Q, i))))
        return mI(z, powV(x), Q, v_ext(z, s, p, q))
    return iffI(memV(z, powV(x)), subV(z, x), fwd, bwd)
mem_pow = ThmN('mem_pow', Vt, Vt, lambda z, x: Iff(memV(z, powV(x)), subV(z, x)), _mp)
PV = arr(Vt, Prop); FV_ = arr(Vt, Vt)
def INV(p): return piN(Vt, Vt, lambda x, y: arr(eqV(x, y), p(x), p(y)))
def STB(p): return pi(Vt, lambda x: arr(nn(p(x)), p(x)))
def CNG(f): return piN(Vt, Vt, lambda x, y: arr(eqV(x, y), eqV(f(x), f(y))))
sepV = Def('sepV', lamN(Vt, PV, lambda x, p: subset(x, lam(dom(x), lambda i: p(elt(x, i))))))
def _ms_(p, hi, hs, z, x):
    Q = lam(dom(x), lambda i: p(elt(x, i))); s = sepV(x, p); c = And(memV(z, x), p(z))
    fwd = lambda h: conj(bind(open_(h, z, s), memV(z, x), lambda i, e: mI(z, x, val(dom(x), Q, i), e)),
        hs(z, bind(open_(h, z, s), nn(p(z)), lambda i, e: nnI(hi(elt(x, val(dom(x), Q, i)), z, v_symm(z, elt(x, val(dom(x), Q, i)), e), prop(dom(x), Q, i))))))
    return iffI(memV(z, s), c, fwd, lambda h: bind(open_(pr1(h), z, x), memV(z, s), lambda i, e: mI(z, s, C('Sub.mk')(dom(x), Q, i, hi(z, elt(x, i), e, pr2(h))), e)))
mem_sep = ThmN('mem_sep', PV, INV, lambda p, h: STB(p), Vt, Vt, lambda p, hi, hs, z, x: Iff(memV(z, sepV(x, p)), And(memV(z, x), p(z))), _ms_)
imV = Def('imV', lamN(Vt, FV_, lambda x, f: vm(dom(x), lam(dom(x), lambda i: f(elt(x, i))))))
mem_im = ThmN('mem_im', FV_, CNG, Vt, Vt, lambda f, hc, z, x: Iff(memV(z, imV(x, f)), nn(Ex(Vt, lambda y: And(memV(y, x), eqV(z, f(y)))))), lambda f, hc, z, x: (lambda G: iffI(memV(z, imV(x, f)), nn(G),
    lambda h: bind(open_(h, z, imV(x, f)), nn(G), lambda i, e: nnI(exI(Vt, lambda y: And(memV(y, x), eqV(z, f(y))), elt(x, i), conj(mI(elt(x, i), x, i, v_refl(elt(x, i))), e)))),
    lambda h: bind(h, memV(z, imV(x, f)), lambda y, k: bind(open_(pr1(k), y, x), memV(z, imV(x, f)), lambda i, e: mI(z, imV(x, f), i, v_trans(z, f(y), f(elt(x, i)), pr2(k), hc(y, elt(x, i), e)))))))(Ex(Vt, lambda y: And(memV(y, x), eqV(z, f(y))))))
G2 = arr(Vt, Vt, Vt)
recV = Def('recV', lamN(G2, Vt, lambda g, x: vrec(lambda _: Vt, lambda A_, f, ih: g(vm(A_, ih), vm(A_, f)), x)))
rec_eq = ThmN('rec_eq', G2, Vt, lambda g, x: eq(recV(g, x), g(imV(x, recV(g)), x)), lambda g, x: vcase(lambda x: eq(recV(g, x), g(imV(x, recV(g)), x)), lambda A_, f: rfl(recV(g, vm(A_, f))), x))
def CNG2(g): return piN(Vt, Vt, Vt, Vt, lambda a, b, c, d: arr(eqV(a, b), eqV(c, d), eqV(g(a, c), g(b, d))))
def _rc(g, hg):
    def k(A_, f, ih, B, h):
        X, Y = vm(A_, f), vm(B, h); R1, R2 = lam(A_, lambda a: recV(g, f(a))), lam(B, lambda b: recV(g, h(b)))
        def body(e):
            e1 = ascribe(conj(lam(A_, lambda a: bind(pr1(e)(a), nn(Ex(B, lambda b: eqV(R1(a), R2(b)))), lambda b, q: nnI(exI(B, lambda b: eqV(R1(a), R2(b)), b, ih(a, h(b), q))))),
                lam(B, lambda b: bind(pr2(e)(b), nn(Ex(A_, lambda a: eqV(R1(a), R2(b)))), lambda a, q: nnI(exI(A_, lambda a: eqV(R1(a), R2(b)), a, ih(a, h(b), q)))))), eqV(vm(A_, R1), vm(B, R2)))
            return ascribe(hg(vm(A_, R1), vm(B, R2), X, Y, e1, e), eqV(recV(g, X), recV(g, Y)))
        return lam(eqV(X, Y), body)
    return lam(Vt, lambda x: two_(x, lambda x, y: arr(eqV(x, y), eqV(recV(g, x), recV(g, y))), k))
rec_cong = ThmN('rec_cong', G2, CNG2, lambda g, hg: piN(Vt, Vt, lambda x, y: arr(eqV(x, y), eqV(recV(g, x), recV(g, y)))), _rc)
eps_ind = ThmN('eps_ind', PV, INV, lambda p, h: STB(p), lambda p, h, h2: pi(Vt, lambda x: arr(pi(Vt, lambda y: arr(memV(y, x), p(y))), p(x))), Vt, lambda p, hi, hs, H, x: p(x),
    lambda p, hi, hs, H, x: vrec(lambda x: p(x), lambda A_, f, ih: H(vm(A_, f), lamN(Vt, lambda y: memV(y, vm(A_, f)), lambda y, m: hs(y, bind(open_(m, y, vm(A_, f)), nn(p(y)), lambda a, e: nnI(hi(f(a), y, v_symm(y, f(a), e), ih(a))))))), x))
