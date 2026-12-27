"""第 9.3 节：Coll*_φ 等价于小界原理；有界的收集成立；有描述算子时替换成立。φ 是对 eqV 不变的任意关系。"""
from vsets2 import *
G2p = arr(Vt, Vt, Prop)
def INV2(p): return piN(Vt, Vt, Vt, Vt, lambda x, x2, y, y2: arr(eqV(x, x2), eqV(y, y2), p(x, y), p(x2, y2)))
def COLL(p): return pi(Vt, lambda a: arr(pi(Vt, lambda x: arr(memV(x, a), Not(pi(Vt, lambda y: Not(p(x, y)))))), CB(p, a)))
def CB(p, a): return Not(pi(Vt, lambda b: Not(pi(Vt, lambda x: arr(memV(x, a), Not(pi(Vt, lambda y: Not(And(memV(y, b), p(x, y))))))))))
def BB(p, A_, f): return nn(Ex(Type, lambda B: Ex(arr(B, Vt), lambda g: pi(A_, lambda i: nn(Ex(B, lambda j: p(f(i), g(j))))))))
def BND(p): return piN(Type, lambda A_: arr(A_, Vt), lambda A_, f: arr(pi(A_, lambda i: nn(Ex(Vt, lambda y: p(f(i), y)))), BB(p, A_, f)))
def _fwd(p, hi, H):                              # Coll* ⟹ BND
    def body(A_, f, h):
        a = vm(A_, f)
        def pre(x, m): return lam(pi(Vt, lambda y: Not(p(x, y))), lambda n: open_(m, x, a)(lam(Ex(A_, lambda i: eqV(x, elt(a, i))), lambda e: exE(e, F, lambda i, q: h(i)(lam(Ex(Vt, lambda y: p(f(i), y)), lambda e2: exE(e2, F, lambda y, r: n(y, hi(f(i), x, y, y, v_symm(x, f(i), q), v_refl(y), r)))))))))
        c = H(a, lamN(Vt, lambda x: memV(x, a), pre)); goal = Ex(Type, lambda B: Ex(arr(B, Vt), lambda g: pi(A_, lambda i: nn(Ex(B, lambda j: p(f(i), g(j)))))))
        def onb(ng):
            def q(b, k):
                def pt(i):
                    Pj = lambda j: p(f(i), elt(b, j)); r = k(f(i), mI(f(i), a, i, v_refl(f(i))))
                    def onn(n):
                        def ony(y, u):
                            fin = lambda j, e: n(exI(dom(b), Pj, j, hi(f(i), f(i), y, elt(b, j), v_refl(f(i)), e, pr2(u))))
                            return open_(pr1(u), y, b)(lam(Ex(dom(b), lambda j: eqV(y, elt(b, j))), lambda e: exE(e, F, fin)))
                        return r(lamN(Vt, lambda y: And(memV(y, b), p(f(i), y)), ony))
                    return lam(Not(Ex(dom(b), Pj)), onn)
                return ng(exI(Type, lambda B: Ex(arr(B, Vt), lambda g: pi(A_, lambda i: nn(Ex(B, lambda j: p(f(i), g(j)))))), dom(b), exI(arr(dom(b), Vt), lambda g: pi(A_, lambda i: nn(Ex(dom(b), lambda j: p(f(i), g(j))))), elt(b), lam(A_, pt))))
            return c(lamN(Vt, lambda b: pi(Vt, lambda x: arr(memV(x, a), Not(pi(Vt, lambda y: Not(And(memV(y, b), p(x, y))))))), q))
        return lam(Not(goal), onb)
    return lamN(Type, lambda A_: arr(A_, Vt), lambda A_, f: pi(A_, lambda i: nn(Ex(Vt, lambda y: p(f(i), y)))), body)
def cover(p, hi, a, b, x, m, i, e, j, r):        # x ~ a_i，φ(a_i, b_j) ⟹ ∃ y∈b, φ(x, y)
    return conj(mI(elt(b, j), b, j, v_refl(elt(b, j))), hi(elt(a, i), x, elt(b, j), elt(b, j), v_symm(x, elt(a, i), e), v_refl(elt(b, j)), r))
def _bwd(p, hi, H):                              # BND ⟹ Coll*
    def body(a, h):
        f = elt(a); A_ = dom(a)
        h2 = lam(A_, lambda i: lam(Not(Ex(Vt, lambda y: p(f(i), y))), lambda n: h(f(i), mI(f(i), a, i, v_refl(f(i))))(lamN(Vt, lambda y: p(f(i), y), lambda y, r: n(exI(Vt, lambda y: p(f(i), y), y, r))))))
        def onb(nb):
            def fin(B, e):
                def g_(g, k):
                    b = vm(B, g)
                    def each(x, m): return lam(pi(Vt, lambda y: Not(And(memV(y, b), p(x, y)))), lambda n: open_(m, x, a)(lam(Ex(A_, lambda i: eqV(x, f(i))), lambda e: exE(e, F, lambda i, e: k(i)(lam(Ex(B, lambda j: p(f(i), g(j))), lambda q: exE(q, F, lambda j, r: n(g(j), cover(p, hi, a, b, x, m, i, e, j, r)))))))))
                    return nb(b, lamN(Vt, lambda x: memV(x, a), each))
                return exE(e, F, g_)
            return H(A_, f, h2)(lam(Ex(Type, lambda B: Ex(arr(B, Vt), lambda g: pi(A_, lambda i: nn(Ex(B, lambda j: p(f(i), g(j))))))), lambda e: exE(e, F, fin)))
        return lam(whnf(CB(p, a)).a, onb)
    return lamN(Vt, lambda a: pi(Vt, lambda x: arr(memV(x, a), Not(pi(Vt, lambda y: Not(p(x, y)))))), body)
P93a = ThmN('P93a', G2p, INV2, lambda p, hi: Iff(COLL(p), BND(p)), lambda p, hi: iffI(COLL(p), BND(p), lambda H: _fwd(p, hi, H), lambda H: _bwd(p, hi, H)))
# 有显式界 t 的收集：φ(x, y) ⟹ y ∈ t(x)
def _bc(p, hi, t, ht, hb, a, h):
    b = unV(imV(a, t))
    def each(x, m): return lam(pi(Vt, lambda y: Not(And(memV(y, b), p(x, y)))), lambda n: h(x, m)(lamN(Vt, lambda y: p(x, y), lambda y, r: n(y, conj(
        mpr(mem_un(y, imV(a, t)), nnI(exI(Vt, lambda w: And(memV(w, imV(a, t)), memV(y, w)), t(x), conj(mpr(mem_im(t, ht, t(x), a), nnI(exI(Vt, lambda w: And(memV(w, a), eqV(t(x), t(w))), x, conj(m, v_refl(t(x)))))), hb(x, y, r))))), r)))))
    return lam(whnf(CB(p, a)).a, lambda nb: nb(b, lamN(Vt, lambda x: memV(x, a), each)))
BColl = ThmN('BColl', G2p, INV2, FV_, lambda p, h, t: CNG(t), lambda p, h, t, h2: piN(Vt, Vt, lambda x, y: arr(p(x, y), memV(y, t(x)))), Vt,
    lambda p, h, t, h2, h3, a: pi(Vt, lambda x: arr(memV(x, a), Not(pi(Vt, lambda y: Not(p(x, y)))))), lambda p, h, t, h2, h3, a, h4: CB(p, a), _bc)
# 描述算子 ⟹ 替换（作为假设，不是定理）
DESC = pi(PV, lambda q: arr(nn(Ex(Vt, lambda y: q(y))), piN(Vt, Vt, lambda y, y2: arr(q(y), q(y2), eqV(y, y2))), Vt))
def SPEC(d): return pi(PV, lambda q: pi(nn(Ex(Vt, lambda y: q(y))), lambda h: pi(piN(Vt, Vt, lambda y, y2: arr(q(y), q(y2), eqV(y, y2))), lambda u: q(d(q, h, u)))))
def EXs(p, a): return pi(Vt, lambda x: arr(memV(x, a), nn(Ex(Vt, lambda y: p(x, y)))))
def UNs(p, a): return pi(Vt, lambda x: arr(memV(x, a), piN(Vt, Vt, lambda y, y2: arr(p(x, y), p(x, y2), eqV(y, y2)))))
def IMs(p, a, b): return pi(Vt, lambda z: Iff(memV(z, b), nn(Ex(Vt, lambda x: And(memV(x, a), p(x, z))))))
def _repl(d, sp, p, hi, a, h, u):
    A_, f = dom(a), elt(a); mm = lambda i: mI(f(i), a, i, v_refl(f(i))); q = lambda i: lam(Vt, lambda y: p(f(i), y))
    g = lam(A_, lambda i: d(q(i), h(f(i), mm(i)), u(f(i), mm(i)))); b = vm(A_, g); gs = lambda i: sp(q(i), h(f(i), mm(i)), u(f(i), mm(i)))
    P_ = lambda z: lambda x: And(memV(x, a), p(x, z))
    def pt(z): return iffI(memV(z, b), nn(Ex(Vt, P_(z))), lambda m: bind(open_(m, z, b), nn(Ex(Vt, P_(z))), lambda i, e: nnI(exI(Vt, P_(z), f(i), conj(mm(i), hi(f(i), f(i), g(i), z, v_refl(f(i)), v_symm(z, g(i), e), gs(i)))))),
        lambda m: bind(m, memV(z, b), lambda x, k: bind(open_(pr1(k), x, a), memV(z, b), lambda i, e: mI(z, b, i, u(f(i), mm(i), z, g(i), hi(x, f(i), z, z, e, v_refl(z), pr2(k)), gs(i))))))
    return exI(Vt, lambda b: IMs(p, a, b), b, lam(Vt, pt))
Repl = ThmN('Repl_of_desc', DESC, SPEC, G2p, lambda d, s, p: INV2(p), Vt, lambda d, s, p, h, a: EXs(p, a), lambda d, s, p, h, a, h2: UNs(p, a), lambda d, s, p, h, a, h2, h3: Ex(Vt, lambda b: IMs(p, a, b)), _repl)
