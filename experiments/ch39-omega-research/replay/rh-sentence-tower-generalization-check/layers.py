"""第 3.1、3.5 节：SEL 及四个运算，沿 SEL 等式的搬运。"""
from lib import *

def _fields(k):                                  # k(C, S, E, refl, symm, trans, stab 的类型)
    return pi(Type, lambda c: pi(arr(c, Prop), lambda s: pi(arr(c, c, Prop), lambda e: arr(
        pi(c, lambda x: e(x, x)),
        pi(c, lambda x: pi(c, lambda y: arr(e(x, y), e(y, x)))),
        pi(c, lambda x: pi(c, lambda y: pi(c, lambda z: arr(e(x, y), e(y, z), e(x, z))))),
        pi(c, lambda x: pi(c, lambda y: arr(s(x), s(y), nn(e(x, y)), e(x, y)))),
        k))))
SEL = C('SEL')
add_ind('SEL', 0, 0, lambda: Type1, [('SEL.mk', lambda: _fields(SEL))])
def selrec(v, mot, minor, s):
    M = lam(SEL, mot)
    t = whnf(cty(C('SEL.mk'))); xs = []
    while t.t == 'p': x = fresh(t.a); xs.append(x); t = whnf(inst(t.b, x))
    return C('SEL.rec', v)(M, lams(xs, minor(*xs)), s)
cC = Def('SEL.C', lam(SEL, lambda s: selrec(2, lambda _: Type, lambda *f: f[0], s)))
cS = Def('SEL.S', lam(SEL, lambda s: selrec(1, lambda s: arr(cC(s), Prop), lambda *f: f[1], s)))
cE = Def('SEL.E', lam(SEL, lambda s: selrec(1, lambda s: arr(cC(s), cC(s), Prop), lambda *f: f[2], s)))
_t = [lambda s: pi(cC(s), lambda x: cE(s, x, x)),
      lambda s: pi(cC(s), lambda x: pi(cC(s), lambda y: arr(cE(s, x, y), cE(s, y, x)))),
      lambda s: pi(cC(s), lambda x: pi(cC(s), lambda y: pi(cC(s), lambda z: arr(cE(s, x, y), cE(s, y, z), cE(s, x, z))))),
      lambda s: pi(cC(s), lambda x: pi(cC(s), lambda y: arr(cS(s, x), cS(s, y), nn(cE(s, x, y)), cE(s, x, y))))]
rE, sE, tE, stE = [Thm('SEL.' + n, pi(SEL, t), lam(SEL, lambda s, t=t, i=i: selrec(0, t, lambda *f: f[3 + i], s)))
                   for i, (n, t) in enumerate(zip(['refl', 'symm', 'trans', 'stab'], _t))]
mk = C('SEL.mk')
natL = Def('natL', mk(Nat, lam(Nat, lambda _: T), lam(Nat, lambda x: lam(Nat, lambda y: eq(x, y))),
    lam(Nat, rfl), lam(Nat, lambda x: lam(Nat, lambda y: lam(eq(x, y), sym))),
    lam(Nat, lambda x: lam(Nat, lambda y: lam(Nat, lambda z: lam(eq(x, y), lambda h: lam(eq(y, z), lambda k: trans(h, k)))))),
    lam(Nat, lambda x: lam(Nat, lambda y: lam(T, lambda _: lam(T, lambda _: lam(nn(eq(x, y)), lambda h: stab_em(natEM(x, y), eq(x, y), h))))))))
emptyL = Def('emptyL', mk(Empty, lam(Empty, lambda _: F), lam(Empty, lambda _: lam(Empty, lambda _: T)),
    lam(Empty, lambda _: triv), lam(Empty, lambda _: lam(Empty, lambda _: lam(T, lambda _: triv))),
    lam(Empty, lambda _: lam(Empty, lambda _: lam(Empty, lambda _: lam(T, lambda _: lam(T, lambda _: triv))))),
    lam(Empty, lambda _: lam(Empty, lambda _: lam(F, lambda _: lam(F, lambda _: lam(nn(T), lambda _: triv)))))))
def cl1(A, X): return pi(cC(A), lambda x: arr(X(x), cS(A, x)))
def cl2(A, X): return pi(cC(A), lambda x: arr(cS(A, x), nn(X(x)), X(x)))
def cl3(A, X): return pi(cC(A), lambda x: pi(cC(A), lambda y: arr(cS(A, x), cS(A, y), cE(A, x, y), X(x), X(y))))
def _powL(A):
    c = arr(cC(A), Prop)
    s = lam(c, lambda X: And(cl1(A, X), And(cl2(A, X), cl3(A, X))))
    e = lam(c, lambda X: lam(c, lambda Y: pi(cC(A), lambda x: arr(cS(A, x), Iff(X(x), Y(x))))))
    E = lambda X, Y: e(X, Y)
    def stab(X, Y, sX, sY, h):
        def body(x, sx):
            def f(hx): return pr1(pr2(sY))(x, sx, lam(Not(Y(x)), lambda ny: h(lam(E(X, Y), lambda k: ny(mp(k(x, sx), hx))))))
            def g(hy): return pr1(pr2(sX))(x, sx, lam(Not(X(x)), lambda nx: h(lam(E(X, Y), lambda k: nx(mpr(k(x, sx), hy))))))
            return iffI(X(x), Y(x), f, g)
        return lam(cC(A), lambda x: lam(cS(A, x), lambda sx: body(x, sx)))
    return mk(c, s, e, lam(c, lambda X: lam(cC(A), lambda x: lam(cS(A, x), lambda _: iff_rfl(X(x))))),
        lam(c, lambda X: lam(c, lambda Y: lam(E(X, Y), lambda h: lam(cC(A), lambda x: lam(cS(A, x), lambda sx: iff_symm(h(x, sx))))))),
        lam(c, lambda X: lam(c, lambda Y: lam(c, lambda W: lam(E(X, Y), lambda h: lam(E(Y, W), lambda k: lam(cC(A), lambda x: lam(cS(A, x), lambda sx: iff_trans(h(x, sx), k(x, sx))))))))),
        lam(c, lambda X: lam(c, lambda Y: lam(s(X), lambda sX: lam(s(Y), lambda sY: lam(nn(E(X, Y)), lambda h: stab(X, Y, sX, sY, h)))))))
powL = Def('powL', lam(SEL, _powL))

FAM = arr(Nat, SEL)
def SigT(f): return C('Sigma', 1, 1)(Nat, lam(Nat, lambda n: cC(f(n))))
def pair(f, n, v): return C('Sigma.mk', 1, 1)(Nat, lam(Nat, lambda k: cC(f(k))), n, v)
def sigrec(f, v, mot, minor, a):                 # minor(n, x)
    return C('Sigma.rec', v, 1, 1)(Nat, lam(Nat, lambda k: cC(f(k))), lam(SigT(f), mot),
        lam(Nat, lambda n: lam(cC(f(n)), lambda x: minor(n, x))), a)
fst = Def('fst', lam(FAM, lambda f: lam(SigT(f), lambda a: sigrec(f, 1, lambda _: Nat, lambda n, x: n, a))))
snd = Def('snd', lam(FAM, lambda f: lam(SigT(f), lambda a: sigrec(f, 1, lambda a: cC(f(fst(f, a))), lambda n, x: x, a))))
trF = Def('trF', lam(FAM, lambda f: lam(Nat, lambda m: lam(Nat, lambda n: lam(eq(m, n), lambda h: lam(cC(f(m)), lambda x:
    J(h, lambda y, e: cC(f(y)), x)))))))
# L3（Hedberg）：对任意类型，相等可判定推出等式的证明唯一。不用证明无关性。
EMt = lambda al: piN(al, al, lambda a, b: Or(eq(a, b), Not(eq(a, b))))
def _uip(al, em, p, q, h1, h2):
    def f(y, e):                                 # e : p = y ⟼ p = y，值与 e 无关
        return C('Or.rec', 0)(eq(p, y), Not(eq(p, y)), lam(Or(eq(p, y), Not(eq(p, y))), lambda _: eq(p, y)), lam(eq(p, y), lambda x: x), lam(Not(eq(p, y)), lambda x: bot(x(e), eq(p, y))), em(p, y))
    def fc(o):                                   # 对 em 的值分情形：f 是常值
        return C('Or.rec', 0)(eq(p, q), Not(eq(p, q)), lam(Or(eq(p, q), Not(eq(p, q))), lambda o: eq(g(o, h1), g(o, h2))), lam(eq(p, q), lambda x: rfl(x)), lam(Not(eq(p, q)), lambda x: bot(x(h1), eq(g(C('Or.inr')(eq(p, q), Not(eq(p, q)), x), h1), g(C('Or.inr')(eq(p, q), Not(eq(p, q)), x), h2)))), o)
    def g(o, e): return C('Or.rec', 0)(eq(p, q), Not(eq(p, q)), lam(Or(eq(p, q), Not(eq(p, q))), lambda _: eq(p, q)), lam(eq(p, q), lambda x: x), lam(Not(eq(p, q)), lambda x: bot(x(e), eq(p, q))), o)
    st = lambda y, k: J(k, lambda y, k: eq(trans(sym(k), k), rfl(y)), rfl(rfl(p)))                     # trans (sym k) k = rfl
    aux = lambda h: J(h, lambda y, h: eq(trans(sym(f(p, rfl(p))), f(y, h)), h), st(p, f(p, rfl(p))))   # 任何 h 都由 f h 恢复
    return trans(sym(aux(h1)), trans(ascribe(cong(lambda k: trans(sym(f(p, rfl(p))), k), fc(em(p, q))), eq(trans(sym(f(p, rfl(p))), f(q, h1)), trans(sym(f(p, rfl(p))), f(q, h2)))), aux(h2)))
uip = ThmN('uip_of_em', Type, lambda al: EMt(al), lambda al, em: al, lambda al, em, p: al, lambda al, em, p, q: eq(p, q), lambda al, em, p, q, h1: eq(p, q),
           lambda al, em, p, q, h1, h2: eq(h1, h2), _uip)
trF_self = Thm('trF_self', pi(FAM, lambda f: pi(Nat, lambda n: pi(eq(n, n), lambda h: pi(cC(f(n)), lambda x: eq(trF(f, n, n, h, x), x))))),
    lam(FAM, lambda f: lam(Nat, lambda n: lam(eq(n, n), lambda h: lam(cC(f(n)), lambda x:
        tr(uip(Nat, natEM, n, n, rfl(n), h), lambda h: eq(trF(f, n, n, h, x), x), rfl(x)))))))
def sumS(f, a): return cS(f(fst(f, a)), snd(f, a))
def sumE(f, a, b):
    return Ex(eq(fst(f, a), fst(f, b)), lambda h: cE(f(fst(f, b)), trF(f, fst(f, a), fst(f, b), h, snd(f, a)), snd(f, b)))
def sumEi(f, a, b, h, e):
    return exI(eq(fst(f, a), fst(f, b)), lambda h: cE(f(fst(f, b)), trF(f, fst(f, a), fst(f, b), h, snd(f, a)), snd(f, b)), h, e)
def same(f, n, x, y, e): return sumEi(f, pair(f, n, x), pair(f, n, y), rfl(n), e)      # 同一层上的 E 给出 sumE
def sume_elim(f, mot, k):
    """为证明 ∀ a b, sumE a b → mot a b：归结为同一层上的 mot ⟨n,x⟩ ⟨n,y⟩。返回 (a,b,h) ↦ 证明。"""
    def run(a, b, h):
        def on_a(m, x):
            def on_b(n, y):
                g = mot(pair(f, m, x), pair(f, n, y))
                def ex(p, e):                    # p : m = n
                    Q = lambda n2, p2: pi(cC(f(n2)), lambda y2: arr(cE(f(n2), trF(f, m, n2, p2, x), y2), mot(pair(f, m, x), pair(f, n2, y2))))
                    return J(p, Q, lam(cC(f(m)), lambda y2: lam(cE(f(m), x, y2), lambda e2: k(m, x, y2, e2))))(y, e)
                return lam(sumE(f, pair(f, m, x), pair(f, n, y)), lambda h: exE(h, g, ex))
            return sigrec(f, 0, lambda b: arr(sumE(f, pair(f, m, x), b), mot(pair(f, m, x), b)), on_b, b)
        return sigrec(f, 0, lambda a: arr(sumE(f, a, b), mot(a, b)), on_a, a)(h)
    return run
def _sumN(f):
    c = SigT(f)
    s = lam(c, lambda a: sumS(f, a)); e = lam(c, lambda a: lam(c, lambda b: sumE(f, a, b)))
    E = lambda a, b: sumE(f, a, b)
    refl = lam(c, lambda a: sigrec(f, 0, lambda a: E(a, a), lambda n, x: same(f, n, x, x, rE(f(n), x)), a))
    symm = lam(c, lambda a: lam(c, lambda b: lam(E(a, b), lambda h:
        sume_elim(f, lambda a, b: E(b, a), lambda n, x, y, e: same(f, n, y, x, sE(f(n), x, y, e)))(a, b, h))))
    def tr3(a, b, d, h, k):                      # 先拆 h，再拆 k
        def step1(n, x, y, e1):
            return lam(E(pair(f, n, y), d), lambda k: 
                sume_elim(f, lambda b, d: pi(cC(f(fst(f, b))), lambda x2: arr(cE(f(fst(f, b)), x2, snd(f, b)), E(pair(f, fst(f, b), x2), d))),
                    lambda n2, y2, z2, e2: lam(cC(f(n2)), lambda x2: lam(cE(f(n2), x2, y2), lambda e: same(f, n2, x2, z2, tE(f(n2), x2, y2, z2, e, e2)))))(pair(f, n, y), d, k)(x, e1))
        return sume_elim(f, lambda a, b: arr(E(b, d), E(a, d)), step1)(a, b, h)(k)
    tran = lam(c, lambda a: lam(c, lambda b: lam(c, lambda d: lam(E(a, b), lambda h: lam(E(b, d), lambda k: tr3(a, b, d, h, k))))))
    def stab():
        def on_a(m, x):
            def on_b(n, y):
                a, b = pair(f, m, x), pair(f, n, y); g = E(a, b)
                def eqcase(p):
                    Q = lambda n2, p2: pi(cC(f(n2)), lambda y2: arr(cS(f(m), x), cS(f(n2), y2), nn(E(a, pair(f, n2, y2))), E(a, pair(f, n2, y2))))
                    def base(y2, s1, s2, h):
                        def inner(ne): return h(lam(E(a, pair(f, m, y2)), lambda q: exE(q, F, lambda h2, e2:
                            ne(tr(trF_self(f, m, h2, x), lambda w: cE(f(m), w, y2), e2)))))
                        return same(f, m, x, y2, stE(f(m), x, y2, s1, s2, lam(Not(cE(f(m), x, y2)), inner)))
                    return J(p, Q, lam(cC(f(m)), lambda y2: lam(cS(f(m), x), lambda s1: lam(cS(f(m), y2), lambda s2: lam(nn(E(a, pair(f, m, y2))), lambda h: base(y2, s1, s2, h))))))(y)
                def necase(ne): return lam(cS(f(m), x), lambda s1: lam(cS(f(n), y), lambda s2: lam(nn(g), lambda h:
                    bot(h(lam(g, lambda q: exE(q, F, lambda h2, e2: ne(h2)))), g))))
                goal = arr(cS(f(m), x), cS(f(n), y), nn(g), g)
                return orE(natEM(m, n), goal, eqcase, necase)
            return lam(c, lambda b: sigrec(f, 0, lambda b: arr(cS(f(m), x), sumS(f, b), nn(E(pair(f, m, x), b)), E(pair(f, m, x), b)), on_b, b))
        return lam(c, lambda a: sigrec(f, 0, lambda a: pi(c, lambda b: arr(sumS(f, a), sumS(f, b), nn(E(a, b)), E(a, b))), on_a, a))
    return mk(c, s, e, refl, symm, tran, stab())
sumN = Def('sumN', lam(FAM, _sumN))

# --- 沿 SEL 等式的搬运（第 3.5 节）---
cst = Def('cst', lam(SEL, lambda A: lam(SEL, lambda B: lam(eq(A, B), lambda h: lam(cC(A), lambda x: J(h, lambda X, e: cC(X), x))))))
def ALL2(k): return pi(SEL, lambda A: pi(SEL, lambda B: pi(eq(A, B), lambda h: k(A, B, h))))
def LAM2(k): return lam(SEL, lambda A: lam(SEL, lambda B: lam(eq(A, B), lambda h: k(A, B, h))))
def cS_st(A, B, h): return pi(cC(A), lambda x: Iff(cS(A, x), cS(B, cst(A, B, h, x))))
cst_S = Thm('cst_S', ALL2(cS_st), LAM2(lambda A, B, h: J(h, lambda B, h: cS_st(A, B, h), lam(cC(A), lambda x: iff_rfl(cS(A, x))))))
def cE_st(A, B, h): return pi(cC(A), lambda x: pi(cC(A), lambda y: Iff(cE(A, x, y), cE(B, cst(A, B, h, x), cst(A, B, h, y)))))
cst_E = Thm('cst_E', ALL2(cE_st), LAM2(lambda A, B, h: J(h, lambda B, h: cE_st(A, B, h), lam(cC(A), lambda x: lam(cC(A), lambda y: iff_rfl(cE(A, x, y)))))))
sym2 = Thm('SEL_eq_symm', ALL2(lambda A, B, h: eq(B, A)), LAM2(lambda A, B, h: sym(h)))
def ci_st(A, B, h): return pi(eq(B, A), lambda k: pi(cC(A), lambda x: eq(cst(B, A, k, cst(A, B, h, x)), x)))
