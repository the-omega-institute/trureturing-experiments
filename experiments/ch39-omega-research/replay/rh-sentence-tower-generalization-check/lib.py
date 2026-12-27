"""基本归纳类型与造证明项的小工具。所有工具只产生项；最后由 kernel.define 从头检查。"""
from kernel import *
import kernel as K

add_ind('True', 0, 0, lambda: Prop, [('True.intro', lambda: C('True'))])
add_ind('False', 0, 0, lambda: Prop, [])
add_ind('Empty', 0, 0, lambda: Type, [])
add_ind('Nat', 0, 0, lambda: Type, [('zero', lambda: C('Nat')), ('succ', lambda: arr(C('Nat'), C('Nat')))])
add_ind('Bool', 0, 0, lambda: Type, [('false', lambda: C('Bool')), ('true', lambda: C('Bool'))])
_pp = lambda f: pi(Prop, lambda a: pi(Prop, lambda b: f(a, b)))
add_ind('And', 0, 2, lambda: _pp(lambda a, b: Prop), [('And.intro', lambda: _pp(lambda a, b: arr(a, b, C('And')(a, b))))])
add_ind('Iff', 0, 2, lambda: _pp(lambda a, b: Prop), [('Iff.intro', lambda: _pp(lambda a, b: arr(arr(a, b), arr(b, a), C('Iff')(a, b))))])
add_ind('Or', 0, 2, lambda: _pp(lambda a, b: Prop),
        [('Or.inl', lambda: _pp(lambda a, b: arr(a, C('Or')(a, b)))), ('Or.inr', lambda: _pp(lambda a, b: arr(b, C('Or')(a, b))))])
add_ind('Exists', 1, 2, lambda u: pi(S(u), lambda a: arr(arr(a, Prop), Prop)),
        [('Exists.intro', lambda u: pi(S(u), lambda a: pi(arr(a, Prop), lambda p: pi(a, lambda w: arr(p(w), C('Exists', u)(a, p))))))])
add_ind('Eq', 1, 2, lambda u: pi(S(u), lambda a: arr(a, a, Prop)),
        [('Eq.refl', lambda u: pi(S(u), lambda a: pi(a, lambda x: C('Eq', u)(a, x, x))))])
add_ind('Sigma', 2, 2, lambda u, v: pi(S(u), lambda a: arr(arr(a, S(v)), S(max(u, v)))),
        [('Sigma.mk', lambda u, v: pi(S(u), lambda a: pi(arr(a, S(v)), lambda b: pi(a, lambda x: arr(b(x), C('Sigma', u, v)(a, b))))))])
add_ind('Acc', 1, 2, lambda u: pi(S(u), lambda a: arr(arr(a, a, Prop), a, Prop)),
        [('Acc.intro', lambda u: pi(S(u), lambda a: pi(arr(a, a, Prop), lambda r: pi(a, lambda x:
            arr(pi(a, lambda y: arr(r(y, x), C('Acc', u)(a, r, y))), C('Acc', u)(a, r, x))))))])

T, F, Nat, Bool, Empty = C('True'), C('False'), C('Nat'), C('Bool'), C('Empty')
Z, tt, ff, triv = C('zero'), C('true'), C('false'), C('True.intro')
def su(n): return C('succ')(n)
def dec(ty, name):                               # 把类型化到以 name 开头，返回实参
    h, xs = spine(whnf(ty))
    if h.t != 'c' or h.a != name: raise Err('expected %s, got %s' % (name, show(ty)))
    return h, xs
def eq(a, b):
    al = infer(a); return C('Eq', sortof(al))(al, a, b)
def rfl(a):
    al = infer(a); return C('Eq.refl', sortof(al))(al, a)
def J(h, mot, base, sort=None):                  # mot(b, h) 是目标；base : mot(a, rfl)
    hd, (al, a, b) = dec(infer(h), 'Eq'); u = hd.b[0]
    M = lam(al, lambda y: lam(C('Eq', u)(al, a, y), lambda e: mot(y, e)))
    if sort is None: sort = sortof(mot(b, h))
    return C('Eq.rec', sort, u)(al, a, M, base, b, h)
def tr(h, Q, t): return J(h, lambda y, e: Q(y), t)    # t : Q a 得到 Q b
def sym(h):
    _, (al, a, b) = dec(infer(h), 'Eq'); return J(h, lambda y, e: eq(y, a), rfl(a))
def trans(h, k):
    _, (al, a, b) = dec(infer(h), 'Eq'); return J(k, lambda y, e: eq(a, y), h)
def cong(f, h):
    _, (al, a, b) = dec(infer(h), 'Eq'); return J(h, lambda y, e: eq(f(a), f(y)), rfl(f(a)))
def Not(p): return P(p, F)
def nn(p): return Not(Not(p))
def And(a, b): return C('And')(a, b)
def Iff(a, b): return C('Iff')(a, b)
def Or(a, b): return C('Or')(a, b)
def conj(x, y): return C('And.intro')(infer(x), infer(y), x, y)
def pr1(h):
    _, (a, b) = dec(infer(h), 'And'); return C('And.rec', 0)(a, b, lam(And(a, b), lambda _: a), lam(a, lambda x: lam(b, lambda y: x)), h)
def pr2(h):
    _, (a, b) = dec(infer(h), 'And'); return C('And.rec', 0)(a, b, lam(And(a, b), lambda _: b), lam(a, lambda x: lam(b, lambda y: y)), h)
def iffI(a, b, f, g): return C('Iff.intro')(a, b, lam(a, f), lam(b, g))
def mp(h, x):
    _, (a, b) = dec(infer(h), 'Iff'); return C('Iff.rec', 0)(a, b, lam(Iff(a, b), lambda _: arr(a, b)), lam(arr(a, b), lambda f: lam(arr(b, a), lambda g: f)), h)(x)
def mpr(h, x):
    _, (a, b) = dec(infer(h), 'Iff'); return C('Iff.rec', 0)(a, b, lam(Iff(a, b), lambda _: arr(b, a)), lam(arr(a, b), lambda f: lam(arr(b, a), lambda g: g)), h)(x)
def iff_symm(h):
    _, (a, b) = dec(infer(h), 'Iff'); return iffI(b, a, lambda x: mpr(h, x), lambda x: mp(h, x))
def iff_trans(h, k):
    _, (a, b) = dec(infer(h), 'Iff'); _, (b2, c) = dec(infer(k), 'Iff')
    return iffI(a, c, lambda x: mp(k, mp(h, x)), lambda x: mpr(h, mpr(k, x)))
def iff_rfl(a): return iffI(a, a, lambda x: x, lambda x: x)
def Ex(al, p): return C('Exists', sortof(al))(al, lam(al, p))
def exI(al, p, w, h): return C('Exists.intro', sortof(al))(al, lam(al, p), w, h)
def exE(h, goal, k):                             # k(w, hw) : goal
    hd, (al, p) = dec(infer(h), 'Exists')
    return C('Exists.rec', 0, *hd.b)(al, p, lam(infer(h), lambda _: goal), lam(al, lambda w: lam(p(w), lambda hw: k(w, hw))), h)
def orE(h, goal, f, g):
    _, (a, b) = dec(infer(h), 'Or')
    return C('Or.rec', 0)(a, b, lam(Or(a, b), lambda _: goal), lam(a, f), lam(b, g), h)
def inl(a, b, x): return C('Or.inl')(a, b, x)
def inr(a, b, x): return C('Or.inr')(a, b, x)
def bot(h, goal):                                # h : False
    v = sortof(goal); return C('False.rec', v)(lam(F, lambda _: goal), h)
def natrec(mot, z, s, n):                        # s(k, ih)
    M = lam(Nat, mot); v = sortof(M(Z))
    return C('Nat.rec', v)(M, z, lam(Nat, lambda k: lam(mot(k), lambda ih: s(k, ih))), n)
def boolrec(mot, f, t, b):
    M = lam(Bool, mot); return C('Bool.rec', sortof(M(ff)))(M, f, t, b)
def ascribe(t, ty):                              # (fun x : ty => x) t
    return lam(ty, lambda x: x)(t)
def Thm(name, ty, val): return define(name, ty, val, thm=True)
def Def(name, val, ty=None): return define(name, ty if ty is not None else infer(val), val)

# --- L1 ---
one = su(Z); two = su(one)
isSucc = Def('isSucc', lam(Nat, lambda n: natrec(lambda _: Prop, F, lambda k, ih: T, n)))
isTrue = Def('isTrue', lam(Bool, lambda b: boolrec(lambda _: Prop, F, T, b)))
pred = Def('pred', lam(Nat, lambda n: natrec(lambda _: Nat, Z, lambda k, ih: k, n)))
succ_ne_zero = Thm('succ_ne_zero', pi(Nat, lambda n: Not(eq(su(n), Z))),
    lam(Nat, lambda n: lam(eq(su(n), Z), lambda h: tr(h, lambda y: isSucc(y), triv))))
tf = Thm('true_ne_false', Not(eq(tt, ff)), lam(eq(tt, ff), lambda h: tr(h, lambda y: isTrue(y), triv)))
natEM_ty = pi(Nat, lambda a: pi(Nat, lambda b: Or(eq(a, b), Not(eq(a, b)))))
def _nem(a):
    def base(b): return natrec(lambda b: Or(eq(Z, b), Not(eq(Z, b))), inl(eq(Z, Z), Not(eq(Z, Z)), rfl(Z)),
        lambda k, _: inr(eq(Z, su(k)), Not(eq(Z, su(k))), lam(eq(Z, su(k)), lambda h: succ_ne_zero(k, sym(h)))), b)
    def step(n, ih, b): return natrec(lambda b: Or(eq(su(n), b), Not(eq(su(n), b))),
        inr(eq(su(n), Z), Not(eq(su(n), Z)), succ_ne_zero(n)),
        lambda k, _: orE(ih(k), Or(eq(su(n), su(k)), Not(eq(su(n), su(k)))),
            lambda h: inl(eq(su(n), su(k)), Not(eq(su(n), su(k))), cong(lambda y: su(y), h)),
            lambda h: inr(eq(su(n), su(k)), Not(eq(su(n), su(k))), lam(eq(su(n), su(k)), lambda e: h(cong(lambda y: pred(y), e))))), b)
    return natrec(lambda a: pi(Nat, lambda b: Or(eq(a, b), Not(eq(a, b)))), lam(Nat, base), lambda n, ih: lam(Nat, lambda b: step(n, ih, b)), a)
natEM = Thm('natEM', natEM_ty, lam(Nat, _nem))
def stab_em(em, goal, h):                        # em : goal ∨ ¬goal, h : ¬¬goal
    return orE(em, goal, lambda x: x, lambda x: bot(h(x), goal))
bool_cases = Thm('bool_cases', pi(Bool, lambda b: Or(eq(b, tt), eq(b, ff))),
    lam(Bool, lambda b: boolrec(lambda b: Or(eq(b, tt), eq(b, ff)), inr(eq(ff, tt), eq(ff, ff), rfl(ff)), inl(eq(tt, tt), eq(tt, ff), rfl(tt)), b)))
def bem(b):                                      # b = true ∨ ¬ b = true
    g = Or(eq(b, tt), Not(eq(b, tt)))
    return orE(bool_cases(b), g, lambda h: inl(eq(b, tt), Not(eq(b, tt)), h),
               lambda h: inr(eq(b, tt), Not(eq(b, tt)), lam(eq(b, tt), lambda k: tf(trans(sym(k), h)))))
# Hedberg：对任意 α : Type，相等可判定推出等式证明唯一（不用证明无关性）
def _hed():
    def body(al, em, p, q, h1, h2):
        def f(y, e):                             # e : p = y  ->  p = y，常值
            M = lam(Or(eq(p, y), Not(eq(p, y))), lambda _: eq(p, y))
            return C('Or.rec', 0)(eq(p, y), Not(eq(p, y)), M, lam(eq(p, y), lambda x: x), lam(Not(eq(p, y)), lambda x: bot(x(e), eq(p, y))), em(p, y))
        return f
    return body

def _bindN(mk, ts):
    *tys, fn = ts; xs = []
    for t in tys: xs.append(fresh(t(*xs) if callable(t) and not isinstance(t, N) else t))
    return mk(xs, fn(*xs))
def lamN(*ts): return _bindN(lams, ts)           # lamN(D, D, lambda a, b: P a b, lambda a, b, h: ...)
def piN(*ts): return _bindN(pis, ts)
def ThmN(name, *ts):                             # ThmN(name, 类型…, 结论(xs), 证明(xs))
    *tys, concl, prf = ts
    return Thm(name, piN(*tys, concl), lamN(*tys, prf))
