"""第 9.2 节的语法一级：类项与公式同时归纳。为省去互归纳，二者合成一个归纳类型 Sy，不分类：
语义取值在 W = V × Prop，项的真值取假，公式的集合值取 ω。变元用 de Bruijn 编号，环境是 Nat → V。
本文件证明引理 A、B（稳定、替换）、C（改名、代入），都对 Sy 归纳。"""
from vsets3 import *

F1T, F2T, NN = arr(Nat, Nat), arr(Nat, Nat, Nat), arr(Nat, Nat)
EnvV = arr(Nat, Vt); W = C('W'); Sy = C('Sy')
add_ind('W', 0, 0, lambda: Type1, [('W.mk', lambda: arr(Vt, Prop, W))])
wk = C('W.mk')
wv = Def('wv', lam(W, lambda w: C('W.rec', 2)(lam(W, lambda _: Vt), lamN(Vt, Prop, lambda v, p: v), w)))
wp = Def('wp', lam(W, lambda w: C('W.rec', 1)(lam(W, lambda _: Prop), lamN(Vt, Prop, lambda v, p: p), w)))
# 构造子与参数种类：n 数，f1、f2 函数，0、1、2 是 Sy 参数，数字是它绑定的变元个数
KIND = dict(yv='n', yo='', yp='00', yu='0', yw='0', ys='01', yi='01', yr='20', y1='f0', y2='g00', yn='20', zb='', ze='00', zm='00', za='00', zo='00', zi='00', zq='1', zx='1')
TY = {'n': Nat, 'f': F1T, 'g': F2T, '0': Sy, '1': Sy, '2': Sy}
add_ind('Sy', 0, 0, lambda: Type, [(c, lambda k=k: arr(*[TY[x] for x in k], Sy)) for c, k in KIND.items()])
yv, yo, yp, yu, yw, ys, yi, yr, y1, y2, yn, zb, ze, zm, za, zo, zi, zq, zx = map(C, KIND)
TERMS = [c for c in KIND if c[0] == 'y']
def syrec(mot, case, s):                         # case(c, 非语法参数, 语法参数, 归纳假设)
    M = lam(Sy, mot); ms = []
    for c, k in KIND.items():
        rec = [i for i, x in enumerate(k) if x in '012']; nd = [i for i, x in enumerate(k) if x not in '012']
        xs = [fresh(TY[x]) for x in k]; ih = [fresh(mot(xs[i])) for i in rec]
        ms.append(lams(xs + ih, case(c, [xs[i] for i in nd], [xs[i] for i in rec], ih)))
    return C('Sy.rec', sortof(M(yo)))(M, *ms, s)
def bds(c): return [int(x) for x in KIND[c] if x in '012']
cv = Def('cnv', lamN(Vt, EnvV, Nat, lambda x, r, n: natrec(lambda _: Vt, x, lambda k, _: r(k), n)))
def op(c, d, a):                                 # 各构造子的语义；a 是语法参数的指称（绑定 1、2 个变元的是函数）
    T_ = lambda v: wk(v, F); G = lambda p: wk(omV, p); g2 = lambda f: lamN(Vt, Vt, lambda y, x: wv(f(y, x)))
    return {'yo': lambda: T_(omV), 'yp': lambda: T_(pairV(wv(a[0]), wv(a[1]))), 'yu': lambda: T_(unV(wv(a[0]))), 'yw': lambda: T_(powV(wv(a[0]))),
        'ys': lambda: T_(sepV(wv(a[0]), lam(Vt, lambda x: wp(a[1](x))))), 'yi': lambda: T_(imV(wv(a[0]), lam(Vt, lambda x: wv(a[1](x))))), 'yr': lambda: T_(recV(g2(a[0]), wv(a[1]))),
        'y1': lambda: T_(fhat(d[0], wv(a[0]))), 'y2': lambda: T_(fhat2(d[0], wv(a[0]), wv(a[1]))), 'yn': lambda: T_(recN(g2(a[0]), wv(a[1]))),
        'zb': lambda: G(F), 'ze': lambda: G(eqV(wv(a[0]), wv(a[1]))), 'zm': lambda: G(memV(wv(a[0]), wv(a[1]))), 'za': lambda: G(And(wp(a[0]), wp(a[1]))), 'zo': lambda: G(o2(wp(a[0]), wp(a[1]))),
        'zi': lambda: G(arr(wp(a[0]), wp(a[1]))), 'zq': lambda: G(pi(Vt, lambda x: wp(a[0](x)))), 'zx': lambda: G(Not(pi(Vt, lambda x: Not(wp(a[0](x))))))}[c]()
def den(f, b, r):                                # f : EnvV → W，绑定 b 个变元
    return f(r) if b == 0 else (lambda x: f(cv(x, r))) if b == 1 else (lambda y, x: f(cv(y, cv(x, r))))
sem = Def('sem', lam(Sy, lambda s: syrec(lambda _: arr(EnvV, W), lambda c, d, a, ih: lam(EnvV, lambda r: wk(r(d[0]), F) if c == 'yv' else op(c, d, [den(i, b, r) for i, b in zip(ih, bds(c))])), s)))
def P_(a, r): return wp(sem(a, r))
def Vl(a, r): return wv(sem(a, r))
def EQ(r, q): return pi(Nat, lambda n: eqV(r(n), q(n)))
def Rel(a, b): return And(eqV(wv(a), wv(b)), Iff(wp(a), wp(b)))
def Stb(a): return arr(nn(wp(a)), wp(a))
def relT(a, b, c, h, k): return ascribe(conj(v_trans(wv(a), wv(b), wv(c), pr1(h), pr1(k)), iff_trans(pr2(h), pr2(k))), Rel(a, c))
def relS(a, b, h): return ascribe(conj(v_symm(wv(a), wv(b), pr1(h)), iff_symm(pr2(h))), Rel(b, a))
def relR(a): return ascribe(conj(v_refl(wv(a)), iff_rfl(wp(a))), Rel(a, a))
def eqR(r): return lam(Nat, lambda n: v_refl(r(n)))
def eqS(r, q, e): return lam(Nat, lambda n: v_symm(r(n), q(n), e(n)))
def eqT(r, q, w, e, h): return lam(Nat, lambda n: v_trans(r(n), q(n), w(n), e(n), h(n)))
eq_cv = ThmN('eq_cv', Vt, Vt, EnvV, EnvV, lambda x, y, r, q: eqV(x, y), lambda x, y, r, q, e: EQ(r, q), lambda x, y, r, q, e, h: EQ(cv(x, r), cv(y, q)),
    lambda x, y, r, q, e, h: lam(Nat, lambda n: natrec(lambda n: eqV(cv(x, r, n), cv(y, q, n)), e, lambda k, _: h(k), n)))
# --- 递归项对类项 t 本身的同余 ---
def EX2(g, h): return piN(Vt, Vt, lambda y, x: eqV(g(y, x), h(y, x)))
def _re(g, h, hg, e, x):                         # t 逐点相等 ⟹ Rec_t 逐点相等
    def k(A_, f, ih):
        G_, H_, X = lam(A_, lambda a: recV(g, f(a))), lam(A_, lambda a: recV(h, f(a))), vm(A_, f)
        e1 = ascribe(conj(lam(A_, lambda a: nnI(exI(A_, lambda b: eqV(G_(a), H_(b)), a, ih(a)))), lam(A_, lambda b: nnI(exI(A_, lambda a: eqV(G_(a), H_(b)), b, ih(b))))), eqV(vm(A_, G_), vm(A_, H_)))
        return ascribe(v_trans(g(vm(A_, G_), X), g(vm(A_, H_), X), h(vm(A_, H_), X), hg(vm(A_, G_), vm(A_, H_), X, X, e1, v_refl(X)), e(vm(A_, H_), X)), eqV(recV(g, X), recV(h, X)))
    return vrec(lambda x: eqV(recV(g, x), recV(h, x)), k, x)
rec_ext = ThmN('rec_ext', G2, G2, lambda g, h: CNG2(g), lambda g, h, hg: EX2(g, h), Vt, lambda g, h, hg, e, x: eqV(recV(g, x), recV(h, x)), _re)
lift_ext = ThmN('lift_ext', NV, NV, lambda g, h: pi(Nat, lambda n: eqV(g(n), h(n))), Vt, lambda g, h, e, x: eqV(liftV(g, x), liftV(h, x)), lambda g, h, e, x: un_cong(LK(g, x), LK(h, x),
    ascribe(conj(*[lam(Sub(Nat, LP(x)), lambda s, i=i: nnI(exI(Sub(Nat, LP(x)), (lambda t: eqV(g(val(Nat, LP(x), s)), h(val(Nat, LP(x), t)))) if i == 0 else (lambda t: eqV(g(val(Nat, LP(x), t)), h(val(Nat, LP(x), s)))), s, e(val(Nat, LP(x), s))))) for i in (0, 1)]), eqV(LK(g, x), LK(h, x)))))
def _fe(g, h, hg, e, p):                         # 沿 (N1) 归纳：t 逐点相等 ⟹ F 逐点相等
    M = lambda p: eqV(FN(g, p), FN(h, p))
    def st(x, ih):
        A_ = Sub(Nat, Low(x)); G_, H_ = graph(x, REC(g, x)), graph(x, REC(h, x)); v_ = lambda s: val(Nat, Low(x), s)
        el_ = lambda t, s: opV(num(v_(s)), FN(t, v_(s)))
        one_ = lambda s: op_cong(num(v_(s)), num(v_(s)), FN(g, v_(s)), FN(h, v_(s)), v_refl(num(v_(s))), ih(v_(s), prop(Nat, Low(x), s)))
        e1 = ascribe(conj(lam(A_, lambda s: nnI(exI(A_, lambda t: eqV(el_(g, s), el_(h, t)), s, one_(s)))), lam(A_, lambda t: nnI(exI(A_, lambda s: eqV(el_(g, s), el_(h, t)), t, one_(t))))), eqV(G_, H_))
        m = v_trans(g(G_, num(x)), g(H_, num(x)), h(H_, num(x)), hg(G_, H_, num(x), num(x), e1, v_refl(num(x))), e(H_, num(x)))
        return tr(sym(F_eq(g, x)), lambda w: eqV(w, FN(h, x)), tr(sym(F_eq(h, x)), lambda w: eqV(g(G_, num(x)), w), m))
    return C('Acc.rec', 0, 1)(Nat, Rn, lam(Nat, lambda p: lam(AccR(p), lambda _: M(p))), lamN(Nat, lambda x: pi(Nat, lambda y: arr(Rn(y, x), AccR(y))), lambda x, _: pi(Nat, lambda y: arr(Rn(y, x), M(y))), lambda x, _, ih: st(x, ih)), p, N1(p))
FN_ext = ThmN('FN_ext', G2, G2, lambda g, h: CNG2(g), lambda g, h, hg: EX2(g, h), Nat, lambda g, h, hg, e, p: eqV(FN(g, p), FN(h, p)), _fe)
