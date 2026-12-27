"""检查器的自测：应拒绝的声明必须以 kernel.Err 拒绝，对照项必须接受。
前六节是一般规则（多数由另一位核对者写成），第七节是 kernel.py 曾有过、已经改正的漏洞（能给出 False 的闭证明，能覆盖已有的名字，或把两个不同的值判为相等；其中 h6、h7、h8 三个样例由独立复核者写成），第八节是改正以后补上的几条。"""
import sys
from lib import *
import kernel as K
cnt, tally, wrong = [0], {'拒绝': 0, '接受': 0}, []
def attempt(f):
    try: f(); return True, ''
    except K.Err as e: return False, ' '.join(str(e).split())[:80]
def bad(group, what, f):
    ok, e = attempt(f); tally['接受' if ok else '拒绝'] += 1
    if ok: wrong.append(what)
    print('%s [%s] %s%s' % ('错误地接受' if ok else '拒绝', group, what, '' if ok else '  —— ' + e))
def good(group, what, f):
    ok, e = attempt(f); tally['接受' if ok else '拒绝'] += 1
    if not ok: wrong.append(what)
    print('%s [%s，对照] %s%s' % ('接受' if ok else '错误地拒绝', group, what, '' if ok else '  —— ' + e))
def d(ty, val, thm=False): cnt[0] += 1; return define('t%d' % cnt[0], ty, val, thm)
def ind(name, sort, *ctors): return add_ind(name, 0, 0, lambda: sort, [('%s.mk%d' % (name, i), (lambda c=c: c)) for i, c in enumerate(ctors)])
NN = arr(Nat, Nat); nadd = Def('nadd', lam(Nat, lambda a: lam(Nat, lambda b: natrec(lambda _: Nat, a, lambda k, ih: su(ih), b))))

print('== 1. 函数外延、命题外延、选择、排中律 ==')
pw = lambda f, g: pi(Nat, lambda n: eq(f(n), g(n))); fe = piN(NN, NN, lambda f, g: arr(pw(f, g), eq(f, g)))
bad('外延', 'funext：rfl', lambda: d(fe, lamN(NN, NN, pw, lambda f, g, h: rfl(f))))
bad('外延', 'funext：先 η 展开再逐点搬运', lambda: d(fe, lamN(NN, NN, pw, lambda f, g, h: C('Eq.rec', 0, 1)(Nat, Z, lam(Nat, lambda y: lam(eq(Z, y), lambda _: eq(f, lam(Nat, lambda n: g(n))))), rfl(f), Z, rfl(Z)))))
bad('外延', 'funext：用 h 0 当作全体', lambda: d(fe, lamN(NN, NN, pw, lambda f, g, h: tr(h(Z), lambda y: eq(f, lam(Nat, lambda n: y)), rfl(f)))))
bad('外延', 'fun n => 0 + n 与 fun n => n 由 rfl 相等', lambda: d(eq(lam(Nat, lambda n: nadd(Z, n)), lam(Nat, lambda n: n)), rfl(lam(Nat, lambda n: n))))
bad('外延', 'propext：rfl', lambda: d(piN(Prop, Prop, lambda a, b: arr(Iff(a, b), eq(a, b))), lamN(Prop, Prop, lambda a, b: Iff(a, b), lambda a, b, h: rfl(b))))
bad('外延', '两个命题 True 与 0 = 0 由 rfl 相等', lambda: d(eq(T, eq(Z, Z)), rfl(T)))
exN = Ex(Nat, lambda n: T)
bad('选择', 'Exists.rec 到 Type', lambda: d(arr(exN, Nat), lam(exN, lambda h: C('Exists.rec', 1, 1)(Nat, lam(Nat, lambda n: T), lam(exN, lambda _: Nat), lam(Nat, lambda w: lam(T, lambda _: w)), h))))
bad('选择', 'Exists.rec 到 Prop，再把结果当 Nat', lambda: d(arr(exN, Nat), lam(exN, lambda h: C('Exists.rec', 0, 1)(Nat, lam(Nat, lambda n: T), lam(exN, lambda _: Nat), lam(Nat, lambda w: lam(T, lambda _: w)), h))))
bad('选择', 'Or.rec 到 Type', lambda: d(arr(Or(T, T), Bool), lam(Or(T, T), lambda h: C('Or.rec', 1)(T, T, lam(Or(T, T), lambda _: Bool), lam(T, lambda _: tt), lam(T, lambda _: ff), h))))
bad('选择', '¬¬A → A 由恒等函数', lambda: d(pi(Prop, lambda a: arr(nn(a), a)), lam(Prop, lambda a: lam(nn(a), lambda h: h))))
bad('选择', '排中律由 Or.inl', lambda: d(pi(Prop, lambda a: Or(a, Not(a))), lam(Prop, lambda a: inl(a, Not(a), triv))))

print('\n== 2. 宇宙 ==')
bad('宇宙', 'Type : Type', lambda: d(Type, Type))
bad('宇宙', '(X : Type) → X → X 放进 Type', lambda: d(Type, pi(Type, lambda X: arr(X, X))))
bad('宇宙', '∀ X : Type, (℘℘X → X) → ℘℘X 放进 Type（Hurkens 的 U）', lambda: d(Type, pi(Type, lambda X: arr(arr(arr(arr(X, Prop), Prop), X), arr(arr(X, Prop), Prop)))))
bad('宇宙', 'Σ X : Type, X 放进 Type', lambda: d(Type, C('Sigma', 2, 1)(Type, lam(Type, lambda X: X))))
bad('宇宙', 'Σ X : Type, X 用在 Sigma.{1,1}', lambda: d(Type, C('Sigma', 1, 1)(Type, lam(Type, lambda X: X))))
bad('宇宙', '归纳 S : Type | mk : (X : Type) → (X → S) → S', lambda: ind('S1', Type, pi(Type, lambda X: arr(arr(X, C('S1')), C('S1')))))
bad('宇宙', '归纳 S : Type | mk : Prop → Type → S', lambda: ind('S2', Type, arr(Prop, Type, C('S2'))))
bad('宇宙', '归纳 G : Type | mk : Type → G', lambda: ind('Gy', Type, arr(Type, C('Gy'))))
bad('宇宙', 'Nat → Prop 当作 Prop', lambda: d(Prop, arr(Nat, Prop)))
bad('宇宙', '累积性：Nat : Type 当作 Type 1 的元素', lambda: d(Type1, Nat))
bad('宇宙', 'fun a : Type => Type 当作 Type → Type', lambda: d(arr(Type, Type), lam(Type, lambda a: Type)))
bad('宇宙', 'Exists.intro 的层级与类型不符', lambda: d(Ex(Type, lambda a: T), C('Exists.intro', 1)(Type, lam(Type, lambda a: T), Nat, triv)))
good('宇宙', '(X : Type) → True : Prop（非直谓）', lambda: d(Prop, pi(Type, lambda X: T)))
good('宇宙', '(X : Type 1) → (X → Prop) → True : Prop', lambda: d(Prop, pi(Type1, lambda X: pi(arr(X, Prop), lambda _: T))))
good('宇宙', 'Nat → Prop : Type', lambda: d(Type, arr(Nat, Prop)))
good('宇宙', '归纳 S : Type 1 | mk : (X : Type) → (X → S) → S', lambda: ind('S3', Type1, pi(Type, lambda X: arr(arr(X, C('S3')), C('S3')))))

print('\n== 3. 归纳类型 ==')
bad('正性', '(I → Nat) → I', lambda: ind('I1', Type, arr(arr(C('I1'), Nat), C('I1'))))
bad('正性', '(I → I) → I', lambda: ind('I1b', Type, arr(arr(C('I1b'), C('I1b')), C('I1b'))))
bad('正性', '((I → Nat) → Nat) → I（正但不严格正）', lambda: ind('I2', Type, arr(arr(arr(C('I2'), Nat), Nat), C('I2'))))
bad('正性', '(Nat → I → Nat) → I', lambda: ind('I3', Type, arr(arr(Nat, C('I3'), Nat), C('I3'))))
bad('正性', 'Prop 中的非正归纳', lambda: ind('I4', Prop, arr(arr(C('I4'), F), C('I4'))))
bad('正性', '藏在 β 可约项里：((fun X => X → Nat) I) → I', lambda: ind('I5', Type, arr(lam(Type, lambda X: arr(X, Nat))(C('I5')), C('I5'))))
neg = Def('neg', lam(Type, lambda X: arr(X, Nat)))
bad('正性', '藏在定义里：neg I → I', lambda: ind('I6', Type, arr(neg(C('I6')), C('I6'))))
bad('正性', 'Eq 的自变量里出现 I', lambda: ind('I7', Type, arr(C('Eq', 2)(Type, C('I7'), Nat), C('I7'))))
bad('正性', '构造子的结果不是 I', lambda: ind('I8', Type, arr(Nat, Nat)))
bad('正性', '参数在递归字段里改变', lambda: add_ind('I9', 0, 1, lambda: arr(Type, Type), [('I9.mk', lambda: pi(Type, lambda a: arr(C('I9')(arr(a, a)), C('I9')(a))))]))
good('正性', '被拒绝的名字没有留下痕迹：I1 重新声明为 Nat → I1', lambda: ind('I1', Type, arr(Nat, C('I1'))))

print('\n== 4. 定义等式 ==')
bad('等式', '0 + n ≡ n（n 是变元）', lambda: d(pi(Nat, lambda n: eq(nadd(Z, n), n)), lam(Nat, lambda n: rfl(n))))
bad('等式', '用命题等式 h : a = b 直接换类型', lambda: d(piN(arr(Nat, Type), Nat, Nat, lambda P, a, b: arr(eq(a, b), P(a), P(b))), lamN(arr(Nat, Type), Nat, Nat, lambda P, a, b: eq(a, b), lambda P, a, b, h: P(a), lambda P, a, b, h, x: x)))
bad('等式', '0 = 1 由 rfl', lambda: d(eq(Z, one), rfl(Z)))
good('等式', 'n + 0 ≡ n', lambda: d(pi(Nat, lambda n: eq(nadd(n, Z), n)), lam(Nat, lambda n: rfl(n))))
good('等式', '函数 η：f ≡ fun n => f n', lambda: d(pi(NN, lambda f: eq(f, lam(Nat, lambda n: f(n)))), lam(NN, lambda f: rfl(f))))
R = lam(Nat, lambda a: lam(Nat, lambda b: eq(su(a), b))); Ac = lambda x: C('Acc', 1)(Nat, R, x)
_mn = lam(Nat, lambda x: lam(pi(Nat, lambda y: arr(R(y, x), Ac(y))), lambda h: lam(pi(Nat, lambda y: arr(R(y, x), Nat)), lambda ih: su(Z))))
accF = lam(Nat, lambda x: lam(Ac(x), lambda h: C('Acc.rec', 1, 1)(Nat, R, lam(Nat, lambda x: lam(Ac(x), lambda _: Nat)), _mn, x, h)))
bad('等式', 'Acc.rec 在变元证明上展开', lambda: d(pi(Nat, lambda x: pi(Ac(x), lambda h: eq(accF(x, h), su(Z)))), lam(Nat, lambda x: lam(Ac(x), lambda h: rfl(su(Z))))))
good('等式', 'Acc.rec 在 Acc.intro 上展开', lambda: d(pi(Nat, lambda x: pi(pi(Nat, lambda y: arr(R(y, x), Ac(y))), lambda h: eq(accF(x, C('Acc.intro', 1)(Nat, R, x, h)), su(Z)))), lam(Nat, lambda x: lam(pi(Nat, lambda y: arr(R(y, x), Ac(y))), lambda h: rfl(su(Z))))))
bad('等式', '不同命题的证明相同', lambda: d(eq(triv, triv), C('Eq.refl', 0)(eq(Z, Z), rfl(Z))))
bad('等式', '两个 Bool 变元相同', lambda: d(piN(Bool, Bool, lambda a, b: eq(a, b)), lamN(Bool, Bool, lambda a, b: rfl(a))))
bad('等式', '两个 Prop 变元相同', lambda: d(piN(Prop, Prop, lambda a, b: eq(a, b)), lamN(Prop, Prop, lambda a, b: rfl(a))))
bad('等式', 'fun x y => x ≡ fun x y => y', lambda: d(eq(lamN(Nat, Nat, lambda x, y: x), lamN(Nat, Nat, lambda x, y: y)), rfl(lamN(Nat, Nat, lambda x, y: x))))
good('等式', '同一命题的两个证明相同', lambda: d(pi(Prop, lambda p: piN(p, p, lambda h, k: eq(h, k))), lam(Prop, lambda p: lamN(p, p, lambda h, k: rfl(h)))))

# 打开绑定子时固定使用同一个自由变元；比较时必须换新变元，否则会把 fun y, y 与 fun y, x 当成相等
a_ = lam(Nat, lambda y: y); x_, _ = K.opened(a_)
def fixedvar():
    if not (defeq(a_, L(Nat, x_)) or defeq(L(Nat, x_), a_)): raise K.Err('不相等')
bad('等式', 'fun y, y ≡ fun y, x（x 是前者的固定变元）', fixedvar)
def diffprop():
    if not (defeq(triv, rfl(Z)) or defeq(rfl(Z), triv)): raise K.Err('不相等')
bad('等式', 'True 的证明 ≡ 0 = 0 的证明（直接比较）', diffprop)

print('\n== 5. 依赖动机 ==')
bad('动机', 'Eq.rec：分支类型写成 b 端', lambda: d(piN(arr(Nat, Type), Nat, Nat, lambda P, a, b: arr(eq(a, b), P(b), P(a))),
    lamN(arr(Nat, Type), Nat, Nat, lambda P, a, b: eq(a, b), lambda P, a, b, h: P(b), lambda P, a, b, h, x: tr(h, lambda y: P(y), x))))
bad('动机', 'Bool.rec：两支都给成 b = true 的类型', lambda: d(pi(Bool, lambda b: eq(b, tt)), lam(Bool, lambda b: C('Bool.rec', 0)(lam(Bool, lambda b: eq(b, tt)), rfl(tt), rfl(tt), b))))
bad('动机', 'Bool.rec：false 支直接用 true 支的值', lambda: d(piN(arr(eq(tt, tt), Nat), lambda f: pi(Bool, lambda b: arr(eq(b, tt), Nat))),
    lam(arr(eq(tt, tt), Nat), lambda f: lam(Bool, lambda b: C('Bool.rec', 1)(lam(Bool, lambda b: arr(eq(b, tt), Nat)), f, f, b)))))
good('动机', 'Bool.rec：false 支由矛盾给出', lambda: d(piN(arr(eq(tt, tt), Nat), lambda f: pi(Bool, lambda b: arr(eq(b, tt), Nat))),
    lam(arr(eq(tt, tt), Nat), lambda f: lam(Bool, lambda b: C('Bool.rec', 1)(lam(Bool, lambda b: arr(eq(b, tt), Nat)), lam(eq(ff, tt), lambda h: bot(tf(sym(h)), Nat)), f, b)))))
bad('动机', 'False.rec 的主前提给成 True 的证明', lambda: d(Nat, C('False.rec', 1)(lam(F, lambda _: Nat), triv)))
bad('动机', 'Nat.rec 当作一般递归（归纳假设用在 k+1）', lambda: d(arr(Nat, Nat), lam(Nat, lambda n: C('Nat.rec', 1)(lam(Nat, lambda _: Nat), Z, lam(Nat, lambda k: lam(Nat, lambda ih: ih(su(k)))), n))))

print('\n== 6. 声明 ==')
bad('声明', '定理的类型不是命题', lambda: d(Nat, Z, True))
bad('声明', '重名定义', lambda: define('nadd', Nat, Z))
bad('声明', '自由变元外逸', lambda: d(arr(Nat, Nat), lam(Nat, lambda x: fresh(Nat))))
bad('声明', '引用不存在的常量', lambda: d(Nat, C('没有')))
bad('声明', 'False 由 True 的证明', lambda: d(F, triv, True))

print('\n== 7. 已改正的漏洞。能推出 False 的写成完整推导，必须在某一步被拒绝 ==')
absurd = lambda e: Thm('hole%d' % cnt[0], F, lam(eq(Z, one), lambda h: succ_ne_zero(Z, sym(h)))(e))
def h1():                                        # Prop 里带数据字段的归纳类型若可大消去，由证明无关性得 0 = 1
    ind('Bx', Prop, arr(Nat, C('Bx')))
    g = Def('unB', lam(C('Bx'), lambda b: C('Bx.rec', 1)(lam(C('Bx'), lambda _: Nat), lam(Nat, lambda n: n), b)))
    absurd(ascribe(rfl(g(C('Bx.mk0')(Z))), eq(g(C('Bx.mk0')(Z)), g(C('Bx.mk0')(one)))))
bad('漏洞', 'Prop 中 | mk : Nat → Bx 大消去到 Nat（消去范围改由程序计算）', h1)
def h2():
    ind('Two', Prop, C('Two'), C('Two')); g = Def('unT', lam(C('Two'), lambda b: C('Two.rec', 1)(lam(C('Two'), lambda _: Nat), Z, one, b)))
    absurd(ascribe(rfl(g(C('Two.mk0'))), eq(g(C('Two.mk0')), g(C('Two.mk1')))))
bad('漏洞', 'Prop 中两个构造子大消去到 Nat', h2)
def h3():                                        # 非正归纳藏在后定义的名字里：先登记，再定义，再用
    ok1, e1 = attempt(lambda: ind('Bad', Type, arr(C('BadF'), C('Bad')))); ty = arr(C('Bad'), Empty)
    ok2, e2 = attempt(lambda: define('BadF', Type, ty)); BadF = define('BadF', Type, ty); B = C('Bad')
    un = Def('unbad', lam(B, lambda b: C('Bad.rec', 1)(lam(B, lambda _: BadF), lam(BadF, lambda f: f), b))); om = lam(B, lambda b: un(b)(b))
    Thm('hole3', F, C('Empty.rec', 0)(lam(Empty, lambda _: F), om(C('Bad.mk0')(om))))
bad('漏洞', '引用未声明名字的归纳类型，失败一次之后再用（登记时就核对，不通过则撤销）', h3)
def h3b():                                       # 带层级的同一件事：核对推迟到第一次使用，失败的实例永久作废
    add_ind('BadP', 1, 0, lambda u: Type, [('BadP.mk', lambda u: arr(C('BadF2'), C('BadP', u)) if u == 0 else C('BadP', u))])
    attempt(lambda: infer(C('BadP', 0))); define('BadF2', Type, arr(C('BadP', 0), Empty))
bad('漏洞', '带层级的归纳类型，某个实例失败一次之后再用', h3b)
def h4():                                        # Sort(-1) : Prop，于是其中两个类型由证明无关性相等
    S1 = S(-1); ind('Em', S1); ind('Un', S1, C('Un')); Thm('hole4', F, C('Em.rec', 0)(lam(C('Em'), lambda _: F), C('Un.mk0')))
bad('漏洞', 'Sort(-1) 与证明无关性', h4)
bad('漏洞', 'assume 覆盖已有的定理名', lambda: assume('succ_ne_zero', pi(Nat, lambda n: Not(eq(su(n), Z)))))
def h6():                                        # J0 : Type 没有自变量却声称有 1 个参数：归约错位一格，t (c1 ..) 的类型说第一分量是 0，归约出来是 1
    add_ind('Sb', 0, 2, lambda: pi(Type, lambda a: arr(arr(a, Prop), Type)), [('Sb.mk', lambda: pi(Type, lambda a: pi(arr(a, Prop), lambda p: pi(a, lambda x: arr(p(x), C('Sb')(a, p))))))])
    P0, P1 = lam(Nat, lambda n: eq(n, Z)), lam(Nat, lambda n: eq(n, one)); T2, T3, J0 = C('Sb')(Nat, P0), C('Sb')(Nat, P1), C('J0')
    v0 = define('sb_val', arr(T2, Nat), lam(T2, lambda s: C('Sb.rec', 1)(Nat, P0, lam(T2, lambda _: Nat), lam(Nat, lambda n: lam(P0(n), lambda h: n)), s)))
    pr = Thm('sb_prf', pi(T2, lambda s: eq(v0(s), Z)), lam(T2, lambda s: C('Sb.rec', 0)(Nat, P0, lam(T2, lambda s: eq(v0(s), Z)), lam(Nat, lambda n: lam(P0(n), lambda h: h)), s)))
    add_ind('J0', 0, 1, lambda: Type, [('J0.c1', lambda: arr(T, T, T, J0)), ('J0.c2', lambda: arr(T, T, J0)), ('J0.c3', lambda: arr(F, J0))])
    g = define('j_ty', arr(J0, Type), lam(J0, lambda x: C('J0.rec', 2)(lam(J0, lambda _: Type), lam(T, lambda a: lam(T, lambda b: lam(T, lambda c: Nat))), lam(T, lambda a: lam(T, lambda b: T2)), lam(F, lambda a: T3), x)))
    m1 = lam(T, lambda a: lam(T, lambda b: lam(T, lambda c: C('Sb.mk')(Nat, P0, Z, rfl(Z))))); m2 = lam(T, lambda a: lam(T, lambda b: C('Sb.mk')(Nat, P1, one, rfl(one))))
    m3 = lam(F, lambda h: C('False.rec', 1)(lam(F, lambda _: g(C('J0.c3')(h))), h))
    t = define('j_val', pi(J0, lambda x: g(x)), lam(J0, lambda x: C('J0.rec', 1)(lam(J0, lambda x: g(x)), m1, m2, m3, x)))
    absurd(sym(pr(t(C('J0.c1')(triv, triv, triv)))))
bad('漏洞', '参数个数多于类型的自变量个数：J0 : Type 配 1 个参数', h6)
Wi = lambda u: C('Wi', u)                        # Wi.{1} : Type，Wi.{2} : Nat → Type；先用层级 2，再看层级 1 的归约
add_ind('Wi', 1, 0, lambda u: Type if u == 1 else arr(Nat, Type), [('Wi.a', lambda u: Wi(1) if u == 1 else Wi(u)(Z)), ('Wi.b', lambda u: Wi(1) if u == 1 else Wi(u)(one))])
def h7two():
    r = C('Wi.rec', 1, 2)(lam(Nat, lambda i: lam(Wi(2)(i), lambda _: Nat)), Z, one, one, C('Wi.b', 2)); infer(r)
    if whnf(r) is not one: raise K.Err('归约到 ' + show(whnf(r)))
good('漏洞', '指标个数随层级变化：层级 2 的归约给出 1', h7two)
_wr = lambda n: C('Wi.rec', 1, 1)(lam(Wi(1), lambda _: arr(Wi(1), Nat)), lam(Wi(1), lambda _: n), lam(Wi(1), lambda _: one), C('Wi.a', 1), C('Wi.b', 1))
bad('漏洞', '指标个数随层级变化：层级 1 的 f b = g b 由 rfl（按正确的规则是 0 = 1）', lambda: d(eq(_wr(Z), _wr(one)), rfl(_wr(Z)), True))
good('漏洞', '同一条等式推出 False', lambda: d(arr(eq(_wr(Z), _wr(one)), F), lam(eq(_wr(Z), _wr(one)), lambda h: succ_ne_zero(Z, sym(h))), True))
def h8():                                        # Bh.{2} 的字段是 Ah → False，而 Ah 更晚登记，字段是 Bh.{2}：一对互相递归、不严格正的类型
    add_ind('Bh', 1, 0, lambda u: Type, [('Bh.mk', lambda u: arr(arr(C('Ah'), F), C('Bh', 2)) if u == 2 else arr(T, C('Bh', u)))])
    A0, B2 = C('Ah'), C('Bh', 2); add_ind('Ah', 0, 0, lambda: Type, [('Ah.mk', lambda: arr(B2, A0))])
    n = Thm('ah_no', arr(A0, F), lam(A0, lambda a: C('Ah.rec', 0)(lam(A0, lambda _: F), lam(B2, lambda b: C('Bh.rec', 0, 2)(lam(B2, lambda _: F), lam(arr(A0, F), lambda f: f(C('Ah.mk')(C('Bh.mk', 2)(f)))), b)), a)))
    Thm('hole8', F, n(C('Ah.mk')(C('Bh.mk', 2)(n))))
bad('漏洞', '构造子提到更晚登记的类型，藏在只查过层级 1 的类型里', h8)

print('\n== 8. 修补后补上的 ==')
bad('登记', '在自己的声明里换层级：Lv.{1} 的字段是 Lv.{0}', lambda: add_ind('Lv', 1, 0, lambda u: Type, [('Lv.mk', lambda u: arr(C('Lv', 0), C('Lv', u)) if u == 1 else C('Lv', u))]))
bad('登记', '常量的层级个数不符', lambda: infer(C('Eq', 1, 1)(Nat, Z, Z)))
bad('登记', '两个构造子同名', lambda: add_ind('Dup', 0, 0, lambda: Type, [('Dup.a', lambda: C('Dup')), ('Dup.a', lambda: C('Dup'))]))
bad('登记', '构造子占用已有的名字', lambda: add_ind('Dup2', 0, 0, lambda: Type, [('zero', lambda: C('Dup2'))]))
bad('登记', '只经构造子使用没有通过核对的归纳类型', lambda: (attempt(lambda: ind('Q0', Type, arr(arr(C('Q0'), Nat), C('Q0')))), infer(C('Q0.mk0'))))
good('登记', 'Eq、Acc 可消去到 Type；And 也可（两个字段都是证明）', lambda: (infer(C('Eq.rec', 1, 1)), infer(C('Acc.rec', 2, 1)), infer(C('And.rec', 1))))
print('\n拒绝 %d 项，接受 %d 项，与预期不符 %d 项 %s' % (tally['拒绝'], tally['接受'], len(wrong), wrong or ''))
print('RESULT: as stated' if not wrong else 'RESULT: FAILED'); sys.exit(1 if wrong else 0)
