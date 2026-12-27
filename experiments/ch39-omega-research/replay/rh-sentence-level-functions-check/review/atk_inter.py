"""攻击二：新规则之间的相互作用。每条环境先用手算判断写出的规则该不该收，再看检查器。
“坏”环境指：若收下，就得到降级（Type<2> 当 Type<1>）、无界族的有限上界，或 Tow；它们都应当被拒绝。
“好”环境是对照：语义上成立，规则推得出；检查器若拒绝，只算误拒，记在“误拒”一栏。
用法：python3 -B atk_inter.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from vlib import *                                   # noqa: E402,F401,F403

W1, W2 = Ty(w(1)), Ty(w(2))
UNIT, STAR = C('Unit'), C('Unit.star')
FAM = arrow(NAT, TYW)
BF = Res(FAM)
ident = lambda X: X
ROWS = []


def go(group, name, build, rules, checker_=None):
    """rules: 写出的规则推得出（True）还是推不出（False），手算。checker_: 预期检查器的结果，缺省同 rules。"""
    want = rules if checker_ is None else checker_
    try:
        a, why = run(build)
        got = a is not None
    except (KeyError, TypeError, RecursionError, IndexError) as x:
        got, why = None, '%s %s' % (type(x).__name__, x)
    ok = got is want
    ROWS.append((group, name, rules, got, ok))
    print('%s %s %-78s 规则%s 检查器%s%s' % (
        'ok  ' if ok else 'FAIL', group, name, '收' if rules else '拒', {True: '收', False: '拒', None: '崩溃'}[got],
        '' if got else '：' + (why or '').split('\n')[0][:110]))


def Def(name, typ, val):
    return lambda e: e.define(name, typ, val)


def withN(build):
    def b(e):
        with_N(e)
        build(e)
    return b


N = lambda k: app(C('N'), k)

# ---------------- 甲组：rk 用在含约束变元的项上 ----------------
go('A', 'Sigma X:Type<w>, X : Type<w>', Def('d', TYW, sigma(TYW, ident)), False)
go('A', 'Sigma X:Type<w>, X : Type<w+1>', Def('d', W1, sigma(TYW, ident)), True)
go('A', 'Sigma X:Type<w>, Type<rk X> : Type<w>', Def('d', TYW, sigma(TYW, lambda X: Ty(L(0, rk(X))))), False)
go('A', 'fun X => Type<rk X> : Type<w> -> Type<w>', Def('d', arrow(TYW, TYW), lam('X', TYW, lambda X: Ty(L(0, rk(X))))), True)
go('A', 'Pi X:Type<5>, Type<rk X> : Type<7>', Def('d', Ty((0, 7)), pi('X', Ty((0, 5)), lambda X: Ty(L(0, rk(X))))), True)
go('A', 'Pi X:Type<5>, Type<rk X> : Type<6>', Def('d', Ty((0, 6)), pi('X', Ty((0, 5)), lambda X: Ty(L(0, rk(X))))), False)
go('A', 'Pi j:Nat, N j : Type<w>（无界族的积）', withN(Def('d', TYW, pi('j', NAT, N))), False)
go('A', 'Pi j:Nat, Type<rk (N j)> : Type<w+1>（取值层数无界，应当是 w+2）', withN(Def('d', W1, pi('j', NAT, lambda j: Ty(L(0, rk(N(j))))))), False)
go('A', 'Pi j:Nat, Type<rk (N j)> : Type<w+2>', withN(Def('d', W2, pi('j', NAT, lambda j: Ty(L(0, rk(N(j))))))), True)
go('A', 'rk N 写在级里（N 是无界族）', withN(Def('d', TYW, Ty(L(0, rk(C('N')))))), False)
go('A', 'rk (Sigma j, N j) 写在级里', withN(Def('d', TYW, Ty(L(0, rk(sigma(NAT, N)))))), False)
go('A', 'rk (fun X:Type<w> => X) 写在级里', Def('d', TYW, Ty(L(0, rk(lam('X', TYW, ident))))), False)
go('A', 'rk (fun X:Type<5> => X) 写在级里', Def('d', TYW, Ty(L(0, rk(lam('X', Ty((0, 5)), ident))))), True)

# ---------------- 乙组：层函数里放递归子、放 rk ----------------
two_pow = lambda n: natrec(ONE_, lambda _: NAT, num(1), lambda _n, x: add(x, x), n)      # 2^n
go('B', '2^n 当级：Type<2^n + 2^n> 与 Type<2^(n+1)> 相同', Def('d', pi('n', NAT, lambda n: arrow(
    Ty(L(1, two_pow(n), two_pow(n))), Ty(L(1, two_pow(app(succ, n)))))), lam('n', NAT, lambda n: lam(
        'X', Ty(L(1, two_pow(n), two_pow(n))), ident))), True)
go('B', 'Type<2^(n+1)> -> Type<2^n>', Def('d', pi('n', NAT, lambda n: arrow(
    Ty(L(1, two_pow(app(succ, n)))), Ty(L(1, two_pow(n))))), lam('n', NAT, lambda n: lam(
        'X', Ty(L(1, two_pow(app(succ, n)))), ident))), False)
down = lambda n: natrec(ONE_, lambda _: NAT, num(4), lambda _n, _x: zero, n)               # 0 -> 4，n+1 -> 0
go('B', '分段的级 f(0)=4、f(n+1)=0：Type<1+f n> -> Type<1+f(n+1)>', Def('d', pi('n', NAT, lambda n: arrow(
    Ty(L(1, down(n))), Ty(L(1, down(app(succ, n)))))), lam('n', NAT, lambda n: lam('X', Ty(L(1, down(n))), ident))), False)
go('B', '分段的级：Type<1+f 0> 与 Type<5>、Type<1+f 1> 与 Type<1> 相同', Def('d', arrow(
    Ty((0, 5)), Ty((0, 1)), prod(Ty(L(1, down(zero))), Ty(L(1, down(num(1)))))), lam('X', Ty((0, 5)), lambda X: lam(
        'Y', Ty((0, 1)), lambda Y: app(C('Prod.mk'), Ty(L(1, down(zero))), Ty(L(1, down(num(1)))), X, Y)))), True)
Gv = lambda v: Ty(L(1, v))
go('B', '对级变元 v 递归，把 Type<v+1> 送回 Type<1>', Def('d', pi('v', NAT, lambda v: arrow(Gv(v), ONE_)), lam(
    'v', NAT, lambda v: natrec(T, lambda u: arrow(Gv(u), ONE_), lam('X', ONE_, ident), lambda u, ih: lam(
        'X', Gv(app(succ, u)), lambda X: app(ih, X)), v))), False)
go('B', '对级变元 v 递归，把 Type<1> 送到 Type<v+1>', Def('d', pi('v', NAT, lambda v: arrow(ONE_, Gv(v))), lam(
    'v', NAT, lambda v: natrec(T, lambda u: arrow(ONE_, Gv(u)), lam('X', ONE_, ident), lambda u, ih: lam(
        'X', ONE_, lambda X: app(ih, X)), v))), True)
go('B', '级里的递归子含 rk：Nat.rec (rk X) (r + rk X) n', Def('d', pi('X', TYW, lambda X: pi('n', NAT, lambda n: arrow(
    Ty(L(0, rk(X))), Ty(L(0, natrec(ONE_, lambda _: NAT, rk(X), lambda _n, r: add(r, rk(X)), app(succ, n))))))), lam(
        'X', TYW, lambda X: lam('n', NAT, lambda n: lam('Y', Ty(L(0, rk(X))), ident)))), True)
U_ = sigma(NAT, lambda v: Gv(v))
go('B', 'U := Sigma v:Nat, Type<v+1> : Type<w>', Def('d', TYW, U_), False)
go('B', 'U : Type<w+1>', Def('d', W1, U_), True)

# U 对 Nat 指标的和封闭？
pr1 = lambda u: app(('rec', 'Sigma', T), NAT, lam('v', NAT, Gv), lam('_', U_, lambda _: NAT), lam(
    'v', NAT, lambda v: lam('X', Gv(v), lambda X: v)), u)
pr2 = lambda u: app(('rec', 'Sigma', T), NAT, lam('v', NAT, Gv), lam('x', U_, lambda x: Gv(pr1(x))), lam(
    'v', NAT, lambda v: lam('X', Gv(v), lambda X: X)), u)
mkU = lambda v, X: app(C('Sigma.mk'), NAT, lam('v', NAT, Gv), v, X)
go('B', 'U 对幂封闭：(v,X) |-> (v+1, X->Prop)', Def('p', arrow(U_, U_), lam('u', U_, lambda u: mkU(
    app(succ, pr1(u)), pow_(pr2(u))))), True)
go('B', 'U 对 Nat 指标的和封闭：F |-> (v0, Sigma n, F n)，v0 取 0', Def('s', arrow(arrow(NAT, U_), U_), lam(
    'F', arrow(NAT, U_), lambda F: mkU(zero, sigma(NAT, lambda n: pr2(app(F, n)))))), False)
go('B', '同上，v0 取 (F 0).1', Def('s', arrow(arrow(NAT, U_), U_), lam('F', arrow(NAT, U_), lambda F: mkU(
    pr1(app(F, zero)), sigma(NAT, lambda n: pr2(app(F, n)))))), False)

# ---------------- 丙组：(O2) 的假设从哪里来 ----------------
one, two = num(1), num(2)
abs_ = Le(one, zero)
go('C', '矛盾语境：h : 1 <= 0 |- Type<2> <= Type<1>（空的，无害）', Def('d', arrow(abs_, TWO_, ONE_), lam(
    'h', abs_, lambda h: lam('X', TWO_, ident))), True, False)
go('C', '同上，写成层函数 Type<1+0>', Def('d', arrow(abs_, Ty(L(1, one)), Ty(L(1, zero))), lam(
    'h', abs_, lambda h: lam('X', Ty(L(1, one)), ident))), True, False)
go('C', 'h : m+1 <= m（m 是变元）|- Type<m+2> <= Type<m+1>', Def('d', pi('m', NAT, lambda m: arrow(
    Le(app(succ, m), m), Ty(L(2, m)), Ty(L(1, m)))), lam('m', NAT, lambda m: lam('h', Le(app(succ, m), m), lambda h: lam(
        'X', Ty(L(2, m)), ident)))), True)
go('C', '去掉假设 h 再写同一件事', Def('d', pi('m', NAT, lambda m: arrow(Ty(L(2, m)), Ty(L(1, m)))), lam(
    'm', NAT, lambda m: lam('X', Ty(L(2, m)), ident))), False)
go('C', '归纳假设当 (O2) 的假设：由 ih : n <= f n 得 Type<n+1> -> Type<f n+1>', Def('d', pi('f', arrow(NAT, NAT), lambda f: arrow(
    pi('n', NAT, lambda n: arrow(Le(n, app(f, n)), arrow(Ty(L(1, n)), PROP, PROP))), TRUE)), lam('f', arrow(NAT, NAT), lambda f: lam(
        '_', pi('n', NAT, lambda n: arrow(Le(n, app(f, n)), arrow(Ty(L(1, n)), PROP, PROP))), lambda _: TT))), True)
leT = lambda f: pi('n', NAT, lambda n: exq(Ty(L(1, app(f, n))), lambda Y: eq(TYW, Y, app(C('K'), n))))


def ih_use(good):
    """K n : Type<n+1>。对 n 归纳证 n <= f n，再在归纳步里用 ih 把 K n 放进 Type<f n + 1>。good=False 时假设换成 n <= n。"""
    def build(e):
        e.axiom('K', pi('n', NAT, lambda n: Ty(L(1, n))))
        e.axiom('f', arrow(NAT, NAT))
        f = C('f')
        mot = lambda n: Le(n, app(f, n)) if good else Le(n, n)
        e.axiom('z', mot(zero))
        P = e.axiom('P', arrow(NAT, PROP))
        e.axiom('sP', pi('n', NAT, lambda n: arrow(exq(Ty(L(1, app(f, n))), lambda Y: eq(TYW, Y, app(C('K'), n))), mot(app(succ, n)))))
        e.define('d', pi('n', NAT, mot), rec_prop(mot, C('z'), lambda n, ih: app(C('sP'), n, exists_intro(
            Ty(L(1, app(f, n))), lambda Y: eq(TYW, Y, app(C('K'), n)), app(C('K'), n), refl(TYW, app(C('K'), n))))))
    return build


go('C', '归纳步里 ih : n <= f n，把 K n : Type<n+1> 放进 Type<f n+1>', ih_use(True), True)
go('C', '同上，ih 换成 n <= n', ih_use(False), False)


def ex_use(e):
    """h : exists m, (n <= m) and True 写成 exists m, n <= m；消去以后在 Prop 里用。"""
    e.axiom('K', pi('n', NAT, lambda n: Ty(L(1, n))))
    e.axiom('G', PROP)
    e.axiom('use', pi('m', NAT, lambda m: arrow(Ty(L(1, m)), C('G'))))
    H = lambda n: exq(NAT, lambda m: Le(n, m))
    e.define('d', pi('n', NAT, lambda n: arrow(H(n), C('G'))), lam('n', NAT, lambda n: lam('h', H(n), lambda h: exists_elim(
        NAT, lambda m: Le(n, m), C('G'), lambda m, hm: app(C('use'), m, app(C('K'), n)), h))))


go('C', 'Exists 消去给出 m 与 n <= m，再把 K n 当 Type<m+1> 的元素', ex_use, True)
go('C', 'Sigma m, Sigma (h : m < n), N m 对 n 取上界（h 只压住 m）', withN(Def('d', TYW, sigma(NAT, lambda n: app(
    C('Subtype'), sigma(NAT, lambda m: N(m)), lam('x', sigma(NAT, lambda m: N(m)), lambda x: TRUE))))), False)


def chain(e):
    """m <= n 与 n <= m 互相压，取上界时不能循环地消去。"""
    e.define('N', pi('n', NAT, Gv), lam('k', NAT, lambda k: natrec(T, lambda j: Gv(j), NAT, lambda _j, X: pow_(X), k)))
    e.inductive(Ind('Loop', [], [], TYW, [Ctor('Loop.mk', [
        lambda ps, ys: NAT, lambda ps, ys: NAT, lambda ps, ys: Le(ys[0], ys[1]), lambda ps, ys: Le(ys[1], ys[0]), lambda ps, ys: app(C('N'), ys[0])])]))


go('C', '结构体 (m n) (m<=n) (n<=m) (x : N m) : Type<w>', chain, False)


def chain2(e):
    e.define('N', pi('n', NAT, Gv), lam('k', NAT, lambda k: natrec(T, lambda j: Gv(j), NAT, lambda _j, X: pow_(X), k)))
    e.inductive(Ind('Fine', [], [], Ty((0, 4)), [Ctor('Fine.mk', [
        lambda ps, ys: NAT, lambda ps, ys: NAT, lambda ps, ys: Le(ys[0], ys[1]), lambda ps, ys: Le(ys[1], num(3)), lambda ps, ys: app(C('N'), ys[0])])]))


go('C', '结构体 (m n) (m<=n) (n<=3) (x : N m) : Type<4>', chain2, True)

# ---------------- 丁组：嵌套的限制类型、逆变 ----------------
go('D', '((Nat -> Type<w>)|<w>)|<5>，F 0 : Type<5>', Def('d', arrow(Res(BF, L(5)), Ty((0, 5))), lam('F', Res(BF, L(5)), lambda F: app(F, zero))), True)
go('D', '同上，F 0 : Type<4>', Def('d', arrow(Res(BF, L(5)), Ty((0, 4))), lam('F', Res(BF, L(5)), lambda F: app(F, zero))), False)
go('D', '(Pi j, Type<5>) <= (Pi j, Type<w>)|<5>', Def('d', arrow(arrow(NAT, Ty((0, 5))), Res(FAM, L(5))), lam('F', arrow(NAT, Ty((0, 5))), ident)), True)
go('D', '(Pi j, Type<5>) <= (Pi j, Type<w>)|<4>', Def('d', arrow(arrow(NAT, Ty((0, 5))), Res(FAM, L(4))), lam('F', arrow(NAT, Ty((0, 5))), ident)), False)
PJ = pi('j', NAT, Gv)
go('D', '(Pi j, Type<j+1>) <= (Nat -> Type<w>)|<w>', Def('d', arrow(PJ, BF), lam('F', PJ, ident)), False)
go('D', '(Pi j, Type<w>|<j+1>) <= (Nat -> Type<w>)|<w>', Def('d', arrow(pi('j', NAT, lambda j: Res(TYW, L(1, j))), BF), lam(
    'F', pi('j', NAT, lambda j: Res(TYW, L(1, j))), ident)), False)
go('D', 'Nat -> Type<w> 当作 (Nat -> Type<w>)|<w>', Def('d', arrow(FAM, BF), lam('F', FAM, ident)), False)
A_ = sigma(TYW, ident)
go('D', '逆变：f : A -> Nat 直接当作 A|<5> -> Nat', Def('d', arrow(arrow(A_, NAT), Res(A_, L(5)), NAT), lam('f', arrow(A_, NAT), ident)), False)
go('D', '同上，插入 eta 展开', Def('d', arrow(arrow(A_, NAT), Res(A_, L(5)), NAT), lam('f', arrow(A_, NAT), lambda f: lam(
    'x', Res(A_, L(5)), lambda x: app(f, x)))), True)
go('D', '逆变的另一头：f : A|<5> -> Nat 当作 A -> Nat', Def('d', arrow(arrow(Res(A_, L(5)), NAT), A_, NAT), lam('f', arrow(Res(A_, L(5)), NAT), ident)), False)
go('D', '同上，插入 eta 展开也不行', Def('d', arrow(arrow(Res(A_, L(5)), NAT), A_, NAT), lam('f', arrow(Res(A_, L(5)), NAT), lambda f: lam(
    'x', A_, lambda x: app(f, x)))), False)
go('D', 'Type<w>|<5> 与 Type<5> 作定义域时相同', Def('d', arrow(arrow(Res(TYW, L(5)), NAT), Ty((0, 5)), NAT), lam('f', arrow(Res(TYW, L(5)), NAT), ident)), True)
# 下一行第一次跑时检查器的预期写成了“收”，不符；规则由 (B-E)(V-T) 推得出，检查器的 _rank 不认限制类型里的类型变元，是误拒
go('D', 'Type<7>|<5> 当作 Type<5>（规则由 (B-E)(V-T) 推出）', Def('d', arrow(Res(Ty((0, 7)), L(5)), Ty((0, 5))), lam('X', Res(Ty((0, 7)), L(5)), ident)), True, False)
go('D', 'p : Prop|<w> 当作类型用（规则 (B-E) 许可）', Def('d', arrow(Res(PROP), PROP), lam('p', Res(PROP), lambda p: arrow(p, p))), True, False)

# ---------------- 戊组：有界族由 Nat.rec 或 Quot.lift 给出 ----------------
fam_rec = lambda step: lam('n', NAT, lambda n: natrec(Ty(TOP), lambda _: TYW, NAT, lambda _n, X: step(X), n))
go('E', 'fun n => Nat.rec Nat (X |-> X -> Prop) n 是有界族', Def('d', BF, fam_rec(pow_)), False)
fam_low = lam('n', NAT, lambda n: natrec(Ty(TOP), lambda _: ONE_, NAT, lambda _n, X: prod(X, X), n))
go('E', 'fun n => Nat.rec Nat (X |-> X x X) n（动机 Type<1>）是有界族', Def('d', BF, fam_low), True)


def quot_fam(e):
    """商 Q := Quot (fun a b : Nat => False)，F := Quot.lift N h : Q -> Type<w>。"""
    with_N(e)
    r = lam('a', NAT, lambda a: lam('b', NAT, lambda b: C('False')))
    Q = e.define('Q', ONE_, app(C('Quot'), NAT, r))
    h = lam('a', NAT, lambda a: lam('b', NAT, lambda b: lam('x', app(r, a, b), lambda x: app(
        ('rec', 'False', PROP), lam('_', C('False'), lambda _: eq(TYW, N(a), N(b))), x))))
    return Q, app(C('Quot.lift'), NAT, r, TYW, C('N'), h), r


def q1(e):
    Q, F, r = quot_fam(e)
    e.define('F', arrow(Q, TYW), F)


def q2(e):
    q1(e)
    e.define('d', Res(arrow(C('Q'), TYW)), C('F'))


def q3(out):
    def build(e):
        q1(e)
        e.define('d', out, sigma(C('Q'), lambda q: app(C('F'), q)))
    return build


def q4(e):
    Q, F, r = quot_fam(e)
    e.define('F', arrow(Q, TYW), F)
    e.define('d', pi('n', NAT, lambda n: arrow(Ty(L(0, rk(app(C('F'), app(C('Quot.mk'), NAT, r, n))))), Ty(L(0, rk(N(n)))))), lam(
        'n', NAT, lambda n: lam('X', Ty(L(0, rk(app(C('F'), app(C('Quot.mk'), NAT, r, n))))), ident)))


go('E', 'F := Quot.lift N _ : Q -> Type<w>', q1, True)
go('E', 'F 是有界族', q2, False)
go('E', 'Sigma q:Q, F q : Type<w>', q3(TYW), False)
go('E', 'Sigma q:Q, F q : Type<w+1>', q3(W1), True)
go('E', 'rk (F (mk n)) 与 rk (N n) 相同（归约）', q4, True)
go('E', 'F : 有界族 |- Sigma j, F j : Type<rk F>', Def('d', pi('F', BF, lambda F: Ty(L(0, rk(F)))), lam('F', BF, lambda F: sigma(NAT, lambda j: app(F, j)))), True)
go('E', 'F : 有界族 |- Pi j, F j : Type<rk F>（Pi 的代价：max(2, rk F)）', Def('d', pi('F', BF, lambda F: Ty(L(0, rk(F)))), lam('F', BF, lambda F: pi('j', NAT, lambda j: app(F, j)))), False)
go('E', 'F : 有界族 |- Pi j, F j : Type<max(2, rk F)>', Def('d', pi('F', BF, lambda F: Ty(lmax(2, L(0, rk(F))))), lam('F', BF, lambda F: pi('j', NAT, lambda j: app(F, j)))), True)
go('E', 'F : 无界族，h : forall j, rk (F j) <= v |- Sigma j, F j : Type<v>（(O2) 用项 h j）', Def('d', pi('F', FAM, lambda F: pi('v', NAT, lambda v: arrow(
    pi('j', NAT, lambda j: Le(rk(app(F, j)), v)), Ty(lmax(1, L(0, v)))))), lam('F', FAM, lambda F: lam('v', NAT, lambda v: lam(
        'h', pi('j', NAT, lambda j: Le(rk(app(F, j)), v)), lambda h: sigma(NAT, lambda j: app(F, j)))))), True, False)

# ---------------- 己组：元素的层数 (E-Elt) 之后再取 rk ----------------
go('F', 'A : Type<w+1>, x : A |- Type<rk x>', Def('d', pi('A', W1, lambda A: arrow(A, TYW)), lam('A', W1, lambda A: lam('x', A, lambda x: Ty(L(0, rk(x)))))), True)
go('F', 'A : Type<w+2>, x : A |- Type<rk x>', Def('d', pi('A', W2, lambda A: arrow(A, TYW)), lam('A', W2, lambda A: lam('x', A, lambda x: Ty(L(0, rk(x)))))), False)
go('F', 'A : Type<w+1> |- Sigma x:A, Type<rk x> : Type<w>', Def('d', arrow(W1, TYW), lam('A', W1, lambda A: sigma(A, lambda x: Ty(L(0, rk(x)))))), False)
go('F', 'A : Type<5>, x : A |- Type<rk x> : Type<5>', Def('d', pi('A', Ty((0, 5)), lambda A: arrow(A, Ty((0, 5)))), lam('A', Ty((0, 5)), lambda A: lam('x', A, lambda x: Ty(L(0, rk(x)))))), True)
go('F', 'A : Type<5>, x : A |- Type<rk x> : Type<4>', Def('d', pi('A', Ty((0, 5)), lambda A: arrow(A, Ty((0, 4)))), lam('A', Ty((0, 5)), lambda A: lam('x', A, lambda x: Ty(L(0, rk(x)))))), False)
go('F', 'Sum.inl Nat (Sigma j, N j) 0 的 rk：参数很大，字段很小', withN(Def('d', ONE_, app(C('Prod'), NAT, app(C('Subtype'), NAT, lam('_', NAT, lambda _: exq(
    Ty(L(1, rk(app(C('Sum.inl'), NAT, sigma(NAT, N), zero)))), lambda Y: TRUE)))))), True)

# ---- G：有界的积与和，假设写在另一个约束里 ----
# 规则：在 h 还在语境里时先由 (O2) 把 G k 的层数 k+1 放宽成 n+1，再依次对 h、k 取上界（说明第 2.3 节的 (V-sup)）。
# 检查器在里层不放宽，到外层对 k 取上界时 h 已经不在语境里，于是跳到 w：误拒。写成一个结构的三个字段就没有这个问题。
GF = pi('k', NAT, lambda k: Ty(L(1, k)))
over_G = lambda out, body: Def('d', pi('G', GF, lambda g: pi('n', NAT, lambda n: Ty(out(n)))), lam('G', GF, lambda g: lam('n', NAT, lambda n: body(g, n))))
go('G', 'Pi k (h : k<=n), G k : Type<max(2,n+1)>', over_G(lambda n: lmax(2, L(1, n)), lambda g, n: pi('k', NAT, lambda k: pi('h', Le(k, n), lambda _: app(g, k)))), True, False)
go('G', 'Sigma k, Sigma (h : k<=n), G k : Type<n+1>', over_G(lambda n: L(1, n), lambda g, n: sigma(NAT, lambda k: sigma(Le(k, n), lambda _: app(g, k)))), True, False)


def one_struct(c):
    def build(e):
        B_ = below(e, 'BelowN', NAT, Le)
        over_G(lambda n: L(c, n), lambda g, n: B_(n, lambda k, _: app(g, k)))(e)
    return build


go('G', '同一个和写成一个结构的三个字段：Type<n+1>', one_struct(1), True)
go('G', '    少一层：Type<max(1,n)>', lambda e: over_G(lambda n: lmax(1, L(0, n)), lambda g, n: (lambda B_: B_(n, lambda k, _: app(g, k)))(below(e, 'BelowN', NAT, Le) if 'BelowN' not in e.types else None))(e), False)

bad = [x for x in ROWS if not x[4]]
fr = [x for x in ROWS if x[2] and x[3] is False]
un = [x for x in ROWS if not x[2] and x[3]]
print('%d 条环境；检查器与预期不符 %d 条；检查器收下而规则推不出的 %d 条；规则推得出而检查器拒绝（误拒）%d 条' % (len(ROWS), len(bad), len(un), len(fr)))
print('RESULT: ' + ('FAILED' if bad or un else 'as stated'))
sys.exit(1 if bad or un else 0)
