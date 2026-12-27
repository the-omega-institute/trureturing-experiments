"""新规则的样例，两侧都有。规则名见 rh-sentence-level-functions.md 第 2 节；必须拒绝的例子见 new_reject.py。"""
from vlib import *

rkX = lambda X, c=0, k=1: L(c, (rk(X), k))


def fixed(name, typ, val, *pres):
    def build(e):
        for p in pres:
            p(e)
        e.define(name, typ, val)
    return build


def N_at(ell, step=pow_, start=NAT, name='N'):
    """N : forall n, Type<ell n> := fun k => Nat.rec (motive := fun n => Type<ell n>) start (fun n X => step X) k"""
    return lambda e: e.define(name, pi('n', NAT, lambda n: Ty(ell(n))), lam('k', NAT, lambda k: natrec(
        T, lambda n: Ty(ell(n)), start, lambda n, X: step(X), k)))


Nn = lambda n: app(C('N'), n)
stdN = N_at(lambda n: L(1, n))
two = lambda X: pow_(pow_(X))

print('== 一、层函数 (V-*) ==')
case('N : forall n, Type<n+1>', stdN, True)
case('N : forall n, Type<n>', N_at(lambda n: L(0, n)), False, reason='可能取 0')
case('N : forall n, Type<max(1,n)>', N_at(lambda n: lmax(1, L(0, n))), False)
for c in (1, 2, 5):
    case('N : forall n, Type<%d>（常数）' % c, N_at(lambda n: L(c)), False)
case('每步两次幂，Type<2n+1>', N_at(lambda n: L(1, (n, 2)), two), True)
case('每步两次幂，Type<n+5>', N_at(lambda n: L(5, n), two), False)
case('同一族，动机写成 Type<w>（原有的规则）', N_at(lambda n: OMEGA), True)
case('Type<n+1> 的族用作 Nat -> Type<w>', fixed('f', arrow(NAT, TYW), lam('n', NAT, Nn), stdN), True)
case('Sigma n, N n : Type<w+1>', fixed('S', Ty(w(1)), sigma(NAT, Nn), stdN), True)
case('Sigma n, N n : Type<w>', fixed('S', TYW, sigma(NAT, Nn), stdN), False, reason='w+1')
case('Type<n+1> 当作 Type<m+n+1>', fixed('f', pi('m', NAT, lambda m: pi('n', NAT, lambda n: arrow(
    Ty(L(1, n)), Ty(L(1, m, n))))), lam('m', NAT, lambda m: lam('n', NAT, lambda n: lam('X', Ty(L(1, n)), lambda X: X)))), True)
case('反过来：Type<m+n+1> 当作 Type<n+1>', fixed('f', pi('m', NAT, lambda m: pi('n', NAT, lambda n: arrow(
    Ty(L(1, m, n)), Ty(L(1, n))))), lam('m', NAT, lambda m: lam('n', NAT, lambda n: lam('X', Ty(L(1, m, n)), lambda X: X)))), False)

print('\n== 二、层函数的相等：只按值比较 ==')
P_ = lambda e: e.axiom('P', pi('n', NAT, lambda n: arrow(Ty(L(1, n)), PROP)))


def same(g, ok, name):
    """P n 的定义域是 Type<n+1>；喂给它的变元标 g n。"""
    case(name, fixed('h', pi('n', NAT, lambda n: arrow(arrow(Ty(L(1, n)), PROP), arrow(Ty(g(n)), PROP))), lam(
        'n', NAT, lambda n: lam('p', arrow(Ty(L(1, n)), PROP), lambda p: p)), P_), ok)


same(lambda n: L(0, app(succ, n)), True, 'Type<n+1> 与 Type<succ n>')
same(lambda n: L(0, add(n, num(1))), True, 'Type<n+1> 与 Type<Nat.add n 1>')
same(lambda n: L(0, add(num(1), n)), True, 'Type<n+1> 与 Type<Nat.add 1 n>（按值相等）')
same(lambda n: lmax(L(1, n), 1), True, 'Type<n+1> 与 Type<max(n+1,1)>')
same(lambda n: L(2, n), False, 'Type<n+1> 与 Type<n+2>')
same(lambda n: L(1, (n, 2)), False, 'Type<n+1> 与 Type<2n+1>')
same(lambda n: OMEGA, False, 'Type<n+1> 与 Type<w>')

print('\n== 三、用语境里的假设 m <= n 比较 ==')


def use_le(hyp, lo, hi, ok, name):
    ctxt = lambda body: pi('m', NAT, lambda m: pi('n', NAT, lambda n: arrow(hyp(m, n), body(m, n))))
    case(name, fixed('f', ctxt(lambda m, n: arrow(Ty(lo(m, n)), Ty(hi(m, n)))), lam('m', NAT, lambda m: lam(
        'n', NAT, lambda n: lam('h', hyp(m, n), lambda h: lam('X', Ty(lo(m, n)), lambda X: X))))), ok)


use_le(Le, lambda m, n: L(1, m), lambda m, n: L(1, n), True, 'm <= n：Type<m+1> 当作 Type<n+1>')
use_le(Lt, lambda m, n: L(2, m), lambda m, n: L(1, n), True, 'm < n：Type<m+2> 当作 Type<n+1>')
use_le(Le, lambda m, n: L(2, m), lambda m, n: L(1, n), False, 'm <= n：Type<m+2> 当作 Type<n+1>')
use_le(lambda m, n: TRUE, lambda m, n: L(1, m), lambda m, n: L(1, n), False, '没有假设：Type<m+1> 当作 Type<n+1>')
use_le(Le, lambda m, n: L(1, n), lambda m, n: L(1, m), False, 'm <= n：Type<n+1> 当作 Type<m+1>')
use_le(lambda m, n: ex(NAT, lam('d', NAT, lambda d: eq(NAT, add(n, d), n))), lambda m, n: L(2, n), lambda m, n: L(1, n),
       False, '假设是 n <= n：Type<n+2> 当作 Type<n+1>')


def bounded_sum(strict, out, hyp=True):
    """fun n => Sigma m (h : m < n), N m"""
    rel = Lt if strict else Le

    def build(e):
        stdN(e)
        B = below(e, 'Below', NAT, rel if hyp else lambda y, x: TRUE)
        e.define('S', pi('n', NAT, lambda n: Ty(out(n))), lam('n', NAT, lambda n: B(n, lambda m, h: Nn(m))))
    return build


case('Sigma (m < n), N m : Type<max(1,n)>', bounded_sum(True, lambda n: lmax(1, L(0, n))), True)
case('Sigma (m <= n), N m : Type<n+1>', bounded_sum(False, lambda n: L(1, n)), True)
case('Sigma (m <= n), N m : Type<max(1,n)>', bounded_sum(False, lambda n: lmax(1, L(0, n))), False)
case('去掉 m < n：Sigma (m n), N m : Type<n+9>', bounded_sum(True, lambda n: L(9, n), hyp=False), False)
case('去掉 m < n：Sigma (m n), N m : Type<w+1>', bounded_sum(True, lambda n: w(1), hyp=False), True)

print('\n== 四、强递归：V n = Sigma (m < n), (V m -> Prop) ==')


def strong(ell, rel=Lt, A=None, step=pow_):
    """V : forall x, Acc rel x -> Type<ell x>，用 Acc.rec；V x := Below x (fun y h => step (V y))。"""
    def build(e):
        a = A(e) if A else NAT
        r = rel(e) if A else rel
        rl = lam('y', a, lambda y: lam('x', a, lambda x: r(y, x)))
        acc = lambda x: app(C('Acc'), a, rl, x)
        B = below(e, 'Below', a, r)
        ih_t = lambda x: pi('y', a, lambda y: arrow(app(rl, y, x), Ty(ell(y))))
        acc_t = lambda x: pi('y', a, lambda y: arrow(app(rl, y, x), acc(y)))
        minor = lam('x', a, lambda x: lam('h', acc_t(x), lambda _h: lam('ih', ih_t(x), lambda ih: B(
            x, lambda y, h: step(app(ih, y, h))))))
        e.define('V', pi('x', a, lambda x: arrow(acc(x), Ty(ell(x)))), app(
            ('rec', 'Acc', T), a, rl, lam('x', a, lambda x: lam('_', acc(x), lambda _: Ty(ell(x)))), minor))
    return build


case('V n : Type<n+1>', strong(lambda n: L(1, n)), True)
case('V n : Type<max(1,n)>（少一层）', strong(lambda n: lmax(1, L(0, n))), False)
case('V n : Type<w>（原有的规则，误拒）', strong(lambda n: OMEGA), False)
case('关系是 m <= n：Type<n+1>', strong(lambda n: L(1, n), rel=Le), False)


def ranked(e):
    e.axiom('al', TYW)
    e.axiom('ht', arrow(C('al'), NAT))
    e.axiom('rl', arrow(C('al'), C('al'), PROP))
    return C('al')


ht = lambda x: app(C('ht'), x)
RK = lambda x: L(1, ht(x), rk(C('al')))
case('一般的 al，关系里带 ht y < ht x：Type<rk al + ht x + 1>', strong(
    RK, rel=lambda e: (lambda y, x: Lt(ht(y), ht(x))), A=ranked), True)
case('一般的 al 与一般的关系 rl：同一个层函数', strong(
    RK, rel=lambda e: (lambda y, x: app(C('rl'), y, x)), A=ranked), False)

print('\n== 五、层数 rk (K-*) ==')
Xpi = lambda f: pi('X', TYW, lambda X: f(X))
Xlam = lambda f: lam('X', TYW, lambda X: f(X))


def onX(out, body, ok, name):
    """forall X : Type<w>, Type<out X>，值 body X"""
    case(name, fixed('f', Xpi(lambda X: Ty(out(X))), Xlam(body)), ok)


onX(rkX, lambda X: X, True, 'X : Type<rk X>')
onX(lambda X: rkX(X, 1), pow_, True, '(X -> Prop) : Type<rk X + 1>')
onX(rkX, pow_, False, '(X -> Prop) : Type<rk X>')
onX(lambda X: L(3), lambda X: X, False, 'X : Type<3>')
onX(lambda X: L(0, rk(pow_(X))), pow_, True, '(X -> Prop) : Type<rk (X -> Prop)>')
onX(lambda X: rkX(X, 1), lambda X: arrow(X, X), True, '(X -> X) : Type<rk X + 1>')
onX(rkX, lambda X: app(C('List'), X), True, 'List X : Type<rk X>')
onX(rkX, lambda X: app(C('Quot'), X, lam('a', X, lambda a: lam('b', X, lambda b: TRUE))), True, 'Quot X : Type<rk X>')
case('X : Type<w>，Y : Type<rk X> 推出 Y 的层数不超过 rk X', fixed('f', Xpi(lambda X: arrow(Ty(rkX(X)), Ty(rkX(X, 1)))), Xlam(
    lambda X: lam('Y', Ty(rkX(X)), lambda Y: arrow(Y, X)))), True)
case('rk X 用在 X : Type<w+1>', fixed('f', pi('X', Ty(w(1)), lambda X: Ty(rkX(X, 1))), lam('X', Ty(w(1)), lambda X: NAT)),
     False, reason='rk 只给层数有限的项')
case('rk (Sigma n, N n)', fixed('f', Ty(L(1, rk(sigma(NAT, Nn)))), NAT, stdN), False, reason='rk 只给层数有限的项')
case('rk (List X)：声明里的级很大，实例的层数有限', fixed('f', Xpi(lambda X: Ty(L(0, rk(app(C('List'), X))))), Xlam(
    lambda X: app(C('List'), X))), True)
case('rk (N n)', fixed('f', pi('n', NAT, lambda n: Ty(L(0, rk(Nn(n))))), lam('n', NAT, Nn), stdN), True)
case('rk N（无界的族）', fixed('f', Ty(L(1, rk(C('N')))), NAT, stdN), False, reason='rk 只给层数有限的项')
ITER = lambda ell, step, src=OMEGA: fixed('it', pi('X', Ty(src), lambda X: pi('n', NAT, lambda n: Ty(ell(X, n)))), lam(
    'X', Ty(src), lambda X: lam('k', NAT, lambda k: natrec(T, lambda n: Ty(ell(X, n)), X, lambda n, Y: step(Y), k))))
case('(I) 从 X 出发每步两次幂：Type<rk X + 2n>', ITER(lambda X, n: L(0, rk(X), (n, 2)), two), True)
case('    写成 Type<rk X + n>', ITER(lambda X, n: L(0, rk(X), n), two), False)
case('    写成 Type<2n+1>（不提 X）', ITER(lambda X, n: L(1, (n, 2)), two), False)
case('    X : Type<w+1>：没有 rk 可用', ITER(lambda X, n: L(0, rk(X), (n, 2)), two, w(1)), False, reason='rk 只给层数有限的项')
Pp = lambda e: e.axiom('P', arrow(TYW, PROP))
allk = pi('k', NAT, lambda k: pi('X', Ty(L(1, k)), lambda X: app(C('P'), X)))
allw = pi('X', TYW, lambda X: app(C('P'), X))
case('(I) 由“每个 k、每个 X : Type<k+1>”得“每个 X : Type<w>”', fixed('f', arrow(allk, allw), lam('h', allk, lambda h: lam(
    'X', TYW, lambda X: app(h, app(C('Nat.add'), zero, rk(X)), X))), Pp), True)
case('    反过来', fixed('f', arrow(allw, allk), lam('h', allw, lambda h: lam('k', NAT, lambda k: lam(
    'X', Ty(L(1, k)), lambda X: app(h, X)))), Pp), True)
case('    由“每个 X : Type<w>”得“每个 X : Type<w+1>”', fixed('f', arrow(allw, pi('X', Ty(w(1)), lambda X: app(C('P'), X))), lam(
    'h', allw, lambda h: lam('X', Ty(w(1)), lambda X: app(h, X))), Pp), False)

print('\n== 六、限制类型与有界族 (B-*) ==')
BF = Res(arrow(NAT, TYW))
case('F : (Nat -> Type<w>)|<w>，Sigma n, F n : Type<w>', fixed('f', arrow(BF, TYW), lam('F', BF, lambda F: sigma(
    NAT, lambda n: app(F, n)))), True)
case('    写成 Type<rk F>', fixed('f', pi('F', BF, lambda F: Ty(L(0, rk(F)))), lam('F', BF, lambda F: sigma(
    NAT, lambda n: app(F, n)))), True)
case('    每个成员 F n : Type<rk F>', fixed('f', pi('F', BF, lambda F: arrow(NAT, Ty(L(0, rk(F))))), lam(
    'F', BF, lambda F: lam('n', NAT, lambda n: app(F, n)))), True)
case('    F : (Nat -> Type<w>)|<2>，每个成员 F n : Type<2>', fixed('f', arrow(Res(arrow(NAT, TYW), L(2)), arrow(NAT, TWO_)), lam(
    'F', Res(arrow(NAT, TYW), L(2)), lambda F: lam('n', NAT, lambda n: app(F, n)))), True)
case('    同上，成员标成 Type<1>', fixed('f', arrow(Res(arrow(NAT, TYW), L(2)), arrow(NAT, ONE_)), lam(
    'F', Res(arrow(NAT, TYW), L(2)), lambda F: lam('n', NAT, lambda n: app(F, n)))), False)
case('    幂的积：forall n, (F n -> Prop) : Type<rk F + 1>', fixed('f', pi('F', BF, lambda F: Ty(L(1, rk(F)))), lam(
    'F', BF, lambda F: pi('n', NAT, lambda n: pow_(app(F, n))))), True)
case('    同上，写成 Type<rk F>', fixed('f', pi('F', BF, lambda F: Ty(L(0, rk(F)))), lam(
    'F', BF, lambda F: pi('n', NAT, lambda n: pow_(app(F, n))))), False)
case('F : Nat -> Type<w>，Sigma n, F n : Type<w>', fixed('f', arrow(arrow(NAT, TYW), TYW), lam(
    'F', arrow(NAT, TYW), lambda F: sigma(NAT, lambda n: app(F, n)))), False, reason='w+1')
case('N 当作有界族', fixed('f', BF, C('N'), stdN), False)
case('fun n => N n 当作有界族', fixed('f', BF, lam('n', NAT, Nn), stdN), False)
case('fun n => N 3 当作有界族', fixed('f', BF, lam('n', NAT, lambda n: Nn(num(3))), stdN), True)
case('(Nat -> Type<v+1>) 的元素当作有界族', fixed('f', pi('v', NAT, lambda v: arrow(arrow(NAT, Ty(L(1, v))), BF)), lam(
    'v', NAT, lambda v: lam('F', arrow(NAT, Ty(L(1, v))), lambda F: F))), True)
case('(Nat -> Type<w>) 的元素当作有界族', fixed('f', arrow(arrow(NAT, TYW), BF), lam('F', arrow(NAT, TYW), lambda F: F)), False)
case('有界族当作 Nat -> Type<w>', fixed('f', arrow(BF, arrow(NAT, TYW)), lam('F', BF, lambda F: F)), True)
case('有界族的指标在 Type<w+1>：J = Sigma n, N n，F = fun _ => Nat', fixed('f', Res(arrow(sigma(NAT, Nn), TYW)), lam(
    'j', sigma(NAT, Nn), lambda _: NAT), stdN), False)
bN = lambda k: Res(TYW, L(k))
case('Type<w>|<3> 就是 Type<3>', fixed('f', arrow(bN(3), Ty((0, 3))), lam('X', bN(3), lambda X: X)), True)
case('Type<w>|<3> 当作 Type<2>', fixed('f', arrow(bN(3), Ty((0, 2))), lam('X', bN(3), lambda X: X)), False)
case('Type<w+2>|<w> 就是 Type<w>', fixed('f', arrow(Res(Ty(w(2))), TYW), lam('X', Res(Ty(w(2))), lambda X: X)), True)
case('F 逐点乘幂仍是有界族', fixed('f', arrow(BF, BF), lam('F', BF, lambda F: lam('n', NAT, lambda n: pow_(app(F, n))))), True)
case('对有界族作 Nat.rec：每步逐点取幂', fixed('f', arrow(BF, NAT, BF), lam('F', BF, lambda F: lam('k', NAT, lambda k: natrec(
    T, lambda _: BF, F, lambda _n, G: lam('n', NAT, lambda n: pow_(app(G, n))), k)))), True)


def system(cellT, body):
    """结构 Sys：I : Type<w>，F : cellT I；再定义 body(I c, F c)。"""
    def build(e):
        fs = [lambda ps, ys: TYW, lambda ps, ys: cellT(ys[0])]
        e.inductive(Ind('Sys', [], [], Ty('t'), [Ctor('Sys.mk', fs)]))
        S = C('Sys')
        minor = lambda k: lam('I', TYW, lambda I: lam('F', cellT(I), lambda F: (I, F)[k]))
        I_ = lambda c: app(('rec', 'Sys', T), lam('_', S, lambda _: TYW), minor(0), c)
        F_ = lambda c: app(('rec', 'Sys', T), lam('c', S, lambda c: cellT(I_(c))), minor(1), c)
        typ, val = body(I_, F_)
        e.define('f', pi('c', S, typ), lam('c', S, val))
    return build


member = lambda I, F: (lambda c: arrow(I(c), Ty(L(0, rk(F(c))))), lambda c: lam('i', I(c), lambda i: app(F(c), i)))
product = lambda I, F: (lambda c: TYW, lambda c: pi('i', I(c), lambda i: app(F(c), i)))
bdd = lambda I: Res(arrow(I, TYW))
case('结构的字段 F : (I -> Type<w>)|<w>：成员 F c i : Type<rk (F c)>', system(bdd, member), True, {'t': w(1)})
case('    乘积 forall i, F c i : Type<w>', system(bdd, product), True, {'t': w(1)})
case('    字段是 F : I -> Type<w>：没有 rk (F c) 可用', system(lambda I: arrow(I, TYW), member), False, reason='rk 只给层数有限的项')
case('    字段是 F : I -> Type<w>：乘积 : Type<w>', system(lambda I: arrow(I, TYW), product), False, reason='w+2')

print('\n== 七、打包的结构与投影 (E-Mk)、(E-Proj) ==')
ALG = C('Alg')


def packed(field=OMEGA):
    """结构 Alg：X : Type<field>，m : X -> X -> X。"""
    return lambda e: e.inductive(Ind('Alg', [], [], Ty('g'), [Ctor('Alg.mk', [
        lambda ps, ys: Ty(field), lambda ps, ys: arrow(ys[0], ys[0], ys[0])])]))


def of(b, f=lambda X: X, G=TYW):
    """Alg.rec (fun X m => f X) b；f 取恒等时就是投影 X b。"""
    return app(('rec', 'Alg', T), lam('_', ALG, lambda _: G), lam('X', G, lambda X: lam('m', arrow(X, X, X), lambda _: f(X))), b)


def mk(X):
    return app(C('Alg.mk'), X, lam('x', X, lambda x: lam('y', X, lambda _: x)))


def onB(out, body, ok, name, field=OMEGA, reason=None):
    """forall b : Alg, out b，值 body b"""
    case(name, fixed('f', pi('b', ALG, out), lam('b', ALG, body), packed(field)), ok, reason=reason)


onB(lambda b: Ty(rkX(b)), of, True, '投影 X b : Type<rk b>')
onB(lambda b: Ty(rkX(b, 1)), lambda b: pow_(of(b)), True, '(X b -> Prop) : Type<rk b + 1>')
onB(lambda b: Ty(rkX(b)), lambda b: pow_(of(b)), False, '(X b -> Prop) : Type<rk b>')
onB(lambda b: Ty(rkX(b)), lambda b: of(b, pow_), False, 'Alg.rec (fun X m => X -> Prop) b 不是投影，不能标 Type<rk b>')
onB(lambda b: Res(ALG, rkX(b)), lambda b: mk(of(b)), True, '换一个乘法：Alg.mk (X b) m : Alg|<rk b>')
onB(lambda b: Res(ALG, rkX(b, 1)), lambda b: mk(pow_(of(b))), True, 'Alg.mk (X b -> Prop) m : Alg|<rk b + 1>')
onB(lambda b: Res(ALG, rkX(b)), lambda b: mk(pow_(of(b))), False, 'Alg.mk (X b -> Prop) m : Alg|<rk b>')
onB(lambda b: Ty(rkX(b, 1)), lambda b: NAT, False, '字段 X : Type<w+1>：没有 rk b 可用', field=w(1), reason='rk 只给层数有限的项')
AF = arrow(NAT, ALG)
for G, ok, what in ((Res(AF), True, '(Nat -> Alg)|<w>'), (AF, False, 'Nat -> Alg')):
    case('F : %s，乘积 Pi n, X (F n) 是 Alg' % what, fixed('f', arrow(G, ALG), lam('F', G, lambda F: mk(
        pi('n', NAT, lambda n: of(app(F, n))))), packed()), ok)
finish()
