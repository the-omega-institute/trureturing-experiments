"""层数式的数值核对，四组。固定随机种子。
一、随机造类型，变元 X_i : Type<a n + b m + c>。新检查器给出含 n、m 的层数式；把 n、m 换成 0..3 的数，
    再用归档的旧检查器（rh-sentence-lean-fragment-criterion-check/，只有常数级）重算，两边应当相等。
二、变元 X, Y : Type<w> 与 F : (Nat -> Type<w>)|<w>。新检查器给出含 rk X、rk Y、rk F 的层数式；
    把 X、Y 换成层数是 1..4 的闭类型，F 换成取这些值的常值族，再用旧检查器重算，两边应当相等。
三、有界和 Sigma (k < n), 步骤 (N k)：层数式在 n = 1..5 的值与逐个代入、取最大值相比。
四、热点里每步的抬高：B 的层数是 r、势是 beth_(r-1) 时，三个构造的层数都是 r+2，势都是 beth_(r+1)。
    层数是 c 的集合，势不超过 beth_(c-1)，所以换成任何等势的类型，层数也不会小于 r+2。
"""
import importlib
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.normpath(os.path.join(HERE, '..', 'rh-sentence-lean-fragment-criterion-check'))
sys.path.insert(0, OLD)
old = importlib.import_module('checker')                      # 归档的 checker.py 与 terms.py
for m in ('checker', 'terms'):
    del sys.modules[m]
sys.path[0] = HERE
from vlib import *                                             # noqa: E402,F401,F403
import checker as new                                          # noqa: E402

assert old.__file__ != new.__file__
random.seed(192)
E_new = vbase()


def old_base():
    """旧检查器用的同一组声明。声明里的函数只造项，两边的项写法相同，直接搬过去。"""
    e = old.Env()
    e.defs, e.types, e.inds, e.ctors, e.order = E_new.defs, E_new.types, E_new.inds, E_new.ctors, E_new.order
    return e


E_old = old_base()
n, m = ('v', 'n'), ('v', 'm')


def ev(form, env):
    c, atoms = form
    return c + sum(k * env[t[1]] for t, k in atoms)


def value(e, env):
    """层数式在 n、m 处的值；与旧检查器的写法一致：('k', r) 或 ('w', j)。"""
    return e if e[0] in ('k', 'w') else ('k', max(1, max(ev(x, env) for x in e[1])))


def rand_type(xs, d, bound):
    """xs：语境里的类型变元。bound：已经约束的变元个数，只用来取名字。"""
    if d == 0 or random.random() < 0.15:
        return random.choice(xs + [NAT, PROP, C('Bool')])
    k = random.choice(['pi', 'pow', 'sum', 'prod', 'sigma', 'list', 'quot', 'sub', 'w', 'type', 'fam', 'famsum', 'big'])
    r = lambda: rand_type(xs, d - 1, bound)
    if k == 'pi':
        return arrow(r(), r())
    if k == 'pow':
        return pow_(r())
    if k in ('sum', 'prod'):
        return app(C('Sum' if k == 'sum' else 'Prod'), r(), r())
    if k == 'sigma':
        A, B = r(), r()
        return sigma(A, lambda _: B)
    if k == 'list':
        return app(C('List'), r())
    if k == 'quot':
        A = r()
        return app(C('Quot'), A, lam('a', A, lambda a: lam('b', A, lambda b: TRUE)))
    if k == 'sub':
        A = r()
        return app(C('Subtype'), A, lam('a', A, lambda a: TRUE))
    if k == 'w':
        A, B = r(), r()
        return app(C('W'), A, lam('_', A, lambda _: B))
    if k == 'big':                                             # 这里会到 w 以上
        A = r()
        return random.choice([Ty(w(random.randrange(3))), pi('Y', TYW, lambda Y: arrow(A, Y)), sigma(TYW, lambda Y: pow_(Y)),
                              pi('F', arrow(NAT, TYW), lambda F: sigma(NAT, lambda j: app(F, j)))])
    if k == 'type':
        a, b, c = random.randrange(3), random.randrange(3), random.randrange(1, 4)
        return Ty(L(c, (n, a), (m, b)) if a or b else L(c))
    g = L(random.randrange(1, 4), (n, random.randrange(1, 3)))
    if k == 'fam':                                             # 对一个类型变元作积
        A = r()
        return pi('Y', Ty(g), lambda Y: random.choice([Y, pow_(Y), arrow(A, Y)]))
    return sigma(Ty(g), lambda Y: random.choice([Y, pow_(Y)]))


def put(t, env):
    """把层函数里的 n、m 换成数，变成旧检查器认识的常数级。"""
    k = t[0]
    if k == 'Type' and is_lv(t[1]):
        return ('Type', (0, value(t[1], env)[1]))
    if k in ('Pi', 'Lam'):
        return (k, t[1], put(t[2], env), put(t[3], env))
    if k == 'App':
        return ('App', put(t[1], env), put(t[2], env))
    return t


count, wcount = 0, 0
bad = []
for trial in range(1500):
    ctx, xs = {'n': NAT, 'm': NAT}, []
    for i in range(random.randrange(1, 4)):
        x = ('v', 'X%d' % i)
        ctx['X%d' % i] = Ty(L(random.randrange(1, 5), (n, random.randrange(3)), (m, random.randrange(3))))
        xs.append(x)
    t = rand_type(xs, random.randrange(1, 5), 0)
    e = new.Checker(E_new, {}).rank(ctx, t)
    for a in range(4):
        for b in range(4):
            env = {'n': a, 'm': b}
            octx = {k: put(v, env) for k, v in ctx.items()}
            f = old.Checker(E_old, {}).rank(octx, put(t, env))
            count += 1
            wcount += f[0] == 'w'
            if value(e, env) != f:
                bad.append((show(t), env, e, f))
print('随机类型 1500 个，每个代入 16 组 (n, m)：比较 %d 次，其中 w 以上的 %d 次，不相等 %d 次' % (count, wcount, len(bad)))
for x in bad[:5]:
    print('   ', x)
RESULTS.append(not bad and 0 < wcount < count)

# ---- 二、rk ----
LV = [NAT]
for _ in range(3):
    LV.append(pow_(LV[-1]))                                    # 层数 1、2、3、4 的闭类型
X, Y, F = ('v', 'X'), ('v', 'Y'), ('v', 'F')
ctx = {'X': TYW, 'Y': TYW, 'F': Res(arrow(NAT, TYW))}
count = 0
bad = []


def ev_rk(form, env):
    c, atoms = form
    for t, k in atoms:
        h = spine(t[1])[0]
        assert t[0] == 'rk' and h[0] == 'v', t
        c += k * env[h[1]]
    return c


for trial in range(1500):
    A = rand_type([X, Y], random.randrange(1, 4), 0)
    G_ = rand_type([X, Y], random.randrange(1, 3), 0)
    t = random.choice([A, pi('j', NAT, lambda j: arrow(app(F, j), A)), sigma(NAT, lambda j: arrow(A, app(F, j))),
                       pi('j', NAT, lambda j: app(C('Prod'), A, pow_(app(F, j)))), app(C('Sum'), A, arrow(G_, app(F, zero)))])
    if fv(t) & {'n', 'm'}:
        continue
    e = new.Checker(E_new, {}).rank(ctx, t)
    for a in range(4):
        b, c = random.randrange(4), random.randrange(4)
        val = {'X': a + 1, 'Y': b + 1, 'F': c + 1}
        u = t
        for name_, T_ in (('X', LV[a]), ('Y', LV[b]), ('F', lam('j', NAT, lambda j, c=c: LV[c]))):
            u = subst(u, name_, T_)
        f = old.Checker(E_old, {}).rank({}, put(u, {}))
        got = e if e[0] in ('k', 'w') else ('k', max(1, max(ev_rk(x, val) for x in e[1])))
        count += 1
        if got != f:
            bad.append((show(t), val, e, f))
print('rk 与有界族：比较 %d 次，不相等 %d 次' % (count, len(bad)))
for x in bad[:5]:
    print('   ', x)
RESULTS.append(not bad and count > 1000)

# ---- 三、有界和：Sigma (k < n), 步骤 (N k) 与逐个代入的层数 ----
steps = {'X': lambda X: X, 'X->Prop': pow_, 'X->X': lambda X: arrow(X, X), '(X->Prop)->Prop': lambda X: pow_(pow_(X)),
         'List X': lambda X: app(C('List'), X), 'Nat->X': lambda X: arrow(NAT, X)}
e = vbase()
e.define('N', pi('n', NAT, lambda k: Ty(L(1, k))), lam('k', NAT, lambda k: natrec(
    T, lambda j: Ty(L(1, j)), NAT, lambda _j, X: pow_(X), k)))
B = below(e, 'Below', NAT, Lt)
assert solve(e)[0] is not None
ok = True
for name, step in steps.items():
    ck = new.Checker(e, {})
    r = ck.rank({'n': NAT}, B(n, lambda k, h: step(app(C('N'), k))))
    exact = []
    for a in range(1, 6):                                      # 每个成员 N k 的层数是 k+1；和的层数是成员层数的最大值
        val = max(new.Checker(e, {}).rank({}, step(app(C('N'), num(k))))[1] for k in range(a))
        exact.append((value(r, {'n': a})[1], val))
    ok = ok and all(x >= y for x, y in exact)
    print('Sigma (k < n), %-18s 层数式 %-14s n=1..5：公式 %s，逐个代入 %s' % (
        name, show_rank(r), [x for x, _ in exact], [y for _, y in exact]))
    RESULTS.append(all(x == y for x, y in exact))

# ---- 四、热点里每步的抬高取到等号 ----
beth_pow = lambda a, b: max(a, b + 1)                          # beth_a ^ beth_b，a 是 0 或后继
constructs = {                                                 # 名字: (类型, 势的下标)；B 的势是 beth_a
    '热点 1、4：(B -> Prop) -> (B -> B) -> B': (lambda B: arrow(pow_(B), arrow(B, B), B),
                                         lambda a: beth_pow(beth_pow(a, beth_pow(a, a)), a + 1)),
    '热点 2：forall t : (B -> B -> Prop), B': (lambda B: arrow(arrow(B, B, PROP), B), lambda a: beth_pow(a, a + 1)),
    '热点 3：forall q : (B -> Prop), B': (lambda B: arrow(pow_(B), B), lambda a: beth_pow(a, a + 1)),
}
for name, (f, card) in constructs.items():
    rows = [(new.Checker(E_new, {}).rank({}, f(LV[r - 1])), card(r - 1) + 1) for r in range(1, 5)]
    print('%s：r=1..4 的层数 %s，势给出的下界 %s' % (name, [e[1] for e, _ in rows], [c for _, c in rows]))
    RESULTS.append(all(e == ('k', c) and c == r + 2 for r, (e, c) in enumerate(rows, 1)))
finish('项核对')
