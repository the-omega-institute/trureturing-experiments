"""通过与拒绝的测试。期望的结果按 rh-sentence-lean-fragment-criterion.md 第 3 节的规则手算。
用法：python3 tests.py            检查器原样，全部测试必须与期望一致
      python3 tests.py <名字>     先按 broken.py 改坏一条规则，必须有测试报警
A 开头的编号指第 9 节的攻击表。例子写成项，由玩具检查器检查；库中的公理与局部假设是直接给出的。
"""
import sys

import broken
from lib import *          # noqa

sys.setrecursionlimit(4000)
RESULTS = []
if len(sys.argv) > 1:
    print('改坏的规则：' + broken.apply(sys.argv[1]))


def case(name, build, expect, grades=None, reason=None):
    """expect: True 通过，False 拒绝；grades: 部分级变元的期望值；reason: 拒绝理由里应有的字样。"""
    e, assign = base(), None
    try:
        build(e)
        assign, why = solve(e)
    except Reject as r:
        why = str(r)
    except RecursionError:
        why, expect = '检查器没有停下', None            # 总算作与期望不符
    ok = (assign is not None) is expect
    shown = ''
    if assign is not None:
        shown = ', '.join('%s=%s' % (k, show_grade(v)) for k, v in sorted(assign.items()))
        for k, v in (grades or {}).items():
            ok = ok and assign.get(k, (0, 1)) == v
    else:
        shown = why.split('\n')[0]
        ok = ok and (reason is None or reason in why)
    RESULTS.append(ok)
    print('%s  %-58s %s' % ('ok  ' if ok else 'FAIL', name.strip(), '通过' if assign is not None else '拒绝'))
    print('        ' + shown[:170])


# ---- 第一座塔与极限 ----
case('N: 从 Nat 出发取幂', with_N, True, {'N.motive': OMEGA})
case('M0 := Sigma j, N j', with_M0, True, {'M0': w(1)})


def truncated(e):
    with_M0(e)
    prev = C('M0')
    for i in range(1, 5):
        prev = e.define('M%d' % i, Ty('M%d' % i), pow_(prev))


case('M1..M4 各写一条定义', truncated, True, {'M4': w(5)})


# ---- 例 (a)：从第二座塔出发的递归，换不同的步骤 ----
def second(step, extra=None):
    def build(e):
        with_M0(e)
        if extra:
            extra(e)
        iterate('g', C('M0'), step, 'M', e, 'out')
        e.define('D', Ty('D'), sigma(NAT, lambda k: app(C('M'), k)))
    return build


CYC = '正圈'
case('(a) M: X |-> (X -> Prop)', second(pow_), False, reason=CYC)
case('    X |-> (X -> X)', second(lambda X: arrow(X, X)), False, reason=CYC)
case('    X |-> (X -> Nat)', second(lambda X: arrow(X, NAT)), False, reason=CYC)
case('    X |-> ULift (X -> Prop)', second(lambda X: app(C('ULift'), pow_(X))), False, reason=CYC)
case('    X |-> X + (X -> Prop)', second(lambda X: app(C('Sum'), X, pow_(X))), False, reason=CYC)
case('    X |-> X * X', second(lambda X: prod(X, X)), True, {'g': w(1), 'D': w(1)})
case('    X |-> List X', second(lambda X: app(C('List'), X)), True, {'g': w(1)})
case('    X |-> Quot (X, 恒真关系)', second(lambda X: app(
    C('Quot'), X, lam('a', X, lambda a: lam('b', X, lambda b: C('True'))))), True, {'g': w(1)})
case('    X |-> (Nat -> X)', second(lambda X: arrow(NAT, X)), True, {'g': w(2), 'D': w(2)})
case('    X |-> 可数分支的树 W X Nat', second(lambda X: app(C('W'), X, lam('_', X, lambda _: NAT))),
     True, {'g': w(2)})
case('    X |-> (E -> X), E = M0 -> Prop', second(
    lambda X: arrow(C('E'), X), lambda e: e.define('E', Ty('E'), pow_(C('M0')))), True, {'g': w(3)})


# ---- 例 (b)：命题里对 Type -> Type 的量词 ----
U, V = Ty('U'), Ty('V')


def F_n(F, A, n):
    return natrec(T, lambda _n: U, A, lambda _n, X: app(F, X), n)


def iter_body(F, A):
    return lam('B', V, lambda B: pi('n', NAT, lambda n: app(C('Nonempty'), arrow(F_n(F, A, n), B))))


def iter_proof(F, A):
    fam = lam('n', NAT, lambda n: F_n(F, A, n))
    B = app(C('Sigma'), NAT, fam)
    pf = lam('n', NAT, lambda n: app(C('Nonempty.intro'), arrow(F_n(F, A, n), B), lam(
        'x', F_n(F, A, n), lambda x: app(C('Sigma.mk'), NAT, fam, n, x))))
    return app(C('Exists.intro'), V, iter_body(F, A), B, pf)


def iter_lemma(e):
    """forall (F : Type -> Type) (A : Type), exists B : Type, forall n, Nonempty (F^n A -> B)，取 B := Sigma n, F^n A。"""
    e.define('iter', pi('F', arrow(U, U), lambda F: pi('A', U, lambda A: ex(V, iter_body(F, A)))),
             lam('F', arrow(U, U), lambda F: lam('A', U, lambda A: iter_proof(F, A))))


case('(b) iter 引理：forall F : Type -> Type', iter_lemma, True)


def iter_use(start_M0):
    def build(e):
        with_M0(e)
        iter_lemma(e)
        A, F = (C('M0') if start_M0 else NAT), lam('X', U, pow_)
        e.define('use', ex(V, iter_body(F, A)), app(C('iter'), F, A))
    return build


case('    实例 F = (. -> Prop), A = Nat', iter_use(False), True, {'U': OMEGA, 'V': w(1)})
case('    实例 F = (. -> Prop), A = M0', iter_use(True), False, reason=CYC)


def closed_universe(clauses):
    """exists U El, 若干封闭性；证明取 U := Type<c>, El := id。"""
    def build(e):
        big, val = Ty('a'), Ty('b')

        def props(U, El):
            ps = []
            if 'pow' in clauses:
                ps.append(pi('x', U, lambda x: ex(U, lam('y', U, lambda y: eq(val, app(El, y), pow_(app(El, x)))))))
            if 'sum' in clauses:
                ps.append(pi('f', arrow(NAT, U), lambda f: ex(U, lam('y', U, lambda y: eq(
                    val, app(El, y), sigma(NAT, lambda n: app(El, app(f, n))))))))
            return ps

        def conj(ps):
            return ps[0] if len(ps) == 1 else app(C('And'), ps[0], conj(ps[1:]))

        Uc = Ty('c')
        El0 = lam('X', Uc, lambda X: X)
        proofs = {
            'pow': lam('x', Uc, lambda x: app(C('Exists.intro'), Uc, lam('y', Uc, lambda y: eq(
                val, app(El0, y), pow_(app(El0, x)))), pow_(x), refl(val, pow_(x)))),
            'sum': lam('f', arrow(NAT, Uc), lambda f: app(C('Exists.intro'), Uc, lam('y', Uc, lambda y: eq(
                val, app(El0, y), sigma(NAT, lambda n: app(El0, app(f, n))))),
                sigma(NAT, lambda n: app(f, n)), refl(val, sigma(NAT, lambda n: app(f, n))))),
        }

        def P(U):
            return lam('El', arrow(U, val), lambda El: conj(props(U, El)))
        stmt = ex(big, lam('U', big, lambda U: ex(arrow(U, val), P(U))))
        pf = proofs[clauses[0]] if len(clauses) == 1 else app(
            C('And.intro'), *props(Uc, El0), proofs[clauses[0]], proofs[clauses[1]])
        e.define('CU', stmt, app(C('Exists.intro'), big, lam('U', big, lambda U: ex(arrow(U, val), P(U))), Uc,
                                 app(C('Exists.intro'), arrow(Uc, val), P(Uc), El0, pf)))
    return build


case('    (CU) 只对幂封闭', closed_universe(['pow']), True, {'c': OMEGA})
case('    (CU) 只对 Nat 指标的和封闭', closed_universe(['sum']), True, {'c': (0, 1)})
case('    (CU) 两者都要', closed_universe(['pow', 'sum']), False, reason=CYC)


# ---- 例 (c1)：命题里归纳，再用选择取出类型 ----
def c1(start_M0):
    def build(e):
        with_M0(e)
        A, G = (C('M0') if start_M0 else NAT), Ty('g')

        def R(n, X):
            return app(natrec(T, lambda _n: arrow(G, PROP), lam('X', G, lambda X: eq(G, X, A)), lambda _n, ih: lam(
                'X', G, lambda X: ex(G, lam('Y', G, lambda Y: app(
                    C('And'), app(ih, Y), eq(G, X, pow_(Y)))))), n), X)

        def S(n):
            return ex(G, lam('X', G, lambda X: R(n, X)))

        def step(n, ih):
            inner = lambda Y: lam('Z', G, lambda Z: app(C('And'), R(n, Z), eq(G, pow_(Y), pow_(Z))))
            body = lam('Y', G, lambda Y: lam('h', R(n, Y), lambda h: app(
                C('Exists.intro'), G, lam('X', G, lambda X: R(app(succ, n), X)), pow_(Y),
                app(C('Exists.intro'), G, inner(Y), Y, app(
                    C('And.intro'), R(n, Y), eq(G, pow_(Y), pow_(Y)), h, refl(G, pow_(Y)))))))
            return app(('rec', 'Exists', PROP), G, lam('X', G, lambda X: R(n, X)),
                       lam('_', S(n), lambda _: S(app(succ, n))), body, ih)
        base_ = app(C('Exists.intro'), G, lam('X', G, lambda X: R(zero, X)), A, refl(G, A))
        e.define('tower_exists', pi('n', NAT, S), lam('n', NAT, lambda n: natrec(PROP, S, base_, step, n)))
        # 用选择取出类型

        def sub(n):
            return app(C('Subtype'), G, lam('X', G, lambda X: R(n, X)))

        def ne(n):
            return app(('rec', 'Exists', PROP), G, lam('X', G, lambda X: R(n, X)),
                       lam('_', S(n), lambda _: app(C('Nonempty'), sub(n))),
                       lam('X', G, lambda X: lam('h', R(n, X), lambda h: app(
                           C('Nonempty.intro'), sub(n), app(C('Subtype.mk'), G, lam('X', G, lambda X: R(n, X)), X, h)))),
                       app(C('tower_exists'), n))
        e.define('pick', arrow(NAT, G), lam('n', NAT, lambda n: app(
            ('rec', 'Subtype', T), G, lam('X', G, lambda X: R(n, X)), lam('_', sub(n), lambda _: G),
            lam('X', G, lambda X: lam('h', R(n, X), lambda h: X)), app(C('choice'), sub(n), ne(n)))))
        e.define('B', Ty('B'), sigma(NAT, lambda n: app(C('pick'), n)))
    return build


case('(c1) forall n, exists X, R n X；从 Nat 出发，再用选择', c1(False), True, {'g': OMEGA, 'B': w(1)})
case('(c1) 同上，从 M0 出发', c1(True), False, reason=CYC)


# ---- 例 (c2)：动机是打包的结构体 ----
def c2(start_M0, step=pow_):
    def build(e):
        with_M0(e)
        G, S = Ty('g'), C('Str')
        e.inductive(Ind('Str', [], [], Ty('s'), [
            Ctor('Str.mk', [lambda ps, ys: G, lambda ps, ys: arrow(ys[0], NAT, PROP)])]))

        def carrier(x):
            return app(('rec', 'Str', T), lam('_', S, lambda _: G), lam('X', G, lambda X: lam(
                'r', arrow(X, NAT, PROP), lambda r: X)), x)

        def mk(X):
            return app(C('Str.mk'), X, lam('x', X, lambda x: lam('n', NAT, lambda n: C('True'))))
        e.define('Seq', arrow(NAT, S), lam('n', NAT, lambda n: natrec(
            T, lambda _n: S, mk(C('M0') if start_M0 else NAT), lambda _n, x: mk(step(carrier(x))), n)))
        e.define('B', Ty('B'), sigma(NAT, lambda n: carrier(app(C('Seq'), n))))
    return build


case('(c2) 打包结构体的递归，从 Nat 出发', c2(False), True, {'g': OMEGA, 'B': w(1)})
case('(c2) 打包结构体的递归，从 M0 出发', c2(True), False, reason=CYC)
case('     同上，步骤换成 X * X', c2(True, lambda X: prod(X, X)), True, {'g': w(1)})


# ---- 例 (c3)(c4)：基数 ----
def card(e, want):
    G = Ty('g')
    e.axiom('Quot.ind', pi('A', T, lambda A: pi('r', arrow(A, A, PROP), lambda r: pi(
        'P', arrow(app(C('Quot'), A, r), PROP), lambda P: arrow(
            pi('a', A, lambda a: app(P, app(C('Quot.mk'), A, r, a))), pi(
                'q', app(C('Quot'), A, r), lambda q: app(P, q)))))))
    r = lam('X', G, lambda X: lam('Y', G, lambda Y: eq(G, X, Y)))
    K = e.define('Card', Ty('K'), app(C('Quot'), G, r))
    mk = lambda X: app(C('Quot.mk'), G, r, X)

    def fib(c):
        return app(C('Subtype'), G, lam('X', G, lambda X: eq(K, mk(X), c)))
    e.define('out', arrow(K, G), lam('c', K, lambda c: app(
        ('rec', 'Subtype', T), G, lam('X', G, lambda X: eq(K, mk(X), c)), lam('_', fib(c), lambda _: G),
        lam('X', G, lambda X: lam('h', eq(K, mk(X), c), lambda h: X)),
        app(C('choice'), fib(c), app(C('Quot.ind'), G, r, lam('c', K, lambda c: app(C('Nonempty'), fib(c))),
                                     lam('X', G, lambda X: app(C('Nonempty.intro'), fib(mk(X)), app(
                                         C('Subtype.mk'), G, lam('Y', G, lambda Y: eq(K, mk(Y), mk(X))), X,
                                         refl(K, mk(X))))), c)))))
    if 'pow' in want:
        resp = lam('a', G, lambda a: lam('b', G, lambda b: lam('h', eq(G, a, b), lambda h: app(
            ('rec', 'Eq', PROP), G, a, lam('y', G, lambda y: lam('_', eq(G, a, y), lambda _: eq(
                K, mk(pow_(a)), mk(pow_(y))))), refl(K, mk(pow_(a))), b, h))))
        e.define('two_pow', arrow(K, K), lam('c', K, lambda c: app(
            C('Quot.lift'), G, r, K, lam('X', G, lambda X: mk(pow_(X))), resp, c)))
    if 'sum' in want:
        A = Ty('A')
        e.define('sum', pi('I', A, lambda I: arrow(arrow(I, K), K)), lam('I', A, lambda I: lam(
            'f', arrow(I, K), lambda f: mk(sigma(I, lambda i: app(C('out'), app(f, i)))))))
    return K


case('(c3) Cardinal 上只有 2^c', lambda e: card(e, ['pow']), True, {'g': OMEGA})
case('(c3) Cardinal 上只有族的和', lambda e: card(e, ['sum']), True, {'g': (0, 1)})
case('(c3) 同一个 Cardinal 上两者都有', lambda e: card(e, ['pow', 'sum']), False, reason=CYC)


def c4(e):
    """良序定理的库证明的核心：g : s -> Cardinal 是满射，取 x 使 g x = 2^(sum g)。"""
    K = card(e, ['sum'])
    G = Ty('g')
    r = lam('X', G, lambda X: lam('Y', G, lambda Y: eq(G, X, Y)))
    e.axiom('sg', Ty('A'))
    e.axiom('gg', arrow(C('sg'), K))
    e.axiom('surj', pi('c', K, lambda c: ex(C('sg'), lam('x', C('sg'), lambda x: eq(K, app(C('gg'), x), c)))))
    s2 = app(C('Quot.mk'), G, r, pow_(app(C('out'), app(C('sum'), C('sg'), C('gg')))))
    e.define('x0', ex(C('sg'), lam('x', C('sg'), lambda x: eq(K, app(C('gg'), x), s2))), app(C('surj'), s2))


case('(c4) s -> Cardinal 的单射（良序定理的库证明）', c4, False, reason=CYC)


# ---- 例 (c5)：Acc.rec 造出的类型族 ----
def c5(step):
    def build(e):
        with_M0(e)
        G = Ty('g')
        r = e.axiom('lt', arrow(NAT, NAT, PROP))

        def pred(x):
            return app(C('Subtype'), NAT, lam('y', NAT, lambda y: app(r, y, x)))

        def val(x, s):
            return app(('rec', 'Subtype', T), NAT, lam('y', NAT, lambda y: app(r, y, x)), lam('_', pred(x), lambda _: NAT),
                       lam('y', NAT, lambda y: lam('h', app(r, y, x), lambda h: y)), s)

        def prf(x, s):
            return app(('rec', 'Subtype', PROP), NAT, lam('y', NAT, lambda y: app(r, y, x)),
                       lam('t', pred(x), lambda t: app(r, val(x, t), x)),
                       lam('y', NAT, lambda y: lam('h', app(r, y, x), lambda h: h)), s)
        ih_t = lambda x: pi('y', NAT, lambda y: arrow(app(r, y, x), G))
        acc_t = lambda x: pi('y', NAT, lambda y: arrow(app(r, y, x), app(C('Acc'), NAT, r, y)))
        minor = lam('x', NAT, lambda x: lam('h', acc_t(x), lambda h: lam('ih', ih_t(x), lambda ih: app(
            C('Sum'), NAT, sigma(pred(x), lambda s: step(app(ih, val(x, s), prf(x, s))))))))
        e.define('F', pi('x', NAT, lambda x: arrow(app(C('Acc'), NAT, r, x), G)), app(
            ('rec', 'Acc', T), NAT, r, lam('x', NAT, lambda x: lam('_', app(C('Acc'), NAT, r, x), lambda _: G)), minor))
    return build


case('(c5) F x = Nat + Sigma y<x, (F y -> Prop)，一般的 r', c5(pow_), False, reason=CYC)
case('     F x = Nat + Sigma y<x, F y * F y', c5(lambda X: prod(X, X)), True, {'g': (0, 1)})


# ---- 集合的树 PSet ----
def replacement(e, S, mk, ty, fn, rec):
    """关系形式的替换：phi 对每个 y 有 z，则对每个 x 有 b，使 x 的每个元素 y 在 b 中有 z 与 phi y z。用选择。"""
    some = lambda p, y: lam('z', S, lambda z: app(p, y, z))
    total = lambda p: pi('y', S, lambda y: ex(S, some(p, y)))
    sub = lambda p, y: app(C('Subtype'), S, some(p, y))
    val = lambda p, y, s: app(('rec', 'Subtype', T), S, some(p, y), lam('_', sub(p, y), lambda _: S), lam(
        'z', S, lambda z: lam('h', app(p, y, z), lambda h: z)), s)
    prf = lambda p, y, s: app(('rec', 'Subtype', PROP), S, some(p, y), lam('s', sub(p, y), lambda s: app(
        p, y, val(p, y, s))), lam('z', S, lambda z: lam('h', app(p, y, z), lambda h: h)), s)
    rel = arrow(S, S, PROP)
    e.define('pick', pi('p', rel, lambda p: arrow(total(p), pi('y', S, lambda y: sub(p, y)))), lam(
        'p', rel, lambda p: lam('H', total(p), lambda H: lam('y', S, lambda y: app(C('choice'), sub(p, y), app(
            ('rec', 'Exists', PROP), S, some(p, y), lam('_', ex(S, some(p, y)), lambda _: app(C('Nonempty'), sub(p, y))),
            lam('z', S, lambda z: lam('h', app(p, y, z), lambda h: app(C('Nonempty.intro'), sub(p, y), app(
                C('Subtype.mk'), S, some(p, y), z, h)))), app(H, y)))))))
    hit = lambda p, x, b, i: lam('j', ty(b), lambda j: app(p, app(fn(x), i), app(fn(b), j)))
    good = lambda p, x: lam('b', S, lambda b: pi('i', ty(x), lambda i: ex(ty(b), hit(p, x, b, i))))

    def proof(p, H):
        def step(A, F):
            got = lambda a: app(C('pick'), p, H, app(F, a))
            x, b = app(mk, A, F), app(mk, A, lam('a', A, lambda a: val(p, app(F, a), got(a))))
            return app(C('Exists.intro'), S, good(p, x), b, lam('i', A, lambda i: app(
                C('Exists.intro'), A, hit(p, x, b, i), i, prf(p, app(F, i), got(i)))))
        return lam('x', S, lambda x: rec(lambda x: ex(S, good(p, x)), step, x, PROP))
    e.define('replace', pi('p', rel, lambda p: arrow(total(p), pi('x', S, lambda x: ex(S, good(p, x))))), lam(
        'p', rel, lambda p: lam('H', total(p), lambda H: proof(p, H))))


def pset(want):
    def build(e):
        G = Ty('g')
        S = e.inductive(Ind('PSet', [], [], Ty('p'), [Ctor('PSet.mk', [lambda ps, ys: G], [
            ([lambda ps, ys, zs: ys[0]], lambda ps, ys, zs: [])])]))
        mk = C('PSet.mk')

        def rec(motive, f, x, sort=T):
            ihm = lambda A, F: pi('a', A, lambda a: motive(app(F, a)))
            return app(('rec', 'PSet', sort), lam('x', S, motive), lam('A', G, lambda A: lam(
                'F', arrow(A, S), lambda F: lam('ih', ihm(A, F), lambda ih: f(A, F)))), x)
        ty = lambda x: rec(lambda _: G, lambda A, F: A, x)
        fn = lambda x: rec(lambda x: arrow(ty(x), S), lambda A, F: F, x)
        if 'pow' in want:
            def pw(A, F):
                sub = lambda q: app(C('Subtype'), A, q)
                val = lambda q, s: app(('rec', 'Subtype', T), A, q, lam('_', sub(q), lambda _: A), lam(
                    'a', A, lambda a: lam('h', app(q, a), lambda h: a)), s)
                return app(mk, pow_(A), lam('q', pow_(A), lambda q: app(mk, sub(q), lam('s', sub(q), lambda s: app(F, val(q, s))))))
            e.define('powerset', arrow(S, S), lam('x', S, lambda x: rec(lambda _: S, pw, x)))
        if 'sum' in want:
            def un(A, F):
                fam = lam('a', A, lambda a: ty(app(F, a)))
                tot = app(C('Sigma'), A, fam)
                return app(mk, tot, lam('s', tot, lambda s: app(
                    ('rec', 'Sigma', T), A, fam, lam('_', tot, lambda _: S), lam('a', A, lambda a: lam(
                        'b', ty(app(F, a)), lambda b: app(fn(app(F, a)), b))), s)))
            e.define('sUnion', arrow(S, S), lam('x', S, lambda x: rec(lambda _: S, un, x)))
        if 'image' in want:
            e.define('image', arrow(arrow(S, S), S, S), lam('f', arrow(S, S), lambda f: lam('x', S, lambda x: rec(
                lambda _: S, lambda A, F: app(mk, A, lam('a', A, lambda a: app(f, app(F, a)))), x))))
            replacement(e, S, mk, ty, fn, rec)
    return build


case('PSet 只要幂集', pset(['pow']), True, {'g': OMEGA, 'p': w(2)})
case('PSet 只要并', pset(['sum']), True, {'g': (0, 1), 'p': (0, 2)})
case('PSet 只要替换（像集，与关系形式的替换）', pset(['image']), True, {'g': (0, 1), 'p': (0, 2)})
case('PSet 幂集与替换', pset(['pow', 'image']), True, {'g': OMEGA, 'p': w(2)})
case('PSet 并与替换', pset(['sum', 'image']), True, {'g': (0, 1), 'p': (0, 2)})
case('PSet 同时要幂集与并', pset(['pow', 'sum']), False, reason=CYC)


# ---- 攻击 A7：用归纳族当宇宙的代码 ----
def codes(want):
    def build(e):
        G = Ty('g')
        cs = [Ctor('Code.nat', result=lambda ps, ys: [NAT])]
        if 'pow' in want:
            cs.append(Ctor('Code.pow', [lambda ps, ys: G], [([], lambda ps, ys, zs: [ys[0]])],
                           lambda ps, ys: [pow_(ys[0])]))
        if 'sum' in want:
            cs.append(Ctor('Code.sum', [lambda ps, ys: arrow(NAT, G)], [([lambda ps, ys, zs: NAT],
                      lambda ps, ys, zs: [app(ys[0], zs[0])])],
                lambda ps, ys: [sigma(NAT, lambda n: app(ys[0], n))]))
        e.inductive(Ind('Code', [], [lambda ps, is_: G], Ty('s'), cs))
    return build


case('A7 代码：nat 与 pow', codes(['pow']), True, {'g': OMEGA})
case('A7 代码：nat 与 sum', codes(['sum']), True, {'g': (0, 1)})
case('A7 代码：三者', codes(['pow', 'sum']), False, reason=CYC)

# ---- 其余攻击 ----
one, two, three = Ty((0, 1)), Ty((0, 2)), Ty((0, 3))


def fixed(name, typ, val, pre=None):
    def build(e):
        if pre:
            pre(e)
        e.define(name, typ, val)
    return build


case('A8 大字段藏进指标：Box : Type -> Type<1>', lambda e: e.inductive(Ind(
    'Box', [], [lambda ps, is_: Ty('g')], one, [Ctor('Box.mk', [lambda ps, ys: Ty('g'), lambda ps, ys: ys[0]],
                                                   result=lambda ps, ys: [ys[0]])])), False)
case('A11 定义域逆变：直接用', fixed('h', arrow(one, NAT), C('f'), lambda e: e.axiom('f', arrow(two, NAT))), False)
case('A11 定义域逆变：插入 η 展开', fixed('h', arrow(one, NAT), lam('x', one, lambda x: app(C('f'), x)),
                                 lambda e: e.axiom('f', arrow(two, NAT))), True)
case('A12 rfl : Type<1> = Type<2>', fixed('h', eq(three, one, two), refl(three, one)), False)
case('A12 rfl : Type<1> = Type<1>', fixed('h', eq(three, one, one), refl(three, one)), True)
case('A13 X : Type<w+1> 推出 Nat -> X : Type<w+1>', fixed(
    'h', arrow(Ty(w(1)), Ty(w(1))), lam('X', Ty(w(1)), lambda X: arrow(NAT, X))), False)
case('A13 X : Type<w+2> 推出 Nat -> X : Type<w+2>', fixed(
    'h', arrow(Ty(w(2)), Ty(w(2))), lam('X', Ty(w(2)), lambda X: arrow(NAT, X))), True)
case('A14 M0 的有限表仍在 w+1', lambda e: (with_M0(e), e.define('L', Ty(w(1)), app(C('List'), C('M0')))), True)
case('A15 M0 标签的可数分支树不在 w+1', lambda e: (with_M0(e), e.define(
    'L', Ty(w(1)), app(C('W'), C('M0'), lam('_', C('M0'), lambda _: NAT)))), False)
case('A16 Exists 消去到 Type', fixed('h', arrow(ex(NAT, lam('n', NAT, lambda n: C('True'))), NAT), app(
    ('rec', 'Exists', T), NAT, lam('n', NAT, lambda n: C('True')), lam('_', ex(NAT, lam(
        'n', NAT, lambda n: C('True'))), lambda _: NAT), lam('n', NAT, lambda n: lam('h', C('True'), lambda h: n)))),
    False, reason='只能消去到 Prop')
case('Type : Type（同一处）', fixed('h', Ty('g'), Ty('g')), False, reason=CYC)


def a4(start_M0, step):
    def build(e):
        with_M0(e)
        G = Ty('g')
        e.define('Pn', arrow(NAT, G, G), lam('n', NAT, lambda n: natrec(
            T, lambda _n: arrow(G, G), lam('X', G, lambda X: X), lambda _n, f: lam('X', G, lambda X: app(f, step(X))), n)))
        A = C('M0') if start_M0 else NAT
        e.define('B', Ty('B'), sigma(NAT, lambda n: app(C('Pn'), n, A)))
    return build


case('A4 多态递归 f (X -> Prop)，用在 Nat', a4(False, pow_), True, {'g': OMEGA})
case('A4 多态递归 f (X -> Prop)，用在 M0', a4(True, pow_), False, reason=CYC)
case('   分裂域式的多态递归 f (Nat -> X)，用在 M0', a4(True, lambda X: arrow(NAT, X)), True, {'g': w(2)})


def limits(same):
    def build(e):
        J, G = Ty('g' if same else 'j'), Ty('g')
        prodJ = lambda D, F: pi('d', D, lambda d: app(F, d))
        body = lambda D, F: lam('L', G, lambda L: eq(Ty('b'), L, prodJ(D, F)))
        e.define('lim', pi('D', J, lambda D: pi('F', arrow(D, G), lambda F: ex(G, body(D, F)))), lam(
            'D', J, lambda D: lam('F', arrow(D, G), lambda F: app(
                C('Exists.intro'), G, body(D, F), prodJ(D, F), refl(Ty('b'), prodJ(D, F))))))
    return build


case('Type 的小极限，指标范畴在较低的级', limits(False), True, {'j': (0, 1), 'g': (0, 2)})
case('Type 的小极限，指标范畴与对象同一处 Type', limits(True), False, reason=CYC)


def twice(e):
    """代数闭包式：N 步、代价为正的递归，在结果上再做一次。"""
    st = lambda X: arrow(X, NAT)
    iterate('g1', NAT, st, 'S1', e, 'o1')
    e.define('K1', Ty('K1'), sigma(NAT, lambda n: app(C('S1'), n)))
    if e.twice:
        iterate('g2', C('K1'), st, 'S2', e, 'o2')


def once(e):
    e.twice = False
    twice(e)


def both(e):
    e.twice = True
    twice(e)


case('代数闭包式的递归一次', once, True, {'g1': OMEGA, 'K1': w(1)})
case('代数闭包式的递归两次', both, False, reason=CYC)


# ---- 命题 10.2：每条规则在取到等号的那一层通过，低一层就拒绝 ----
def at(what, T_, g, low, pre=None):
    """T_ 恰好在 Type<g>，不在 Type<low>。"""
    for h, ok in ((g, True), (low, False)):
        case('层数 %s : Type<%s>' % (what, show_grade(h)), fixed('t', Ty(h), T_, pre), ok)


F2, W1 = (0, 2), w(1)
Nn = pi('n', NAT, lambda n: app(C('N'), n))
WN = app(C('W'), NAT, lam('_', NAT, lambda _: NAT))
at('Type<1>', one, F2, (0, 1))
at('Type<w>', Ty(OMEGA), W1, OMEGA)
at('Nat -> Prop', pow_(NAT), F2, (0, 1))
at('Pi n, N n', Nn, w(2), W1, with_N)
at('Nat -> Type<w>', arrow(NAT, Ty(OMEGA)), w(2), W1)
at('Sigma n, N n', sigma(NAT, lambda n: app(C('N'), n)), W1, OMEGA, with_N)
at('Sigma X:Type<w>, X', sigma(Ty(OMEGA), lambda X: X), W1, OMEGA)
at('标签与分支都是 Nat 的树 W', WN, F2, (0, 1))
at('标签在 M0 中的可数分支树', app(C('W'), C('M0'), lam('_', C('M0'), lambda _: NAT)), w(2), W1, with_M0)
at('Quot (Type<1>)', app(C('Quot'), one, lam('a', one, lambda a: lam('b', one, lambda b: C('True')))), F2, (0, 1))


def with_var(g, body, h):
    return fixed('t', arrow(Ty(g), Ty(h)), lam('X', Ty(g), body))


case('X : Type<w> 推出 X -> X : Type<w>', with_var(OMEGA, lambda X: arrow(X, X), OMEGA), True)
case('X : Type<w> 推出 List X : Type<w>', with_var(OMEGA, lambda X: app(C('List'), X), OMEGA), True)
case('X : Type<2> 推出 X -> X : Type<2>', with_var(F2, lambda X: arrow(X, X), F2), False)
case('X : Type<2> 推出 X -> X : Type<3>', with_var(F2, lambda X: arrow(X, X), (0, 3)), True)


# ---- A24 (R-I) 的前提：严格正性 ----
def ind(name, sort, *ctors):
    return lambda e: e.inductive(Ind(name, [], [], sort, list(ctors)))


NOT_YET = '还没有声明'
BAD = C('Bad')
badmk = Ctor('Bad.mk', [lambda ps, ys: arrow(BAD, C('False'))])


def falso(e):
    """由负出现的 Bad 造出 False 的闭项。"""
    ind('Bad', PROP, badmk)(e)
    n = e.define('notb', arrow(BAD, C('False')), lam('b', BAD, lambda b: app(
        ('rec', 'Bad', PROP), lam('_', BAD, lambda _: C('False')),
        lam('h', arrow(BAD, C('False')), lambda h: app(h, app(C('Bad.mk'), h))), b)))
    e.define('falso', C('False'), app(n, app(C('Bad.mk'), n)))


case('A24 Bad.mk : (Bad -> False) -> Bad，Prop', ind('Bad', PROP, badmk), False, reason=NOT_YET)
case('A24 由它造出 falso : False', falso, False, reason=NOT_YET)
D_ = C('D')
case('A24 D.mk : (D -> Nat) -> D，Type', ind('D', Ty('g'), Ctor('D.mk', [lambda ps, ys: arrow(D_, NAT)])),
     False, reason=NOT_YET)
case('A24 D.mk : ((D -> Prop) -> D) -> D，正但不严格正', ind('D', Ty('g'), Ctor('D.mk', recs=[
    ([lambda ps, ys, zs: pow_(D_)], lambda ps, ys, zs: [])])), False, reason=NOT_YET)
case('    对照：D.mk : (Nat -> D) -> D', ind('D', Ty('g'), Ctor('D.z'), Ctor('D.mk', recs=[
    ([lambda ps, ys, zs: NAT], lambda ps, ys, zs: [])])), True, {'g': F2})
case('A24 结果指标提到自己', lambda e: e.inductive(Ind('D', [], [lambda ps, is_: Ty((0, 5))], Ty('g'), [
    Ctor('D.mk', result=lambda ps, ys: [app(D_, NAT)])])), False, reason=NOT_YET)

# ---- A24 声明的先后，与先查类型再归约 ----
case('A24 def X : False := X', fixed('X', C('False'), C('X')), False, reason=NOT_YET)
case('A24 用到后面才声明的 B', lambda e: (e.define('A', NAT, C('B')), e.define('B', NAT, zero)), False, reason=NOT_YET)
case('    对照：B 声明在前', lambda e: (e.define('B', NAT, zero), e.define('A', NAT, C('B'))), True)
case('A24 重新声明 Nat', fixed('Nat', one, C('Bool')), False, reason='已经声明过')
idT = lambda g: lam('X', Ty(g), lambda X: X)
case('A24 (fun X : Type<1> => X) M0 当作类型', fixed('t', Ty(w(5)), app(idT((0, 1)), C('M0')), with_M0), False)
case('    对照：fun X : Type<w+1>', fixed('t', Ty(w(5)), app(idT(W1), C('M0')), with_M0), True)
case('A24 (fun h : False => Nat) Nat 当作类型', fixed('t', one, app(lam('h', C('False'), lambda h: NAT), NAT)), False)


# ---- A12 η 展开时定义域也要相等 ----
def eta(g):
    f1 = lambda f: lam('x', Ty(g), lambda x: app(f, x))
    typ = arrow(two, NAT)
    return fixed('h', pi('f', typ, lambda f: eq(typ, f, f1(f))), lam('f', typ, lambda f: refl(typ, f)))


case('A12 f = fun x : Type<2> => f x，f 的定义域是 Type<2>', eta(F2), True)
case('A12 f = fun x : Type<1> => f x，f 的定义域是 Type<2>', eta((0, 1)), False)


# ---- 引理 8.2 用到的定义：公式的满足关系，与由 (CU) 造论域 ----
def sat(g):
    """Sat D E : Form -> (Nat -> D) -> Prop，论域 D : Type<g>。"""
    def build(e):
        FORM, BOOL, G = C('Form'), C('Bool'), Ty(g)
        nf, rf = (lambda ps, ys: NAT), ([], lambda ps, ys, zs: [])
        e.inductive(Ind('Form', [], [], one, [
            Ctor('Form.bot'), Ctor('Form.eq', [nf, nf]), Ctor('Form.mem', [nf, nf]),
            Ctor('Form.imp', [], [rf, rf]), Ctor('Form.all', [nf], [rf])]))
        f_, t_ = C('Bool.false'), C('Bool.true')
        nb = lambda z, s, n: natrec(two, lambda _: BOOL, z, s, n)
        e.define('eqb', arrow(NAT, NAT, BOOL), lam('m', NAT, lambda m: natrec(
            two, lambda _: arrow(NAT, BOOL), lam('n', NAT, lambda n: nb(t_, lambda k, _: f_, n)),
            lambda _m, ih: lam('n', NAT, lambda n: nb(f_, lambda k, _: app(ih, k), n)), m)))
        env = lambda D: arrow(NAT, D)
        ite = lambda D, b, x, y: app(('rec', 'Bool', G), lam('_', BOOL, lambda _: D), y, x, b)
        upd = lambda D, s, i, d: lam('j', NAT, lambda j: ite(D, app(C('eqb'), i, j), d, app(s, j)))
        val = lambda D: arrow(env(D), PROP)
        at2 = lambda D, f: lam('i', NAT, lambda i: lam('j', NAT, lambda j: lam(
            's', env(D), lambda s: f(app(s, i), app(s, j)))))
        e.define('Sat', pi('D', G, lambda D: arrow(arrow(D, D, PROP), FORM, env(D), PROP)), lam(
            'D', G, lambda D: lam('E', arrow(D, D, PROP), lambda E: lam('p', FORM, lambda p: app(
                ('rec', 'Form', Ty('m')), lam('_', FORM, lambda _: val(D)),
                lam('s', env(D), lambda s: C('False')), at2(D, lambda x, y: eq(D, x, y)), at2(D, lambda x, y: app(E, x, y)),
                lam('p', FORM, lambda _p: lam('q', FORM, lambda _q: lam('a', val(D), lambda a: lam(
                    'b', val(D), lambda b: lam('s', env(D), lambda s: arrow(app(a, s), app(b, s))))))),
                lam('i', NAT, lambda i: lam('p', FORM, lambda _p: lam('a', val(D), lambda a: lam(
                    's', env(D), lambda s: pi('d', D, lambda d: app(a, upd(D, s, i, d))))))), p)))))
    return build


for g_ in ((0, 1), (0, 4), OMEGA, W1, w(7)):
    case('引理 8.2 满足关系，论域在 Type<%s>' % show_grade(g_), sat(g_), True)


def from_cu(g, h):
    """(CU) 加选择给出的数据 U, El, nat, pow, sig 作假设；B := Sigma k, El (pow^k (sig (fun n => pow^n nat)))。"""
    def build(e):
        hyps = [('U', lambda v: Ty(g)), ('El', lambda v: arrow(v[0], Ty(h))), ('nat', lambda v: v[0]),
                ('pow', lambda v: arrow(v[0], v[0])), ('sig', lambda v: arrow(arrow(NAT, v[0]), v[0]))]
        close = lambda kind, body: tele(kind, [f for _, f in hyps], body)
        it = lambda v, a, n: natrec(Ty(g), lambda _: v[0], a, lambda _n, x: app(v[3], x), n)
        M_ = lambda v, k: it(v, app(v[4], lam('n', NAT, lambda n: it(v, v[2], n))), k)
        e.define('B', close('Pi', lambda v: Ty('B')), close('Lam', lambda v: sigma(NAT, lambda k: app(v[1], M_(v, k)))))
    return build


for g_, h_, b_ in ((F2, (0, 3), (0, 3)), (w(3), OMEGA, W1), (w(3), w(5), w(5))):
    case('引理 8.2 由 (CU) 造论域 B，U : Type<%s>，El 到 Type<%s>' % (show_grade(g_), show_grade(h_)),
         from_cu(g_, h_), True, {'B': b_})

print('%d 条测试，%d 条与期望不符' % (len(RESULTS), len(RESULTS) - sum(RESULTS)))
print('RESULT: as stated' if all(RESULTS) else 'RESULT: FAILED')
sys.exit(0 if all(RESULTS) else 1)
