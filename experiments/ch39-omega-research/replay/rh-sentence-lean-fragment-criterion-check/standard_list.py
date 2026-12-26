"""第 2.4 节固定清单里的普通声明，逐条写成玩具检查器的项。模式匹配已经改写成递归子。

std_env(nat_sort, bool_sort) 给出一个新环境：Nat、Bool、Eq、True、False、And、Or、Not、Exists、Iff、Nonempty，
Nat.add、Nat.mul，以及解释说明第 9.1 节的 17 个目标函数。Nat 与 Bool 所在的类型留作参数：
清单第三稿的那一行只写了构造子，没有写它们在 Type 中还是在 Prop 中，nat_in_prop.py 用到这一点。

直接运行本文件：在通常的自然数上逐个算这些项，与另写的 Python 函数对照。
用法：python3 standard_list.py        （用到同目录的 lib.py）
"""
import sys

from lib import *      # noqa: E402,F401,F403

sys.setrecursionlimit(20000)
ONE = Ty((0, 1))
N, B = C('Nat'), C('Bool')
tt, ff = C('Bool.true'), C('Bool.false')
FALSE, TRUE = C('False'), C('True')
GOAL_FUNCTIONS = ['cnd', 'band', 'bor', 'isZero', 'eqb', 'leb', 'anyUpTo', 'allUpTo', 'dvdb', 'pr', 'pw', 'fact',
                  'rhsA', 'isq', 'bl', 'core', 'Rψ']


def num(n):
    t = zero
    for _ in range(n):
        t = app(succ, t)
    return t


def lams(*args):
    """lams(('m', N), ('n', N), f)：依次约束，最后接 f(变元...)。"""
    *binders, f = args

    def go(k, xs):
        if k == len(binders):
            return f(*xs)
        return lam(binders[k][0], binders[k][1], lambda x: go(k + 1, xs + [x]))
    return go(0, [])


def call(name):
    return lambda *a: app(C(name), *a)


ADD, MUL = call('Nat.add'), call('Nat.mul')
CND, BAND, BOR, ISZ = call('cnd'), call('band'), call('bor'), call('isZero')
EQB, LEB, ANY, ALL = call('eqb'), call('leb'), call('anyUpTo'), call('allUpTo')
DVD, PW, FACT, RHS, ISQ, BL = call('dvdb'), call('pw'), call('fact'), call('rhsA'), call('isq'), call('bl')


def std_env(nat_sort=ONE, bool_sort=ONE):
    e = Env()
    e.inductive(Ind('Nat', [], [], nat_sort, [Ctor('Nat.zero'), Ctor('Nat.succ', recs=[([], lambda ps, ys, zs: [])])]))
    e.inductive(Ind('Bool', [], [], bool_sort, [Ctor('Bool.false'), Ctor('Bool.true')]))
    logic(e)
    functions(e, nat_sort, bool_sort)
    return e


def logic(e):
    two = [lambda ps: PROP, lambda ps: PROP]
    e.inductive(Ind('Eq', [lambda ps: T, lambda ps: ps[0]], [lambda ps, is_: ps[0]], PROP, [
        Ctor('Eq.refl', result=lambda ps, ys: [ps[1]])]))
    e.inductive(Ind('True', [], [], PROP, [Ctor('True.intro')]))
    e.inductive(Ind('False', [], [], PROP, []))
    e.inductive(Ind('And', two, [], PROP, [Ctor('And.intro', [lambda ps, ys: ps[0], lambda ps, ys: ps[1]])]))
    e.inductive(Ind('Or', two, [], PROP, [Ctor('Or.inl', [lambda ps, ys: ps[0]]), Ctor('Or.inr', [lambda ps, ys: ps[1]])]))
    e.define('Not', arrow(PROP, PROP), lam('a', PROP, lambda a: arrow(a, FALSE)))
    e.inductive(Ind('Exists', [lambda ps: T, lambda ps: arrow(ps[0], PROP)], [], PROP, [
        Ctor('Exists.intro', [lambda ps, ys: ps[0], lambda ps, ys: app(ps[1], ys[0])])]))
    e.inductive(Ind('Iff', two, [], PROP, [Ctor('Iff.intro', [
        lambda ps, ys: arrow(ps[0], ps[1]), lambda ps, ys: arrow(ps[1], ps[0])])]))
    e.inductive(Ind('Nonempty', [lambda ps: T], [], PROP, [Ctor('Nonempty.intro', [lambda ps, ys: ps[0]])]))


def functions(e, sN, sB):
    sF = PROP if sB == PROP else Ty((0, 2))          # 动机 Nat → Bool 所在的类型
    nn, nb, bb = arrow(N, N, N), arrow(N, N, B), arrow(B, B, B)
    one = num(1)

    def nrec(z, s, n):
        return natrec(sN, lambda _: N, z, s, n)

    def brec(z, s, n):
        return natrec(sB, lambda _: B, z, s, n)

    def brec_on(sort, out, at_false, at_true, b):    # 构造子的次序是 false、true
        return app(('rec', 'Bool', sort), lam('_', B, lambda _: out), at_false, at_true, b)

    d = e.define
    d('Nat.add', nn, lams(('m', N), ('n', N), lambda m, n: nrec(m, lambda k, ih: app(succ, ih), n)))
    d('Nat.mul', nn, lams(('m', N), ('n', N), lambda m, n: nrec(zero, lambda k, ih: ADD(ih, m), n)))
    d('cnd', arrow(B, N, N, N), lams(('b', B), ('x', N), ('y', N), lambda b, x, y: brec_on(sN, N, y, x, b)))
    d('band', bb, lams(('a', B), ('b', B), lambda a, b: brec_on(sB, B, ff, b, a)))
    d('bor', bb, lams(('a', B), ('b', B), lambda a, b: brec_on(sB, B, b, tt, a)))
    d('isZero', arrow(N, B), lam('n', N, lambda n: brec(tt, lambda k, ih: ff, n)))

    def two_step(at_zero):                           # eqb、leb：先对 a 递归，再对 b 分情形
        return lam('a', N, lambda a: natrec(sF, lambda _: arrow(N, B), at_zero, lambda k, ih: lam(
            'b', N, lambda b: brec(ff, lambda j, _: app(ih, j), b)), a))

    d('eqb', nb, two_step(lam('b', N, lambda b: brec(tt, lambda k, ih: ff, b))))
    d('leb', nb, two_step(lam('b', N, lambda b: tt)))
    upto = arrow(arrow(N, B), N, B)
    for name, op in (('anyUpTo', BOR), ('allUpTo', BAND)):
        d(name, upto, lams(('P', arrow(N, B)), ('n', N), lambda P, n, op=op: brec(
            app(P, zero), lambda k, ih: op(ih, app(P, app(succ, k))), n)))
    d('dvdb', nb, lams(('j', N), ('l', N), lambda j, l: ANY(lam('q', N, lambda q: EQB(MUL(q, j), l)), l)))
    d('pr', nn, lams(('a', N), ('b', N), lambda a, b: ADD(MUL(ADD(a, b), ADD(a, b)), a)))
    d('pw', nn, lams(('a', N), ('k', N), lambda a, k: nrec(one, lambda _, ih: MUL(ih, a), k)))
    d('fact', arrow(N, N), lam('k', N, lambda k: nrec(one, lambda j, ih: MUL(ih, app(succ, j)), k)))
    d('rhsA', nn, lams(('e', N), ('n', N), lambda ee, n: nrec(
        one, lambda k, ih: ADD(MUL(app(succ, k), ih), PW(ee, app(succ, k))), n)))
    d('isq', arrow(N, N), lam('k', N, lambda k: nrec(zero, lambda j, ih: CND(
        LEB(MUL(app(succ, ih), app(succ, ih)), app(succ, j)), app(succ, ih), ih), k)))
    d('bl', arrow(N, N), lam('k', N, lambda k: nrec(zero, lambda j, ih: CND(
        LEB(PW(num(2), ih), app(succ, j)), app(succ, ih), ih), k)))

    def core(m):                                     # 三个 let 按 (ζ) 代入
        ee = ADD(m, MUL(ISQ(m), MUL(BL(m), BL(m))))
        f, r = FACT(ADD(ee, ee)), RHS(ee, ADD(ee, ee))
        return ANY(lam('l', N, lambda l: BAND(LEB(one, l), BAND(
            ALL(lam('j', N, lambda j: BOR(ISZ(j), DVD(j, l))), m), LEB(MUL(f, l), r)))), r)

    d('core', arrow(N, B), lam('m', N, core))
    d('Rψ', arrow(N, B), lam('n', N, lambda n: brec(tt, lambda m, _: app(C('core'), app(succ, m)), n)))


def goal():
    """∀ m, Rψ m = true"""
    return pi('m', N, lambda m: eq(B, app(C('Rψ'), m), tt))


# ---------- 在通常的自然数上取值 ----------
class Thunk:
    """按需求值，并记住结果。不按需求值时，leb 一类先递归再分情形的函数要算指数多次。"""

    def __init__(self, f):
        self.f, self.done = f, False

    def get(self):
        if not self.done:
            self.v, self.done, self.f = self.f(), True, None
        return self.v


def force(x):
    return x.get() if isinstance(x, Thunk) else x


def model(e):
    memo = {}

    def const(name):
        if name not in memo:
            if name in e.defs:
                memo[name] = ev(e.defs[name], ())
            else:
                memo[name] = {'Nat.zero': 0, 'Nat.succ': lambda n: force(n) + 1, 'Bool.true': True, 'Bool.false': False}.get(name, name)
        return memo[name]

    def nat_rec(motive, z, s, n):
        n = force(n)
        if force(motive)(0) == 'Nat':                # 取值为自然数的递归逐步往上算，免得嵌套太深
            acc = force(z)
            for k in range(n):
                acc = force(force(s)(k)(acc))
            return acc
        return force(z) if n == 0 else force(s)(n - 1)(Thunk(lambda: nat_rec(motive, z, s, n - 1)))

    def ev(t, env):
        k = t[0]
        if k == 'b':
            return force(env[t[1]])
        if k == 'Lam':
            return lambda x: ev(t[3], (x,) + env)
        if k == 'App':
            return ev(t[1], env)(Thunk(lambda: ev(t[2], env)))
        if k == 'c':
            return const(t[1])
        if k == 'rec':
            if t[1] == 'Nat':
                return lambda m: lambda z: lambda s: lambda n: nat_rec(m, z, s, n)
            return lambda _m: lambda f: lambda g: lambda b: force(g) if force(b) else force(f)
        return t[0]                                  # 类型，不参与取值

    return const


def compare():
    f = model(std_env())
    two = lambda name: (lambda a, b: f(name)(a)(b))
    from math import factorial, isqrt
    R = range
    bad = 0

    def test(name, got, want, args):
        nonlocal bad
        wrong = [a for a in args if got(*a) != want(*a)]
        bad += bool(wrong)
        print('%s %-8s %5d 组%s' % ('BAD ' if wrong else 'ok  ', name, len(args), '，第一处不符 %r' % (wrong[0],) if wrong else ''))

    pairs = [(a, b) for a in R(13) for b in R(13)]
    bools = [(a, b) for a in (False, True) for b in (False, True)]
    test('Nat.add', two('Nat.add'), lambda a, b: a + b, pairs)
    test('Nat.mul', two('Nat.mul'), lambda a, b: a * b, pairs)
    test('cnd', lambda b, x, y: f('cnd')(b)(x)(y), lambda b, x, y: x if b else y, [(b, 3, 5) for b in (True, False)])
    test('band', two('band'), lambda a, b: a and b, bools)
    test('bor', two('bor'), lambda a, b: a or b, bools)
    test('isZero', lambda n: f('isZero')(n), lambda n: n == 0, [(n,) for n in R(9)])
    test('eqb', two('eqb'), lambda a, b: a == b, pairs)
    test('leb', two('leb'), lambda a, b: a <= b, pairs)
    sets = [frozenset(k for k in R(5) if m >> k & 1) for m in R(32)]
    test('anyUpTo', lambda s, n: f('anyUpTo')(lambda k: force(k) in s)(n), lambda s, n: any(k in s for k in R(n + 1)),
         [(s, n) for s in sets for n in R(5)])
    test('allUpTo', lambda s, n: f('allUpTo')(lambda k: force(k) in s)(n), lambda s, n: all(k in s for k in R(n + 1)),
         [(s, n) for s in sets for n in R(5)])
    test('dvdb', two('dvdb'), lambda j, l: l % j == 0, [(j, l) for j in R(1, 9) for l in R(25)])
    test('pr', two('pr'), lambda a, b: (a + b) ** 2 + a, [(a, b) for a in R(7) for b in R(7)])
    test('pw', two('pw'), lambda a, k: a ** k, [(a, k) for a in R(5) for k in R(6)])
    test('fact', lambda k: f('fact')(k), factorial, [(k,) for k in R(7)])
    test('rhsA', two('rhsA'), lambda x, n: sum(x ** j * factorial(n) // factorial(j) for j in R(n + 1)),
         [(x, n) for x in R(4) for n in R(6)])
    test('isq', lambda k: f('isq')(k), isqrt, [(k,) for k in R(60)])
    test('bl', lambda k: f('bl')(k), lambda k: k.bit_length(), [(k,) for k in R(40)])
    test('core', lambda m: f('core')(m), lambda m: True, [(0,), (1,)])
    test('Rψ', lambda m: f('Rψ')(m), lambda m: True, [(0,), (1,)])
    return bad


if __name__ == '__main__':
    wrong = compare()
    a, why = solve(std_env())
    print('%s 清单连同 17 个函数通过玩具检查器%s' % ('ok  ' if a is not None else 'BAD ', '' if a is not None else '：' + str(why)))
    wrong += a is None
    print('RESULT: as stated' if not wrong else 'RESULT: FAILED')
    sys.exit(1 if wrong else 0)
