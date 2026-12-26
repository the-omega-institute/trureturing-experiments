"""被加速的函数各自的定值句，写成同一份数据，四个用处：
  1. 印成 Lean 的写法；
  2. 核对通常的函数满足它；
  3. 核对它把值定死：从空表开始，只用“别处的值都已定出”的实例，逐处看候选值里还剩几个。
     候选值是 0..B 与通常的值上下各一；
  4. 写成玩具检查器的项，在第 2.4 节清单的环境里查类型，并核对它只提到清单上的名字与函数自己。
函数在核里的名单与通常的值凭记忆（n / 0 = 0，n % 0 = n，log2 0 = 0，减法在 0 处截断）。

第 2、3 项只看有限范围；对一切自然数的唯一性由正文的归纳给出。每个 ∃ 与里层的 ∀ 的搜索上界 LIM 都够用：
见到的见证或者不超过句中的变元，或者在候选值为 0 时取 0；gcd 的 d 要试到 B+1（用来排除 gcd 0 0 ≠ 0）。
用法：python3 value_sentences.py        （用到同目录的 standard_list.py 与 lib.py）
"""
import itertools
import math
import sys

from standard_list import *

RANGE, B_MAX = 9, 40                                # 变元取 0..RANGE-1，候选值取 0..B_MAX 与通常的值上下各一
LIM = B_MAX + 2


# ---------- 句子 ----------
def V(x): return ('v', x)
def K(k): return ('k', k)
def S1(t): return ('succ', t)
def plus(a, b): return ('+', a, b)
def times(a, b): return ('*', a, b)
def c(*a): return ('c',) + a
def same(a, b): return ('=', a, b)
def both(p, q, *more): return ('and', p, both(q, *more) if more else q)
def either(p, q): return ('or', p, q)
def no(p): return ('not', p)
def imp(p, q): return ('imp', p, q)
def allq(xs, p): return ('all', xs.split(), p)
def exq(xs, p): return ('ex', xs.split(), p)


m, n, k, q, r, a, b, d, e_ = map(V, 'm n k q r a b d e'.split())
YES, NO = ('bool', True), ('bool', False)
two = K(2)


def bits(f):
    """四个最低位的组合；f(i, j) 是结果的最低位。"""
    dbl = lambda x, i: S1(times(two, x)) if i else times(two, x)
    return allq('a b', both(*[same(c(dbl(a, i), dbl(b, j)), dbl(c(a, b), f(i, j))) for i in (0, 1) for j in (0, 1)]))


SENTENCES = {
    'Nat.add': (lambda m, n: m + n, allq('m n', both(same(c(m, K(0)), m), same(c(m, S1(n)), S1(c(m, n)))))),
    'Nat.mul': (lambda m, n: m * n, allq('m n', both(same(c(m, K(0)), K(0)), same(c(m, S1(n)), plus(c(m, n), m))))),
    'Nat.pow': (lambda m, n: m ** n, allq('m n', both(same(c(m, K(0)), K(1)), same(c(m, S1(n)), times(c(m, n), m))))),
    'Nat.sub': (lambda m, n: max(m - n, 0), allq('n k', both(same(c(plus(n, k), n), k), same(c(n, plus(n, k)), K(0))))),
    'Nat.div': (lambda m, n: m // n if n else 0, allq('m n', both(
        imp(same(n, K(0)), same(c(m, n), K(0))),
        imp(no(same(n, K(0))), exq('r k', both(same(m, plus(times(n, c(m, n)), r)), same(S1(plus(r, k)), n))))))),
    'Nat.mod': (lambda m, n: m % n if n else m, allq('m n', both(
        imp(same(n, K(0)), same(c(m, n), m)),
        imp(no(same(n, K(0))), both(exq('q', same(m, plus(times(n, q), c(m, n)))), exq('k', same(S1(plus(c(m, n), k)), n))))))),
    'Nat.gcd': (math.gcd, allq('m n', both(
        exq('a', same(m, times(c(m, n), a))), exq('b', same(n, times(c(m, n), b))),
        allq('d', imp(exq('a', same(m, times(d, a))), imp(exq('b', same(n, times(d, b))), exq('e', same(c(m, n), times(d, e_))))))))),
    'Nat.beq': (lambda m, n: m == n, allq('m n', both(
        imp(same(m, n), same(c(m, n), YES)), imp(no(same(m, n)), same(c(m, n), NO))))),
    'Nat.ble': (lambda m, n: m <= n, allq('m k', both(same(c(m, plus(m, k)), YES), same(c(S1(plus(m, k)), m), NO)))),
    'Nat.land': (lambda m, n: m & n, bits(lambda i, j: i & j)),
    'Nat.lor': (lambda m, n: m | n, bits(lambda i, j: i | j)),
    'Nat.xor': (lambda m, n: m ^ n, bits(lambda i, j: i ^ j)),
    'Nat.shiftLeft': (lambda m, n: m << n, allq('m n', both(same(c(m, K(0)), m), same(c(m, S1(n)), times(two, c(m, n)))))),
    'Nat.shiftRight': (lambda m, n: m >> n, allq('m n', both(same(c(m, K(0)), m), either(
        same(c(m, n), times(two, c(m, S1(n)))), same(c(m, n), S1(times(two, c(m, S1(n))))))))),
    'Nat.log2': (lambda m: m.bit_length() - 1 if m else 0, allq('q', both(same(c(K(0)), K(0)), same(c(K(1)), K(0)), imp(
        no(same(q, K(0))), both(same(c(times(two, q)), S1(c(q))), same(c(S1(times(two, q))), S1(c(q)))))))),
}
BOOLEAN = {'Nat.beq', 'Nat.ble'}


# ---------- 1. 印成 Lean 的写法 ----------
def lean(t, name, prec=0):
    def wrap(s, p):
        return '(' + s + ')' if p < prec else s
    op, x = t[0], t[1:]
    if op == 'v' or op == 'k':
        return str(x[0])
    if op == 'bool':
        return 'true' if x[0] else 'false'
    if op == 'succ':
        return wrap('succ ' + lean(x[0], name, 100), 90)
    if op == 'c':
        return wrap(' '.join([name] + [lean(y, name, 100) for y in x]), 90)
    if op in '+*':
        p = 65 if op == '+' else 70
        return wrap('%s %s %s' % (lean(x[0], name, p), op, lean(x[1], name, p + 1)), p)
    if op == '=':
        return wrap('%s = %s' % (lean(x[0], name, 51), lean(x[1], name, 51)), 50)
    if op == 'not':
        return wrap('¬ ' + lean(x[0], name, 51), 40)
    if op in ('and', 'or', 'imp'):
        p, sign = {'and': (35, '∧'), 'or': (30, '∨'), 'imp': (25, '→')}[op]
        return wrap('%s %s %s' % (lean(x[0], name, p + 1), sign, lean(x[1], name, p)), p)
    return wrap('%s %s, %s' % ('∀' if op == 'all' else '∃', ' '.join(x[0]) + (' : Nat' if op == 'all' else ''), lean(x[1], name)), 1)


# ---------- 2、3. 取值 ----------
class Unknown(Exception):
    pass


def term(t, env, f):
    op, x = t[0], t[1:]
    if op == 'v':
        return env[x[0]]
    if op in ('k', 'bool'):
        return x[0]
    v = [term(y, env, f) for y in x]
    return v[0] + 1 if op == 'succ' else v[0] + v[1] if op == '+' else v[0] * v[1] if op == '*' else f(tuple(v))


def holds(t, env, f):
    op, x = t[0], t[1:]
    if op == '=':
        return term(x[0], env, f) == term(x[1], env, f)
    if op == 'and':
        return holds(x[0], env, f) and holds(x[1], env, f)
    if op == 'or':
        return holds(x[0], env, f) or holds(x[1], env, f)
    if op == 'not':
        return not holds(x[0], env, f)
    if op == 'imp':
        return not holds(x[0], env, f) or holds(x[1], env, f)
    choices = (dict(env, **dict(zip(x[0], vs))) for vs in itertools.product(range(LIM), repeat=len(x[0])))
    return (all if op == 'all' else any)(holds(x[1], s, f) for s in choices)


def conjuncts(t):
    return conjuncts(t[1]) + conjuncts(t[2]) if t[0] == 'and' else [t]


def true_here(name):
    """通常的函数满足每个实例；这里不管实例提到的处所在不在表的范围里。"""
    fn, (_, xs, body) = SENTENCES[name]
    return all(holds(body, dict(zip(xs, vs)), lambda z: fn(*z)) for vs in itertools.product(range(RANGE), repeat=len(xs)))


def pinned(name):
    """从空表开始逐处定值。返回 (定出的表, 剩下多于一个候选的处所, 一个候选也不剩的处所)。"""
    fn, (_, xs, body) = SENTENCES[name]
    arity = fn.__code__.co_argcount if hasattr(fn, '__code__') else 2
    cells = list(itertools.product(range(RANGE), repeat=arity))
    def values(cell):
        v = fn(*cell)
        return [False, True] if name in BOOLEAN else sorted({*range(B_MAX + 1), max(v - 1, 0), v, v + 1})
    inst = [(p, dict(zip(xs, vs))) for p in conjuncts(body) for vs in itertools.product(range(RANGE), repeat=len(xs))]
    uses = {cell: [] for cell in cells}             # 每处被哪些实例提到
    for p, env in inst:
        seen = set()

        def probe(z):
            seen.add(z)
            return fn(*z)
        mention(p, env, probe)
        for z in seen:
            if z in uses:
                uses[z].append((p, env))
    table = {}
    while True:
        new = {}
        for cell in cells:
            if cell in table:
                continue
            left = []
            for v in values(cell):
                def f(z):
                    if z == cell:
                        return v
                    if z in table:
                        return table[z]
                    raise Unknown
                ok = True
                for p, env in uses[cell]:
                    try:
                        if not holds(p, env, f):
                            ok = False
                            break
                    except Unknown:
                        pass
                if ok:
                    left.append(v)
            if not left:
                return table, [], [cell]
            if len(left) == 1:
                new[cell] = left[0]
        if not new:
            return table, [z for z in cells if z not in table], []
        table.update(new)


def mention(t, env, f):
    """走遍实例里 c 出现的地方（量词取界内的值），只为记下处所。"""
    if t[0] in ('all', 'ex'):
        for vs in itertools.product(range(2), repeat=len(t[1])):
            mention(t[2], dict(env, **dict(zip(t[1], vs))), f)
    elif t[0] in ('v', 'k', 'bool'):
        return
    elif t[0] in ('=', 'c', 'succ', '+', '*'):
        term(t, env, f) if t[0] != '=' else (term(t[1], env, f), term(t[2], env, f))
    else:
        for y in t[1:]:
            mention(y, env, f)


# ---------- 4. 写成玩具检查器的项 ----------
def toy(t, env, name):
    op, x = t[0], t[1:]
    if op == 'v':
        return env[x[0]]
    if op == 'k':
        return num(x[0])
    if op == 'bool':
        return tt if x[0] else ff
    if op in ('all', 'ex'):
        def go(xs, env):
            if not xs:
                return toy(x[1], env, name)
            body = lambda y: go(xs[1:], dict(env, **{xs[0]: y}))
            return pi(xs[0], N, body) if op == 'all' else ex(N, lam(xs[0], N, body))
        return go(x[0], env)
    v = [toy(y, env, name) for y in x]
    if op == '=':
        return eq(B if 'bool' in (x[0][0], x[1][0]) else N, *v)
    if op == 'imp':
        return arrow(*v)
    head = {'succ': succ, '+': C('Nat.add'), '*': C('Nat.mul'), 'c': C(name), 'and': C('And'), 'or': C('Or'), 'not': C('Not')}[op]
    return app(head, *v)


def constants(t):
    if t[0] == 'c':
        return {t[1]}
    return set().union(*[constants(y) for y in t[1:] if isinstance(y, tuple)], set())


LISTED = {'Nat', 'Nat.zero', 'Nat.succ', 'Bool', 'Bool.true', 'Bool.false', 'Eq', 'Nat.add', 'Nat.mul', 'And', 'Or', 'Not',
          'Exists', 'True', 'False'}


def typed(name):
    """把函数当作只有类型的常量加进清单的环境，查这句是一条命题，并且只提到清单上的名字与它自己。"""
    e = Env()
    std = std_env()
    fn = 'accelerated'                              # 换一个名字，免得与清单上的 Nat.add、Nat.mul 相混
    for ind in ('Nat', 'Bool', 'Eq', 'True', 'False', 'And', 'Or', 'Exists'):
        e.inductive(std.inds[ind])
    e.define('Not', std.types['Not'], std.defs['Not'])
    for f in ('Nat.add', 'Nat.mul'):
        e.define(f, std.types[f], std.defs[f])
    e.axiom(fn, arrow(*([N] * (1 if name == 'Nat.log2' else 2)), B if name in BOOLEAN else N))
    s = toy(SENTENCES[name][1], {}, fn)
    e.define('sentence', PROP, s)
    ok, why = solve(e)
    return ok is not None and constants(s) <= LISTED | {fn}, why


def main():
    bad = 0
    for name, (fn, s) in SENTENCES.items():
        table, open_, none = pinned(name)
        wrong = none + [z for z, v in table.items() if v != fn(*z)]
        ok_type, why = typed(name)
        ok = not open_ and not wrong and ok_type and true_here(name)
        bad += not ok
        print('%s %-14s %s' % ('ok  ' if ok else 'BAD ', name, lean(s, 'c')))
        if not ok:
            print('      未定死 %r，不符 %r，类型 %s %s，通常的函数满足它 %s' % (open_[:4], wrong[:4], ok_type, why, true_here(name)))
    # 对照：去掉余数的界，Nat.div 就没有定死；把 Nat.sub 的后一半去掉，截断处没有定死
    loose = {'Nat.div': allq('m n', both(imp(same(n, K(0)), same(c(m, n), K(0))),
                                         imp(no(same(n, K(0))), exq('r', same(m, plus(times(n, c(m, n)), r)))))),
             'Nat.sub': allq('n k', same(c(plus(n, k), n), k)),
             'Nat.gcd': allq('m n', both(exq('a', same(m, times(c(m, n), a))), exq('b', same(n, times(c(m, n), b)))))}
    for name, s in loose.items():
        keep = SENTENCES[name]
        SENTENCES[name] = (keep[0], s)
        open_ = pinned(name)[1]
        SENTENCES[name] = keep
        bad += not open_
        print('%s 对照：%s 少写一半，没有定死的处所有 %d 个，例如 %r' % ('ok  ' if open_ else 'BAD ', name, len(open_), open_[:1]))
    keep = SENTENCES['Nat.shiftLeft']               # 把“二倍”改成“加二”
    SENTENCES['Nat.shiftLeft'] = (keep[0], allq('m n', both(same(c(m, K(0)), m), same(c(m, S1(n)), plus(two, c(m, n))))))
    caught = not true_here('Nat.shiftLeft')
    SENTENCES['Nat.shiftLeft'] = keep
    bad += not caught
    print('%s 对照：Nat.shiftLeft 的“二倍”改成“加二”，通常的函数不满足它：%s' % ('ok  ' if caught else 'BAD ', caught))
    print('RESULT: as stated' if not bad else 'RESULT: FAILED')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
