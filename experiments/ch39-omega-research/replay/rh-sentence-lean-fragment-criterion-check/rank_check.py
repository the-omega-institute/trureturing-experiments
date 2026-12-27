"""层数规则与基数对照：随机造闭类型 T，一边由检查器按第 3.2、3.4 节算层数 c，一边另算 T 在标准模型中的势。
V_c 的元素的势至多是 |V_(c^-)|（c = w 时小于 beth_w），所以势超过它就说明规则少算了层数。
用法：python3 rank_check.py           检查器原样，不许有一处超过
      python3 rank_check.py <名字>    先按 broken.py 改坏一条规则，必须有超过的
势的写法：(0,m) 有限数 m；(1,k) 是 beth_k；(2,j) 是 beth_(w+j)。按元组次序比较。用到的基数算术：
  2^beth_a = beth_(a+1)；a 是后继时 beth_a^Y = max(beth_a, 2^Y)；beth_w^Y = beth_(w+1)，Y 无穷且小于 beth_w。
这只是必要条件的抽查，不是可靠性的证明。
"""
import random
import sys

import broken
from lib import *          # noqa

rnd = random.Random(1024)
CAP = 10 ** 6
aleph0, W_ = (1, 0), (2, 0)


def two_to(y):
    return (0, min(2 ** min(y[1], 20), CAP)) if y[0] == 0 else (y[0], y[1] + 1)


def power(x, y):
    """|Y -> X|"""
    if y == (0, 0):
        return (0, 1)
    if x[0] == 0 and x[1] <= 1:
        return x
    if y[0] == 0:
        return (0, min(x[1] ** min(y[1], 20), CAP)) if x[0] == 0 else x
    if x <= two_to(y):
        return two_to(y)
    return (2, 1) if x == W_ else x


def add(x, y):
    return (0, min(x[1] + y[1], CAP)) if x[0] == y[0] == 0 else max(x, y)


def times(x, y):
    if (0, 0) in (x, y):
        return (0, 0)
    return (0, min(x[1] * y[1], CAP)) if x[0] == y[0] == 0 else max(x, y)


def layer_size(g):
    """|V_g|"""
    return (g[0] + 1, g[1])


def tail(env):
    """比语境里出现的有限数都大得多的一个数。各族在变元很大时或者不变，或者逐项变大，看最后两项就知道是否无界。"""
    top = max([v if isinstance(v, int) else v[1] for v in env.values()] + [0])
    return top + 12


def over(env, x, dom, f):
    """变元 x 跑遍 dom（'nat' 或级 g）时 f 的值：(有没有空的, 上确界, 最远处的值)。"""
    n = tail(env)
    if dom == 'nat':
        vals = [f({**env, x: v}) for v in range(n + 1)]
    else:
        fin = [(0, m) for m in range(3)] + [(1, k) for k in range((dom[1] if dom[0] == 0 else n + 1))]
        vals = [f({**env, x: s}) for s in fin]
    grows = (dom == 'nat' or dom[0] == 1) and vals[-2] < vals[-1] < W_
    sup = max(max(vals), W_) if grows else max(vals)
    if dom != 'nat' and dom[0] == 1:
        big = [f({**env, x: (2, j)}) for j in range(dom[1])]
        vals, sup = vals + big, max([sup] + big)
    return (0, 0) in vals, sup, vals[-1]


# ---- 类型的抽象写法 (构造, 参数...)；term 给出检查器的项，size 给出势 ----
def term(t, env):
    k = t[0]
    if k == 'atom':
        return {'Nat': NAT, 'Bool': C('Bool'), 'Prop': PROP, 'Unit': C('Unit')}[t[1]]
    if k == 'type':
        return Ty(t[1])
    if k == 'N':
        return app(C('N'), env[t[1]] if isinstance(t[1], str) else numeral(t[1]))
    if k == 'var':
        return env[t[1]]
    if k in ('->', '*', '+', 'Tree'):
        a, b = term(t[1], env), term(t[2], env)
        return arrow(a, b) if k == '->' else app(C({'*': 'Prod', '+': 'Sum', 'Tree': 'Tree'}[k]), a, b)
    if k == 'List':
        return app(C('List'), term(t[1], env))
    if k == 'NTree':
        return C('NTree')
    dom = NAT if t[2] == 'nat' else Ty(t[2])
    return (pi if k == 'Pi' else sigma_)(t[1], dom, lambda x: term(t[3], {**env, t[1]: x}))


def sigma_(hint, A, f):
    return sigma(A, f, hint)


def numeral(m):
    return zero if m == 0 else app(succ, numeral(m - 1))


def size(t, env):
    k = t[0]
    if k == 'atom':
        return {'Nat': aleph0, 'Bool': (0, 2), 'Prop': (0, 2), 'Unit': (0, 1)}[t[1]]
    if k == 'type':
        return layer_size(t[1])
    if k == 'N':
        return (1, env[t[1]] if isinstance(t[1], str) else t[1])
    if k == 'var':
        return env[t[1]]
    if k == 'List':
        x = size(t[1], env)
        return (0, 1) if x == (0, 0) else max(aleph0, x)
    if k == 'NTree':                                     # 分支类型是各个 N n：k^(beth_n) = k 对一切 n，最小的是 beth_(w+1)
        return (2, 1)
    if k in ('->', '*', '+', 'Tree'):
        a, b = size(t[1], env), size(t[2], env)
        if k == '->':
            return power(b, a)
        if k == '*':
            return times(a, b)
        if k == '+':
            return add(a, b)
        if a == (0, 0) or b == (0, 0):                   # Tree A B：叶 a，或结点 a 加上 B 指标的子树
            return add(a, a)
        return max(aleph0, a) if b[0] == 0 else power(max(a, (0, 2)), b)
    empty, sup, last = over(env, t[1], t[2], lambda e: size(t[3], e))
    count = aleph0 if t[2] == 'nat' else layer_size(t[2])
    if k == 'Sigma':
        return sup if sup == (0, 0) else max(count, sup)
    if empty:
        return (0, 0)
    return sup if last == (0, 1) else power(sup, count)


def rand(depth, xs):
    """xs：语境里的变元与它们的种类。"""
    leaves = [('atom', a) for a in ('Nat', 'Bool', 'Prop')] + [('type', g) for g in ((0, 1), (0, 2), OMEGA, w(1), w(2))]
    leaves += [('N', rnd.randrange(3)), ('NTree',)]
    leaves += 3 * [('N', x) if d == 'nat' else ('var', x) for x, d in xs]
    k = rnd.choice(['->', '->', '*', '+', 'List', 'Tree', 'Pi', 'Pi', 'Sigma', 'Sigma', 'leaf']) if depth else 'leaf'
    if k == 'leaf':
        return rnd.choice(leaves)
    if k == 'List':
        return (k, rand(depth - 1, xs))
    if k in ('Pi', 'Sigma'):
        x, d = 'xyzuv'[len(xs)], rnd.choice(['nat', 'nat', 'nat', (0, 1), (0, 2), OMEGA, w(1)])
        return (k, x, d, rand(depth - 1, xs + [(x, d)]))
    return (k, rand(depth - 1, xs), rand(depth - 1, xs))


def text(t):
    k = t[0]
    if k in ('atom', 'var'):
        return t[1]
    if k == 'type':
        return 'Type<%s>' % show_grade(t[1])
    if k == 'N':
        return 'N %s' % t[1]
    if k in ('->', '*', '+'):
        return '(%s %s %s)' % (text(t[1]), k, text(t[2]))
    if k in ('Pi', 'Sigma'):
        return '(%s %s:%s, %s)' % (k, t[1], 'Nat' if t[2] == 'nat' else 'Type<%s>' % show_grade(t[2]), text(t[3]))
    return '(%s)' % ' '.join([k] + [text(a) for a in t[1:]]) if len(t) > 1 else k


def limit(e):
    """层数式 e 的类型的势的上界：(界, 是否可以取到)。"""
    if e[0] == 'phi' or e == ('w', 0):
        return W_, False
    return ((1, e[1] - 1) if e[0] == 'k' else (2, e[1] - 1)), True


if len(sys.argv) > 1:
    print('改坏的规则：' + broken.apply(sys.argv[1]))
env = base()
with_N(env, OMEGA, OMEGA)
env.inductive(Ind('Tree', [lambda ps: T, lambda ps: T], [], BIG, [
    Ctor('Tree.leaf', [lambda ps, ys: ps[0]]),
    Ctor('Tree.node', [lambda ps, ys: ps[0]], [([lambda ps, ys, zs: ps[1]], lambda ps, ys, zs: [])])]))
env.inductive(Ind('NTree', [], [], BIG, [
    Ctor('NTree.a'), Ctor('NTree.b'),
    Ctor('NTree.node', [lambda ps, ys: NAT], [([lambda ps, ys, zs: app(C('N'), ys[0])], lambda ps, ys, zs: [])])]))
ck = Checker(env, {})

F2, W1 = (0, 2), w(1)
FIXED = [('type', (0, 1)), ('type', OMEGA), ('->', ('atom', 'Nat'), ('atom', 'Prop')), ('->', ('type', W1), ('atom', 'Prop')),
         ('Pi', 'x', 'nat', ('N', 'x')), ('->', ('atom', 'Nat'), ('type', OMEGA)), ('Sigma', 'x', 'nat', ('N', 'x')),
         ('Sigma', 'x', OMEGA, ('var', 'x')), ('Tree', ('atom', 'Nat'), ('atom', 'Nat')),
         ('Tree', ('Sigma', 'x', 'nat', ('N', 'x')), ('atom', 'Nat')), ('NTree',),
         ('Pi', 'x', W1, ('List', ('var', 'x'))), ('Pi', 'x', F2, ('->', ('var', 'x'), ('var', 'x')))]
bad = tight = high = loose = 0
seen = set()
for i in range(3000):
    t = FIXED[i] if i < len(FIXED) else rand(rnd.randrange(1, 5), [])
    if t in seen:
        continue
    seen.add(t)
    e, s = ck.rank({}, term(t, {})), size(t, {})
    top, hit = limit(e)
    ok = s <= top if hit else s < top
    bad += not ok
    tight += hit and s == top
    high += s >= W_
    if i < len(FIXED) or not ok and bad <= 5:
        print('%s %-52s 层数 %-4s 势 %s，上界 %s%s' % ('ok  ' if ok else 'BAD ', text(t), show_rank(e), s, '' if hit else '小于 ', top))
    loose += i < len(FIXED) and s != top
print('前 %d 个是命题 10.2 的实例，其中没有取到等号的 %d 个' % (len(FIXED), loose))
print('%d 个不同的类型，其中 %d 个的势不小于 beth_w；势等于上界的 %d 个；超过上界的 %d 个' % (len(seen), high, tight, bad))
print('RESULT: as stated' if not bad + loose else 'RESULT: FAILED')
sys.exit(1 if bad + loose else 0)
