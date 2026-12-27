"""在遗传有限集上核对 rh-sentence-lean-fragment-criterion.md 第 1、4 节的编码。每个定义照正文逐字写。
用法：python3 coding_check.py        按正文：标签、方向、谓词元素都写成 [k;x..] = <k^,<x..>>
      python3 coding_check.py flat   对照：改用平的组 <k^,x..>（这篇说明的第一稿如此），必须查出冲突
只查有限情形的恒等式与单射性，不查层数；不是证明。
"""
import itertools
import random
import sys
from functools import lru_cache

FLAT = sys.argv[1:] == ['flat']
BLOCKS = 200
E = frozenset()
_num = [E]


def num(m):
    while len(_num) <= m:
        _num.append(frozenset(_num))
    return _num[m]


def value(x):
    """x 是数字 m^ 时返回 m，否则 None。"""
    return len(x) if x == num(len(x)) else None


@lru_cache(None)
def shift(a, d):
    return frozenset(x if value(x) is None else num(value(x) + d) for x in a)


phi = lambda a: shift(a, 1)                                              # 第 1.4 节的 phi


def pair(x, y):                                                          # 第 1.4 节
    return frozenset([phi(a) for a in x] + [phi(a) | {num(0)} for a in y])


def unpair(p):
    return (frozenset(shift(a, -1) for a in p if num(0) not in a),
            frozenset(shift(a - {num(0)}, -1) for a in p if num(0) in a))


def tup(xs):                                                             # <> = 0，<x> = x，<x1,..> = <x1,<x2,..>>
    xs = list(xs)
    return E if not xs else xs[0] if len(xs) == 1 else pair(xs[0], tup(xs[1:]))


def br(k, xs):                                                           # [k;x..]
    return tup([num(k)] + list(xs)) if FLAT else pair(num(k), tup(xs))


def lam(A, F):                                                           # 第 1.5 节
    return frozenset(pair(x, y) for x in A for y in F(x))


def app(f, x):
    return frozenset(b for a, b in map(unpair, f) if a == x)


def lams(Zs, F, zs=()):                                                  # 对一串变元取 lam
    return F(zs) if len(zs) == len(Zs) else lam(Zs[len(zs)], lambda z: lams(Zs, F, zs + (z,)))


def apps(f, zs):
    for z in zs:
        f = app(f, z)
    return f


# ---- 第 4.2 节：路径、结点、子树 ----
@lru_cache(None)
def cons(d, p):                                                          # d 接在路径 p 前面
    return frozenset([pair(num(0), x) for x in d] + [pair(num(value(i) + 1), x) for i, x in map(unpair, p)])


@lru_cache(None)
def uncons(p):
    q = [unpair(e) for e in p]
    return (frozenset(x for i, x in q if i == E), frozenset(pair(num(value(i) - 1), x) for i, x in q if i != E))


def node(c, ys, subs):                                                   # subs：{(j, zs): 子树}
    return frozenset([pair(E, x) for x in br(c, ys)] + [
        pair(cons(br(j, zs), p), x) for (j, zs), t in subs.items() for p, x in map(unpair, t)])


def label(T):
    return frozenset(x for p, x in map(unpair, T) if p == E)


def subtrees(T):                                                         # {d: {<p,x> : <d p,x> 在 T 中}}
    out = {}
    for p, x in map(unpair, T):
        if p != E:
            d, rest = uncons(p)
            out.setdefault(d, set()).add(pair(rest, x))
    return lambda j, zs: frozenset(out.get(br(j, zs), ()))               # T/(j,zs)


results = []


def say(name, ok, note=''):
    results.append(bool(ok))
    print('%s %s%s' % ('ok  ' if ok else 'BAD ', name, '：' + str(note) if note != '' else ''))


rnd = random.Random(164)


def rset(depth):
    if depth == 0 or rnd.random() < .25:
        return num(rnd.randrange(4))
    return frozenset(rset(depth - 1) for _ in range(rnd.randrange(4)))


def sorted_repr(x):
    return '{%s}' % ','.join(sorted(map(sorted_repr, x)))


pool = sorted({rset(3) for _ in range(400)} | {num(i) for i in range(6)}, key=sorted_repr)
rnd.shuffle(pool)

# ---- 第 1.4、1.5 节 ----
seen = {}
say('引理 1.3：配对可还原，不同的元素对有不同的配对', all(
    unpair(pair(x, y)) == (x, y) and seen.setdefault(pair(x, y), (x, y)) == (x, y)
    for x, y in itertools.product(pool[:130], repeat=2)), '%d 对' % len(seen))
say('<1^,m^> = (m+1)^，所以 2^ = <1^,1^>', all(pair(num(1), num(m)) == num(m + 1) for m in range(12)))
good = True
for _ in range(400):
    A = rnd.sample(pool, 5)
    F = {x: rnd.choice(pool) for x in A}
    f = lam(A, F.get)
    good = good and all(app(f, x) == F[x] for x in A) and lam(A, lambda x: app(f, x)) == f
say('引理 1.4 与函数 eta：app(lam(A,F),x) = F(x)，f = lam(A, app f)', good, '400 个函数')


def Pi(A, B):
    return {lam(A, dict(zip(A, v)).get) for v in itertools.product(*[list(B(x)) for x in A])}


good = True
for n in range(4):
    A = rnd.sample(pool, n)
    for bits in itertools.product([num(0), num(1)], repeat=n):
        good = good and Pi(A, dict(zip(A, bits)).get) == ({E} if all(b == num(1) for b in bits) else set())
say('引理 4.1 第 2 条：真值的 Pi 是真值', good)

# ---- 引理 1.3a：长度由 k 决定时，[k;x..] 决定 k 与 x.. ----
small = pool[:7] + [num(0), num(1), num(2), num(3)]
total = clash = 0
for arity in itertools.product(range(3), repeat=4):
    seen = {}
    for k, q in enumerate(arity, 1):
        for xs in itertools.product(small, repeat=q):
            total += 1
            clash += seen.setdefault(br(k, xs), (k, xs)) != (k, xs)
say('引理 1.3a 第 1 条：81 组长度，%d 个 [k;x..] 中的冲突数' % total, clash == 0, clash)
say('引理 1.3a 第 3 条：[k;x..] 非空，[1;] = 1^', br(1, []) == num(1) and all(
    br(k, xs) for k in range(1, 5) for q in range(3) for xs in itertools.product(small, repeat=q)))

# ---- 两个小例子 ----
zero = node(1, [], {})                                                   # Nat 的 zero
say('Nat 的 zero 的值是 1^', zero == num(1))
var0, bot = node(1, [zero], {}), node(2, [], {})
say('inductive Tm | var (n : Nat) | bot：var 0 与 bot 的值不同', var0 != bot)
false, true = node(1, [], {}), node(2, [], {})
say('inductive W | node (f : Bool -> W) (t : W) | leaf：方向 (1,false) 与 (2) 不同', br(1, [false]) != br(2, []))


# ---- 第 4.2 节：随机的归纳块 ----
def block():
    """1 或 2 个互递归类型，1 到 5 个构造子；每个有 0 到 3 个非递归字段、0 到 2 个递归字段，分支类型依赖 ys。"""
    q, cs = rnd.choice([1, 1, 2]), []
    for c in range(1, rnd.randrange(1, 6) + 1):
        fields = [rnd.sample(small, rnd.randrange(1, 4)) for _ in range(rnd.choice([0, 0, 1, 1, 2, 3]))]
        recs = []
        for _ in range(rnd.choice([0, 0, 1, 2])):
            n = rnd.choice([0, 0, 1, 1, 2])
            table = [[rnd.sample(small, rnd.randrange(0, 3)) for _ in range(n)] for _ in range(2)]
            recs.append((table, rnd.randrange(q)))
        cs.append((c, rnd.randrange(q), fields, recs))
    return q, cs


def branches(table, ys):
    return table[len(ys[0]) % 2] if ys else table[0]


def trees(q, cs, rounds=3, cap=120):
    """抽象的树 (c, ys, ((j, zs, 子树), ..))，按类型分开。"""
    have = [[] for _ in range(q)]
    for _ in range(rounds):
        new = [dict.fromkeys(h) for h in have]
        for c, s, fields, recs in cs:
            for ys in itertools.product(*fields):
                slots = [(j, zs, t) for j, (table, t) in enumerate(recs, 1)
                         for zs in itertools.product(*branches(table, ys))]
                if any(not have[t] for _, _, t in slots):
                    continue
                count = 1
                for _, _, t in slots:
                    count *= len(have[t])
                picks = itertools.product(*[have[t] for _, _, t in slots]) if count <= 30 else [
                    [rnd.choice(have[t]) for _, _, t in slots] for _ in range(30)]
                for ch in picks:
                    if len(new[s]) < cap:
                        new[s][(c, ys, tuple((j, zs, x) for (j, zs, _), x in zip(slots, ch)))] = None
        have = [list(n) for n in new]
    return have


def code(t, memo):
    if t not in memo:
        c, ys, subs = t
        memo[t] = node(c, ys, {(j, zs): code(s, memo) for j, zs, s in subs})
    return memo[t]


def minor(c, ys, xs, Vs):
    """随便取的小前提：一个依赖全部自变量的集合。"""
    return frozenset([num(c)] + list(ys) + [pair(num(5), num(len(x) % 7)) for x in xs] + [
        pair(num(6), num(sum(map(len, v)) % 7)) for v in Vs])


n_trees = same = unread = recfail = 0
for _ in range(BLOCKS):
    q, cs = block()
    memo, seen, vals = {}, {}, {}
    for t in sorted((t for h in trees(q, cs) for t in h), key=lambda t: str(t).count('(')):
        n_trees += 1
        c, ys, subs = t
        T = code(t, memo)
        same += seen.setdefault(T, t) != t
        sub = subtrees(T)
        ok = label(T) == br(c, ys) and all(sub(j, zs) == code(s, memo) for j, zs, s in subs)
        unread += not ok
        # iota：值由规则逐层给出；同一个 T 不许有两个值
        recs = cs[c - 1][3]
        look = {(j, zs): code(s, memo) for j, zs, s in subs}
        xs = [lams(branches(tb, ys), lambda zs, j=j: look[j, zs]) for j, (tb, _) in enumerate(recs, 1)]
        if ok:
            xs2 = [lams(branches(tb, ys), lambda zs, j=j: sub(j, zs)) for j, (tb, _) in enumerate(recs, 1)]
            recfail += xs != xs2 or any(apps(x, zs) != look[j, zs] for (j, zs) in look for x in [xs[j - 1]])
        if all(s in vals for s in look.values()):
            Vs = [lams(branches(tb, ys), lambda zs, j=j: vals[look[j, zs]]) for j, (tb, _) in enumerate(recs, 1)]
            v = minor(c, ys, xs, Vs)
            recfail += vals.setdefault(T, v) != v
say('%d 个随机的归纳块，%d 棵树：不同的树有相同编码的次数' % (BLOCKS, n_trees), same == 0, same)
say('由编码读回标签 [c;ys] 与子树 T/(j,zs)，读错的树', unread == 0, unread)
say('x_j = lam T/(j,zs)，且递归子规则在每个 T 上只给一个值，违反的次数', recfail == 0, recfail)

# ---- 结构体的投影与 eta；第 4.3 节的谓词元素 ----
good = True
for _ in range(300):
    ys = [rnd.choice(small) for _ in range(rnd.randrange(4))]
    T = node(1, ys, {})
    rest = label(T) if FLAT and not ys else unpair(label(T))[1]
    back = []
    for i in range(len(ys)):
        y, rest = (rest, E) if i == len(ys) - 1 else unpair(rest)
        back.append(y)
    good = good and back == ys and T == node(1, back, {})
say('结构体：由标签读出的投影是各字段，且 T = mk (T.1) .. (T.r)', good, '300 个')
total = clash = 0
for arity in itertools.product(range(3), repeat=3):
    seen = {}
    for s, q in enumerate(arity, 1):
        for i in itertools.product(small, repeat=q):
            total += 1
            clash += seen.setdefault(br(s, i), (s, i)) != (s, i)
say('第 4.3 节的 [s;i..]：27 组指标个数，%d 个元素中的冲突数' % total, clash == 0, clash)

print('RESULT: as stated' if all(results) else 'RESULT: FAILED')
sys.exit(0 if all(results) else 1)
