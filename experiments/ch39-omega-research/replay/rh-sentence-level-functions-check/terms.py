"""玩具核语言的项、级与层数式。只用标准库。
由归档的 rh-sentence-lean-fragment-criterion-check/terms.py 改成；原有的写法不变，加了三样东西（标 [新]）。
章节号指 rh-sentence-lean-fragment-criterion.md；规则名 (V-*) (K-*) (B-*) 指 rh-sentence-level-functions.md 第 2 节。

项（元组）：
  ('b', i)            约束变元（de Bruijn）
  ('v', name)         自由变元（名字唯一）
  ('Prop',)           命题的类型
  ('Type', g)         Type<g>，g 是级常数、级变元名（字符串），或 [新] 层函数
  ('Pi', hint, A, B)  ('Lam', hint, A, t)
  ('App', f, a)
  ('c', name)         常量：定义、公理、归纳类型、构造子
  ('rec', ind, sort)  归纳类型 ind 的递归子，动机取值在 sort 中
  ('rk', t)           [新] Nat 项：t 的层数；只许用于层数有限的 t
  ('Res', A, g)       [新] 限制类型 A↾g：A 中层数不超过 g 的元素；g 是 OMEGA（层数有限）或层函数
级常数：(0, n) 是有限级 n；(1, j) 是 omega+j。按元组次序比较。
层函数 [新]：('lv', 式的元组)，读作各线性式的最大值；线性式是 (c, ((Nat 项, 系数), ...))，系数是自然数，常数 c 可以是负的。只取有限值。
层数式：('k', n)；('lv', ...) [新]；('phi', frozenset(变元名))；('w', j) 即 omega+j，j=0 只作上确界的中间结果。
"""
from itertools import count

_fresh = count(1)


def fresh(hint='x'):
    return ('v', '%s#%d' % (hint.split('#')[0], next(_fresh)))


OMEGA = (1, 0)


def w(j):
    return (1, j)


def is_lv(g):
    return isinstance(g, tuple) and g[0] == 'lv'


def show_grade(g):
    if isinstance(g, str):
        return '?' + g
    if is_lv(g):
        return show_lv(g)
    a, n = g
    return str(n) if a == 0 else ('w' if n == 0 else 'w+%d' % n)


# ---------- [新] 线性式与层函数 ----------
def lin_make(c, atoms):
    """合并同类项。atoms: [(项, 系数)]。"""
    acc = {}
    for t, k in atoms:
        acc[t] = acc.get(t, 0) + k
    return (c, tuple(sorted(((t, k) for t, k in acc.items() if k), key=repr)))


def lin_add(x, y, k=1):
    """x + k*y"""
    return lin_make(x[0] + k * y[0], list(x[1]) + [(t, k * m) for t, m in y[1]])


def lin_low(x):
    """x 的一个下界：层数项至少是 1，其余的项至少是 0。"""
    return x[0] + sum(k for t, k in x[1] if t[0] == 'rk')


def lin_dom(x, y):
    """逐项比较就看得出 x <= y。"""
    d = dict(y[1])
    for t, k in x[1]:
        if d.get(t, 0) < k:
            return False
        d[t] -= k
    return x[0] <= y[0] + sum(k for t, k in d.items() if t[0] == 'rk')


def lv(*forms):
    """各线性式的最大值；去掉被别的式子压住的。"""
    fs = sorted(set(forms), key=repr)
    keep = [x for i, x in enumerate(fs) if not any(
        j != i and lin_dom(x, y) and not (lin_dom(y, x) and j > i) for j, y in enumerate(fs))]
    return ('lv', tuple(keep))


def lv_const(g):
    """不含变元的层函数的值，否则 None。"""
    return max(c for c, _ in g[1]) if all(not a for _, a in g[1]) else None


def lv_map(g, f):
    """对层函数里的每个 Nat 项作用 f。"""
    if not is_lv(g):
        return g
    return lv(*[lin_make(c, [(f(t), k) for t, k in atoms]) for c, atoms in g[1]])


def lv_fv(g):
    acc = set()
    if is_lv(g):
        for _, atoms in g[1]:
            for t, _k in atoms:
                fv(t, acc)
    return acc


def L(c, *atoms):
    """层函数 c + 各项之和；项写成 t 或 (t, 系数) 的二元组。规则要求系数是自然数，检查器的 level 拒绝负系数；常数 c 可以是负的。"""
    return lv(lin_make(c, [a if len(a) == 2 and isinstance(a[1], int) and isinstance(a[0], tuple) else (a, 1) for a in atoms]))


def lmax(*gs):
    return lv(*[x for g in gs for x in (g if is_lv(g) else L(g))[1]])


def lplus(g, n):
    return lv(*[(c + n, a) for c, a in g[1]])


def rk(t):
    return ('rk', t)


def Res(A, g=OMEGA):
    return ('Res', A, g)


def show_lin(x):
    parts = [('%d*' % k if k != 1 else '') + show(t) for t, k in x[1]]
    return ' + '.join(parts + ([str(x[0])] if x[0] or not parts else []))


def show_lv(g):
    s = [show_lin(x) for x in g[1]]
    return s[0] if len(s) == 1 else 'max(%s)' % ', '.join(s)


# ---------- 约束变元的打开与关闭 ----------
def instantiate(t, a, d=0):
    """把第 d 个约束变元换成（局部闭的）项 a。"""
    k = t[0]
    if k == 'b':
        return a if t[1] == d else t
    if k in ('Pi', 'Lam'):
        return (k, t[1], instantiate(t[2], a, d), instantiate(t[3], a, d + 1))
    if k == 'App':
        return ('App', instantiate(t[1], a, d), instantiate(t[2], a, d))
    if k == 'Type' and is_lv(t[1]):
        return ('Type', lv_map(t[1], lambda u: instantiate(u, a, d)))
    if k == 'rk':
        return ('rk', instantiate(t[1], a, d))
    if k == 'Res':
        return ('Res', instantiate(t[1], a, d), lv_map(t[2], lambda u: instantiate(u, a, d)))
    return t


def abstract(t, name, d=0):
    """把自由变元 name 变成第 d 个约束变元。"""
    k = t[0]
    if k == 'v':
        return ('b', d) if t[1] == name else t
    if k in ('Pi', 'Lam'):
        return (k, t[1], abstract(t[2], name, d), abstract(t[3], name, d + 1))
    if k == 'App':
        return ('App', abstract(t[1], name, d), abstract(t[2], name, d))
    if k == 'Type' and is_lv(t[1]):
        return ('Type', lv_map(t[1], lambda u: abstract(u, name, d)))
    if k == 'rk':
        return ('rk', abstract(t[1], name, d))
    if k == 'Res':
        return ('Res', abstract(t[1], name, d), lv_map(t[2], lambda u: abstract(u, name, d)))
    return t


def subst(t, name, a):
    return instantiate(abstract(t, name), a)


def fv(t, acc=None):
    if acc is None:
        acc = set()
    k = t[0]
    if k == 'v':
        acc.add(t[1])
    elif k in ('Pi', 'Lam'):
        fv(t[2], acc)
        fv(t[3], acc)
    elif k == 'App':
        fv(t[1], acc)
        fv(t[2], acc)
    elif k == 'Type':
        acc |= lv_fv(t[1])
    elif k == 'rk':
        fv(t[1], acc)
    elif k == 'Res':
        fv(t[1], acc)
        acc |= lv_fv(t[2])
    return acc


# ---------- 造项的便利函数（用 Python 函数写约束） ----------
PROP = ('Prop',)


def Ty(g):
    assert isinstance(g, str) or is_lv(g) or g >= (0, 1), '级至少是 1'
    return ('Type', g)


def C(name):
    return ('c', name)


def app(f, *args):
    for a in args:
        f = ('App', f, a)
    return f


def _bind(kind, hint, A, f):
    x = fresh(hint)
    return (kind, hint, A, abstract(f(x), x[1]))


def pi(hint, A, f):
    return _bind('Pi', hint, A, f)


def lam(hint, A, f):
    return _bind('Lam', hint, A, f)


def arrow(A, *rest):
    if len(rest) == 1:
        return ('Pi', '_', A, rest[0])
    return ('Pi', '_', A, arrow(*rest))


def spine(t):
    args = []
    while t[0] == 'App':
        args.append(t[2])
        t = t[1]
    return t, args[::-1]


def show(t, names=()):
    k = t[0]
    if k == 'b':
        return names[t[1]] if t[1] < len(names) else '^%d' % t[1]
    if k == 'v':
        return t[1].split('#')[0]
    if k == 'Prop':
        return 'Prop'
    if k == 'Type':
        return 'Type<%s>' % show_grade(t[1])
    if k == 'Pi':
        return '(%s:%s) -> %s' % (t[1], show(t[2], names), show(t[3], (t[1],) + tuple(names)))
    if k == 'Lam':
        return 'fun %s:%s => %s' % (t[1], show(t[2], names), show(t[3], (t[1],) + tuple(names)))
    if k == 'App':
        f, args = spine(t)
        return '(%s %s)' % (show(f, names), ' '.join(show(a, names) for a in args))
    if k == 'c':
        return t[1]
    if k == 'rk':
        return 'rk %s' % show(t[1], names)
    if k == 'Res':
        return '(%s)|<%s>' % (show(t[1], names), show_grade(t[2]))
    return '%s.rec[%s]' % (t[1], show(t[2]))


# ---------- 层数式 ----------
def r_k(n):
    return ('k', n)


def r_phi(xs):
    return ('phi', frozenset(xs))


def r_w(j):
    return ('w', j)


def r_lv(g):
    """层函数当作层数式；没有变元时就是常数。"""
    c = lv_const(g)
    return g if c is None else ('k', c)


def r_key(e):
    return {'k': 0, 'lv': 1, 'phi': 2, 'w': 3}[e[0]]


def r_fv(e):
    return e[1] if e[0] == 'phi' else frozenset(lv_fv(e)) if e[0] == 'lv' else frozenset()


def r_forms(e):
    """有限层数式的线性式。"""
    return ((e[1], ()),) if e[0] == 'k' else e[1]


def r_max(*es):
    best = r_k(1)
    for e in es:
        if e[0] == 'w' or best[0] == 'w':
            if r_key(e) > r_key(best):
                best = e
            elif r_key(e) == r_key(best):
                best = ('w', max(e[1], best[1]))
        elif e[0] == 'phi' or best[0] == 'phi':
            best = r_phi(r_fv(best) | r_fv(e))
        elif e[0] == best[0] == 'k':
            best = ('k', max(e[1], best[1]))
        else:
            best = r_lv(lv(*(r_forms(best) + r_forms(e))))
    return best


def r_succ(e):
    if e[0] == 'lv':
        return lplus(e, 1)
    return e if e[0] == 'phi' else (e[0], e[1] + 1)


def r_sup(e, names):
    """对变元 names 取上界。"""
    return r_w(0) if e[0] in ('phi', 'lv') and r_fv(e) & set(names) else e


def r_sigma(e):
    return r_w(1) if e == r_w(0) else e


def r_sharp(e):
    return r_w(2) if e in (r_w(0), r_w(1)) else e


def r_floor(e):
    """使 e <=* g 的最小的级常数 g。"""
    return (0, e[1]) if e[0] == 'k' else OMEGA if e[0] in ('phi', 'lv') else (1, e[1])


def r_of_grade(g):
    """级 g 不是 omega 时，(R-E) 给出的层数式。"""
    return r_k(g[1]) if g[0] == 0 else r_w(g[1])


def r_finite(e):
    return e[0] != 'w'


def show_rank(e):
    if e[0] == 'k':
        return str(e[1])
    if e[0] == 'lv':
        return '[%s]' % show_lv(e)
    if e[0] == 'phi':
        return 'phi{%s}' % ','.join(sorted(x.split('#')[0] for x in e[1]))
    return 'w' if e[1] == 0 else 'w+%d' % e[1]
