"""玩具核语言的项、级与层数式。只用标准库。章节号指 rh-sentence-lean-fragment-criterion.md。

项（元组）：
  ('b', i)            约束变元（de Bruijn）
  ('v', name)         自由变元（名字唯一）
  ('Prop',)           命题的类型
  ('Type', g)         Type<g>，g 是级常数或级变元名（字符串）
  ('Pi', hint, A, B)  ('Lam', hint, A, t)
  ('App', f, a)
  ('c', name)         常量：定义、公理、归纳类型、构造子
  ('rec', ind, sort)  归纳类型 ind 的递归子，动机取值在 sort 中
级常数：(0, n) 是有限级 n；(1, j) 是 omega+j。按元组次序比较。
层数式：('k', n)；('phi', frozenset(变元名))；('w', j) 即 omega+j，j=0 只作上确界的中间结果。
"""
from itertools import count

_fresh = count(1)


def fresh(hint='x'):
    return ('v', '%s#%d' % (hint.split('#')[0], next(_fresh)))


OMEGA = (1, 0)


def w(j):
    return (1, j)


def show_grade(g):
    if isinstance(g, str):
        return '?' + g
    a, n = g
    return str(n) if a == 0 else ('w' if n == 0 else 'w+%d' % n)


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
    return acc


# ---------- 造项的便利函数（用 Python 函数写约束） ----------
PROP = ('Prop',)


def Ty(g):
    assert isinstance(g, str) or g >= (0, 1), '级至少是 1'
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
    return '%s.rec[%s]' % (t[1], show(t[2]))


# ---------- 层数式 ----------
def r_k(n):
    return ('k', n)


def r_phi(xs):
    return ('phi', frozenset(xs))


def r_w(j):
    return ('w', j)


def r_key(e):
    return {'k': 0, 'phi': 1, 'w': 2}[e[0]]


def r_max(*es):
    best = r_k(1)
    for e in es:
        if r_key(e) > r_key(best):
            best = e
        elif r_key(e) == r_key(best):
            best = r_phi(best[1] | e[1]) if e[0] == 'phi' else (e[0], max(e[1], best[1]))
    return best


def r_succ(e):
    return e if e[0] == 'phi' else (e[0], e[1] + 1)


def r_sup(e, names):
    """对变元 names 取上界。"""
    return r_w(0) if e[0] == 'phi' and e[1] & set(names) else e


def r_sigma(e):
    return r_w(1) if e == r_w(0) else e


def r_sharp(e):
    return r_w(2) if e in (r_w(0), r_w(1)) else e


def r_floor(e):
    """使 e <=* g 的最小的级 g。"""
    return (0, e[1]) if e[0] == 'k' else OMEGA if e[0] == 'phi' else (1, e[1])


def r_of_grade(g):
    """级 g 不是 omega 时，(R-E) 给出的层数式。"""
    return r_k(g[1]) if g[0] == 0 else r_w(g[1])


def show_rank(e):
    if e[0] == 'k':
        return str(e[1])
    if e[0] == 'phi':
        return 'phi{%s}' % ','.join(sorted(x.split('#')[0] for x in e[1]))
    return 'w' if e[1] == 0 else 'w+%d' % e[1]
