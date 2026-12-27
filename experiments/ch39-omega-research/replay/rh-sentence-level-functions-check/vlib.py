"""新样例共用的小库：在 lib.base() 之上添 Nat.add、Le、Lt、Below，另有写层函数与跑样例的便利函数。"""
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
for _d in ('rh-sentence-lean-fragment-criterion-check', 'rh-sentence-frozen-proof-level-survey-check'):
    _p = os.path.normpath(os.path.join(_HERE, '..', _d))
    if _p not in sys.path:
        sys.path.append(_p)          # lib.py 与归档的骨架在这两个目录里；terms、checker 取本目录的

from lib import *          # noqa: E402,F401,F403

sys.setrecursionlimit(8000)
ONE_, TWO_ = Ty((0, 1)), Ty((0, 2))
TYW = Ty(OMEGA)                       # Type<w>：每个有限层的类型
TRUE, TT = C('True'), C('True.intro')
CYC = '正圈'
RESULTS = []


def add(a, b):
    return app(C('Nat.add'), a, b)


def Le(a, b):
    return app(C('Le'), a, b)


def Lt(a, b):
    return app(C('Lt'), a, b)


def num(m):
    return zero if m == 0 else app(succ, num(m - 1))


def TyL(g):
    """Type<l>，l 是层函数。"""
    return Ty(g)


def vbase():
    e = base()
    e.define('Nat.add', arrow(NAT, NAT, NAT), lam('m', NAT, lambda m: lam('n', NAT, lambda n: natrec(
        ONE_, lambda _: NAT, m, lambda _n, ih: app(succ, ih), n))))
    e.define('Le', arrow(NAT, NAT, PROP), lam('a', NAT, lambda a: lam('b', NAT, lambda b: ex(
        NAT, lam('d', NAT, lambda d: eq(NAT, add(a, d), b))))))
    e.define('Lt', arrow(NAT, NAT, PROP), lam('a', NAT, lambda a: lam('b', NAT, lambda b: Le(app(succ, a), b))))
    return e


def below(e, name, A, rel):
    """Below x F：某个 y 与 h : rel y x，再加 F y h 的一个元素。即 Sigma y:{y // rel y x}, F y，写成三个字段。"""
    e.inductive(Ind(name, [lambda ps: A, lambda ps: pi('y', A, lambda y: arrow(rel(y, ps[0]), T))], [], BIG, [
        Ctor(name + '.mk', [lambda ps, ys: A, lambda ps, ys: rel(ys[0], ps[0]), lambda ps, ys: app(ps[1], ys[0], ys[1])])]))
    return lambda x, F: app(C(name), x, lam('y', A, lambda y: lam('h', rel(y, x), lambda h: F(y, h))))


def exists_elim(A, p, goal, body, h):
    """h : exists x:A, p x；goal 是命题；body(x, hx) : goal。"""
    pl = lam('x', A, p)
    return app(('rec', 'Exists', PROP), A, pl, lam('_', ex(A, pl), lambda _: goal),
               lam('x', A, lambda x: lam('hx', app(pl, x), lambda hx: body(x, hx))), h)


def exists_intro(A, p, x, h):
    return app(C('Exists.intro'), A, lam('x', A, p), x, h)


def exq(A, p):
    return ex(A, lam('x', A, p))


def pick(G, p, h):
    """由 h : exists X : G, p X 用选择取出 X : G。"""
    pl = lam('X', G, p)
    S = app(C('Subtype'), G, pl)
    ne = app(('rec', 'Exists', PROP), G, pl, lam('_', ex(G, pl), lambda _: app(C('Nonempty'), S)),
             lam('X', G, lambda X: lam('hX', app(pl, X), lambda hX: app(
                 C('Nonempty.intro'), S, app(C('Subtype.mk'), G, pl, X, hX)))), h)
    return app(('rec', 'Subtype', T), G, pl, lam('_', S, lambda _: G),
               lam('X', G, lambda X: lam('hX', app(pl, X), lambda hX: X)), app(C('choice'), S, ne))


def rec_prop(motive, z, s):
    """forall n, motive n；s(n, ih)。"""
    return lam('n', NAT, lambda n: natrec(PROP, motive, z, s, n))


def run(build):
    """返回 (赋值或 None, 理由)。"""
    e = vbase()
    try:
        build(e)
        return solve(e)
    except Reject as r:
        return None, str(r)


def case(name, build, expect, grades=None, reason=None, quiet=False):
    assign, why = run(build)
    ok = (assign is not None) is expect
    if assign is not None:
        shown = ', '.join('%s=%s' % (k, show_grade(v)) for k, v in sorted(assign.items()))
        ok = ok and all(assign.get(k, (0, 1)) == v for k, v in (grades or {}).items())
    else:
        shown = why.split('\n')[0]
        ok = ok and (reason is None or reason in why)
    RESULTS.append(ok)
    if not quiet or not ok:
        print('%s  %-66s %s' % ('ok  ' if ok else 'FAIL', name, '通过' if assign is not None else '拒绝'))
        if shown:
            print('        ' + shown[:200])
    return ok


def finish(what='条样例'):
    bad = RESULTS.count(False)
    print('%d %s，%d 条与期望不符' % (len(RESULTS), what, bad))
    print('RESULT: ' + ('FAILED' if bad else 'as stated'))
    sys.exit(1 if bad else 0)
