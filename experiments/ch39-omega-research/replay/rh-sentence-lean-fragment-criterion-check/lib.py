"""测试用的小库：每次调用 base() 得到一个新环境。参数的类型写成 Type<TOP>，层数按实例计算。"""
from terms import *
from checker import *

TOP = w(99)
T = Ty(TOP)
BIG = Ty(w(199))        # 归纳类型族的结果写成很大的级；实例的层数另按 (R-I) 计算
NAT = C('Nat')
zero, succ = C('Nat.zero'), C('Nat.succ')


def base():
    e = Env()
    I = e.inductive
    I(Ind('False', [], [], PROP, []))
    I(Ind('True', [], [], PROP, [Ctor('True.intro')]))
    I(Ind('Empty', [], [], Ty((0, 1)), []))
    I(Ind('Unit', [], [], Ty((0, 1)), [Ctor('Unit.star')]))
    I(Ind('Bool', [], [], Ty((0, 1)), [Ctor('Bool.false'), Ctor('Bool.true')]))
    I(Ind('Nat', [], [], Ty((0, 1)), [
        Ctor('Nat.zero'), Ctor('Nat.succ', recs=[([], lambda ps, ys, zs: [])])]))
    I(Ind('Prod', [lambda ps: T, lambda ps: T], [], BIG, [
        Ctor('Prod.mk', [lambda ps, ys: ps[0], lambda ps, ys: ps[1]])]))
    I(Ind('Sum', [lambda ps: T, lambda ps: T], [], BIG, [
        Ctor('Sum.inl', [lambda ps, ys: ps[0]]), Ctor('Sum.inr', [lambda ps, ys: ps[1]])]))
    I(Ind('Sigma', [lambda ps: T, lambda ps: arrow(ps[0], T)], [], BIG, [
        Ctor('Sigma.mk', [lambda ps, ys: ps[0], lambda ps, ys: app(ps[1], ys[0])])]))
    I(Ind('Subtype', [lambda ps: T, lambda ps: arrow(ps[0], PROP)], [], BIG, [
        Ctor('Subtype.mk', [lambda ps, ys: ps[0], lambda ps, ys: app(ps[1], ys[0])])]))
    I(Ind('List', [lambda ps: T], [], BIG, [
        Ctor('List.nil'), Ctor('List.cons', [lambda ps, ys: ps[0]], [([], lambda ps, ys, zs: [])])]))
    I(Ind('ULift', [lambda ps: T], [], BIG, [Ctor('ULift.up', [lambda ps, ys: ps[0]])]))
    # W：标签 A，分支 B a
    I(Ind('W', [lambda ps: T, lambda ps: arrow(ps[0], T)], [], BIG, [
        Ctor('W.sup', [lambda ps, ys: ps[0]],
             [([lambda ps, ys, zs: app(ps[1], ys[0])], lambda ps, ys, zs: [])])]))
    I(Ind('Eq', [lambda ps: T, lambda ps: ps[0]], [lambda ps, is_: ps[0]], PROP, [
        Ctor('Eq.refl', result=lambda ps, ys: [ps[1]])]))
    I(Ind('And', [lambda ps: PROP, lambda ps: PROP], [], PROP, [
        Ctor('And.intro', [lambda ps, ys: ps[0], lambda ps, ys: ps[1]])]))
    I(Ind('Exists', [lambda ps: T, lambda ps: arrow(ps[0], PROP)], [], PROP, [
        Ctor('Exists.intro', [lambda ps, ys: ps[0], lambda ps, ys: app(ps[1], ys[0])])]))
    I(Ind('Nonempty', [lambda ps: T], [], PROP, [Ctor('Nonempty.intro', [lambda ps, ys: ps[0]])]))
    # Acc r x
    I(Ind('Acc', [lambda ps: T, lambda ps: arrow(ps[0], ps[0], PROP)], [lambda ps, is_: ps[0]], PROP, [
        Ctor('Acc.intro', [lambda ps, ys: ps[0]],
             [([lambda ps, ys, zs: ps[0], lambda ps, ys, zs: app(ps[1], zs[0], ys[0])],
               lambda ps, ys, zs: [zs[0]])],
             result=lambda ps, ys: [ys[0]])]))
    # 商与三条公理
    e.axiom('Quot', pi('A', T, lambda A: arrow(arrow(A, A, PROP), BIG)))
    e.axiom('Quot.mk', pi('A', T, lambda A: pi('r', arrow(A, A, PROP), lambda r: arrow(A, app(C('Quot'), A, r)))))
    e.axiom('Quot.lift', pi('A', T, lambda A: pi('r', arrow(A, A, PROP), lambda r: pi('B', T, lambda B: pi(
        'f', arrow(A, B), lambda f: arrow(
            pi('a', A, lambda a: pi('b', A, lambda b: arrow(app(r, a, b), eq(B, app(f, a), app(f, b))))),
            app(C('Quot'), A, r), B))))))
    e.axiom('choice', pi('A', T, lambda A: arrow(app(C('Nonempty'), A), A)))
    e.axiom('propext', pi('a', PROP, lambda a: pi('b', PROP, lambda b: arrow(
        arrow(a, b), arrow(b, a), eq(PROP, a, b)))))
    return e


def eq(A, a, b):
    return app(C('Eq'), A, a, b)


def refl(A, a):
    return app(C('Eq.refl'), A, a)


def ex(A, p):
    return app(C('Exists'), A, p)


def sigma(A, f, hint='x'):
    return app(C('Sigma'), A, lam(hint, A, f))


def prod(A, B):
    return app(C('Prod'), A, B)


def pow_(X):
    """X -> Prop"""
    return arrow(X, PROP)


def natrec(sort, motive, z, s, n):
    """motive: n -> 类型；s: (n, ih) -> 项"""
    return app(('rec', 'Nat', sort), lam('n', NAT, motive), z,
               lam('n', NAT, lambda n: lam('ih', motive(n), lambda ih: s(n, ih))), n)


def iterate(g, start, step, name, e, out):
    """def name : Nat -> Type<out> := fun k => Nat.rec (fun _ => Type<g>) start (fun _ X => step X) k"""
    return e.define(name, arrow(NAT, Ty(out)), lam('k', NAT, lambda k: natrec(
        Ty(TOP), lambda _n: Ty(g), start, lambda _n, X: step(X), k)))


def with_N(e, g='N.motive', out='N.out'):
    return iterate(g, NAT, pow_, 'N', e, out)


def with_M0(e):
    with_N(e)
    return e.define('M0', Ty('M0'), sigma(NAT, lambda j: app(C('N'), j)))
