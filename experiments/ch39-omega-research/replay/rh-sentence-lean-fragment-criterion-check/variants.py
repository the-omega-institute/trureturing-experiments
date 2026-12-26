"""独立复核者写的变体，对象是攻击 A24 的三类输入：负出现；自引用与向前引用；没有类型的项。

每个变体要满足两条：
  1. 检查器拒绝它；
  2. 只关掉对应的那一处检查（broken.py 的 no-block / no-order / untyped）以后，它被接受，
     或者至少拒绝的理由变了。这一条说明拒绝确实来自那处检查，不是例子自己写坏了。
另有正面对照：形状相近、但没有毛病的声明必须通过。
broken.apply 只换函数，这里在每次运行以后还原。归档时只删去了对第一稿检查器的兼容写法。
"""
import sys

import broken
import checker
from lib import *

sys.setrecursionlimit(6000)

FALSE, TRUE = C('False'), C('True')
one, two = Ty((0, 1)), Ty((0, 2))
SAVE = {n: getattr(checker.Checker, n) for n in ('block', 'known', 'typed')}


def restore():
    for n, f in SAVE.items():
        setattr(checker.Checker, n, f)


def run(build):
    e = base()
    try:
        build(e)
        a, why = solve(e)
    except Reject as r:
        return False, str(r).split('\n')[0]
    except RecursionError:
        return None, '没有停下'
    return a is not None, '' if a is not None else str(why).split('\n')[0]


def ind(name, sort, *ctors, params=(), indices=()):
    return lambda e: e.inductive(Ind(name, list(params), list(indices), sort, list(ctors)))


def seq(*fs):
    def build(e):
        for f in fs:
            f(e)
    return build


def d(name, typ, val):
    return lambda e: e.define(name, typ, val)


BAD = C('Bad')
F = lambda T_: lambda ps, ys: T_                       # 不依赖前面字段的字段
neg = lam('X', PROP, lambda X: arrow(X, FALSE))        # fun X : Prop => X -> False
VAR = []


def var(cls, name, build):
    VAR.append((cls, name, build))


# ---------------- 第一类：负出现或不严格正 ----------------
var('no-block', '负出现藏在先前的定义 Neg 里：mk : Neg Bad -> Bad', seq(
    d('Neg', arrow(PROP, PROP), neg), ind('Bad', PROP, Ctor('Bad.mk', [F(app(C('Neg'), BAD))]))))
var('no-block', '负出现藏在 beta 式里：mk : (fun X => X -> False) Bad -> Bad',
    ind('Bad', PROP, Ctor('Bad.mk', [F(app(neg, BAD))])))
var('no-block', '负出现藏在先前的归纳谓词的参数里：mk : Wrap Bad -> Bad，Wrap A | mk (f : A -> False)', seq(
    ind('Wrap', PROP, Ctor('Wrap.mk', [lambda ps, ys: arrow(ps[0], FALSE)]), params=[lambda ps: PROP]),
    ind('Bad', PROP, Ctor('Bad.mk', [F(app(C('Wrap'), BAD))]))))
var('no-block', '负出现藏在 Nat.rec 算出的类型里，由字段 n 决定', ind('Bad', PROP, Ctor('Bad.mk', [
    F(NAT), lambda ps, ys: natrec(two, lambda _: PROP, TRUE, lambda _n, _X: arrow(BAD, FALSE), ys[0])])))
var('no-block', '出现在 List 的参数里、箭头左边：mk : (List D -> Nat) -> D，Type',
    ind('D', Ty('g'), Ctor('D.mk', [F(arrow(app(C('List'), C('D')), NAT))])))
var('no-block', '出现在等式的指标里：mk : (D = Nat) -> D，Type',
    ind('D', one, Ctor('D.mk', [F(eq(two, C('D'), NAT))])))
var('no-block', '出现在 Quot 的关系里：mk : Quot Nat (fun a b => Bad -> False) -> Bad',
    ind('Bad', PROP, Ctor('Bad.mk', [F(app(C('Quot'), NAT, lam('a', NAT, lambda a: lam(
        'b', NAT, lambda b: arrow(BAD, FALSE)))))])))
var('no-block', '分支类型里提到自己的构造子：mk : ((z : Eq Bad2 c c) -> Bad2) -> Bad2', ind('Bad2', one, Ctor('c'), Ctor(
    'Bad2.mk', recs=[([lambda ps, ys, zs: eq(two, C('Bad2'), C('Bad2'))], lambda ps, ys, zs: [])])))

# ---------------- 第二类：引用自己或后面的声明 ----------------
var('no-order', '两条定义互相引用：A : False := B，B : False := A', seq(d('A', FALSE, C('B')), d('B', FALSE, C('A'))))
var('no-order', '自引用藏在 lambda 里：f : Nat -> False := fun n => f (succ n)',
    d('f', arrow(NAT, FALSE), lam('n', NAT, lambda n: app(C('f'), app(succ, n)))))
var('no-order', '三条绕一圈，中间经过一个正常的函数：A := id B，B := C，C := A', seq(
    d('id', arrow(FALSE, FALSE), lam('h', FALSE, lambda h: h)),
    d('A', FALSE, app(C('id'), C('B'))), d('B', FALSE, C('Cc')), d('Cc', FALSE, C('A'))))
var('no-order', '定义的类型提到后面的常量：t : (B = zero) := refl，B := zero 在后', seq(
    d('t', eq(NAT, C('B'), zero), refl(NAT, zero)), d('B', NAT, zero)))
var('no-order', '用后面才声明的归纳类型的递归子', seq(
    d('t', arrow(C('Late'), NAT), lam('x', C('Late'), lambda x: app(
        ('rec', 'Late', one), lam('_', C('Late'), lambda _: NAT), zero, x))),
    ind('Late', one, Ctor('Late.a'))))
var('no-order', '归纳类型的字段用到后面的定义，后面的定义再引用它（合起来是负出现）', seq(
    ind('Bad', PROP, Ctor('Bad.mk', [F(C('Later'))])), d('Later', PROP, arrow(BAD, FALSE))))
var('no-order', '公理的类型提到后面的常量', seq(lambda e: e.axiom('ax', eq(NAT, C('B'), zero)), d('B', NAT, zero)))

# ---------------- 第三类：类型的位置上放没有类型的项 ----------------
K = seq(d('K', arrow(one, FALSE, one), lam('X', one, lambda X: lam('h', FALSE, lambda h: X))))
var('untyped', '定义域是没有类型的项：(fun x : zero zero => Nat) zero', d('t', one, app(lam('x', app(zero, zero), lambda x: NAT), zero)))
var('untyped', '毛病藏在 Pi 的定义域里：((fun h : False => Nat) zero) -> Nat', d('t', two, arrow(app(lam('h', FALSE, lambda h: NAT), zero), NAT)))
var('untyped', '毛病藏在展开以后消失的参数里：K Nat zero，K := fun X (h : False) => X', seq(K, d('t', one, app(C('K'), NAT, zero))))
var('untyped', '动机的定义域不对：Nat.rec (fun _ : Bool => Type<1>) Nat .. zero', d('t', one, app(
    ('rec', 'Nat', two), lam('_', C('Bool'), lambda _: one), NAT, lam('n', NAT, lambda n: lam('X', one, lambda X: X)), zero)))
var('untyped', '没有用到的小前提不对：Nat.rec (fun _ => Type<1>) Nat (fun n X => n) zero', d('t', one, app(
    ('rec', 'Nat', two), lam('_', NAT, lambda _: one), NAT, lam('n', NAT, lambda n: lam('X', one, lambda X: n)), zero)))
var('untyped', '丢掉的参数的层太高：(fun X : Type<1> => Nat) Type<1>', d('t', one, app(lam('X', one, lambda X: NAT), one)))
var('untyped', '归纳类型的字段里：mk : ((fun h : False => Nat) zero) -> D', ind('D', one, Ctor('D.mk', [
    F(app(lam('h', FALSE, lambda h: NAT), zero))])))
var('untyped', '局部假设的类型里：fun (x : (fun h : False => Nat) zero) => x', d('t', arrow(NAT, NAT), lam(
    'x', app(lam('h', FALSE, lambda h: NAT), zero), lambda x: x)))

# ---------------- 不属于这三类、但也必须拒绝的 ----------------
ALWAYS = [
    ('Quot 的关系没有类型：Quot Nat (fun a b => a)', d('t', one, app(C('Quot'), NAT, lam('a', NAT, lambda a: lam('b', NAT, lambda b: a))))),
    ('等式的两边不在所写的类型里：Eq Nat Nat zero', d('t', PROP, eq(NAT, NAT, zero))),
    ('结构体的第二个字段类型不对：Prod.mk Nat Nat zero Nat', d('t', prod(NAT, NAT), app(C('Prod.mk'), NAT, NAT, zero, NAT))),
    ('构造子与先前的常量重名', ind('E2', one, Ctor('Nat.zero'))),
    ('公理与先前的定义重名', seq(d('q', NAT, zero), lambda e: e.axiom('q', FALSE))),
    ('参数的类型提到自己', ind('D', one, Ctor('D.mk'), params=[lambda ps: arrow(C('D'), PROP)])),
]

# ---------------- 正面对照 ----------------
GOOD = [
    ('Neg 用在别的命题上：mk : Neg False -> G', seq(d('Neg', arrow(PROP, PROP), neg), ind('G', PROP, Ctor('G.mk', [F(app(C('Neg'), FALSE))])))),
    ('beta 式的字段，不提到自己', ind('G', PROP, Ctor('G.mk', [F(app(neg, FALSE))]))),
    ('Wrap False 作字段', seq(ind('Wrap', PROP, Ctor('Wrap.mk', [lambda ps, ys: arrow(ps[0], FALSE)]), params=[lambda ps: PROP]),
                              ind('G', PROP, Ctor('G.mk', [F(app(C('Wrap'), FALSE))])))),
    ('可数分支的树', ind('G', two, Ctor('G.z'), Ctor('G.mk', recs=[([lambda ps, ys, zs: NAT], lambda ps, ys, zs: [])]))),
    ('B 在前，A := B', seq(d('B', NAT, zero), d('A', NAT, C('B')))),
    ('先声明归纳类型，再用递归子', seq(ind('Late', one, Ctor('Late.a')), d('t', arrow(C('Late'), NAT), lam(
        'x', C('Late'), lambda x: app(('rec', 'Late', one), lam('_', C('Late'), lambda _: NAT), zero, x))))),
    ('K Nat h，h : False', seq(K, d('t', arrow(FALSE, one), lam('h', FALSE, lambda h: app(C('K'), NAT, h))))),
    ('Nat.rec (fun _ => Type<1>) Nat (fun n X => X) zero', d('t', one, app(
        ('rec', 'Nat', two), lam('_', NAT, lambda _: one), NAT, lam('n', NAT, lambda n: lam('X', one, lambda X: X)), zero))),
    ('(fun X : Type<2> => Nat) Type<1>', d('t', one, app(lam('X', two, lambda X: NAT), one))),
]

bad, alone, wrong = 0, {}, {}
for cls, name, build in VAR:
    ok, why = run(build)
    wrong[cls] = wrong.get(cls, 0) + (ok is not False)
    broken.apply(cls)
    ok2, why2 = run(build)
    restore()
    due = ok2 is not False or why2 != why          # 关掉以后接受，或换了另一处来拒绝
    alone[cls] = alone.get(cls, 0) + (ok2 is True)
    bad += not (ok is False and due)
    print('%s [%s] %s' % ('ok  ' if ok is False and due else 'BAD ', cls, name))
    print('       原样：%s  %s' % ('接受' if ok else '拒绝' if ok is False else '不停', why[:110]))
    print('       关掉这处检查：%s  %s' % ('接受' if ok2 else '拒绝' if ok2 is False else '不停', why2[:110]))
for name, build in ALWAYS:
    ok, why = run(build)
    bad += ok is not False
    print('%s [另查] %s：%s  %s' % ('ok  ' if ok is False else 'BAD ', name, '接受' if ok else '拒绝', why[:110]))
for name, build in GOOD:
    ok, why = run(build)
    bad += ok is not True
    print('%s [对照] %s：%s  %s' % ('ok  ' if ok is True else 'BAD ', name, '接受' if ok else '拒绝', why[:110]))
if min(alone.values()) < 2:
    bad += 1
n = {c: sum(v[0] == c for v in VAR) for c in ('no-block', 'no-order', 'untyped')}
print('变体 %s，被接受的 %s，只靠对应检查才拒绝的 %s，另查 %d，对照 %d，不符 %d' % (n, wrong, alone, len(ALWAYS), len(GOOD), bad))
print('RESULT: as stated' if not bad else 'RESULT: FAILED')
sys.exit(1 if bad else 0)
