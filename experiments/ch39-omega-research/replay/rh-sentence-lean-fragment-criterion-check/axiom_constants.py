"""对照：不比对标准声明（第 2.4 节）时，演算的其余规则挡不住哪些环境。前两个环境出自独立复核者，第三个是作者补的。

公理的陈述要按通常的意思读，所以陈述里提到的名字也要钉死。这里造三个环境，公理都照字面写，目标用到的 Nat、Bool、Eq
也是标准定义，只重新声明下面的名字，规则就接受了 Empty 或 False 的闭项 bad：
  1. Nonempty 的构造子不带见证，用 Classical.choice；
  2. Iff 的构造子不带证明，用 propext；
  3. Quot 声明成普通的归纳类型，构造子 Quot.mk (a : A)，用 Quot.sound。
换回标准的声明，同样的写法必须被拒绝。
checker.py 不比对标准声明，所以“接受”在这里是预期的结果，不是程序的错；实际的证书检查器必须自己比对。
"""
import sys

from lib import *

sys.setrecursionlimit(6000)
LIB = base()
CHOICE = LIB.types['choice']                         # 库里 choice 的陈述，原样取用
STD = [LIB.inds[n] for n in ('False', 'True', 'Empty', 'Nat', 'Bool', 'Eq')]
TWO = [lambda ps: PROP, lambda ps: PROP]
REL = [lambda ps: T, lambda ps: arrow(ps[0], ps[0], PROP)]

NONEMPTY = {'标准的声明': LIB.inds['Nonempty'], '重新声明': Ind('Nonempty', [lambda ps: T], [], PROP, [Ctor('Nonempty.intro')])}
IFF = {'标准的声明': Ind('Iff', TWO, [], PROP, [Ctor('Iff.intro', [
           lambda ps, ys: arrow(ps[0], ps[1]), lambda ps, ys: arrow(ps[1], ps[0])])]),
       '重新声明': Ind('Iff', TWO, [], PROP, [Ctor('Iff.intro')])}
PROPEXT = pi('a', PROP, lambda a: pi('b', PROP, lambda b: arrow(app(C('Iff'), a, b), eq(PROP, a, b))))


def quot(A, r):
    return app(C('Quot'), A, r)


def mk(A, r, a):
    return app(C('Quot.mk'), A, r, a)


SOUND = pi('A', T, lambda A: pi('r', arrow(A, A, PROP), lambda r: pi('a', A, lambda a: pi('b', A, lambda b: arrow(
    app(r, a, b), eq(quot(A, r), mk(A, r, a), mk(A, r, b)))))))


def fresh_env():
    e = Env()
    for i in STD:
        e.inductive(i)
    return e


def transport(A, a, b, motive, proof, h):
    """由 h : a = b 与 proof : motive a 得到 motive b。"""
    return app(('rec', 'Eq', PROP), A, a, lam('b', A, lambda x: lam('_', eq(A, a, x), lambda _: motive(x))), proof, b, h)


def by_choice(kind):
    e, empty = fresh_env(), C('Empty')
    e.inductive(NONEMPTY[kind])
    e.axiom('choice', CHOICE)
    e.define('bad', empty, app(C('choice'), empty, app(C('Nonempty.intro'), empty)))
    return e


def by_propext(kind):
    e, t, f = fresh_env(), C('True'), C('False')
    e.inductive(IFF[kind])
    e.axiom('propext', PROPEXT)
    h = app(C('propext'), t, f, app(C('Iff.intro'), t, f))                  # True = False
    e.define('bad', f, transport(PROP, t, f, lambda x: x, C('True.intro'), h))
    return e


def by_sound(kind):
    """r 恒真，所以 mk true = mk false；out 把 mk a 读成 a，isT 把 true 读成 True、false 读成 False。"""
    e, B, tt, ff = fresh_env(), C('Bool'), C('Bool.true'), C('Bool.false')
    r = lam('a', B, lambda a: lam('b', B, lambda b: C('True')))
    ident = lam('a', B, lambda a: a)
    if kind == '重新声明':
        e.inductive(Ind('Quot', REL, [], BIG, [Ctor('Quot.mk', [lambda ps, ys: ps[0]])]))
        out = lambda q: app(('rec', 'Quot', T), B, r, lam('_', quot(B, r), lambda _: B), ident, q)
    else:                                            # 四个原始常量里用到的三个；读出 a 只能用 lift，它要 a = b 的证明
        for n in ('Quot', 'Quot.mk', 'Quot.lift'):
            e.axiom(n, LIB.types[n])
        fake = lam('a', B, lambda a: lam('b', B, lambda b: lam('_', app(r, a, b), lambda _: refl(B, a))))
        out = lambda q: app(C('Quot.lift'), B, r, B, ident, fake, q)
    e.axiom('Quot.sound', SOUND)
    is_t = lambda b: app(('rec', 'Bool', T), lam('_', B, lambda _: PROP), C('False'), C('True'), b)
    h = app(C('Quot.sound'), B, r, tt, ff, C('True.intro'))                 # mk true = mk false
    e.define('bad', C('False'), transport(quot(B, r), mk(B, r, tt), mk(B, r, ff), lambda q: is_t(out(q)), C('True.intro'), h))
    return e


bad = 0
for name, make in (('Classical.choice 与 Nonempty', by_choice), ('propext 与 Iff', by_propext), ('Quot.sound 与 Quot', by_sound)):
    for kind, want in (('重新声明', True), ('标准的声明', False)):
        try:
            a, why = solve(make(kind))
        except Reject as r:
            a, why = None, str(r)
        got = a is not None
        bad += got is not want
        print('%s %s，%s：%s' % ('ok  ' if got is want else 'BAD ', name, kind,
                               '接受 bad，它的类型是假命题' if got else '拒绝 ' + str(why).split('\n')[0][:110]))
print('这些环境只有靠比对标准声明才挡得住；玩具检查器不比对，实际的检查器必须比对。')
print('RESULT: as stated' if not bad else 'RESULT: FAILED')
sys.exit(1 if bad else 0)
