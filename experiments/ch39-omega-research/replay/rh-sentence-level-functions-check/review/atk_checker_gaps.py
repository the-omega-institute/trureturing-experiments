"""攻击二：检查器里别的缺口。每条写明“规则怎样判”（手工推出）与“检查器怎样判”。只有第一组是“检查器多收”，其余是误拒或崩溃。
一  限制类型 A|<l> 里的 A 没有先查类型就归约（checker.py 的 typed 只看 App、c、rec，whnf 进到 Res 里面）。
    所以 A 可以是没有类型、但归约以后没有毛病的项。归档的检查器为裸的 A 专门补过这一条（typed 的说明），Res 又把它打开。
    补法：typed 遇到 Res 时先查里面的项。归档的检查器已经补上（开关 TYPED_INSIDE_RES）；这里先把开关关掉，重现补之前的行为，再打开。
二  递归子写着的级 ('rec', ind, Type<l>) 不查形成条件，也不参加代入。
三  归纳类型的级写成层函数。
用法：python3 -B atk_checker_gaps.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import checker                                                    # noqa: E402
from vlib import *                                                # noqa: E402,F401,F403

CK = checker.Checker
DEF = lambda typ, val, name='d': (lambda e: e.define(name, typ, val))


def attempt(build):
    try:
        a, why = run(build)
        return ('接受' if a is not None else '拒绝'), (why or '').split('\n')[0][:110]
    except (KeyError, TypeError, IndexError) as x:
        return '崩溃', type(x).__name__ + ' ' + str(x)[:80]


EMPTY = C('False')
bad = app(lam('x', EMPTY, lambda x: NAT), zero)                      # zero 不是 False 的证明；归约成 Nat
bad2 = lambda n: app(lam('f', NAT, lambda f: arrow(NAT, NAT)), TT)   # TT 不是自然数；归约成 Nat -> Nat
G1 = [
    ('裸的没有类型的项当类型（对照）', DEF(TYW, bad), '拒绝', '拒绝', '拒绝'),
    ('Res(没有类型的项, w)', DEF(TYW, Res(bad, OMEGA)), '拒绝', '接受', '拒绝'),
    ('    当定义域用：Res(..) -> Nat', DEF(arrow(Res(bad, OMEGA), NAT), lam('x', Res(bad, OMEGA), lambda x: x)), '拒绝', '接受', '拒绝'),
    ('    层函数的界：Res(.., Type<1>)', DEF(ONE_, Res(bad, L(1))), '拒绝', '接受', '拒绝'),
    ('    函数类型：Res((fun f : Nat => Nat -> Nat) tt, w)', DEF(TYW, Res(bad2(0), OMEGA)), '拒绝', '接受', '拒绝'),
    ('    它也骗不到低一层：Res(没有类型、归约成 Nat->Prop 的项, w) : Type<1>',
     DEF(ONE_, Res(app(lam('x', EMPTY, lambda x: pow_(NAT)), zero), OMEGA)), '拒绝', '拒绝', '拒绝'),
    ('    归约以后仍有毛病的项', DEF(TYW, Res(app(lam('x', EMPTY, lambda x: zero), zero), OMEGA)), '拒绝', '拒绝', '拒绝'),
]
rec_at = lambda s, mot, z, st, n: app(('rec', 'Nat', s), mot, z, st, n)
const = lambda s, n: rec_at(s, lam('_', NAT, lambda _: NAT), zero, lam('n', NAT, lambda n: lam('ih', NAT, lambda ih: ih)), n)
G2 = [
    ('递归子的级写成 Type<0>（层函数可能取 0）', DEF(NAT, const(Ty(L(0)), num(2))), '拒绝', None, None),
    ('递归子的级里有外层的变元 k：fun k => rec[Type<1+k>] ..', DEF(arrow(NAT, NAT), lam('k', NAT, lambda k: const(Ty(L(1, k)), k))), '接受', None, None),
    ('递归子的级里有没有类型的项', DEF(NAT, const(Ty(L(1, app(lam('x', EMPTY, lambda x: zero), zero))), num(2))), '拒绝', None, None),
    ('动机是变元时：C : Nat -> Type<1+k>，k 在外层', DEF(
        pi('k', NAT, lambda k: pi('C', arrow(NAT, Ty(L(1, k))), lambda Cc: arrow(app(Cc, zero), pi('s', pi('n', NAT, lambda n: arrow(app(Cc, n), app(Cc, app(succ, n)))), lambda s: app(Cc, num(2)))))),
        lam('k', NAT, lambda k: lam('C', arrow(NAT, Ty(L(1, k))), lambda Cc: lam('z', app(Cc, zero), lambda z: lam('s', pi('n', NAT, lambda n: arrow(app(Cc, n), app(Cc, app(succ, n)))), lambda s: rec_at(
            Ty(L(1, k)), Cc, z, s, num(2))))))), '接受', None, None),
]
G3 = [
    ('归纳类型的级写成常数层函数 Type<3>', lambda e: e.inductive(Ind('Box', [lambda ps: ONE_], [], Ty(L(3)), [Ctor('Box.mk', [lambda ps, ys: ps[0]])])), None, None, None),
    ('归纳类型的级写成参数的层数 Type<rk A>', lambda e: e.inductive(Ind('Box', [lambda ps: TYW], [], Ty(L(0, rk(('v', 'p')))), [Ctor('Box.mk', [lambda ps, ys: ps[0]])])), None, None, None),
]
ok, seen = True, []
for title, fix in (('一、补之前的检查器（关掉开关）', False), ('一、补上“Res 里面先查类型”以后（归档的检查器）', True)):
    print('---- %s ----' % title)
    CK.TYPED_INSIDE_RES = fix
    for name, b, rule, w0, w1 in G1:
        got, why = attempt(b)
        want = w1 if fix else w0
        ok &= got == want
        print('%s %-66s 规则：%s  检查器：%s %s' % ('ok  ' if got == want else 'FAIL', name, rule, got, why))
CK.TYPED_INSIDE_RES = True
print('---- 二、递归子写着的级（只记录现象） ----')
for name, b, rule, _, _ in G2:
    got, why = attempt(b)
    seen.append((rule, got))
    print('     %-66s 规则：%s  检查器：%s %s' % (name, rule, got, why))
print('---- 三、归纳类型的级写成层函数（只记录现象；说明第 2 节没有给这种声明的规则） ----')
for name, b, _, _, _ in G3:
    got, why = attempt(b)
    print('     %-66s 检查器：%s %s' % (name, got, why))
print('RESULT: ' + ('as stated' if ok else 'FAILED'))
sys.exit(0 if ok else 1)
