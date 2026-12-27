"""攻击一：层函数的系数取负数。
规则第 2.1 节要求系数 c_i、k_ij 是自然数；检查器的 level() 只查各项是 Nat 项、常数部分不小于 1，不查系数的符号
（terms.py 里 L 的说明写的是“系数是整数”）。
lin_dom 在比较时假定系数不小于零：右边的 -n 被它当作不小于 0，所以 Type<2> <= Type<2-n> 会通过。
直接写 Type<5> -> Type<5-n> 时，另一处比较恰好抛 KeyError（程序崩溃，不算接受）；把级放进命题 exists 里就绕过去了。
对照：补一行“系数必须不小于零”以后，同样的环境都应当拒绝；自然数系数的同类环境照旧。
归档的检查器已经补上这一行（开关 NAT_COEFFICIENTS）；这里先把开关关掉，重现补之前的行为，再打开。
用法：python3 -B atk_neg.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import checker                                       # noqa: E402
from vlib import *                                   # noqa: E402,F401,F403

CK = checker.Checker
same = lambda X: (lambda Y: eq(TYW, Y, X))


def attempt(build):
    try:
        a, why = run(build)
        return ('接受' if a is not None else '拒绝'), (why or '').split('\n')[0][:130]
    except (KeyError, TypeError) as x:
        return '崩溃', type(x).__name__ + ' ' + str(x)[:80]


def seq(e, name, G, start, step):
    e.define(name, arrow(NAT, G), lam('k', NAT, lambda k: app(('rec', 'Nat', T), lam('_', NAT, lambda _: G), start, lam(
        'n', NAT, lambda n: lam('X', G, lambda X: step(X))), k)))


def towers(e, G, out, step):
    S_ = lambda f: sigma(NAT, lambda n: app(C(f), n))
    seq(e, 'N1', G, NAT, step)
    e.define('M0', G, S_('N1'))
    seq(e, 'M', G, C('M0'), step)
    e.define('B', out, S_('M'))


def direct(top, forms):
    """g : forall n, Type<top> -> Type<forms n> := fun n X => X"""
    def build(e):
        e.define('g', pi('n', NAT, lambda n: arrow(Ty((0, top)), Ty(forms(n)))),
                 lam('n', NAT, lambda n: lam('X', Ty((0, top)), lambda X: X)))
    return build


def hidden(forms):
    """dn : forall n, forall X : Type<2>, exists Y : Type<forms n>, Y = X"""
    def build(e):
        G = lambda n: Ty(forms(n))
        e.define('dn', pi('n', NAT, lambda n: pi('X', TWO_, lambda X: exq(G(n), same(X)))), lam('n', NAT, lambda n: lam(
            'X', TWO_, lambda X: exists_intro(G(n), same(X), X, refl(TYW, X)))))
    return build


def tow(e):
    """由 dn 在 n=1 处的实例得到 low X : exists Y : Type<1>, Y = X（X : Type<2>），再每步取幂都压回 Type<1>。"""
    hidden(lambda n: L(2, (n, -1)))(e)
    step = lambda X: pick(ONE_, same(pow_(X)), app(C('dn'), num(1), pow_(X)))
    towers(e, ONE_, ONE_, step)


def rk_neg(e):
    """同一件事，负系数放在 rk 上：Type<2> 里的 X 等于 Type<3 - rk Z> 里的某个 Y。Z := Nat 时右边是 Type<2>，Z := Nat -> Prop 时是 Type<1>。"""
    G = lambda Z: Ty(L(3, (rk(Z), -1)))
    e.define('dn', pi('Z', TWO_, lambda Z: pi('X', TWO_, lambda X: exq(G(Z), same(X)))), lam('Z', TWO_, lambda Z: lam(
        'X', TWO_, lambda X: exists_intro(G(Z), same(X), X, refl(TYW, X)))))


CASES = [
    ('直接写：Type<5> -> Type<5-n>', direct(5, lambda n: L(5, (n, -1))), '崩溃', '拒绝'),
    ('放在 exists 里：X : Type<2> 等于某个 Y : Type<2-n>', hidden(lambda n: L(2, (n, -1))), '接受', '拒绝'),
    ('取 n=1，造出 N1、M0、M、B 全在 Type<1>（Tow 的数据）', tow, '接受', '拒绝'),
    ('负系数放在 rk 上：X : Type<2> 等于某个 Y : Type<3 - rk Z>', rk_neg, '接受', '拒绝'),
    ('对照：Y : Type<2+n>', hidden(lambda n: L(2, n)), '接受', '接受'),
    ('对照：Y : Type<1+n>', hidden(lambda n: L(1, n)), '拒绝', '拒绝'),
    ('对照：Y : Type<max(2,n-1)>（常数为负、系数为正）', hidden(lambda n: lmax(2, L(-1, n))), '接受', '接受'),
]
ok = True
for title, fix in (('一、补之前的检查器（关掉开关）', False), ('二、补上“系数不小于零”以后（归档的检查器）', True)):
    print('---- %s ----' % title)
    CK.NAT_COEFFICIENTS = fix
    for name, b, w0, w1 in CASES:
        got, why = attempt(b)
        want = w1 if fix else w0
        ok &= got == want
        print('%s %-60s %s（预期%s） %s' % ('ok  ' if got == want else 'FAIL', name, got, want, why))
CK.NAT_COEFFICIENTS = True
print('RESULT: ' + ('as stated' if ok else 'FAILED'))
sys.exit(0 if ok else 1)
