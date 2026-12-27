"""反例一：第 2.4 节清单里 `Nat`、`Bool` 那一行没有写它们在 Type 中还是在 Prop 中。

把两者都声明成归纳谓词（构造子照抄那一行，一字不差），清单上其余的声明与解释说明第 9.1 节的 17 个函数原样照写，
每一步递归都只取值在 Prop 中，所以大消去条件不起作用，全部通过。这时 Bool 的两个元素由 (PI) 相等，
目标 `∀ m, Rψ m = true` 的证明就是 `fun m => rfl`，`0 = 1` 的证明也是 rfl。

四种搭配都试一遍。只有两者都在 Prop 中时，既通过规则、又得到没有内容的证明；两者都在 Type 中时，同样的证明被拒绝。
用法：python3 nat_in_prop.py        （用到同目录的 standard_list.py 与 lib.py）
"""
import sys

from standard_list import *

sys.setrecursionlimit(20000)


def first_line(x):
    return str(x).split('\n')[0][:100]


def verdict(e):
    try:
        a, why = solve(e)
    except Reject as r:
        a, why = None, r
    return a is not None, '' if a is not None else first_line(why)


def constructors(e):
    """这两条声明里清单写到的内容：名字、参数、指标、构造子与各自的类型。"""
    return [(n, len(e.inds[n].params), len(e.inds[n].indices), [(c.name, show(e.types[c.name])) for c in e.inds[n].ctors])
            for n in ('Nat', 'Bool')]


WANT = {('Type', 'Type'): (True, False, False), ('Prop', 'Prop'): (True, True, True),
        ('Type', 'Prop'): (False, False, False), ('Prop', 'Type'): (False, False, False)}
SORT = {'Type': ONE, 'Prop': PROP}
bad = 0
for (n, b), want in WANT.items():
    listed, why = verdict(std_env(SORT[n], SORT[b]))
    got = [listed]
    e = std_env(SORT[n], SORT[b])
    e.define('c', goal(), lam('m', N, lambda m: refl(B, tt)))
    ok, why2 = verdict(e)
    got.append(ok)
    e = std_env(SORT[n], SORT[b])
    e.define('zero_eq_one', eq(N, zero, num(1)), refl(N, zero))
    ok, why3 = verdict(e)
    got.append(ok)
    bad += tuple(got) != want
    print('%s Nat : %s，Bool : %s' % ('ok  ' if tuple(got) == want else 'BAD ', n, b))
    print('       清单连同 17 个函数：%s' % ('通过' if got[0] else '拒绝，' + why))
    if got[0]:
        print('       fun m => rfl : ∀ m, Rψ m = true：%s' % ('通过' if got[1] else '拒绝，' + why2))
        print('       rfl : 0 = 1：%s' % ('通过' if got[2] else '拒绝，' + why3))
same = constructors(std_env(ONE, ONE)) == constructors(std_env(PROP, PROP))
bad += not same
print('%s 两种环境里 Nat、Bool 的参数、指标、构造子完全相同：%s' % ('ok  ' if same else 'BAD ', same))
print('RESULT: as stated' if not bad else 'RESULT: FAILED')
sys.exit(1 if bad else 0)
