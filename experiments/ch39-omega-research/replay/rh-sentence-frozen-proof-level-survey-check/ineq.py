"""三条不等式的逐级核对（../rh-sentence-frozen-proof-level-survey-review.md 第 2.4 节）。层数规则直接用 levels.py 里的函数。只用标准库。

  热点 1：引理 exists_functorial_test 对任意一族环 R : J -> CommRingCat<r> 陈述，值域的级 e 满足 e >= r+2。
  热点 2：引理 exists_maximal_tensorPush_ne_zero 里“存在 B”的级 f 满足 f >= e+2，e 是 a 的级。
  热点 3：覆盖实例 exists_padicTest_cover 的值域的级 g 满足 g >= b+2，b 是 B 的级。
归纳假设依次要求 r >= c >= e、e >= f、b >= g，所以三处都无解。
多项式环算两遍：照“支撑加函数”的写法；照代价为 0 的写法（有限表的商）。后一遍说明结论不靠对 Finsupp 的记忆。
这里对级 omega*k+n（k <= KM，n <= NM）逐个求最小的 e、f、g。一般的论证写在 ../rh-sentence-frozen-proof-level-survey-review.md，不靠这个范围。
"""
from levels import NAT, PROP, fin, fits, floor_, lev, limit, mvpoly, mx, pi_, set_, show, sup, tree

KM, NM = 6, 12
GRADES = [(0, n) for n in range(1, NM + 1)] + [(k, n) for k in range(1, KM + 1) for n in range(0, NM + 1)]
ALL = [(0, n) for n in range(1, NM + 9)] + [(k, n) for k in range(1, KM + 2) for n in range(0, NM + 9)]
SOME = [(0, n) for n in range(1, 6)] + [(k, n) for k in range(1, KM + 2) for n in range(0, 3)]
PICK = [(0, 1), (0, 3), (0, 8), (1, 0), (1, 1), (1, 2), (1, 5), (2, 0), (2, 3), (6, 0), (6, 12)]
bad = []


def least(test):
    return next(g for g in ALL if test(g))


def rings(zero):
    """返回 b -> B 上以 SolutionName B 为变元的多项式环的层数。"""
    poly = (lambda s, r: mx(s, r)) if zero else mvpoly
    return lambda b: poly(tree(NAT, NAT, pi_(NAT, NAT), pi_(NAT, poly(NAT, b), 'k')), b)


def hot1(r, big):
    """TestEnvelope.lean:72-74。J 的级 j、S 的级 s 也让它们任取，求最小的 e。"""
    p = big(lev(r, 'R', 'o'))
    def e(j, s):
        x = fin(fin(lev(j, 'J'), sup(set_(p), 'o')), sup(pi_(lev(s, 'S'), p), 'o'))
        return floor_(pi_(x, p, 'o'))
    return min(e(j, s) for j in SOME for s in SOME)


def hot2(e, _big):
    """VDescent.lean:141-158。f 要容下 a 自己，也要容下链上任选的一族 B_t 的乘积。"""
    a = lev(e, 'a')
    rel = pi_(a, pi_(a, PROP))
    return least(lambda f: fits(a, f) and fits(pi_(rel, lev(f, 'B', 't'), 't'), f))


def hot3(b, big):
    """TestCover.lean:73-85 与 ReductionModP.lean:112。i、w 是字段 Index、Cell 的级，任取；g 要容下变元 c 的 ProdRing。"""
    p = big(lev(b, 'B'))
    return min(floor_(pi_(lev(i, 'c'), lev(w, 'c', 'i'), 'i'))
               for i in ALL if fits(set_(p), i) for w in ALL if fits(p, w))


def main():
    for zero in (False, True):
        print('== 多项式环%s ==' % ('代价为 0' if zero else '照支撑加函数的写法'))
        big = rings(zero)
        for name, func, title in (('1', hot1, '热点 1：r 与最小的 e'), ('2', hot2, '热点 2：e 与最小的 f'),
                                  ('3', hot3, '热点 3：b 与最小的 g')):
            d = {g: func(g, big) for g in GRADES}
            bad.extend((name, zero, g, d[g]) for g in GRADES if d[g] < (g[0], g[1] + 2))
            print(title + '：' + '，'.join('%s->%s' % (show(g), show(d[g])) for g in PICK))
    print('核对的级 %d 个，其中极限级 %d 个；不满足“至少高两级”的例外 %d 个' % (
        len(GRADES), sum(map(limit, GRADES)), len(bad)))
    print('\nRESULT: ' + ('FAILED %r' % bad[:5] if bad else 'as stated'))
    return 1 if bad else 0


if __name__ == '__main__':
    raise SystemExit(main())
