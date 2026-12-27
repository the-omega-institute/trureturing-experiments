#!/usr/bin/env python3
"""strong_counterexample.py -- 说明 7.6 的加强 pi_1/pi_2 >= p_1/p_2 在槽数多时不成立。

p_j 是第一次读到 j 的概率。取槽 1、槽 2 接近打平，另有 N 个相同的轻对手。
阶段 A：不用 exactland.py，另写一个精确有理数的递推（没有任何舍入），给出 pi_1、pi_2 的有理数上下界，
        证实 (pi_1/pi_2)/(p_1/p_2) < 1；同一组再用 exactland.py 算一遍，两个区间必须相交。
阶段 B：用 exactland.py（整数、有向舍入）看 N 与 q 变化时差额的符号；定理本身的余量同时列出。
阶段 C：q->0 的展开：pi_i = p_i [1 + q^2 sum_{k!=i} phi(u_k/u_i) + O(q^3)]，phi(x)=(1+x)(1-x^3)/(1+x^2)。
阶段 D：这一族里找到的最少槽数 62 的例子（不保证最小）。
阶段 E：重算说明 7.6 与结果页引用的三个数。
末行 RESULT: as stated / RESULT: FAILED。只用标准库与同目录的 exactland.py。
"""
import time
from fractions import Fraction as Fr
from exactland import Tree, first_read, fl

BAD = []


def check(ok, msg):
    print('  %s %s' % ('[ok]' if ok else '[FAILED]', msg), flush=True)
    if not ok:
        BAD.append(msg)


def rational_bounds(q, a, b, x, N, M):
    """独立的精确有理数递推。槽 1、2 的权重 a、b，另有 N 个权重 x 的槽。
    状态 (k1, k2, 其余各槽被读次数的递减表)。返回 ((lo1,hi1),(lo2,hi2))，都是有理数。"""
    e = 1 - q
    memo = {}

    def tail(v1, v2, rest):
        """第 M 层：领先的槽最终赢的概率 >= 1 - (其余之和)/(领先者*(1-q))；别的槽 j <= v_j/(领先者*(1-q))。"""
        S = v1 + v2 + sum(w * c for w, c in rest)
        big = max([v1, v2] + [w for w, c in rest])
        out = []
        for v in (v1, v2):
            if v == big:
                out.append((max(Fr(0), 1 - (S - big) / (big * e)), Fr(1)))
            else:
                out.append((Fr(0), min(Fr(1), v / (big * e))))
        return out[0] + out[1]

    def rec(k1, k2, lam):
        key = (k1, k2, lam)
        if key in memo:
            return memo[key]
        v1, v2 = a / q ** k1, b / q ** k2
        cnt = {}
        for r in lam:
            cnt[r] = cnt.get(r, 0) + 1
        cnt[0] = N - len(lam)
        rest = [(x / q ** r, c) for r, c in cnt.items() if c]
        if k1 + k2 + sum(lam) == M:
            memo[key] = tail(v1, v2, rest)
            return memo[key]
        U = v1 + v2 + sum(w * c for w, c in rest)
        s2 = v1 * v1 + v2 * v2 + sum(w * w * c for w, c in rest)
        D = q * U * U + e * s2
        parts = [(v1 * (q * U + e * v1) / D, rec(k1 + 1, k2, lam)), (v2 * (q * U + e * v2) / D, rec(k1, k2 + 1, lam))]
        for r, c in cnt.items():
            if c:
                w = x / q ** r
                new = list(lam)
                if r:
                    new.remove(r)
                new.append(r + 1)
                parts.append((c * w * (q * U + e * w) / D, rec(k1, k2, tuple(sorted(new, reverse=True)))))
        assert sum(p for p, _ in parts) == 1
        memo[key] = tuple(sum(p * z[i] for p, z in parts) for i in range(4))
        return memo[key]

    z = rec(0, 0, ())
    return (z[0], z[1]), (z[2], z[3]), len(memo)


def excess(q, a, b, x, N, M):
    cl = [(a, 1), (b, 1), (x, N)]
    T = Tree(q, cl, M)
    A, B, p = T.landing(0), T.landing(1), first_read(q, cl)
    return Fr(A[0], B[1]) * p[1] / p[0] - 1, Fr(A[1], B[0]) * p[1] / p[0] - 1, Fr(A[0], B[1]) / (Fr(a) / Fr(b))


def phi(x):
    return (1 + x) * (1 - x ** 3) / (1 + x * x)


def stageA():
    print('阶段 A：精确有理数，独立的递推')
    for q, a, x, N, M in ((Fr(1, 100), Fr(11, 10), Fr(3, 20), 100, 8), (Fr(1, 10000), Fr(11, 10), Fr(3, 20), 100, 6)):
        t = time.time()
        (l1, h1), (l2, h2), n = rational_bounds(q, a, Fr(1), x, N, M)
        U = a + 1 + N * x
        p1, p2 = a * (q * U + (1 - q) * a), q * U + (1 - q)              # 公因子 1/D 约掉
        up = (h1 / l2) / (p1 / p2) - 1
        dn = (l1 / h2) / (p1 / p2) - 1
        check(up < 0, 'c=%g，m=%d，u=(%s, 1, (%s)×%d)，%d 层 %d 个状态：(pi_1/pi_2)/(p_1/p_2)-1 在 [%.6e, %.6e]，上界 < 0；pi_1/pi_2 在 [%.8f, %.8f]，w_1/w_2=%s；%.0fs'
              % (float(q) ** 0.5, N + 2, a, x, N, M, n, float(dn), float(up), float(l1 / h2), float(h1 / l2), a, time.time() - t))
        check(l1 / h2 > a, '同一组里定理的不等式严格成立')
        lo, hi, th = excess(q, a, Fr(1), x, N, M + 6)                    # 另一份程序：exactland.py，整数、有向舍入，层数也不同
        gap = max(up, hi) - min(dn, lo)
        check(hi < 0 and th > 1 and max(dn, lo) <= min(up, hi) and gap < abs(up) / 10 ** 6,
              '同一组用 exactland.py 再算（%d 层）：差额在 [%.9e, %.9e]，上界 < 0；上面有理数递推的区间是 [%.9e, %.9e]；两个区间相交，合起来的宽度 %.1e'
              % (M + 6, float(lo), float(hi), float(dn), float(up), float(gap)))


def stageB():
    print('阶段 B：差额 (pi_1/pi_2)/(p_1/p_2)-1 随 N 与 q 的变化，u=(11/10, 1, x×N)')
    for q, x, Ns, M in ((Fr(1, 10000), Fr(3, 20), (40, 60, 80, 100, 200), 9), (Fr(1, 1000), Fr(3, 20), (40, 60, 80, 100), 10),
                        (Fr(1, 100), Fr(3, 25), (40, 55, 70, 100), 13), (Fr(1, 20), Fr(1, 10), (60,), 18)):
        row = []
        for N in Ns:
            lo, hi, th = excess(q, Fr(11, 10), Fr(1), x, N, M)
            assert (lo > 0) == (hi > 0) and th > 1
            row.append('N=%d: %+.3e' % (N, float((lo + hi) / 2)))
        print('    q=%-8s x=%-5s %s' % (q, x, '  '.join(row)), flush=True)
    check(True, '每个数的上下界同号；定理的不等式在每一组都严格成立')


def stageC():
    print('阶段 C：q->0 的展开')
    a, x, N = Fr(11, 10), Fr(3, 20), 100
    want = phi(1 / a) - phi(a) + N * (phi(x / a) - phi(x))
    old = None
    for k in (4, 5, 6, 7):
        q = Fr(1, 10 ** k)
        lo, hi, _ = excess(q, a, Fr(1), x, N, 8)
        got = (lo + hi) / 2 / q ** 2
        err = abs(got - want)
        print('    q=1e-%d：差额/q^2 = %.8f，展开式给出 %.8f，相差 %.1e' % (k, float(got), float(want), float(err)))
        if old is not None:
            check(old / 15 < err < old / 6, '误差按 q 的一次方缩小')
        old = err
    # phi'(1) = -3；x*phi'(x) 的最大值约 0.0856
    h = Fr(1, 10 ** 8)
    d1 = (phi(1 + h) - phi(1 - h)) / (2 * h)
    check(abs(d1 + 3) < Fr(1, 10 ** 6), "phi'(1) = -3")

    def xd(x):
        return x * (1 - 2 * x - 4 * x ** 2 - 4 * x ** 3 - x ** 4 - 2 * x ** 5) / (1 + x * x) ** 2
    xs = [Fr(i, 1000) for i in range(1, 1000)]
    check(all(abs(xd(x) - x * (phi(x + h) - phi(x - h)) / (2 * h)) < Fr(1, 10 ** 6) for x in xs[::50]), "x phi'(x) 的显式公式")
    b = max(xs, key=xd)
    check(70 * xd(b) < 6 < 71 * xd(b), 'x phi\'(x) 最大约 %.5f（x=%s），6 除以它约 %.2f：q->0、两槽接近打平时，N>=71（m>=73）差额为负' % (float(xd(b)), b, float(6 / xd(b))))


def stageD():
    print('阶段 D：这一族里找到的最少槽数')
    q, a, x = Fr(1, 90), Fr(101, 100), Fr(11, 100)
    for N, neg in ((59, False), (60, True)):
        lo, hi, th = excess(q, a, Fr(1), x, N, 14)
        check((hi < 0) if neg else (lo > 0), 'm=%d，q=1/90，u=(101/100, 1, (11/100)×%d)：差额在 [%.6e, %.6e]' % (N + 2, N, float(lo), float(hi)))
    worst, thm = Fr(-1), Fr(9)
    for N in range(60, 76):
        lo, hi, th = excess(q, a, Fr(1), x, N, 14)
        worst, thm = max(worst, hi), min(thm, th)
    check(worst < 0 and thm > 1, '同一个 q、x 与 u_1，m=62, 63, ..., 77 的差额都是负的（最大的一个 %.3e）；定理的比值都大于 1（最小 %.5f）。m>=73 另有阶段 C 的展开，所以 m>=62 时每个槽数都有反例' % (float(worst), float(thm)))


def stageE():
    print('阶段 E：重算说明与结果页引用的数')
    q = Fr(1, 400)
    for cl, want in (([(Fr(3, 2), 1), (Fr(1), 1), (Fr(1, 10), 1)], '2.2452'), ([(Fr(3, 2), 1), (Fr(1), 1), (Fr(1, 10) / q, 1)], '2.1901')):
        T = Tree(q, cl, 14)
        A, B = T.landing(0), T.landing(1)
        lo, hi = Fr(A[0], B[1]), Fr(A[1], B[0])
        p = first_read(q, cl)
        check('%.4f' % float(lo) == want == '%.4f' % float(hi), 'c=0.05，u=(1.5, 1, %s)：pi_1/pi_2 在 [%.7f, %.7f]，说明写 %s；这时 p_1/p_2=%.7f' % (cl[2][0], float(lo), float(hi), want, float(p[0] / p[1])))
    q = Fr(9, 100)
    cl = [(Fr(1), 1), (Fr(3462, 10000), 1), (Fr(7, 10000), 1), (Fr(2, 10000), 1), (Fr(8, 10000), 1)]
    T = Tree(q, cl, 22)
    A, B = T.landing(4), T.landing(2)
    lo, hi = Fr(A[0], B[1]), Fr(A[1], B[0])
    # outlier.out 的原始上下界：pi_5 在 (7.399540272568595e-10, 7.399602441364044e-10)，pi_3 在 (4.089324084003333e-10, 4.0893251350027925e-10)
    l0, h0 = Fr('7.399540272568595e-10') / Fr('4.0893251350027925e-10'), Fr('7.399602441364044e-10') / Fr('4.089324084003333e-10')
    check(l0 < lo <= hi < h0, 'c=0.3，五个槽：pi_5/pi_3 在 [%.8f, %.8f]，落在 outlier.out 原始上下界给出的 [%.7f, %.7f] 里；权重比 %.5f，pi_3 约 %.2e'
          % (float(lo), float(hi), float(l0), float(h0), 8 / 7, fl(B[0])))
    print('    结果页把这个区间印成“1.80948 与 1.80949 之间”，下端四舍五入时进了位；按字面看，真值 %.7f 略小于 1.80948。向外取整应写 1.80947 与 1.80950 之间' % float(lo))


if __name__ == '__main__':
    t0 = time.time()
    stageA(), stageB(), stageC(), stageD(), stageE()
    print('用时 %.0f 秒' % (time.time() - t0))
    print('RESULT: FAILED' if BAD else 'RESULT: as stated')
