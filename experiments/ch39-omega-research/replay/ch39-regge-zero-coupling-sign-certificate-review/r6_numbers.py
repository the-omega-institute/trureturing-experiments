"""独立核对 6：说明里所有常数与末步算术（python-flint 球算术），以及运行记录的完整性。

    python3 r6_numbers.py <作者的 package/check 目录>
"""
import re, sys, os
from flint import arb, ctx, fmpq
import numpy as np
ctx.prec = 200
C = sys.argv[1]; bad = 0
def rep(ok, t):
    global bad
    bad += (not ok); print(('[ok]   ' if ok else '[BAD]  ') + t, flush=True)
Q = lambda a, b=1: arb(fmpq(a, b))
lt = lambda x, y: bool(x < y)
# --- 引理 1、2 的常数
m = ((Q(3841, 2)).lgamma() - Q(1920).lgamma()).exp()
rep(lt(m, Q(4381496, 100000)) and lt(Q(4381495, 100000), m), f'm = Gamma(1920.5)/Gamma(1920) = {m.str(15)}')
rep(lt(Q(27) * (-Q(3)).exp(), Q(84, 100) ** 3 * Q(84, 100).exp()) and lt(Q(83, 100) ** 3 * Q(83, 100).exp(), Q(27) * (-Q(3)).exp()),
    f'g^3 e^g > 27 e^-3：g=0.84 成立（{(Q(84,100)**3*Q(84,100).exp()).str(6)} > {(Q(27)*(-Q(3)).exp()).str(6)}），g=0.83 不成立（{(Q(83,100)**3*Q(83,100).exp()).str(6)}）')
for a, v in ((27, 0.0205), (10, 1.06e-3), (5, 1.33e-4), (1, 1.06e-6)):
    p = Q(a) ** 3 / (Q(98) ** 3 + Q(a) ** 3)
    rep(abs(float(p) / v - 1) < 0.01, f'引理 1：a={a} 时允许的失败概率 {p.str(5)}')
# --- 引理 6：16 个 log w 的联合下界
w = sorted((float(x) for x in open(os.path.join(C, 'ais_runs.txt')).read().split()), reverse=True)
def lemma6(w, eps):
    M = len(w); out = []
    for k in range(1, M + 1):
        b = 1
        for j in range(k): b = b * (M - j) // (j + 1)
        out.append((float(arb(w[k - 1]) - (arb(b).log() + (arb(M) / arb(eps)).log()) / k), k))
    return max(out), out
best, tab = lemma6(w, 1e-10)
rep(len(w) == 16 and best[1] == 14 and best[0] >= 1718.28, f'引理 6：16 遍，k={best[1]}，log Z0 >= {best[0]:.4f}（错误概率 1e-10，对 k 平分）')
w2 = sorted((float(x) for x in open(os.path.join(C, 'ais_second.txt')).read().split()), reverse=True)
b2, _ = lemma6(w2, 1e-10)
rep(b2[0] >= 1700.7, f'第二份 AIS：8 遍，k={b2[1]}，log Z0 >= {b2[0]:.3f}')
# --- 运行记录
rows = []
for l in open(os.path.join(C, 'cert_run.txt')):
    g = re.match(r'boxes (\d+)\.\.(\d+) of (\d+) next (\d+) \| time [\d.]+ nodes (\d+) evals (\d+) leaves (\d+) mass ([\d.e+]+) trials (\d+) accepted (\d+) violations (\d+) max log ratio (-[\d.]+)', l)
    rows.append([float(x) for x in g.groups()])
R = np.array(rows)
rep(R[0, 0] == 0 and np.all(R[1:, 0] == R[:-1, 3]) and np.all(R[:, 1] + 1 == R[:, 3]) and R[-1, 3] == 1093061 == R[0, 2],
    f'{len(R)} 个切片首尾相接，盖住 0..1093060')
A = int(R[:, 9].sum()); leaves = int(R[:, 6].sum()); tr = R[:, 8].sum(); mass = R[:, 7].sum()
rep(A == 153006 and leaves == 79717471 and R[:, 10].sum() == 0 and abs(R[:, 11].max() + 1.0915) < 1e-9 and round(tr / 1e10, 2) == 1.07,
    f'接受 {A}，叶子 {leaves}，投点 {tr:.6g}，违例 0，最大对数比 {R[:,11].max()}')
z = (tr - 24 * mass) / np.sqrt(24 * mass)
rep(abs(z) < 5, f'投点数对 Poisson(24*总质量)：z = {z:.2f}；平均损失 log(24*mass/A) = {np.log(24*mass/A):.2f}')
per = (R[:, 8] - 24 * R[:, 7]) / np.sqrt(24 * R[:, 7])
rep(np.max(np.abs(per)) < 5, f'逐切片投点数对 Poisson 的 z：最大 {np.max(np.abs(per)):.2f}，平方和 {np.sum(per**2):.1f}/{len(per)}（质量只印七位，切片误差已含在内）')
P = np.fromfile(os.path.join(C, 'base_points.f64')).reshape(-1, 10)
rep(len(P) == A, f'base_points.f64 有 {len(P)} 点')
# --- 引理 14
X = np.fromfile(os.path.join(C, 'xbar.f64'))
eps = arb('5e-11'); L = (1 / eps).log()
def pois_ok(b): b = arb(b); return bool(-b + A + A * (b / A).log() <= -L)
lo, hi = float(A), 2.0 * A
for _ in range(80):
    mid = (lo + hi) / 2
    if pois_ok(mid): hi = mid
    else: lo = mid
lB = (2 * arb(hi) / 24).log()
def s_of(mu):  # 用双精度的 log1p 求和，误差远小于 1e-6
    return float(np.sum(np.log1p(mu - X)))
l, h = 0.0, 1.0
for _ in range(80):
    mid = (l + h) / 2
    if s_of(mid) >= float(L) + 1e-6: h = mid
    else: l = mid
lX = arb(h).log(); U = 128 * (2 * lB + lX)
rep(len(X) == A // 2 and X.min() >= 0 and X.max() <= 1, f'xbar：{len(X)} 对，值域 [{X.min():.3g},{X.max():.4f}]，均值 {X.mean():.5e}')
rep(lt(lB, Q(9471, 1000)) and lt(lX, Q(-6166, 1000)) and lt(U, Q(16353, 10)), f'log B0 <= {lB.str(7)}，log E X <= {lX.str(7)}，log I <= {(2*lB+lX).str(7)}，128 log I <= {U.str(8)}')
g = Q(171828, 100) - Q(16353, 10); a = m * Q(3, 2)
rep(lt(Q(829, 10), g), f'g >= 1718.28-1635.3 = {g.str(6)}，m*lambda = {a.str(8)}')
g0 = Q(829, 10)
rep(lt(-g0 / a, Q(-126, 100)), f'E T <= {(-g0/a).str(7)}')
rep(lt((27 * (-3 - g0).exp() - g0 ** 3) / a ** 3, Q(-2)), f'E T^3 <= {((27*(-3-g0).exp()-g0**3)/a**3).str(7)}')
rep(lt(a - g0, Q(-171, 10)), f'Pr(T>-1) <= exp({(a-g0).str(7)})；Pr(T>=0) <= exp(-82.9)')
rep(lt((a - g0).exp(), Q(1) / (Q(98) ** 3 + 1)), '引理 1（a=1）所需的失败概率 1.06e-6 已满足')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad > 0)
