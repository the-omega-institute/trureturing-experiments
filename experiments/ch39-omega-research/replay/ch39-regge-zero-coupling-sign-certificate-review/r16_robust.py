"""独立核对 16：结论对错误概率与各步误差的余量。python3 r16_robust.py <作者的 check 目录>"""
import sys, os, math
import numpy as np
from scipy.special import gammaln
from scipy.optimize import brentq
C = sys.argv[1]; X = np.fromfile(os.path.join(C, 'xbar.f64')); A = 153006; w = np.sort(np.loadtxt(os.path.join(C, 'ais_runs.txt')).ravel())[::-1]; bad = 0
def B0(eps): L = math.log(1 / eps); return math.log(2 * brentq(lambda b: -b + A + A * math.log(b / A) + L, A, 3 * A) / 24)
def EX(eps): L = math.log(1 / eps); return math.log(brentq(lambda m: np.log1p(m - X).sum() - L, 0, 1))
def Z0(eps): M = len(w); return max(w[k - 1] - (gammaln(M + 1) - gammaln(k + 1) - gammaln(M - k + 1) + math.log(M / eps)) / k for k in range(1, M + 1))
print('各步错误概率   log B0<=   log EX<=   128 log I<=   log Z0>=      g')
for e in (5e-11, 1e-20, 1e-40, 1e-80, 1e-120):
    b, x, z = B0(e), EX(e), Z0(2 * e); U = 128 * (2 * b + x); print(f'{e:10.0e}   {b:9.4f}  {x:9.4f}   {U:9.1f}   {z:9.2f}   {z-U:8.1f}'); g = z - U
    if e >= 1e-40 and not g > .84: bad = 1
need = (1718.28 - .84) / 128; b, x = B0(5e-11), EX(5e-11); I = 2 * b + x
print(f'两个符号只需 log I <= {need:.4f}；证书给 {I:.4f}，点估计 {2*math.log(2*A/24)+math.log(X.mean()):.4f}')
print(f'所以即使 B0 被低估，只要真实 B0 不超过证书上界的 {math.exp((need-I)/2):.3f} 倍（点估计的 {math.exp((need-I)/2+b-math.log(2*A/24)):.3f} 倍），或 E X 不超过上界的 {math.exp(need-I):.3f} 倍，结论不变')
print(f'我的独立估计：log B0 = 9.4606 +- 0.0279，log EX = -6.434 +- 0.035，log I = {2*9.4606-6.434:.3f} +- {math.hypot(2*.0279,.035):.3f}，128 log I = {128*(2*9.4606-6.434):.0f} +- {128*math.hypot(2*.0279,.035):.0f}；离门槛 {need:.4f} 有 {(need-(2*9.4606-6.434))/math.hypot(2*.0279,.035):.1f} 个标准误')
z1 = 1702.33; print(f'只用我自己的 log Z0 下界 {z1}：g >= {z1-1635.3:.1f}，E T <= {-(z1-1635.3)/(43.81495*1.5):.3f}')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad)
