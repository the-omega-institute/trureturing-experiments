#!/usr/bin/env python3
"""附录 C.13.1 规范句子的有限整数检查与两个常数不等式。

记 b(m) 为 m 的二进制位数，E(m) = m + isqrt(m) * b(m)^2，
R(m):  (2E)! * lcm(1..m) <= sum_{j=0}^{2E} E^j (2E)!/j!。
本程序只用标准库的整数与分数运算，核对：
  1. 1 <= m <= 6000 时 lcm(1..m) <= 2^(E(m)-1)（正文的约化式）；
  2. 0 <= m <= 200 时 R(m) 按原式逐项成立（m = 0 时两边都是 1）；
  3. 正文 m >= 5000 一步用到的两个常数不等式，用有理数上下界判定：
     (1 - 5000^(-1/2)) / (log 2)^2 > 2，以及 (9/8) * 70 * (17/2)^2 > 1 > log 2，
     其中 70 < sqrt(5000) 且 17/2 < log 5000。
全部成立时末行为 RESULT: as stated，退出码 0；否则为 RESULT: FAILED，退出码 1。
"""
import math
import sys
from fractions import Fraction as F


def E(m):
    return m + math.isqrt(m) * m.bit_length() ** 2


def exp_lower(x, terms=40):
    """exp(x) 的有理下界（x >= 0 时泰勒级数的部分和）。"""
    s, t = F(0), F(1)
    for k in range(terms):
        s += t
        t = t * x / (k + 1)
    return s


ok = True

L, good = 1, True
for m in range(1, 6001):
    L = L * m // math.gcd(L, m)
    good &= L <= 2 ** (E(m) - 1)
print('[%s] lcm(1..m) <= 2^(E(m)-1) for 1 <= m <= 6000' % ('ok' if good else 'FAIL'))
ok &= good

L, good = 1, True
for m in range(0, 201):
    if m:
        L = L * m // math.gcd(L, m)
    e = E(m)
    total, term = 0, math.factorial(2 * e)      # term = E^j (2E)!/j!，j = 0
    for j in range(2 * e + 1):
        total += term
        if j < 2 * e:
            term = term * e // (j + 1)          # 整除：(2E)!/(j+1)! 是整数
    good &= math.factorial(2 * e) * L <= total
print('[%s] R(m) in its original form for 0 <= m <= 200' % ('ok' if good else 'FAIL'))
ok &= good

# log 2 < 6932/10000，因为 exp(6932/10000) 的有理下界大于 2
log2_hi = F(6932, 10000)
c1 = exp_lower(log2_hi) > 2
# 5000^(-1/2) < 1415/100000，因为 (1415/100000)^2 * 5000 > 1
inv_sqrt_hi = F(1415, 100000)
c2 = inv_sqrt_hi ** 2 * 5000 > 1
c3 = (1 - inv_sqrt_hi) / log2_hi ** 2 > 2
# 70 < sqrt(5000)；17/2 < log 5000 等价于 exp(1/2)^17 < 5000
c4 = 70 ** 2 < 5000
# exp(1/2) < 1649/1000，因为 exp(-1/2) > 1000/1649：用交错级数的偶数项截断给出 exp(-1/2) 的下界
s, t = F(0), F(1)
for k in range(12):                              # 截到 k = 11（奇数项为负），部分和是下界
    s += t
    t = t * F(-1, 2) / (k + 1)
c5 = s > F(1000, 1649) and F(1649, 1000) ** 17 < 5000
c6 = F(9, 8) * 70 * F(17, 2) ** 2 > 1 and log2_hi < 1
good = c1 and c2 and c3 and c4 and c5 and c6
print('[%s] (1 - 5000^(-1/2))/(log 2)^2 > 2 and (9/8) sqrt(5000) log(5000)^2 > log 2, by rational bounds' % ('ok' if good else 'FAIL'))
ok &= good

print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
