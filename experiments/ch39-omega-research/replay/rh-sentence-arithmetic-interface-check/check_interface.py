#!/usr/bin/env python3
"""第 10 节的有限核对。只用标准库，单进程。

全部是对具体整数的精确计算，只核对“证明里写出的构造确实给出所说的数”，不代替第 3 节的证明。
所有构造都照证明的写法：不出现负数，不用减法求见证（m' 与 e 是“存在”给出的量）。
"""
import sys, time
from math import gcd, factorial, isqrt
sys.set_int_max_str_digits(0)
S = lambda n: n + 1
T0 = time.time()

# ---------------------------------------------------------------- 3.7 Bezout：按 (LNP) 的下降写成循环
def bezout(P, m, trace=None):
    """返回 (g, x, u)，x*P = u*m + g。每一步用证明里的 (x1,u1) 或 (x2,u2)，g 严格下降"""
    Pp, mp = P - 1, m - 1                       # P = S P', m = S m'
    g, x, u = P, 1, 0
    while True:
        assert x * P == u * m + g and g >= 1
        q, r = divmod(P, g)
        if r:
            x, u, g2 = S(q * (x * mp)), q * g + q * (mp * u), r
        else:
            q, r = divmod(m, g)
            if not r: return g, x, u
            x, u, g2 = q * (x * mp) + m, (q * (mp * u) + Pp) + q * g, r
        assert g2 < g
        g = g2
def mu(d, i): return S(S(i) * d)
def rem(c, m): return c % m
def beta(c, d, i): return rem(c, mu(d, i))

n = 0
for P in range(1, 41):
    for m in range(1, 41):
        g, x, u = bezout(P, m); n += 1
        assert g == gcd(P, m)                   # 互素时 g = 1
print('(Bez) descent: %d pairs P,m <= 40, final g = gcd in every case' % n)

# ---------------------------------------------------------------- 3.9 模数互素，以及整除条件不能去掉
n = 0
for k in range(0, 7):
    D0 = factorial(k)
    for D in (D0, 2 * D0, 3 * D0, 5 * D0, 7 * D0):
        for j in range(k + 1):
            for i in range(j):
                assert gcd(mu(D, i), mu(D, j)) == 1; n += 1
print('(Cop) %d pairs coprime; without the divisibility hypothesis: gcd(mu(1,0), mu(1,2)) = %d' % (n, gcd(mu(1, 0), mu(1, 2))))

# ---------------------------------------------------------------- 3.10 中国剩余定理的一步
def crt_t(c0, P, m, r):
    g, x, u = bezout(P, m); assert g == 1
    r0 = c0 % m; e = m - r0                     # r0 + e = m
    q = c0 // m; t = x * (r + e)
    assert c0 + t * P == S(q + (r + e) * u) * m + r
    return t
n = 0
for P in range(1, 16):
    for m in range(1, 16):
        if gcd(P, m) == 1:
            for c0 in range(0, 2 * m + 1):
                for r in range(m):
                    assert rem(c0 + crt_t(c0, P, m, r) * P, m) == r; n += 1
print('(CRT) %d cases' % n)

# ---------------------------------------------------------------- 3.11 β 延长：D0 由 (CM) 的归纳，D := D0*S(c+w)，逐个编码
def CM(n):
    D0 = 1
    for j in range(n): D0 = D0 * S(j)
    return D0
def SE(c, d, k, w, small=False):
    """返回 (c', d')；small=True 时把每步的 C 取成最小代表（只为第 5 项减小数字，不是证明里的写法）"""
    D = CM(S(k)) * S(c + w)
    val = [beta(c, d, i) for i in range(k + 1)] + [w]
    C, P = 0, 1
    for j in range(S(k) + 1):
        M = mu(D, j)
        assert val[j] <= c + w < M and gcd(P, M) == 1
        C, P2 = C + crt_t(C, P, M, val[j]) * P, P * M
        P = P2
        if small: C %= P
        for i in range(j + 1): assert rem(C, mu(D, i)) == val[i] and P % mu(D, i) == 0
    return C, D
n = 0
for c in range(0, 30):
    for d in range(0, 5):
        for k in range(0, 3):
            for w in range(0, 5):
                c1, d1 = SE(c, d, k, w); n += 1
                for i in range(k + 1): assert beta(c1, d1, i) == beta(c, d, i)
                assert beta(c1, d1, S(k)) == w
print('(SE) %d quadruples (c<30, d<5, k<=2, w<5): old values kept, new value w; built exactly as in the proof' % n)
for c, d, k, w in ((123, 7, 5, 9), (1000, 3, 6, 50), (99999, 11, 4, 12345)):
    c1, d1 = SE(c, d, k, w)
    assert all(beta(c1, d1, i) == beta(c, d, i) for i in range(k + 1)) and beta(c1, d1, S(k)) == w
print('(SE) three larger cases with k = 5, 6, 4 also correct')

# ---------------------------------------------------------------- 五个函数（原文 9.1 的递归式）
cnd = lambda b, x, y: x if b else y
def table(g0, step, n):
    v = [g0]
    for u in range(n): v.append(step(u, v[-1]))
    return v
def pw(a, k): return a ** k
def g_pw(a): return (1, lambda u, v: v * a)
g_fact = (1, lambda u, v: v * S(u))
def g_A(e): return (1, lambda u, v: S(u) * v + pw(e, S(u)))
g_isq = (0, lambda u, v: cnd(S(v) * S(v) <= S(u), S(v), v))
g_bl = (0, lambda u, v: cnd(pw(2, v) <= S(u), S(v), v))
graphs = {'pw(2)': g_pw(2), 'pw(3)': g_pw(3), 'fact': g_fact, 'A(2)': g_A(2), 'A(3)': g_A(3), 'isq': g_isq, 'bl': g_bl}
isqT, blT = table(*g_isq, 3000), table(*g_bl, 3000)
assert all(isqT[k] == isqrt(k) and blT[k] == k.bit_length() for k in range(3001))
for e in range(6):
    A = table(*g_A(e), 25)
    assert all(A[N] == sum(e ** j * (factorial(N) // factorial(j)) for j in range(N + 1)) for N in range(26))
print('recursions: isq = floor sqrt and bl = bit length for k <= 3000; A(e,N) = sum e^j N!/j! for e<=5, N<=25')

# ---------------------------------------------------------------- 3.12 (INI)(EXT)：从码 (g0,g0) 出发反复延长
def is_code(c, d, k, y, g0, step):
    """Gr^ar 的三个合取项；Bt 的值唯一，所以 ∀w∀w' 只要看 β 的值。St(u,w,w') 是 w' = step(u,w)"""
    return beta(c, d, 0) == g0 and beta(c, d, k) == y and all(beta(c, d, S(u)) == step(u, beta(c, d, u)) for u in range(k))
for name, (g0, step) in graphs.items():
    c, d = g0, g0; v = table(g0, step, 5)
    assert is_code(c, d, 0, g0, g0, step)
    for u in range(5):
        c, d = SE(c, d, u, v[u + 1], small=True)
        assert is_code(c, d, S(u), v[u + 1], g0, step)
        assert not is_code(c, d, S(u), v[u + 1] + 1, g0, step)
    print('  %-6s codes for k = 0..5 by repeated extension: ok (last code has %d digits); wrong final value refused' % (name, len(str(c))))

# ---------------------------------------------------------------- 第 8 节：沿码归纳的语义内容，对全部小 (c,d) 穷举
n = 0; hit = [0] * 5
for name, (g0, step) in graphs.items():
    v = table(g0, step, 4)
    for d in range(0, 13):
        for c in range(0, 1200):
            for k in range(0, 5):
                n += 1
                if beta(c, d, 0) == g0 and all(beta(c, d, S(u)) == step(u, beta(c, d, u)) for u in range(k)):
                    hit[k] += 1; assert beta(c, d, k) == v[k]
print('positive direction: %d triples (c<1200, d<13, k<=4, 7 graphs); codes found for k=0..4: %s; each has final value G(k)' % (n, hit))
def md(m, c):
    r = 0
    for _ in range(c): r = cnd(S(r) == m, 0, S(r))
    return r
assert all(md(m, c) == c % m for m in range(1, 40) for c in range(0, 200))
print('md recursion = remainder for 1 <= m < 40, c < 200')

# ---------------------------------------------------------------- R_ar(m) 的见证
def parts(m):
    i, b = isqT[m], blT[m]; e = m + i * (b * b); N = e + e
    f = factorial(N); r = table(*g_A(e), N)[N]
    l = 1
    for j in range(1, m + 1): l = l * j // gcd(l, j)
    return i, b, e, f, r, l
i, b, e, f, r, l = parts(1)
assert (i, b, e, f, r, l) == (1, 1, 2, 24, 168, 1)
ok = [m for m in range(1, 41) if (lambda p: p[3] * p[5] <= p[4])(parts(m))]
assert ok == list(range(1, 41))
print('R(1): i=1 b=1 e=2 f=24 r=168 l=1; inequality f*lcm <= r holds for m = 1..40')
print('seconds', round(time.time() - T0, 1))
