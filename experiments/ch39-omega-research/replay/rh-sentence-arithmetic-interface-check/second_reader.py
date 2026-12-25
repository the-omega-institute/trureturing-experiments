# Independent second-reader check of the arithmetic interface (written from the
# statements, not from the first author's programs).
# 1. (Cop)  moduli 1+(i+1)D pairwise coprime when every 1<=s<=n divides D
# 2. (SE)   beta-extension by the construction D = D0*(c+w+1), incremental CRT
# 3. graph formulas: "is a code" => final value equals the recursion (forward
#    direction), and codes exist (backward direction) for the five recursions
# 4. R(m) with the decoded functions: lcm(1..m) * fact(2e) <= rhsA(e,2e), m<=60
from math import gcd, isqrt, factorial
from itertools import product
import random, sys
ok = True
def need(c, msg):
    global ok
    if not c:
        ok = False
        print("FAIL", msg)

def mu(d, i): return 1 + (i + 1) * d
def beta(c, d, i): return c % mu(d, i)
def lcm(a, b): return a * b // gcd(a, b)

# 1 --------------------------------------------------------------
cnt = 0
for n in range(1, 9):
    L = 1
    for s in range(1, n + 1): L = lcm(L, s)
    for mult in (1, 2, 3, 5, 7, 11):
        D = L * mult
        for i in range(n + 1):
            for j in range(i + 1, n + 1):
                need(gcd(mu(D, i), mu(D, j)) == 1, f"cop n={n} D={D} i={i} j={j}")
                cnt += 1
print("1 coprime pairs checked:", cnt)
need(gcd(mu(1, 0), mu(1, 2)) == 2, "expected failure without divisibility")

# 2 --------------------------------------------------------------
def extend(c, d, k, w):
    # values to encode
    vals = [beta(c, d, i) for i in range(k + 1)] + [w]
    D0 = 1
    for s in range(1, k + 2): D0 *= s          # product, as in the proof of (CM)
    D = D0 * (c + w + 1)
    C, P = 0, 1
    for j, v in enumerate(vals):
        m = mu(D, j)
        need(v < m, "bound")
        need(gcd(P, m) == 1, "coprime P m")
        # find t with (C + t P) % m == v  (the proof gives t = x*(r+e))
        x = pow(P, -1, m)
        r0 = C % m
        t = x * (v + (m - r0))
        need((C + t * P) % m == v, "crt step")
        C, P = C + t * P, P * m
    return C, D
random.seed(7)
cnt = 0
for _ in range(4000):
    c = random.randrange(0, 5000); d = random.randrange(0, 30)
    k = random.randrange(0, 6); w = random.randrange(0, 400)
    C, D = extend(c, d, k, w)
    for i in range(k + 1):
        need(beta(C, D, i) == beta(c, d, i), "old values kept")
    need(beta(C, D, k + 1) == w, "new value")
    cnt += 1
print("2 extensions checked:", cnt)

# 3 --------------------------------------------------------------
def pw(a, k): return a ** k
def rhsA(e, N):
    return sum(e ** j * (factorial(N) // factorial(j)) for j in range(N + 1))
def bl(k):   # number of binary digits, bl(0)=0
    return k.bit_length()
def G_pw(a):   return (1, lambda u, w: w * a)
def G_fact():  return (1, lambda u, w: w * (u + 1))
def G_A(e):    return (1, lambda u, w: (u + 1) * w + e ** (u + 1))
def G_isq():   return (0, lambda u, w: w + 1 if (w + 1) * (w + 1) <= u + 1 else w)
def G_bl():    return (0, lambda u, w: w + 1 if 2 ** w <= u + 1 else w)
def rec(g, k):
    v = g[0]
    for u in range(k): v = g[1](u, v)
    return v
# closed forms
for k in range(0, 400):
    need(rec(G_isq(), k) == isqrt(k), f"isq {k}")
    need(rec(G_bl(), k) == bl(k), f"bl {k}")
for e in range(0, 6):
    for N in range(0, 16):
        need(rec(G_A(e), N) == rhsA(e, N), f"rhsA {e} {N}")
for k in range(0, 20):
    need(rec(G_fact(), k) == factorial(k), "fact")
print("3a recursions match closed forms")
def is_code(g, c, d, k, y):
    if beta(c, d, 0) != g[0] or beta(c, d, k) != y: return False
    for u in range(k):
        if beta(c, d, u + 1) != g[1](u, beta(c, d, u)): return False
    return True
fams = [("pw2", G_pw(2)), ("pw3", G_pw(3)), ("fact", G_fact()), ("A2", G_A(2)),
        ("A3", G_A(3)), ("isq", G_isq()), ("bl", G_bl())]
tot = 0; found = 0
for name, g in fams:
    for k in range(0, 4):
        for c in range(0, 700):
            for d in range(0, 11):
                y = beta(c, d, k)
                tot += 1
                if is_code(g, c, d, k, y):
                    found += 1
                    need(y == rec(g, k), f"forward {name} k={k} c={c} d={d}")
print("3b forward direction: tuples", tot, "codes", found)
# backward: build a code by repeated extension from (g0,g0)
for name, g in fams:
    c, d = g[0], g[0]
    need(beta(c, d, 0) == g[0], "initial code")
    for k in range(0, 5):
        need(is_code(g, c, d, k, rec(g, k)), f"backward {name} k={k}")
        need(not is_code(g, c, d, k, rec(g, k) + 1), "wrong value rejected")
        c, d = extend(c, d, k, g[1](k, rec(g, k)))
print("3c backward direction: codes built up to k=5 for", len(fams), "recursions")

# 4 --------------------------------------------------------------
L = 1
for m in range(1, 61):
    L = lcm(L, m)
    i = isqrt(m); b = bl(m); e = m + i * b * b
    f = factorial(2 * e); r = rhsA(e, 2 * e)
    need(f * L <= r, f"R({m})")
    if m == 1:
        need((i, b, e, f, r) == (1, 1, 2, 24, 168), "R(1) witnesses")
print("4 R(m) holds for 1<=m<=60; R(1) witnesses (1,1,2,24,168)")
print("RESULT:", "all as stated" if ok else "FAILED")
sys.exit(0 if ok else 1)
