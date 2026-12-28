#!/usr/bin/env python3
"""Strict two-sided bounds for |c(nu)|, the Fourier coefficient of the hopping exponents of the Tribonacci chain
(note tribonacci-periodic-limit-gaps.md, Sections 4.1 to 4.3).

  c(nu) = lim (1/N) sum_{j<N} k(W_j) e(nu j),   W = ABACABA...,  k = (2,1,0) on (A,B,C),  e(t) = exp(2 pi i t).

Label (a,b) != (0,0):  nu = frac(a/beta + b/beta^2).  All arithmetic is ball arithmetic (python-flint).
  D_n   = 2 Re(g alpha^n),  g = l_A(alpha) (nu - nu')         (phase of sigma^n(A): e(nu T_n) = e(D_n))
  v_n   = block sums over sigma^n(A), sigma^n(B), sigma^n(C):
          v_{n+1} = (v_A + u v_B, v_A + u v_C, v_A),  u = e(D_n),  v_0 = (k_A,k_B,k_C)
  m_n   = beta^-n (v_A/beta + v_B/beta^2 + v_C/beta^3)
  tail bound (Theorem 2):  |c - m_n| <= 2 pi S_n * beta^-n (|v_A|/beta + |v_B|/beta^2 + |v_C|/beta^3),
          S_n = sum_{i>=n} |D_i| <= 2|g| |alpha|^n / (1-|alpha|).

usage: tribonacci_periodic_limit_gaps_chat_bounds.py R [TABLE]    all labels with |a|,|b| <= R; writes them to TABLE if a path is given
       tribonacci_periodic_limit_gaps_chat_bounds.py label a b    one label, about 40 digits
       tribonacci_periodic_limit_gaps_chat_bounds.py control R    weights (1,1,1) instead of (2,1,0): c must be 0
Reads no file.  Other programs of this note import it."""
import sys, time, math
from flint import arb, acb, ctx, fmpz, fmpz_poly

PREC = 192
ctx.prec = PREC

def constants():
    s33 = arb(33).sqrt()
    third = arb(1) / 3
    beta = (1 + (19 + 3 * s33).root(3) + (19 - 3 * s33).root(3)) / 3
    # certify: the ball contains the real root of x^3-x^2-x-1 (sign change at the ends)
    p = lambda x: ((x - 1) * x - 1) * x - 1
    lo, hi = beta.lower(), beta.upper()
    assert p(arb(lo)) < 0 and p(arb(hi)) > 0
    re = (1 - beta) / 2
    im = (1 / beta - re * re).sqrt()
    alpha = acb(re, im)
    q = p(alpha)
    assert q.real.contains(0) and q.imag.contains(0)
    # l_A(alpha): coefficient of alpha^n in T_n = |sigma^n(A)|
    ia = 1 / alpha
    lA = 1 / (2 * ia - ia**2 + ia**4)
    return beta, alpha, lA

BETA, ALPHA, LA = constants()
IB, IB2 = 1 / BETA, 1 / BETA**2
IB3 = 1 / BETA**3
IA, IA2 = 1 / ALPHA, 1 / ALPHA**2
ABSA = (1 / BETA).sqrt()
TWO_PI = 2 * arb.pi()
F = (IB, IB2, IB3)

def self_test():
    # T_n = 2 Re(l_A(alpha) alpha^n) + l_A(beta) beta^n  for the first 40 levels, exactly rounded
    lb = 1 / (2 * IB - IB**2 + IB**4)
    T = [1, 2, 4]
    while len(T) < 40:
        T.append(T[-1] + T[-2] + T[-3])
    an, bn = acb(1), arb(1)
    for t in T:
        v = lb * bn + 2 * (LA * an).real
        assert v.contains(t) and v.rad() < arb(2) ** (-60)
        an *= ALPHA; bn *= BETA
    return True

def bounds(a, b, k=(2, 1, 0), rel=arb(10) ** (-15), nmin=8, nmax=600):
    """returns (n, ball for c) with the tail included; stops when tail <= rel*|m_n| or n = nmax"""
    nu = a * IB + b * IB2                       # not reduced; integer shifts do not matter
    g = LA * (nu - (a * IA + b * IA2))
    ag = abs(g)
    vA, vB, vC = acb(k[0]), acb(k[1]), acb(k[2])
    x = g                                       # g alpha^n
    scale = arb(1)                              # beta^-n
    ta = 2 * ag / (1 - ABSA)                    # bound for S_n
    n = 0
    while True:
        if n >= nmin and n % 4 == 0:
            m = scale * (F[0] * vA + F[1] * vB + F[2] * vC)
            w = scale * (F[0] * abs(vA) + F[1] * abs(vB) + F[2] * abs(vC))
            tail = TWO_PI * ta * w
            if tail < rel * abs(m) or n >= nmax:
                r = arb(0, tail.upper())
                return n, m, tail, m + acb(r, r)
        d = 2 * x.real                          # D_n
        e = acb((2 * d).cos_pi(), (2 * d).sin_pi())   # e(D_n)
        vA, vB, vC = vA + e * vB, vA + e * vC, vA
        x *= ALPHA
        scale *= IB
        ta *= ABSA
        n += 1

def fmt(x, d=12):
    return arb(x).str(d, radius=False)          # rounded to nearest, for display only

def outward(x, d, up):
    """end point x (an exact ball) as a decimal string with d significant digits, rounded outwards:
    the printed number is >= x if up, <= x otherwise; integer arithmetic only"""
    man, ex = x.man_exp(); man, ex = int(man), int(ex)
    if man == 0: return "0"
    if man < 0: return "-" + outward(-x, d, not up)
    num, den = (man << ex, 1) if ex >= 0 else (man, 1 << -ex)
    k = d - 1 - math.floor(math.log10(num) - math.log10(den))
    while True:
        q, r = divmod(num * 10**k, den) if k >= 0 else divmod(num, den * 10**(-k))
        if q >= 10**d: k -= 1
        elif q < 10**(d - 1): k += 1
        else: break
    if up and r: q += 1
    if q == 10**d: q, k = q // 10, k - 1
    s = str(q); e = d - 1 - k
    return f"{s[0]}.{s[1:]}e{e:d}"

def nu_float(a, b):
    v = a * IB + b * IB2
    return v - v.floor()

def main():
    self_test()
    if len(sys.argv) > 1 and sys.argv[1] == "label":
        a, b = int(sys.argv[2]), int(sys.argv[3])
        n, m, tail, c = bounds(a, b, rel=arb(10) ** (-40))
        print("nu =", nu_float(a, b).str(30), " level", n)
        print("c  =", c.str(45)); print("|c| =", abs(c).str(45)); print("2|c| =", (2 * abs(c)).str(45))
        ok = abs(c) > 0; print("RESULT:", "|c| > 0" if ok else "NOT DECIDED"); sys.exit(0 if ok else 1)
    if len(sys.argv) > 1 and sys.argv[1] == "control":
        R = int(sys.argv[2]); worst = arb(0); cnt = 0
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                if (a, b) == (0, 0): continue
                n, m, tail, c = bounds(a, b, k=(1, 1, 1), nmax=200)
                up = (abs(m) + tail).upper()
                assert c.real.contains(0) and c.imag.contains(0)
                worst = max(worst, arb(up)); cnt += 1
        print(f"control k=(1,1,1): {cnt} labels, every enclosure contains 0, every upper bound <= {outward(worst,3,True)}")
        print("RESULT: every enclosure contains 0"); return
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    out = open(sys.argv[2], "w") if len(sys.argv) > 2 else None
    t0 = time.time()
    total = 0; positive = 0; best = None; nmax_used = 0
    if out: out.write("a\tb\tnu\tlower\tupper\tlevel\n")
    for a in range(0, R + 1):
        for b in range(-R, R + 1):
            if a == 0 and b <= 0: continue        # (-a,-b) gives the complex conjugate
            n, m, tail, c = bounds(a, b)
            lo = (abs(m) - tail).lower(); hi = (abs(m) + tail).upper()
            total += 2; nmax_used = max(nmax_used, n)
            if lo > 0: positive += 2
            else: print("NOT DECIDED", a, b, lo, hi)
            if best is None or arb(lo) < best[0]: best = (arb(lo), arb(hi), a, b)
            if out: out.write(f"{a}\t{b}\t{fmt(nu_float(a,b),12)}\t{outward(arb(lo),15,False)}\t{outward(arb(hi),15,True)}\t{n}\n")
    if out: out.close()
    print(f"labels with |a|,|b| <= {R}: {total}  (expected (2R+1)^2-1 = {(2*R+1)**2-1})")
    print(f"strict lower bound > 0 for {positive} of them; largest level used {nmax_used}")
    lo, hi, a, b = best
    print(f"smallest |c|: labels +-({a},{b}), nu = {fmt(nu_float(a,b),12)} and {fmt(1-nu_float(a,b),12)}, {outward(lo,12,False)} <= |c| <= {outward(hi,12,True)}")
    print(f"time {time.time()-t0:.1f} s")
    print("RESULT:", "every |c| > 0" if positive == total else "SOME LABELS NOT DECIDED"); sys.exit(0 if positive == total else 1)

if __name__ == "__main__":
    main()
