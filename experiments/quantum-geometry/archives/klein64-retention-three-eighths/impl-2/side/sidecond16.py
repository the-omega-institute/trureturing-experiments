# Exact-rational side conditions at the right end of each segment (J.5.24 sec. 7, second group; s14 constants).
# Square roots are enclosed by integer square roots at scale 2^-200; L_Q is enclosed from the root formula.
from fractions import Fraction as F
from math import isqrt
SC = 200
def sqrt_lo(q):
    q = F(q); assert q >= 0
    return F(isqrt(q.numerator * 4**SC // q.denominator), 2**SC)
def sqrt_hi(q):
    lo = sqrt_lo(q); return lo if lo * lo == q else lo + F(1, 2**SC)
def LQ_bounds(c):
    c2 = c * c; A = 12 - 21 * c2; B = 48 - 30 * c2
    assert A > 0
    D = B * B + 36 * c2 * A
    return (B + sqrt_lo(D)) / (2 * A) - 4, (B + sqrt_hi(D)) / (2 * A) - 4
def check(name, cbar, b, k=19, g=F(33, 32), ell=4, bs=F(5, 16), h=(F(1, 8), 4, F(1, 4), F(1, 2), F(25, 16))):
    lo, hi = LQ_bounds(cbar)
    LQ = hi                                   # upper bound used for every 'increasing' quantity
    zmax = 4 + LQ; umax = cbar**2 * zmax
    smax = LQ * (1 + umax) / (zmax - bs / b)  # increasing in L_Q
    amax = LQ * (1 + umax) + 3 * umax; sp_max = amax / zmax
    S1 = (b >= F(1, 2), bs <= b, g > 1, ell**2 >= 12, 12 - 21 * cbar**2, 48 - 138 * cbar**2)
    S2 = (2 - g * (1 + 4 * cbar**2), 1 - 4 * g * cbar**2)
    # (S3): b(1-c^2) > k c^3 (1-c)^2 sqrt(4+L_Q)/2 ; with exact-L_Q upper bound and with Fact 2's bound
    rhs = lambda L: k * cbar**3 * (1 - cbar)**2 * sqrt_hi(4 + L) / 2
    LQf2 = 225 * cbar**2 / (48 - 138 * cbar**2)
    S3 = b * (1 - cbar**2) - rhs(LQ); S3f2 = b * (1 - cbar**2) - rhs(LQf2)
    S4p = 1 - cbar**2 * (4 + LQ)
    S5 = all(x > 0 for x in h) and (1 + h[0]).denominator & ((1 + h[0]).denominator - 1) == 0
    oneplusc = 1 / (1 + cbar)
    ok = (all(S1[:4]) and S1[4] > 0 and S1[5] > 0 and S2[0] > 0 and S2[1] > 0 and S3 > 0 and S4p >= 0 and S5
          and smax < F(1, 2) and zmax - bs / b > 0 and oneplusc > F(1, 2) and LQ <= LQf2)
    f = lambda q, n=6: f"{float(q):.{n}f}"
    print(f"{name:4s} cbar={cbar} b={b}: L_Q in [{f(lo,8)},{f(hi,8)}] (Fact2 bound {f(LQf2,5)}), s_max<={f(smax)}, s'_max<={f(sp_max)}, "
          f"zmax-bs/b>={f(zmax-bs/b,5)}, S1 polys {f(S1[4],6)},{f(S1[5],6)}, S2 {f(S2[0],8)},{f(S2[1],8)}, "
          f"S3 l-r>={f(S3,5)} (Fact2 {f(S3f2,5)}), S4' 1-c^2(4+L_Q)>={f(S4p,5)}, 1/(1+c)={f(oneplusc,5)}, S5 {S5} -> {'ok' if ok else 'FAIL'}")
    return ok
segs = [("F", F(139, 400), F(23, 32)), ("G", F(7, 20), F(23, 32)), ("H1", F(71, 200), F(47, 64)), ("H2", F(9, 25), F(47, 64)),
        ("I1", F(73, 200), F(3, 4)), ("I2", F(37, 100), F(3, 4)), ("J1", F(299, 800), F(3, 4)), ("J2", F(3, 8), F(49, 64)),
        ("J*", F(3, 8), F(3, 4))]   # J*: s14 ran J regions 2,3 on [37/100,3/8] with b=3/4
allok = all([check(*s) for s in segs])
print("all side conditions:", "ok" if allok else "FAIL")
# segment coverage and per-c uniqueness of b
ends = [F(139, 400), F(7, 20), F(71, 200), F(9, 25), F(73, 200), F(37, 100), F(299, 800), F(3, 8)]
print("segments contiguous:", all(ends[i] < ends[i + 1] for i in range(len(ends) - 1)), "cover", ends[0], "to", ends[-1])
