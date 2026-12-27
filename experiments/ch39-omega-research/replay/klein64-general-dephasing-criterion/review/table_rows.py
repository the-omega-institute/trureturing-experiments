#!/usr/bin/env python3
"""The rows of the table in section 7 of the note ("leads that still lose"), re-evaluated with my own
7-variable recursion (reduced.py, integers with floor/ceil).  The parameters (c, gamma, p, q, block entry, v2, vB, lead) are
the author's DATA (list TABLE of recheck.py, copied by hand as numbers); no code is shared.
For m >= 6 the author's clump state is the rank-one matrix with all entries b <= 1/G(all-ones), so G(R) <= max(1, G(b J)).
Checks: C >= 0 (3x3 reduction, exact), rho >= 0 (exact), upper bound of G(clump) by outward rounding, first beat with a
slot certainly above 1/2."""
from fractions import Fraction as F
from math import floor
from reduced import orbit, weights
from mpmath import iv, mpf, nstr
iv.dps = 60

ROWS = [
 (2, F(41,50), F(9539,10000), F(1,50), F(9539,500000), (F(25,41), F(1000,1681)), F(1,2**105), F(1,2**108), F(1,2**236)),
 (6, F(14,25), F(3979,5000), F(1,500), F(1,1000), None, F(9,100), F(1,50), F(5,10**11)),
 (10, F(9,20), F(71,100), F(47,5000), F(9,1250), None, F(163,500), F(259,5000), F(6,10**8)),
 (20, F(1,3), F(121,200), F(187,10000), F(133,10000), None, F(37,40), F(15071,100000), F(7,10**6)),
 (30, F(7,25), F(551,1000), F(4,125), F(77,5000), None, F(937,1000), F(10373,50000), F(5,10**5)),
 (50, F(2,9), F(487,1000), F(507,10000), F(229,10000), None, F(118,125), F(9721,50000), F(26,10**5)),
 (100, F(3,20), F(199,500), F(39,500), F(261,10000), None, F(949,1000), F(616,3125), F(87,10**5)),
 (1000, F(1,20), F(9,40), F(73,500), F(179,10000), None, F(941,1000), F(21869,100000), F(13,1000)),
 (10**4, F(1,50), F(1407,10000), F(179,1000), F(43,5000), None, F(118,125), F(49827,250000), F(53,1000)),
 (10**5, F(1,200), F(697,10000), F(207,1000), F(123,50000), None, F(477,500), F(136967,500000), F(103,1000)),
 (10**6, F(1,500), F(437,10000), F(117,500), F(111,100000), None, F(983,1000), F(9343,40000), F(185,1000)),
]

def G_upper(m, c, d, e, beats=70, bits=300):
    """rigorous upper bound of G(clump): (Tr Q^n)^(1/2^n), upward rounding"""
    up = lambda z: -((-z.numerator << bits)//z.denominator)
    D, E = up(d), up(e)
    cn, cd = c.numerator, c.denominator
    ln, w = iv.mpf(0), iv.mpf(1)       # ln of the scale factor taken out so far, weighted by 1/2^n
    for _ in range(beats):
        # Q
        ce = -((-cn*E)//cd)
        D, E = D*D+(m-1)*ce*ce, 2*D*ce+(m-2)*ce*ce      # scale 2^(2 bits)
        w = w/2
        D, E = -((-D) >> bits), -((-E) >> bits)         # scale 2^bits
        # renormalise by a power of two near D
        s = D.bit_length()-bits
        ln = ln + w*s*iv.log(iv.mpf(2))
        if s >= 0: D, E = -((-D) >> s), -((-E) >> s)
        else: D, E = D << -s, E << -s
    return iv.exp(ln+w*iv.log(iv.mpf(m*D)/iv.mpf(2)**bits)).b

def main():
    for m, c, g, p, q, blk, v2, vB, lam in ROWS:
        if blk: d, e = blk
        else:   # largest b on a 1e-13 (1e-9) grid with G(bJ) <= 1 -- recomputed here from my own bound of G(J)
            gJ = G_upper(m, c, F(1), F(1))
            grid = 10**13 if m < 1000 else 10**9
            b = F(floor(mpf(grid)/gJ), grid)
            while G_upper(m, c, b, b) > 1: b -= F(1, grid)
            d = e = b
        U = G_upper(m, c, d, e, 70 if m > 2 else 300, 300 if m > 2 else 500)
        a = 1+lam
        S = (1+(m-1)*c)/m
        psdC = 0 < c < 1 and 0 < p < 1 and 0 < q < 1 and 0 < g < 1 and S-g*g > 0 and (S-g*g)-p*(p*S-g*q)+q*(p*g-q) > 0
        psdR = d >= e > 0 and a-v2*v2-m*vB*vB/(d+(m-1)*e) >= 0
        r = {}
        def stop(t, w):
            for i in (1, 0):
                if w[i][0] > F(1, 2): r['t'] = t; r['w'] = i+1; return True
            return False
        h = orbit((m, c, g, p, q), (a, v2, vB, F(1), F(0), d, e), 300 if m > 2 else 700, 600, stop)
        lead_ok = mpf(U) < mpf(a.numerator)/mpf(a.denominator) if m > 2 else None
        w = h[-1][r['w']-1]
        print(f"{m+2:>8} slots, c={c}: C>=0 {psdC}, rho>=0 {psdR}; G(clump) <= 1 + {nstr(mpf(U)-1, 5)} ; lead over 1: {float(lam):.4g}"
              f"{'' if lead_ok is None else ', a > G(R): '+str(bool(lead_ok))}; beat {r['t']}: slot {r['w']} in [{float(w[0]):.8f}, {float(w[1]):.8f}]")

if __name__ == '__main__':
    main()
