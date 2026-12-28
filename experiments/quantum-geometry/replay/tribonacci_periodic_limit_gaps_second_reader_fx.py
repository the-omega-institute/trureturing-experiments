#!/usr/bin/env python3
"""Second reader: a small rigorous arithmetic on Python integers (no ball-arithmetic library), imported by the other second-reader programs of
the note tribonacci-periodic-limit-gaps.md.
Real numbers are integers in units of 2^-P with an explicit error radius (integer, same unit).  Everything is derived here:
1/beta by an exact sign test, pi by Machin's formula, cos/sin by Taylor series with counted rounding errors.
P = 384 unless the environment variable FXP says otherwise.  Run directly, it tests itself against mpmath.  Reads and writes no files."""
import os
from math import isqrt
P=int(os.environ.get("FXP","384")); ONE=1<<P
def _ib():
    """largest integer r with r^3 + r^2 2^P + r 2^(2P) <= 2^(3P): r/2^P <= 1/beta < (r+1)/2^P because x+x^2+x^3 = 1 at x = 1/beta"""
    f=lambda r: r*r*r+(r*r<<P)+(r<<(2*P))-(1<<(3*P))
    lo,hi=0,ONE
    while hi-lo>1:
        m=(lo+hi)//2
        if f(m)<=0: lo=m
        else: hi=m
    assert f(lo)<=0<f(lo+1); return lo
IB=_ib()                       # 1/beta in [IB, IB+1]
IB2=IB*IB>>P                   # 1/beta^2 in [IB2, IB2+3]:  (IB+1)^2/2^P < IB^2/2^P + 2 IB/2^P + 1 < floor + 1 + 1.1 + 1
IB3=ONE-IB-IB2                 # 1/beta^3 = 1-1/beta-1/beta^2 in [IB3-4, IB3]
def _atan_inv(k):
    """atan(1/k) in units, error < number of terms + 1"""
    t=ONE//k; s=t; n=1; k2=k*k; sg=-1; c=1
    while t:
        t//=k2; n+=2; s+=sg*(t//n); sg=-sg; c+=1
    return s,2*c+2
_a,_ea=_atan_inv(5); _b,_eb=_atan_inv(239)
PI=4*(4*_a-_b); EPI=4*(4*_ea+_eb)                         # |PI - pi 2^P| <= EPI
assert abs(PI-int(3.141592653589793*2**60)*(1<<(P-60)))<(1<<(P-50))
TWOPI=2*PI; ETWOPI=2*EPI
def cossin2pi(t):
    """t integer, |t| <= 2^P: (cos, sin) of 2 pi t/2^P with the bound CSERR on each coordinate"""
    q=(4*t+ONE//2)>>P; r=t-((q*ONE)>>2)                    # |r| <= 1/8 (up to one unit, harmless), exact because 4 | 2^P
    x=(TWOPI*r)>>P                                         # |x - true| <= ETWOPI/8 + 1
    x2=(x*x)>>P
    c=ONE; tm=ONE; k=0
    while tm:
        tm=-((tm*x2)>>P)//((k+1)*(k+2)) if tm>0 else ((-tm*x2)>>P)//((k+1)*(k+2)); k+=2; c+=tm
    s=x; tm=x; k=1
    while tm not in (0,-1):
        u=(abs(tm)*x2>>P)//((k+1)*(k+2)); tm=-u if tm>0 else u; k+=2; s+=tm
        if u==0: break
    q&=3
    return ((c,s),(-s,c),(-c,-s),(s,-c))[q]
# error count for cossin2pi: |x| <= pi/4 + tiny < 0.79.  x has error <= ETWOPI/8+1.  Each Taylor term is obtained from the previous one by one product and
# one division, both rounded towards zero: with e_{j+1} <= e_j x2/((k+1)(k+2)) + (error of x2) + 2 <= e_j/3 + 4 the error of a term is <= 6 units;
# there are fewer than 80 terms (P <= 640) and the truncated rest is < 1 unit.  So the error of each coordinate is <= ETWOPI/8 + 1 + 80*6 + 1.
CSERR=ETWOPI//8+500
# --- complex numbers as (re, im, rad): |true - (re+i im)| <= rad, all integers in units
def cadd(u,v): return (u[0]+v[0],u[1]+v[1],u[2]+v[2])
def cmul_unit(e,v):
    """e = (c,s) approximates a number of modulus 1 with error <= 2 CSERR (Euclidean), v = (re,im,rad)"""
    c,s=e; a,b,r=v
    return ((c*a-s*b)>>P,(c*b+s*a)>>P, r+((abs(a)+abs(b))*(2*CSERR)>>P)+3)
def cabs_bounds(v):
    m=isqrt(v[0]*v[0]+v[1]*v[1]); return max(0,m-v[2]),m+1+v[2]
def scal(x,ex,v):
    """(x +- ex) * v, x >= 0 real"""
    m=abs(v[0])+abs(v[1])+v[2]
    return ((x*v[0])>>P,(x*v[1])>>P,((x+ex)*v[2]>>P)+(ex*m>>P)+3)
def selftest():
    import mpmath as mp
    mp.mp.prec=P+64; b=mp.findroot(lambda x:x**3-x*x-x-1,1.839)
    assert 0<=1/b*2**P-IB<=1 and 0<=1/b**2*2**P-IB2<=3 and 0<=IB3-1/b**3*2**P<=4 and abs(PI-mp.pi*2**P)<=EPI
    import random
    R=random.Random(1); worst=0
    for _ in range(200):
        t=R.randrange(-ONE,ONE); c,s=cossin2pi(t); worst=max(worst,abs(c-mp.cos(2*mp.pi*mp.mpf(t)/ONE)*ONE),abs(s-mp.sin(2*mp.pi*mp.mpf(t)/ONE)*ONE))
    assert worst<CSERR; return float(worst),CSERR
if __name__=="__main__":
    print("bits",P,"; largest error of cos/sin in 200 tests: %.1f units, bound used %d units"%selftest())
    print("RESULT: as stated")
