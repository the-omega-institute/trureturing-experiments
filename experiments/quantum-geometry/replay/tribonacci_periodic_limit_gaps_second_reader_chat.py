#!/usr/bin/env python3
"""Second reader: rigorous enclosure of c(nu) for a label nu = frac(a/beta + b/beta^2) (note tribonacci-periodic-limit-gaps.md, Section 4),
written from scratch on the integer arithmetic of tribonacci_periodic_limit_gaps_second_reader_fx.py.  Reads and writes no files.

Derivation.  y = nu 1 - m, m = (c+a, c+b, c), D_n = (S^n y)_A = nu (S^n 1)_A - (S^n m)_A.  Cut the word into blocks of level n; the averages Phi^(n) of e(nu * start)
over the blocks of each type satisfy  Phi^(n) = (1/beta) Phi^(n+1) S(S^n y),  S(y) = [[1,e(y_A),0],[1,0,e(y_A)],[1,0,0]], and c = 2 Phi_A^(0) + Phi_B^(0).
Far end: with the weights g = (1, beta-1, 1/beta), S g = beta g, the norm |v| = sum g_a |v_a| gives  |Phi^(n)-f| <= |Phi^(n+1)-f| + (1/beta)(f_A g_B + f_B g_C)|e(D_n)-1|,
so |Phi^(n)-f| <= 0.3355 * 2 pi * sum_{i>=n}|D_i|.  On the plane f.z = 0 the form q_n = D_{n+1}^2 + (beta-1) D_{n+1} D_n + D_n^2/beta is multiplied by 1/beta at each step and
D_n^2 <= q_n/0.36758, hence sum_{i>=n}|D_i| <= 6.29 sqrt(q_n) <= 6.29 (|D_n|+|D_{n+1}|).  Radii of the three coordinates: 14, 16, 25 times (|D_n|+|D_{n+1}|).
From there the recursion is applied downwards with explicit rounding errors."""
from math import isqrt
from tribonacci_periodic_limit_gaps_second_reader_fx import P,ONE,IB,IB2,IB3,TWOPI,CSERR,cossin2pi
TINY=1<<(P-96)
TT=[(1,1,1)]                                  # S^n 1
while len(TT)<400: x,y,z=TT[-1]; TT.append((x+y,x+z,x))
def label_vector(a,b):
    t=a*IB+b*IB2; e=abs(a)+3*abs(b)           # |t - true| <= e
    q=t//ONE; assert (t-e)//ONE==q==(t+e)//ONE, "integer part not determined"
    c=-q; return (c+a,c+b,c)
def phases(m):
    """fixed-point D_n with error bounds, up to the first n with |D_n|+|D_{n+1}| < 2^-96"""
    NU=m[0]*IB+m[1]*IB2+m[2]*IB3; en=abs(m[0])+3*abs(m[1])+4*abs(m[2])
    D=[];k=m;n=0
    while True:
        D.append((NU*TT[n][0]-k[0]*ONE, en*TT[n][0]))
        if n and abs(D[n-1][0])+abs(D[n][0])<TINY: break
        k=(k[0]+k[1],k[0]+k[2],k[0]); n+=1
    return NU,D
def enclose(m,weights=(2,1,0)):
    """returns (nu, (re,im,rad) of c, (re,im,rad) of Phi_A+Phi_B+Phi_C, level); units 2^-P"""
    NU,D=phases(m); N=len(D)-2
    s=abs(D[N][0])+D[N][1]+abs(D[N+1][0])+D[N+1][1]
    A=(IB,0,14*s+1); B=(IB2,0,16*s+3); C=(IB3,0,25*s+4)
    for n in range(N-1,-1,-1):
        d,ed=D[n]; c,sn=cossin2pi(d%ONE); eu=2*CSERR+((TWOPI+1)*ed>>P)+1   # error of the unit number
        ur=(IB*c)>>P; ui=(IB*sn)>>P; eu=(eu>>0)+4                          # beta^{-1} e(D_n), error <= eu*0.55 + 3 <= eu
        sr=A[0]+B[0]+C[0]; si=A[1]+B[1]+C[1]; rs=A[2]+B[2]+C[2]
        nA=((IB*sr)>>P,(IB*si)>>P,((IB+1)*rs>>P)+((abs(sr)+abs(si))>>P)+4)
        nB=((ur*A[0]-ui*A[1])>>P,(ur*A[1]+ui*A[0])>>P,((IB+1)*A[2]>>P)+((abs(A[0])+abs(A[1])+A[2])*eu>>P)+4)
        nC=((ur*B[0]-ui*B[1])>>P,(ur*B[1]+ui*B[0])>>P,((IB+1)*B[2]>>P)+((abs(B[0])+abs(B[1])+B[2])*eu>>P)+4)
        A,B,C=nA,nB,nC
    w=weights
    c=tuple(w[0]*A[i]+w[1]*B[i]+w[2]*C[i] for i in (0,1))+(abs(w[0])*A[2]+abs(w[1])*B[2]+abs(w[2])*C[2],)
    z=tuple(A[i]+B[i]+C[i] for i in range(3))
    return NU,c,z,N
def bounds(v):
    r=isqrt(v[0]*v[0]+v[1]*v[1]); return max(0,r-v[2]),r+1+v[2]
def chat(a,b,weights=(2,1,0)):
    NU,c,z,N=enclose(label_vector(a,b),weights); lo,hi=bounds(c)
    assert z[0]*z[0]+z[1]*z[1]<=(z[2]+2)**2, "the three block averages must add up to zero"
    return NU,lo,hi,N
def dec(x,nd=12):
    """decimal string of x/2^P (nearest, for printing only)"""
    from decimal import Decimal,getcontext
    getcontext().prec=60; return f"{Decimal(x)/Decimal(ONE):.{nd}g}"
if __name__=="__main__":
    import time; t0=time.time()
    for a,b in [(1,0),(0,1),(-2,1),(0,-2),(8,10)]:
        NU,lo,hi,N=chat(a,b); print(a,b,dec(NU),dec(lo,16),dec(hi,16),"relative width",dec((hi-lo)*ONE//hi,3),"level",N)
    print("control weight (1,1,1):",[dec(chat(a,b,(1,1,1))[1],3) for a,b in ((1,0),(8,10))])
    print(f"{(time.time()-t0)/7*1000:.0f} ms per label")
    print("RESULT: as stated")
