#!/usr/bin/env python3
"""Second reader (note tribonacci-periodic-limit-gaps.md, Section 6.4): own decision of every string with |N(2 nu-1)| <= 10^6, all M >= 0.
This program writes the constants and the input for tribonacci-periodic-limit-gaps-second-reader-all-strings.c and afterwards settles the strings which that
program leaves open, with 640-bit integers.

usage: tribonacci-periodic-limit-gaps-second-reader-all-strings.py input STRINGS [LIMIT] > INPUT
       (the compiled C program) < INPUT > OUTPUT
       tribonacci-periodic-limit-gaps-second-reader-all-strings.py check STRINGS OUTPUT
STRINGS is written by tribonacci-periodic-limit-gaps-second-reader-strings.py; LIMIT keeps only its first LIMIT lines (for a quick test).
Reads STRINGS and OUTPUT, writes only to standard output; standard library only."""
import os, sys, time
sys.dont_write_bytecode = True
os.environ["FXP"]="640"          # more bits for the few strings with very large t
from decimal import Decimal, getcontext
import tribonacci_periodic_limit_gaps_second_reader_fx as fx
from tribonacci_periodic_limit_gaps_second_reader_fx import P,ONE,IB,IB2,IB3
getcontext().prec=60; t0=time.time()
def c128(x):                      # x integer in units 2^-P -> floor in units 2^-128
    q=x>>(P-128); assert 0<=q<1<<128; return f"{q>>64:x} {q&((1<<64)-1):x}"
T=[1,2,4]
while len(T)<80: T.append(sum(T[-3:]))
BB=ONE*ONE//IB
# G = g/(f.g), g = (1, beta-1, 1/beta)
g=(ONE,BB-ONE,IB); fg=(IB*g[0]+IB2*g[1]+IB3*g[2])>>P; G=[x*ONE//fg for x in g]
L=[c128(IB),c128(IB2)]
MD=16
for M in range(MD+1):
    s=ONE
    for _ in range(4*M): s=s*IB>>P
    for k in range(3): L.append(c128(s*T[4*M+k]>>3))
s=G[0]
for k in range(3): L.append(c128(s>>3)); s=s*BB>>P
dec=lambda x:format(Decimal(x)/Decimal(ONE),".30g")
L.append(" ".join([dec(IB)]+[dec(x) for x in G])); v=(1,1,1)
for M in range(MD):
    L.append(" ".join(map(str,v)))
    for _ in range(4): v=(v[0]+v[1],v[0]+v[2],v[0])
rows=[l.split() for l in open(sys.argv[2])]; lim=int(sys.argv[3]) if sys.argv[1]=="input" and len(sys.argv)>3 else None
if lim: rows=rows[:lim]
inp="\n".join(L)+"\n"+"\n".join(" ".join(r[:3]) for r in rows)+"\n"
if sys.argv[1]=="input": sys.stdout.write(inp); sys.exit(0)
out=open(sys.argv[3]).read(); print(out,end="")
# the strings the 80-bit program leaves open: the same test on integers with 640 bits
import tribonacci_periodic_limit_gaps_second_reader_chat as chat
from fractions import Fraction as Q
from math import isqrt
def Si4(v):
    for _ in range(4): v=(v[2],v[0]-v[2],v[1]-v[2])
    return v
def fallback(x,y,z,M=17,h=5):
    """interval for t at level 4(M-5), valid for every M >= 17, and Lemma 3"""
    v=(x+y,x+z,x); w=v
    for _ in range(M): w=Si4(w)
    m=tuple((c+1)//2 for c in w); NU,D=chat.phases(m); N=len(D)-2; s=abs(D[N][0])+D[N][1]+abs(D[N+1][0])+D[N+1][1]
    A,B,C=(IB,0,14*s+1),(IB2,0,16*s+3),(IB3,0,25*s+4); lev=4*(M-h); tw=1
    ib=ONE
    for _ in range(6*M): ib=ib*IB>>P                        # beta^{-6M}
    ex=2*ib                                                  # 1.26 beta^{-6M-j/2} <= 2 beta^{-6M} beta^{-j/2}; beta^{10} covers j >= -20
    b10=ONE
    for _ in range(10): b10=b10*BB>>P
    ex=ex*b10>>P
    for n in range(N-1,lev-1,-1):
        d,ed=D[n]; c,sn=fx.cossin2pi(d%ONE); eu=2*fx.CSERR+((fx.TWOPI+1)*ed>>P)+5+ex
        ur=IB*c>>P; ui=IB*sn>>P; sr=A[0]+B[0]+C[0]; si=A[1]+B[1]+C[1]; rs=A[2]+B[2]+C[2]
        A,B,C=(IB*sr>>P,IB*si>>P,((IB+1)*rs>>P)+(abs(sr)+abs(si)>>P)+4),((ur*A[0]-ui*A[1])>>P,(ur*A[1]+ui*A[0])>>P,((IB+1)*A[2]>>P)+((abs(A[0])+abs(A[1])+A[2])*eu>>P)+4),((ur*B[0]-ui*B[1])>>P,(ur*B[1]+ui*B[0])>>P,((IB+1)*B[2]>>P)+((abs(B[0])+abs(B[1])+B[2])*eu>>P)+4)
    mu=v[0]*IB+v[1]*IB2+v[2]*IB3; assert 0<mu<ONE
    # delta_a = (1/2) mu beta^{-4M}(S^lev 1)_a
    q=ONE
    for _ in range(4*M): q=q*IB>>P
    Z=[]
    for X,a in ((B,1),(C,2)):
        da=(mu*q>>P)*chat.TT[lev][a]//4                      # delta_a/2 in turns
        c,sn=fx.cossin2pi(da); e=2*fx.CSERR+ex+(1<<(P-300)); Z.append(((c*X[0]-sn*X[1])>>P,(c*X[1]+sn*X[0])>>P,X[2]+((abs(X[0])+abs(X[1])+X[2])*e>>P)+4))
    (b0,b1,rb),(c0,c1,rc)=Z; nc=c0*c0+c1*c1; ac=isqrt(nc)
    if ac<=4*rc: return None
    t=Q(-(b0*c0+b1*c1),nc); et=Q(rb,ac-rc)+(abs(t)+1)*Q(rc,ac-rc)
    sg=Q(101,100)*(Q(1788,1000)*Q(mu,ONE)*Q(IB+1,ONE)**(4*h))**2; hi=t+et; lo=(t-et)*(1-sg)
    if hi<0: return float(t),float(et),True
    assert hi*sg<1; hi=hi/(1-hi*sg); e=2*int(hi//2); return float(t),float(et),(e<2 or e<lo)
left=[l.split() for l in out.splitlines() if l.startswith("UNDECIDED")]; fin=0
if len(left)<=200:
    a=fallback(1,0,-2); assert abs(a[0]+8.79401881)<1e-6, a      # string of (0,-1), t from the 80-bit run and the table of tribonacci-periodic-limit-gaps-norm-strings.py
    for l in left:
        x,y,z=map(int,l[1:4]); assert l[4].startswith("M>="); f=fallback(x,y,z); good=f is not None and f[2]; fin+=good
        print(f"   640-bit integers: (a,b) = ({y//2},{z//2}): t = {f[0]:.7f} +- {f[1]:.1e}: {'no even integer in the interval of Lemma 3' if good else 'STILL OPEN'}")
ok=fin==len(left) and f"strings {len(rows)}, undecided {len(left)};" in out
print("RESULT:","as stated" if ok else "FAILED"); sys.exit(0 if ok else 1)
