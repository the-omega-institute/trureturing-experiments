#!/usr/bin/env python3
"""Second reader (note tribonacci-periodic-limit-gaps.md, Section 4.4): all labels |a|,|b| <= 10^4 by an own scan
(derivation and rounding constants in tribonacci-periodic-limit-gaps-second-reader-full-scan.c); the labels it leaves open, and all labels with |c| < 5e-14,
are recomputed with the 384-bit enclosure tribonacci_periodic_limit_gaps_second_reader_chat.py.

usage: tribonacci-periodic-limit-gaps-second-reader-full-scan.py input R LIMIT > INPUT       (R = 40, LIMIT = 1e9  and  R = 10000, LIMIT = 5e-14)
       (the compiled C program) < INPUT > OUTPUT
       tribonacci-periodic-limit-gaps-second-reader-full-scan.py check OUTPUT40 OUTPUT10000 [SCAN]
SCAN is the output of tribonacci-periodic-limit-gaps-chat-scan.c 10000 0 10000 4e-14; with it, the two lists of labels below 4e-14 are compared.
Reads the files named, writes only to standard output; standard library only."""
import math, time, re, sys
sys.dont_write_bytecode = True
from fractions import Fraction as Q
import tribonacci_periodic_limit_gaps_second_reader_fx as fx, tribonacci_periodic_limit_gaps_second_reader_chat as chat
from tribonacci_periodic_limit_gaps_second_reader_fx import ONE,IB,IB2,IB3
t0=time.time(); bad=0; N=64
S=[[1,1,0],[1,0,1],[1,0,0]]
mul=lambda v: tuple(sum(S[i][j]*v[j] for j in range(3)) for i in range(3))
T,A,B=(1,1,1),(1,0,0),(0,1,0); al=[];ga=[]
for n in range(N+2):
    al.append(T[0]*IB-A[0]*ONE); ga.append(T[0]*IB2-B[0]*ONE); T,A,B=mul(T),mul(A),mul(B)     # units 2^-P, errors <= T_n and 3 T_n units (T_65 < 2^60: below 2^-320)
assert T[0]<2**62
ib,ib2,ib3=IB/ONE,IB2/ONE,IB3/ONE; b=1/ib; gB,gC=b-1,ib
# constants of the text, checked numerically (all with room): S g = beta g; C1 = (f_A g_B + f_B g_C)/beta <= 0.3355; sum of |D_i| <= 6.29(|D_n|+|D_{n+1}|); kappa
assert abs(1+gB-b)<1e-12 and abs(1+gC-b*gB)<1e-12 and abs(1-b*gC)<1e-12
C1=(ib*gB+ib2*gC)*ib; mn=min(( (y*y+(b-1)*y+1/b) for y in [i/1000-5 for i in range(10000)])); geo=1/math.sqrt(1/b-(b-1)**2/4)/(1-b**-.5)
u=2.0**-53; e2=2*8.1e-17+(1+2**.5)*u; k3=e2+(1+2**.5)*u
kap=(ib*(k3*gB+3*u*(1+gB)), ib*(k3*gC+3*u*(1+gC))/gB, 2*u*ib/gC)
if sys.argv[1]=="check": print(f"constants: C1 = {C1:.5f} (0.3355), min of the form D_(n+1)^2+(beta-1)D_(n+1)D_n+D_n^2/beta at D_n = 1: {mn:.5f}, sum constant {geo:.4f} (6.29), kappa needed {kap[0]:.3e} {kap[1]:.3e} {kap[2]:.3e} (7e-16), f.g = {ib+ib2*gB+ib3*gC:.4f} (0.88)")
bad+=C1>0.3355 or geo>6.29 or max(kap)>7e-16 or ib+ib2*gB+ib3*gC>0.88
def scan_input(R,limit):
    tail=0.3355*2*math.pi*6.29*1.0001*R*sum(abs(x[k])/ONE for x in (al,ga) for k in (N,N+1))
    hx=lambda x: (lambda v:f"{v>>64:x} {v&(2**64-1):x}")(((x>>(fx.P-129))+1>>1)%2**128)
    inp=f"{R} {N} {tail!r} {limit!r} {ib!r} {ib2!r} {ib3!r} {1/gB*(1+1e-15)!r} {b*(1+1e-15)!r}\n"+"\n".join(hx(al[n])+" "+hx(ga[n]) for n in range(N))+"\n"
    return tail,inp
if sys.argv[1]=="input": sys.stdout.write(scan_input(int(sys.argv[2]),float(sys.argv[3]))[1]); sys.exit(1 if bad else 0)
def scan(R,limit): return scan_input(R,limit)[0],[l.split() for l in open(sys.argv[2 if R==40 else 3])]
# 1. test on |a|,|b| <= 40: every value and its error bound against the 384-bit enclosure
tail,rows=scan(40,1e9); n=0; w=0
for r in rows:
    if r[0] not in "UL": continue
    _,lo,hi,_=chat.chat(int(r[1]),int(r[2])); v=float(r[3]); n+=1
    if r[0]=="U": bad+=1; continue
    e=v-float(r[4]); d=max(abs(v-lo/ONE),abs(v-hi/ONE)); w=max(w,d/e); bad+=d>e*(1+1e-9)
print(f"1. |a|,|b| <= 40: {n} labels of the half a >= 0, none open; |value - 384-bit value| <= error bound in every case (largest ratio {w:.1e}); tail factor {tail:.2e}"); bad+=n!=3280
# 2. the full range
R=10_000; tail,rows=scan(R,5e-14); s=[r for r in rows if r[0]=="S"][0]; h=[r for r in rows if r[0]=="H"][0][1:]; U=[r for r in rows if r[0]=="U"]; L=[r for r in rows if r[0]=="L"]
print(f"2. |a|,|b| <= {R}: {int(s[1])} labels of one half, i.e. {2*int(s[1])} labels; tail factor {tail:.2e}; proved positive in double precision: {int(s[1])-len(U)}; open: {len(U)}; largest rounding bound E {float(s[7]):.2e}   ({time.time()-t0:.0f} s)",flush=True)
bad+=2*int(s[1])!=(2*R+1)**2-1
print("   number of labels (one half) with 10^-(k+1) < |c| <= 10^-k, k = 0,1,...:"," ".join(h[:17]))
vals=[]
for r in U+L:
    a,b_=int(r[1]),int(r[2]); _,lo,hi,_=chat.chat(a,b_); vals.append((lo,hi,a,b_)); bad+=lo<=0
vals.sort()
print(f"   384-bit enclosures of the {len(U)} open labels and of the {len(L)} further ones below 5e-14: all positive: {all(v[0]>0 for v in vals)}")
print("   smallest:","; ".join(f"({a},{b_}) {chat.dec(lo,13)}" for lo,hi,a,b_ in vals[:12]))
cand=set(); 
for l in (open(sys.argv[4]) if len(sys.argv)>4 else []):
    m=re.match(r"CAND (-?\d+) (-?\d+) ",l)
    if m: cand.add((int(m[1]),int(m[2])))
mine={(a,b_) for lo,hi,a,b_ in vals if hi<4e-14*ONE}
if cand: print(f"   labels with |c| < 4e-14 in my scan: {len(mine)}; candidate list of the first scan: {len(cand)}; mine missing there: {len(mine-cand)}; extra there: {len(cand-mine)}, of which below 4e-14: {sum(chat.chat(*x)[1]<4e-14*ONE for x in cand-mine)}"); bad+=len(sys.argv)>4 and len(mine-cand)>0
bad+=(vals[0][2],vals[0][3])!=(9809,-7622)
print(f"   ({time.time()-t0:.0f} s)"); print("RESULT:","as stated" if not bad else "FAILED"); sys.exit(1 if bad else 0)
