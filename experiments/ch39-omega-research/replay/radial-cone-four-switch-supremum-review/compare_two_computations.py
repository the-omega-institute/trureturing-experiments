#!/usr/bin/env python3
"""Second reader, part 3b: the probabilities printed by chain_correlation_enumerate.c (option "dump") against the definition-level
configurations (omega, sigma) of pinned_law_by_rays.py.  The two programs share no code and no method.
Input: dump4.txt, dump5.txt, dump6.txt in this directory, made by   ./ccr 4 random 160 12 dump , ./ccr 5 random 160 11 dump , ./ccr 6 random 60 13 dump
Graphs with more than 15 coordinates are left out (too many configurations for this program).
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, os, re, sys
from fractions import Fraction as Fr
sys.argv = sys.argv[:1]
from pinned_law_by_rays import Graph
OUT = os.path.dirname(os.path.abspath(__file__))
def read(fn):
    G=None
    for l in open(os.path.join(OUT, fn)):
        if l.startswith('G '):
            a,b=l[2:].split('|'); sr=[tuple(map(int,m)) for m in re.findall(r'(\d)(\d):(\d+)\+(\d+)I',a)]; ks=[tuple(map(int,m)) for m in re.findall(r'(\d)->(\d):(\d+)\+(\d+)K',b)]; G=(sr,ks)
        elif l.startswith('V '): yield G,list(map(float,l[2:].split()))
n=0;worst=0;skip=0
for fn,nv in (('dump4.txt',4),('dump5.txt',5),('dump6.txt',6)):
    for (sr,ks),V in read(fn):
        # raw vertices + hosts; contraction for closed weight 0
        par=list(range(nv))
        def f(i):
            while par[i]!=i: i=par[i]
            return i
        for u,v,c,o in sr:
            if c==0:
                x,y=sorted((f(u),f(v))); par[y]=x
        lab={}; at=[lab.setdefault(f(i),len(lab)) for i in range(nv)]; N=len(lab)
        g=Graph.__new__(Graph); g.term=[at[t] for t in range(3)]; g.rc=[(at[u],at[v],c,o) for u,v,c,o in sr if c>0]; g.kd=[]
        for t,v,z,y in ks:
            if z==0: g.kd.append((t,at[v]))
            else: g.kd.append((t,N)); g.rc.append((N,at[v],z,10*y)); N+=1
        g.N=N; g.ne=len(g.rc); g.nk=len(g.kd); g.m=g.ne+g.nk
        if g.m>15: skip+=1; continue
        Z=0;PL=0;A=[0]*3;AB=[0]*3;K1=[0]*3;K2=[0]*3;EN=[0]*3
        for om in itertools.product((0,1),repeat=g.ne):
            cl=g.clusters(om); ent=[[[j for j,(t,v) in enumerate(g.kd) if t==s and v in X] for s in range(3)] for X in cl]
            for si in itertools.product((0,1),repeat=g.nk):
                w=g.weight_formula(om,si,cl); Z+=w; vs=[]
                for X,en in zip(cl,ent):
                    v=tuple(0 if (g.term[s] not in X and not en[s]) else 2 if (g.term[s] in X or any(si[j] for j in en[s][1:])) else 1 for s in range(3))
                    if sum(a>0 for a in v)>=2: vs.append(v)
                nn=sum(2 in v for v in vs); PL+=w*(nn>0); a=[any(min(v)>=1 and v[t]==2 for v in vs) for t in range(3)]
                for t in range(3):
                    if a[t]:
                        A[t]+=w
                        if any(a[s] for s in range(3) if s!=t): AB[t]+=w
                for p,(i,j) in enumerate(((0,1),(0,2),(1,2))):
                    k=sum(sorted(v)==[0,1,2] and v[i]>0 and v[j]>0 for v in vs); EN[p]+=w*k
                    if k and nn==1: K1[p]+=w
                    if k and nn>=2: K2[p]+=w
        mine=[PL]+[x for t in range(3) for x in (A[t],AB[t])]+[x for p in range(3) for x in (K1[p],K2[p],EN[p])]
        d=max(abs(float(Fr(x,Z))-y) for x,y in zip(mine,V)); worst=max(worst,d); n+=1
        if d>1e-12: print('DIFFERENT',fn,sr,ks,[float(Fr(x,Z)) for x in mine],V); break
print(n, 'graphs compared,', skip, 'left out, largest difference of a probability', worst)
print('RESULT: ' + ('as stated' if n >= 300 and worst < 1e-12 else 'FAILED')); sys.exit(0 if n >= 300 and worst < 1e-12 else 1)
