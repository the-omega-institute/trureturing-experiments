#!/usr/bin/env python3
"""Exact check: one terminal (c) meets only edges with y=z, all edges between hidden points have y=z,
the other two terminals meet any number of arbitrary cone edges   =>   q <= 1/24 - L_ab/8 + M_ab/12,
hence q <= 3/80 when the tables are L=1/25, M=1/100.

A. the inequality on the 27 products f_ab f_ac f_bc with f in {(1,0,0), (1,1,1), (2,1,0)}     (exact fractions)
B. the mixture 9/10, 7/400, 33/400 has the three tables and q=3/80: the bound is the best one these products give
C. random graphs of the class, all rays summed in integers: the inequality holds
D. random series-parallel networks of arbitrary cone edges between the terminals: the inequality holds
usage: radial-cone-same-ray-terminal-bound-check.py [--break=bound|class|product]     Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, random, sys
from fractions import Fraction as Fr
import numpy as np
BREAK=next((a[8:] for a in sys.argv[1:] if a.startswith('--break=')),None); OK=True
def check(name,cond):
    global OK; OK=OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ')+name,flush=True)
co=np.arange(12)//4; I=np.eye(12,dtype=np.int64); SAME=(co[:,None]==co[None,:]).astype(np.int64); J=np.ones((12,12),dtype=np.int64); K=2*I+J-SAME; SD=SAME-I
G=np.indices((12,12,12)); A,B,C=G
def stats(W):
    """Z, L_ab*Z, M_ab*Z and the other pairs, q*Z as fractions"""
    Z=Fr(int(W.sum())); out=[Z]
    for u,v in ((A,B),(A,C),(B,C)):
        s0=int((W*I[u,v]).sum()); s2=int((W*SD[u,v]).sum()); out+=[Fr(s0)-Fr(s2,3),Fr(3*(s0+s2),2)-Z/2]
    return out+[Fr(int((W*SD[A,B]*SD[A,C]*SD[B,C]).sum()))]
CONST=Fr(1,24) if BREAK!='bound' else Fr(1,25)
gain=lambda s:CONST*s[0]-s[1]/8+s[2]/12-s[7]
F={'I':I,'J':J,'K':K if BREAK!='product' else SAME}          # the control uses (1,0,1), outside the cone
low=None
for f,g,h in itertools.product('IJK',repeat=3):
    s=stats(F[f][A,B]*F[g][A,C]*F[h][B,C]); v=gain(s)/s[0]; low=v if low is None else min(low,v)
check('27 products: 1/24 - L_ab/8 + M_ab/12 - q >= 0, smallest value %s'%low,low>=0)
check('at L=1/25, M=1/100 the bound is 3/80',CONST-Fr(1,200)+Fr(1,1200)==Fr(3,80))
mix=[(Fr(9,10),J[A,B]),(Fr(7,400),I[A,B]*I[A,C]),(Fr(33,400),K[A,B]*K[A,C]*K[B,C])]; t=[Fr(0)]*8
for w,W in mix:
    s=stats(W); t=[x+w*y/s[0] for x,y in zip(t,s)]
check('9/10 free + 7/400 all equal + 33/400 triangle: tables 1/25, 1/100 for all pairs and q=3/80',t==[1]+[Fr(1,25),Fr(1,100)]*3+[Fr(3,80)])
# ---------------------------------------------------------------- random graphs of the class
rng=random.Random(20261227)
def cone(): i,j,k=rng.choice([0,0,1,2]),rng.choice([0,1,1,2]),rng.choice([0,1,2]); return (i+(j+k==0))*I+j*J+k*K
def rc(): return J+rng.choice([0,0,1,3,9])*I
def law(n,E):
    """n hidden points 3..n+2; E: {(u,v): 12x12 integer matrix}; sums the hidden rays one after the other"""
    L='abcdefgh'; import string
    ops=[];sub=[]
    for (u,v),M in E.items(): ops.append(M.astype(object)); sub.append(L[u]+L[v])
    left=list(zip(ops,sub))
    for h in range(3,3+n):
        inc=[(o,s) for o,s in left if L[h] in s]; left=[(o,s) for o,s in left if L[h] not in s]
        idx=sorted(set(''.join(s for _,s in inc))-{L[h]})
        T=np.ones((12,)*(len(idx)+1),dtype=object); names=idx+[L[h]]; g=np.indices(T.shape)
        for o,s in inc: T=T*o[tuple(g[names.index(x)] for x in s)]
        left.append((T.sum(axis=-1),''.join(idx)))
    W=np.ones((12,12,12),dtype=object)
    for o,s in left: W=W*(o[tuple(G[L.index(x)] for x in s)] if s else o)
    return W
worst=None; cnt=0
for n in (1,1,2,2,2,3,3,3):
    for _ in range(5):
        V=range(3+n); E={}
        for u,v in itertools.combinations(V,2):
            if rng.random()<.25: continue
            special=(u in (0,1)) and v!=2
            if BREAK=='class': special=u<3
            E[(u,v)]=cone() if special else rc()
        s=stats(law(n,E)); v=gain(s)/s[0]; worst=v if worst is None else min(worst,v); cnt+=1
check('%d random graphs of the class: smallest value %.3e'%(cnt,float(worst)),worst>=0)
if BREAK=='class':
    s=stats(law(1,{(0,3):K,(1,3):K,(2,3):K})); check('one hub with three (2,1,0) edges: value %s'%(gain(s)/s[0]),gain(s)>=0)
def sp(d):
    if d==0: return cone()
    X,Y=sp(d-1),sp(rng.randrange(d)); return X.dot(Y) if rng.random()<.5 else X*Y
worst=None
for _ in range(60):
    s=stats(sp(3).astype(object)[A,B]*sp(3).astype(object)[A,C]*sp(3).astype(object)[B,C]); v=gain(s)/s[0]; worst=v if worst is None else min(worst,v)
check('60 random series-parallel networks between the terminals: smallest value %.3e'%float(worst),worst>=0)
print('RESULT: '+('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
