#!/usr/bin/env python3
"""Exact check: one terminal with any number of y>z edges, the other two with at most one each  =>  q < 0.04045.

After the host conversion terminal a has hosts x_1..x_N, terminal b the host y, terminal c the host z.
An open set gives a partition of the marks a,b,c,y,z; every block without a carries a flag
   (none) no host of a inside,   +  kernel (2,1,0) from a,   *  same ray as a      [(2,1,0)^n = (2,1,0) + (2^n-2) I]
All numbers are integers; the multipliers are decimals read from radial-cone-one-multi-host-certificate.json.
usage: radial-cone-one-multi-host-certificate.py [--cert=FILE] [--break=qbar|sign|drop|table|rule]
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, json, os, sys, time
from fractions import Fraction as Fr
import numpy as np
T0=time.time(); HERE=os.path.dirname(os.path.abspath(__file__))
OPT=dict(a[2:].split('=') for a in sys.argv[1:] if a.startswith('--')); BREAK=OPT.get('break')
OK=True
def check(name,cond):
    global OK; OK=OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ')+name,flush=True)
D=json.load(open(OPT.get('cert',os.path.join(HERE,'radial-cone-one-multi-host-certificate.json'))))
QBAR=Fr(D['bound']); LAM,MM=Fr(1,25),Fr(1,100)
if BREAK=='qbar': QBAR=Fr('0.0404')
if BREAK=='table': LAM=Fr(39,1000)
MARKS='abcyz'; PAIR=[('a','b'),('a','c'),('b','c')]
# ------------------------------------------------------------------ patterns
def partitions(l):
    if not l: yield []; return
    for p in partitions(l[1:]):
        yield [[l[0]]]+p
        for i in range(len(p)): yield p[:i]+[[l[0]]+p[i]]+p[i+1:]
def text(blocks): return '|'.join(''.join(sorted(b))+f for b,f in sorted(blocks,key=lambda u:min(u[0])))
PAT={}
for p in partitions(list(MARKS)):
    home=[b for b in p if 'a' in b][0]; rest=[b for b in p if 'a' not in b]
    for fl in itertools.product(('','+','*'),repeat=len(rest)):
        bl=[(''.join(sorted(home)),'')]+[(''.join(sorted(b)),f) for b,f in zip(rest,fl)]; PAT[text(bl)]=bl
NAMES=sorted(PAT); IX={n:i for i,n in enumerate(NAMES)}; N=len(NAMES)
SW=str.maketrans('bcyz','cbzy'); MIR=[IX[text([(''.join(sorted(b.translate(SW))),f) for b,f in PAT[n]])] for n in NAMES]
check('%d patterns, the exchange b<->c, y<->z permutes them'%N,sorted(MIR)==list(range(N)) and N==sum(s*3**(k-1) for k,s in ((1,1),(2,15),(3,25),(4,10),(5,1))))
# ------------------------------------------------------------------ masses and terminal laws, all rays summed, a at ray 0
co=np.arange(12)//4; EQ=np.eye(12,dtype=np.int64); SAME=(co[:,None]==co[None,:]).astype(np.int64); KK=2*EQ+(1-SAME)
SDIF=SAME-EQ
check('(2,1,0)^n = (2,1,0) + (2^n-2) I for n<=6',all((KK**n==KK+(2**n-2)*EQ).all() for n in range(1,7)))
def table(bl):
    k=len(bl)-1; W=np.ones((12,)*k,dtype=np.int64) if k else np.ones((),dtype=np.int64); g=np.indices((12,)*k) if k else []
    ray={}
    for j,(b,f) in enumerate(bl):
        for m in b: ray[m]=np.zeros((12,)*k,dtype=np.int64) if j==0 else g[j-1]
    for j,(b,f) in enumerate(bl):
        if j and f: W=W*(KK if f=='+' else EQ)[0][g[j-1]]
    return W*KK[ray['b'],ray['y']]*KK[ray['c'],ray['z']],ray
MASS=np.zeros(N,object); NUM=np.zeros((N,7),object)          # numerators times 60000, see below
for n,i in IX.items():
    W,r=table(PAT[n]); m=12*int(W.sum()); MASS[i]=m
    q=12*int((W*SDIF[r['a'],r['b']]*SDIF[r['a'],r['c']]*SDIF[r['b'],r['c']]).sum()); v=[QBAR*m-q]
    s0=[12*int((W*EQ[r[u],r[t]]).sum()) for u,t in PAIR]; s2=[12*int((W*SDIF[r[u],r[t]]).sum()) for u,t in PAIR]
    v+=[a-Fr(b,3)-LAM*m for a,b in zip(s0,s2)]+[Fr(3*(a+b),2)-Fr(m,2)-MM*m for a,b in zip(s0,s2)]
    for t,x in enumerate(v):
        x*=60000
        if x.denominator!=1: raise SystemExit('scale')
        NUM[i,t]=int(x)
check('all masses positive',min(MASS)>0)
# ------------------------------------------------------------------ multipliers l, beta, gamma
SC=1800*10**6; X=np.zeros((N,7),object); seen=set()
for row in D['multipliers']:
    i=IX[row[0]]; l=Fr(row[1]); v=[l]+([-Fr(17,600)*l]*3+[Fr(73,900)*l]*3 if len(row)==2 else [Fr(s) for s in row[2:]])
    w=[v[0],v[2],v[1],v[3],v[5],v[4],v[6]]
    if MIR[i]==i and v!=w: v=[(a+b)/2 for a,b in zip(v,w)]
    for j,u in ((i,v),(MIR[i],w if MIR[i]!=i else v)):
        for t in range(7):
            a=u[t]*2*SC
            if a.denominator!=1: raise SystemExit('scale')
            X[j,t]=int(a)
    seen|={i,MIR[i]}
check('a multiplier for every pattern',len(seen)==N)
check('every l > 0, smallest %.4f'%(min(X[:,0])/(2*SC)),min(X[:,0])>0)
RB,RG=[max(Fr(abs(int(X[i,t])),abs(int(X[i,0]))) for i in range(N) for t in ts) for ts in ((1,2,3),(4,5,6))]
check('without the tables: every |beta| <= 0.18 l (largest ratio %.4f), every |gamma| <= 0.17 l (largest ratio %.4f)'%(RB,RG),RB<=Fr(18,100) and RG<=Fr(17,100))
# ------------------------------------------------------------------ comparison measures: a pinned, ghost edges a - x_i
def join(cl,wiring):
    cl=[set(c) for c in cl]
    for w in wiring:
        hit=[c for c in cl if c&set(w)]; new=set().union(*hit); cl=[c for c in cl if not c&set(w)]+[new]
    return cl
def states(bl,wiring,extra):
    """(weight, cluster of every mark after joining, with ghost edges ; the same without them; clusters holding a or a host)"""
    host=[(set(b),f) for b,f in bl if f]+[({e},'+') for e in extra]      # every + is one ghost edge, open or closed; every * is open
    base=join([set(b) for b,f in bl],wiring); out=[]
    armed=[c for c in base if 'a' in c or any(h&c for h,f in host)]
    free=[h for h,f in host if f=='+']; forced=[h for h,f in host if f=='*']
    for op in itertools.product((0,1),repeat=len(free)):
        hub=set('a').union(*[h for h,o in zip(free,op) if o],*forced); cl=join(base,[hub]); W=1
        for c in cl:
            if 'a' not in c: W*=9 if any(h&c for h in free+forced) else 12
        arm=[c for c in cl if 'a' in c or any(h&c for h in free+forced)]
        out.append((W,cl,base,arm,armed))
    return out
def cl_of(cl,m): return next(c for c in cl if m in c)
def holds(ev,st):
    W,cl,base,arm,armed=st
    if ev[1:]=='=x': return cl_of(cl,ev[0]) in arm
    if ev[1:]=='~x': return cl_of(base,ev[0]) in armed
    return ev[2] in cl_of(cl if ev[1]=='=' else base,ev[0])
def about(ev,m):     # an event that is an increasing function of the cluster of m (ghost edges included)
    return ev[1]=='=' and (ev[0]==m or ev[2]==m)
def legal(q):
    w=q['wiring'].split('|')
    if sorted(''.join(w))!=sorted(MARKS): return False
    if any(not any('a' in b and {'y':'b','z':'c'}[e] in b for b in w) for e in q['extra']): return False
    if q['kind']=='pos': return q['apart']==''
    i,k=q['apart']; E,F=q['events']
    if any(i in b and k in b for b in w) or set(E[0]+E[2])=={i,k} or set(F[0]+F[2])=={i,k}: return False
    if q['kind']=='neg': return about(E,i) and about(F,k)
    return q['kind']=='self' and any(about(E,m) and about(F,m) for m in (i,k))
INE=D['inequalities']
if BREAK=='sign': INE[1]['kind']='neg'; INE[1]['apart']='bc'; INE[1]['events']=['b=x','c=x']
if BREAK=='drop': INE=INE[1:]
if BREAK=='rule': INE[2]['events']=['a=b','a=c']
check('%d inequalities, each of a form covered by the correlation lemma'%len(INE),all(legal(q) for q in INE))
check('every inequality multiplier > 0',all(Fr(q['multiplier'])>0 for q in INE))
U=np.zeros((4,N,len(INE)),object); cache={}
for j,q in enumerate(INE):
    key=(q['wiring'],q['extra'])
    if key not in cache: cache[key]=[states(PAT[n],[set(b) for b in q['wiring'].split('|')],q['extra']) for n in NAMES]
    E,F=q['events']
    for i,sts in enumerate(cache[key]):
        for st in sts:
            if q['apart'] and q['apart'][1] in cl_of(st[1],q['apart'][0]): continue
            e,f=holds(E,st),holds(F,st); U[{(1,1):0,(0,0):1,(1,0):2,(0,1):3}[e,f],i,j]+=st[0]
# ------------------------------------------------------------------ all coefficients of p_P p_P'
LSC=2*SC*60000; MU=np.array([int(Fr(q['multiplier'])*LSC)*(-1 if q['kind']=='neg' else 1) for q in INE],object)
if any(Fr(q['multiplier'])*LSC!=int(Fr(q['multiplier'])*LSC) for q in INE): raise SystemExit('scale')
XM=X*MASS[:,None]; R=XM.dot(NUM.T); R=R+R.T
mir=np.array(MIR)
for s in (np.arange(N),mir):
    a,b,c,d=[u[s] for u in U]; G=(a*MU).dot(b.T)-(c*MU).dot(d.T); R=R-(G+G.T)
S=[[R[i,k],MASS[i]*MASS[k]] for i in range(N) for k in range(i,N)]
low=min(Fr(int(a),int(b)*LSC) for a,b in S)
check('all %d coefficients positive; smallest, per unit of mass, %.4e'%(len(S),float(low)),low>0)
print('       bound %s ; time %d s'%(QBAR,time.time()-T0))
print('RESULT: '+('as stated' if OK else 'FAILED'))
sys.exit(0 if OK else 1)
