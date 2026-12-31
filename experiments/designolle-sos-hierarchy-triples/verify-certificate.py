"""Exact check of the n=3,k=3 Designolle–Farkas level-three certificate.
Standard-library only; the certificate stores Q(c) triples, c^3=c+2/9.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from pathlib import Path
import json,sys,math
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("certificate.json")
d=json.loads(path.read_text())
assert d["n"]==3
zero=(F(0),)*3;one=(F(1),F(0),F(0));c=(F(0),F(1),F(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scl(a,b):return tuple(b*x for x in a)
def mul(a,b):
    v=[F(0)]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):v[i+j]+=x*y
    for k in (4,3):
        v[k-2]+=v[k]
        v[k-3]+=F(2,9)*v[k]
    return tuple(v[:3])
def rat(x):return (F(x),F(0),F(0))
eta=scl(add(one,c),F(1,3))
h=add(mul(c,c),rat(F(-1,3)))
Z=[[tuple(map(F,x)) for x in r] for r in d["Z"]]
W=[[tuple(map(F,x)) for x in r] for r in d["W"]]
B=[[F(x) for x in r] for r in d["B"]]
assert len(Z)==9 and all(len(r)==9 for r in Z)
assert len(W)==len(B)==53 and all(len(r)==53 for r in W)
def words(types):
    return [()]+[w for l in range(1,4) for w in product(range(len(types)),repeat=l) if all(types[w[i]]!=types[w[i+1]] for i in range(l-1))]
mw=words((0,1,1,2,2))
assert len(mw)==74 and all(len(r)==74 for r in B)
for M in (Z,W):
    assert all(M[i][j]==M[j][i] for i,j in product(range(len(M)),repeat=2))
pp=[]; ids=[]
for i in range(3):
    j,k=[j for j in range(3) if i!=j]
    pp.append({(i,):h,(i,j):c,(i,k):c,(i,j,k):one,(i,k,j):one});ids.append((i,))
for i,j in product(range(3),repeat=2):
    if i!=j:pp.append({(i,j,i):one,(i,):rat(F(-1,3))});ids.append((i,j))
for p in permutations(range(3)):
    m=[ids.index(tuple(p[x] for x in a)) for a in ids]
    assert all(Z[i][j]==Z[m[i]][m[j]] for i,j in product(range(9),repeat=2))
def red(word,types):
    out=[]
    for a in word:
        if out and types[out[-1]]==types[a]:
            if a!=out[-1]:return None
        else:out.append(a)
    return tuple(out)
def poly_add(out,w,a):
    if a!=zero:
        out[w]=add(out.get(w,zero),a)
        if out[w]==zero:del out[w]
# Expand p* Z p in selected letters (one outcome per setting).
G={}
for i,j in product(range(9),repeat=2):
    if Z[i][j]==zero:continue
    for u,x in pp[i].items():
        for v,y in pp[j].items():
            w=red(u[::-1]+v,(0,1,2))
            poly_add(G,w,mul(Z[i][j],mul(x,y)))
# Full normalization: remove missing/singleton settings, sum over them.
normal={}
for word,a in G.items():
    active=set(range(3));w=word
    while True:
        w=red(w,(0,1,2))
        i=next((i for i in active if w.count(i)<=1),None)
        if i is None:break
        if w.count(i)==0:a=scl(a,3)
        w=tuple(x for x in w if x!=i);active.remove(i)
    poly_add(normal,w,a)
assert normal=={():one}
# Marginal after eliminating last outcome of each other setting.
marg={}
for w,a in G.items():
    for b,r in product(range(3),repeat=2):
        qm=[((1+b,),1)] if b<2 else [((),1),((1,),-1),((2,),-1)]
        rm=[((3+r,),1)] if r<2 else [((),1),((3,),-1),((4,),-1)]
        subst=[ [((0,),1)],qm,rm ]
        for entries in product(*(subst[i] for i in w)):
            ww=red(tuple(x for u,z in entries for x in u),(0,1,1,2,2))
            if ww is not None:poly_add(marg,ww,scl(a,math.prod(z for u,z in entries)))
poly_add(marg,(0,),scl(eta,-1))
# Compute residual Gram directly as polynomials, not via exact-generation elimination.
bb=[{w:x for w,x in zip(mw,row) if x} for row in B]
rhs={}
for i,j in product(range(53),repeat=2):
    if W[i][j]==zero:continue
    for u,x in bb[i].items():
        for v,y in bb[j].items():
            w=red(u[::-1]+v,(0,1,1,2,2))
            if w is not None:poly_add(rhs,w,scl(W[i][j],x*y))
assert marg==rhs
# Required contact identities lie in row span of B, checked independently by exact elimination.
piv={}
for row in B:
    v={i:x for i,x in enumerate(row) if x}
    while v:
        i=min(v);a=v[i]
        if i not in piv:
            piv[i]={j:x/a for j,x in v.items()};break
        for j,x in piv[i].items():
            z=v.get(j,F(0))-a*x
            if z:v[j]=z
            else:v.pop(j,None)
assert len(piv)==53
for terms in [{(0,):F(1),():F(-1)}]+[{(0,j,0):F(1),():F(-1,3)} for j in range(1,5)]:
    v={mw.index(w):x for w,x in terms.items()}
    while v:
        i=min(v);a=v[i];assert i in piv
        for j,x in piv[i].items():
            z=v.get(j,F(0))-a*x
            if z:v[j]=z
            else:v.pop(j,None)
print("exact field identity: parent words",len(G),"marginal residual words",len(marg),"contact span rank",len(piv),"five contacts verified",flush=True)
# Outward-rounded fixed-point rational intervals certify both Gram matrices positive definite.
S=10**60
def fl(x):return x.numerator*S//x.denominator
def ce(x):return -fl(-x)
def inter(x):return fl(x),ce(x)
def ia(a,b):return a[0]+b[0],a[1]+b[1]
def isub(a,b):return a[0]-b[1],a[1]-b[0]
def idiv(a,b):
    assert b[0]>0 or b[1]<0
    v=[F(x,y) for x in a for y in b];return fl(min(v)),ce(max(v))
def imul(a,b):
    v=[x*y for x in a for y in b];return min(v)//S,-(-max(v)//S)
def poly(x):return x*x*x-x-F(2,9)
l,h=F(1),F(2)
for _ in range(180):
    m=(l+h)/2
    if poly(m)<0:l=m
    else:h=m
assert poly(l)<0<poly(h)
ci=(fl(l),ce(h))
def entry(a):
    a,b,e=a;return ia(inter(a),imul(ci,ia(inter(b),imul(ci,inter(e)))))
for key,M in (("Z",Z),("W",W)):
    A=[[entry(a) for a in row] for row in M];n=len(A);p=[]
    for i in range(n):
        di=A[i][i];assert di[0]>0,(key,i,di);p.append(di[0])
        for j in range(i+1,n):
            for k in range(j,n):
                A[j][k]=A[k][j]=isub(A[j][k],idiv(imul(A[j][i],A[k][i]),di))
    print(key,n,"interval Schur pivots positive; minimum floor 10^12*pivot",min(p)*10**12//S)
print("PASS: exact universal level-three lower-bound certificate")
