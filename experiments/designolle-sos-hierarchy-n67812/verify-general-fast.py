"""Exact degree-four lower certificate for n>=5,k=3, standard library only.
The witness is a finite SOS parent averaged over settings, with marginal SOS
averaged over retained-outcome permutations. No SDP, floats, or block decomposition
is used in verification. The polynomial field is Q(c), c^3=(3/n)c+2/n^2.
"""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import product,permutations,combinations_with_replacement
from pathlib import Path
import json,sys,math
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("certificate.json")
d=json.loads(path.read_text());n=d["n"];t=4;assert n>=5
assert d["n"]==n
zero=(F(0),)*3;one=(F(1),F(0),F(0));c=(F(0),F(1),F(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scl(a,b):return tuple(x*b for x in a)
def mul(a,b):
    v=[F(0)]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):v[i+j]+=x*y
    for k in (4,3):
        v[k-2]+=F(3,n)*v[k]
        v[k-3]+=F(2,n*n)*v[k]
    return tuple(v[:3])
eta=scl(add(one,c),F(1,3))
Z=[[tuple(map(F,x)) for x in row] for row in d["Z"]]
W=[[[tuple(map(F,x)) for x in row] for row in M] for M in d["W"]]
assert [len(M) for M in [Z]+W]==[27,62,39,39,25]
for M in [Z]+W:assert all(len(row)==len(M) for row in M) and all(M[i][j]==M[j][i] for i,j in product(range(len(M)),repeat=2))
mt=tuple([0]+[1]*(n-1)+[2]*(n-1))
def words(types):
    out=[()];cur=[()]
    for l in range(1,t+1):
        cur=[w+(a,) for w in cur for a in range(len(types)) if not w or types[w[-1]]!=types[a]]
        out+=cur
    return out
pw=words((0,1,2));mw=words(mt)
assert pw==[tuple(x) for x in d["pwords"]]
assert mw==[tuple(x) for x in d["mwords"]]
PB=[{pw[int(i)]:tuple(map(F,x)) for i,x in col.items()} for col in d["parent"]]
MB=[[{int(i):int(x) for i,x in col.items()} for col in B] for B in d["marginal"]]
assert len(PB)==27 and [len(B) for B in MB]==[62,39,39,25]
dim=d['sector_dims'];assert dim==[1,n-2,n-2,(n-2)**2] # positive averaging weights; no irreducibility hypothesis needed
def reduce_word(w,types):
    out=[]
    for a in w:
        if out and types[out[-1]]==types[a]:
            if a!=out[-1]:return None
        else:out.append(a)
    return tuple(out)
def put(out,w,a):
    if a!=zero:
        v=add(out.get(w,zero),a)
        if v!=zero:out[w]=v
        else:out.pop(w,None)
# Direct selected-parent amplitude Gram expansion.
raw={}
for i,j in product(range(27),repeat=2):
    if Z[i][j]==zero:continue
    for u,x in PB[i].items():
        for v,y in PB[j].items():
            w=reduce_word(u[::-1]+v,(0,1,2))
            put(raw,w,mul(Z[i][j],mul(x,y)))
# Parent polynomial is explicitly averaged over the six setting permutations.
G={}
for w,a in raw.items():
    for p in permutations(range(3)):put(G,tuple(p[i] for i in w),scl(a,F(1,6)))
normal={}
for w,a in G.items():
    active=set(range(3))
    while True:
        w=reduce_word(w,(0,1,2))
        i=next((i for i in active if w.count(i)<=1),None)
        if i is None:break
        if i not in w:a=scl(a,n)
        w=tuple(x for x in w if x!=i);active.remove(i)
    put(normal,w,a)
assert normal=={():one}
# Canonical orbit under arbitrary independent permutations of the four retained
# Q/R labels. The order of letters/settings is preserved. Reversal is NOT merged.
# A group-averaged polynomial has constant coefficient on every such orbit.
@lru_cache(None)
def orbit(w):
    seen={};nexts=[0,0,0];o=[]
    for a in w:
        g=mt[a]
        if a not in seen:seen[a]=g*10+nexts[g];nexts[g]+=1
        o.append(seen[a])
    return tuple(o)
# Independently expand all five actual outcomes for a fixed marginal. We use
# restricted growth states only to avoid repeating relabelings. The multiplicity
# of a new retained label is (4-used), and the explicit outcome case has 4 choices.
@lru_cache(None)
def marginal_orbits(w):
    out=Counter()
    for qlast,rlast in product((False,True),repeat=2):
        weight=(1 if qlast else n-1)*(1 if rlast else n-1)
        def rec(pos,outword,usedq,usedr,coef):
            if pos==len(w):
                ww=reduce_word(outword,mt)
                if ww is not None:out[orbit(ww)]+=coef
                return
            a=w[pos]
            if a==0:
                rec(pos+1,outword+(0,),usedq,usedr,coef);return
            last=qlast if a==1 else rlast
            used=usedq if a==1 else usedr
            base=1 if a==1 else n
            if not last:
                rec(pos+1,outword+(base,),usedq,usedr,coef);return
            # The eliminated final outcome is I minus the four retained outcomes.
            rec(pos+1,outword,usedq,usedr,coef)
            for i in range(used):
                rec(pos+1,outword+(base+i,),usedq,usedr,-coef)
            if used<n-1:
                rec(pos+1,outword+(base+used,),usedq+int(a==1),usedr+int(a==2),-coef*(n-1-used))
        rec(0,(),0,0,weight)
    return {w:a for w,a in out.items() if a}
marg={}
for w,a in G.items():
    for v,b in marginal_orbits(w).items():put(marg,v,scl(a,b))
put(marg,(0,),scl(eta,-1))
# Independently assemble each pre-average marginal Gram. The group average
# preserves the total coefficient in every retained-label orbit, so it suffices
# to compare orbit sums. Real symmetry is verified above, but no reversal
# quotient is used here. Positivity holds after averaging by construction.
@lru_cache(maxsize=1500000)
def word_product_orbit(i,j):
    w=reduce_word(mw[i][::-1]+mw[j],mt)
    return None if w is None else orbit(w)
# Ordered integer product oracle, compiled from independent source. It
# fully reduces every word and does not merge reversals.
import subprocess,tempfile
oracle=Path(__file__).with_name('verify_orbit_products.cpp')
with tempfile.TemporaryDirectory() as tmp:
    binary=Path(tmp)/'verify_orbit_products'
    subprocess.run(['g++','-O2','-std=c++17',str(oracle),'-o',str(binary)],check=True)
    lines=[f'{n} {len(mw)}']+[' '.join(map(str,(len(w),)+w)) for w in mw]+[str(len(MB))]
    for k,B in enumerate(MB):
        lines.append(f'{dim[k]} {len(B)}')
        for col in B:lines.append(' '.join(map(str,[len(col)]+[x for kv in col.items() for x in kv])))
    inp=Path(tmp)/'input.txt';inp.write_text('\n'.join(lines))
    def decode(key):
        out=[]
        while key>1:out.append(key&31);key>>=5
        assert key==1
        return tuple(out[::-1])
    rhs={};terms=0
    with inp.open() as f:
        proc=subprocess.Popen([str(binary)],stdin=f,stdout=subprocess.PIPE,text=True)
        for line in proc.stdout:
            if line.startswith('COUNT '):terms=int(line.split()[1]);continue
            k,i,j,key,x=map(int,line.split());put(rhs,decode(key),scl(W[k][i][j],x))
        assert proc.wait()==0 and terms>0
assert rhs==marg,(len(rhs),len(marg),list(set(rhs)^set(marg))[:10])
print("PASS exact identities: parent words",len(G),"marginal orbit words",len(marg),"integer pair products",terms,flush=True)
# Outward positive-definite Schur pivots in the specified cubic embedding.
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
def poly(x):return x*x*x-F(3,n)*x-F(2,n*n)
l,h=F(1,2),F(1)
for _ in range(180):
    m=(l+h)/2
    if poly(m)<0:l=m
    else:h=m
assert poly(l)<0<poly(h)
ci=(fl(l),ce(h))
def entry(a):
    a,b,e=a;return ia(inter(a),imul(ci,ia(inter(b),imul(ci,inter(e)))))
for k,M in enumerate([Z]+W):
    A=[[entry(a) for a in row] for row in M];size=len(A);p=[]
    for i in range(size):
        di=A[i][i];assert di[0]>0,(k,i,di);p.append(di[0])
        for j in range(i+1,size):
            for l0 in range(j,size):
                A[j][l0]=A[l0][j]=isub(A[j][l0],idiv(imul(A[j][i],A[l0][i]),di))
    print("positive Gram",k,size,"min floor 10^15*pivot",min(p)*10**15//S)
print("PASS exact level-four n=",n,"lower bound at the conjectured cubic value")
