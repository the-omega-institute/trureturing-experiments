"""Read the actual Chair44 certificate and count unresolved index-weighted frames."""
from collections import Counter,deque,defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sys
data=Path(sys.argv[1]).read_bytes()
assert sha256(data).hexdigest()=='44e9b3f6048497de02d1be72d0c80ddc94aaaf235382138c7468ffdbc5de5ff2'
cert=json.loads(data)
def orientation(g):
    return tuple(g[0]),tuple(g[1])
group=list(map(orientation,cert['orientation_group']))
digits=list(product(range(2),repeat=3))
labels=list(product(group,digits[:-1]))
number={label:j for j,label in enumerate(labels)}

def apply(g,x):
    perm,sign=g
    return tuple(t*x[i] for i,t in zip(perm,sign))

def compose(g,h):
    p,s=g; q,t=h
    return tuple(q[j] for j in p),tuple(a*t[j] for a,j in zip(s,p))

def corner(g,c):
    return tuple(a+min(s,0) for a,s in zip(apply(g,c),g[1]))

lookup=[{} for d in digits]
for g in group:
    positions={}
    for h,offset in cert['children']:
        child=compose(g,orientation(h))
        anchor=apply(g,offset)
        for c in digits[:-1]:
            lower=tuple(x+y for x,y in zip(anchor,corner(child,c)))
            assert lower not in positions
            positions[lower]=number[child,c]
    assert len(positions)==56
    for c in digits[:-1]:
        for j,d in enumerate(digits):
            target=tuple(2*x+y for x,y in zip(corner(g,c),d))
            lookup[j][number[g,c]]=positions[target]

def nextset(D,i):
    return frozenset(lookup[i][j] for j in D)

def pairgraph(order=(0,1,2)):
    states=[frozenset(range(len(labels)))]
    ids={states[0]:0}
    edges=[]
    for D in states:
        row=Counter()
        for u,du in enumerate(digits):
            E=nextset(D,u)
            for v,dv in enumerate(digits):
                G=nextset(E,v)
                if len(G)<=1:
                    continue
                if G not in ids:
                    ids[G]=len(states)
                    states.append(G)
                k=sum(du[j]*dv[order[j]] for j in range(3))
                row[ids[G],k]+=1
        edges.append(row)
    return states,edges

def lump(edges):
    # Refine the partition until every block has identical outgoing weighted counts.
    blocks=[0]*len(edges)
    while True:
        ids={}; new=[]
        for row in edges:
            counts=Counter()
            for (to,k),number in row.items():
                counts[blocks[to],k]+=number
            key=tuple(sorted(counts.items()))
            new.append(ids.setdefault(key,len(ids)))
        if new==blocks:
            return [next(edges[i] for i,b in enumerate(blocks) if b==j) for j in range(len(ids))],blocks
        blocks=new

step=nextset
Ds=list(map(frozenset,[range(len(labels))]))
ids={Ds[0]:0}
digits=list(product(range(8),repeat=2))
chairNext=[]
for D in Ds:
    row=[]
    for u,v in digits:
        E=step(step(D,u),v)
        if len(E)==1:
            row.append(None)
            continue
        if E not in ids:
            ids[E]=len(Ds)
            Ds.append(E)
        row.append(ids[E])
    chairNext.append(row)


"""The Chair phase is low-first; Spectre starts at a single root in input order."""
import runpy
from collections import Counter
from pathlib import Path
from itertools import product
from fractions import Fraction as F
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from flint import arb,acb,ctx

root=Path(__file__).resolve().parent
def build(cal):
    s,m,bad=cal
    def child(t,d):
        return None if t==1 and d==bad else int(d==(m if t else s))
    def pre(mask,d):
        return sum(1<<i for i in range(2) if child(i,d) is not None and mask&(1<<child(i,d)))
    states=[(0,3)]
    index={states[0]:0}
    rows=[]
    for c,T in states:
        row=Counter()
        for j,(u,v) in enumerate(digits):
            d=chairNext[c][j]
            H=pre(pre(T,u),v)
            if d is None or not H: continue
            if (d,H) not in index:
                index[d,H]=len(states)
                states.append((d,H))
            row[index[d,H],(u&v).bit_count()]+=1
        rows.append(row)
    mark=[int(bool(t&1)) for _,t in states]
    blocks=mark[:]
    while True:
        ids={}; reduced=[]; labels=[]; new=[]
        for i,row in enumerate(rows):
            p=Counter()
            for (j,k),n in row.items():
                p[blocks[j],k]+=n
            key=(mark[i],tuple(sorted(p.items())))
            if key not in ids:
                ids[key]=len(reduced)
                reduced.append(p); labels.append(mark[i])
            new.append(ids[key])
        if new==blocks:
            return reduced,labels
        blocks=new

def kernel(rows,labels,q):
    n=len(rows); matrix=sp.zeros(n)
    for i,row in enumerate(rows):
        for (j,k),v in row.items(): matrix[i,j]+=v*q**k
    return matrix,sp.Matrix(labels)

def series(system,rhs):
    dm=DomainMatrix.from_Matrix(system)
    rhs=DomainMatrix.from_Matrix(rhs).convert_to(dm.domain)
    num,den=dm.solve_den(rhs)
    return sp.factor(num.to_Matrix()[0]/dm.domain.to_sympy(den))

if __name__=='__main__':
    q,y=sp.symbols('q y')
    ctx.prec=160
    z=(-(acb.zeta_zero(1)-acb(arb(1)/2))*arb(2).log()).exp()
    def evaluate(poly,t):
        result=0
        for a in sp.Poly(poly,q).all_coeffs(): result=result*t+int(a)
        return result
    answers=[]
    for cal in ((0,1,0),(7,6,7)):
        rows,mark=build(cal)
        M,b=kernel(rows,mark,q); I=sp.eye(M.rows); m=M.subs(q,1)
        G=series(I-y*m,b)
        H=series(64*I-M,64*b)
        den=sp.denom(H);num=sp.numer(H)
        val=evaluate(num,z)/evaluate(den,z)
        # Independent low-order prefix composition and forward Spectre stepping at h=2.
        a,bslot,empty=cal
        coeff=Counter()
        for us in product(range(8),repeat=4):
            tile=0
            for d in us:
                if tile==1 and d==empty: break
                tile=int(d==(bslot if tile else a))
            else:
                D=frozenset(range(len(labels)))
                for d in reversed(us): D=nextset(D,d)
                if len(D)>1:
                    coeff[(us[0]&us[1]).bit_count()+(us[2]&us[3]).bit_count()]+=1
        assert sp.expand((M**2*b)[0]-sum(freq*q**k for k,freq in coeff.items()))==0
        assert sum(coeff.values())==362
        answers.append(G)
        print('calibration',cal,'classes',len(rows),'counts',[(m**h*b)[0] for h in range(5)])
        print('length series',G)
        print('index denominator',den,'mean',H.subs(q,1),'RH',val.str(18))
        print('reduced numerator',num)
    assert sp.cancel(answers[0]-answers[1])==0
    def spectre(y):return (1+y)/(1-62*y+y*y)
    independent=1+28*(spectre(F(4,4096))-1)-48*(spectre(F(1,4096))-1)
    print('independent mean',independent,'second-frame excess probability',F(362,4096)-F(400*3905,4096**2))
