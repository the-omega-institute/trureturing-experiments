"""Exact symmetric spectrum under joint positive/negative ordinate pairing."""
from itertools import product
from collections import Counter
from hashlib import sha256
from pathlib import Path
from flint import arb,ctx,fmpq,fmpq_mat
import sys

def signs_at(i):
    return tuple(1 if i & k else -1 for k in (4,2,1))

def rotation(s):
    x,y,z=s
    return [[0,(x*y-z)//2,(x*z+y)//2],
            [(y*x+z)//2,0,(y*z-x)//2],
            [(z*x-y)//2,(z*y+x)//2,0]]

def sturm(poly):
    seq=[poly,poly.derivative()]
    while not seq[-1].is_zero():
        r=-(seq[-2]%seq[-1])
        if r.is_zero():break
        seq.append(r)
    return seq

def signs_at_x(seq,x):
    vals=[p(x) for p in seq]
    return [1 if v>0 else -1 for v in vals if v]

def changes(s):return sum(a!=b for a,b in zip(s,s[1:]))

def negative_below(seq,x):
    signs=[int((-1)**p.degree())*(1 if p.leading_coefficient()>0 else -1) for p in seq]
    return changes(signs)-changes(signs_at_x(seq,x))

def profile(mat):
    assert mat==mat.transpose()
    f=mat.charpoly()
    assert f.gcd(f.derivative()).degree()==0
    seq=sturm(f)
    assert f(0)!=0
    roots=[]
    for k in range(mat.nrows()):
        low=-1000000;high=1000000
        while high-low>1:
            mid=(low+high)//2
            if negative_below(seq,fmpq(mid,1000000))<=k:low=mid
            else:high=mid
        assert f(fmpq(low,1000000)) and f(fmpq(high,1000000))
        roots.append((low,high))
    return negative_below(seq,0),roots

raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()=='3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632'
ctx.prec=128
rates=[4*arb(p).log()/arb.pi() for p in (2,3)]
counts=Counter()
for row in raw.splitlines()[:10000]:
    x=arb(row.strip().decode(),'0.000000003')
    pos=[];neg=[]
    for r in rates:
        lo=(x*r).floor();hi=(-x*r).floor()
        assert lo.is_exact() and hi.is_exact()
        pos.append(int(lo.unique_fmpz())%8);neg.append(int(hi.unique_fmpz())%8)
    assert neg==[7-i for i in pos]
    counts[tuple(pos)]+=1;counts[tuple(neg)]+=1
assert sum(counts.values())==20000
rot=list(map(lambda i:rotation(signs_at(i)),range(8)))
for p in range(8):assert rot[7-p]==[list(col) for col in zip(*rot[p])]
blocks=[]
for side in (0,1):
    blocks.append(fmpq_mat([[fmpq(sum(n*rot[z[side]][i][j] for z,n in counts.items()),20000) for j in range(3)] for i in range(3)]))
indices=list(product(range(3),repeat=2))
blocks.append(fmpq_mat([[fmpq(sum(n*rot[s][i][k]*rot[t][j][l] for (s,t),n in counts.items()),20000) for k,l in indices] for i,j in indices]))
for name,mat in zip(('left','right','joint'),blocks):
    m,roots=profile(mat)
    print(name,'negative',m,'roots in millionths',roots)
    print('first diagonal of square', (mat*mat)[0,0])
norms=[sum(v*v for v in mat.entries()) for mat in blocks]
joint=norms[2]
all_three=sum(norms)
print('squared block norms',norms)
print('Bell return difference',all_three/16,'real design return difference',joint/12)
print('binary return success',fmpq(1,2)+all_three/32,fmpq(1,2)+joint/24)
# Twelve rational rays. Definitive fourth moments for all index multisets.
rays=[tuple(int(i==j) for i in range(4)) for j in range(4)]
rays.extend((1,*s) for s in product((-1,1),repeat=3))
for inds in product(range(4),repeat=4):
    from math import prod
    val=sum(fmpq(prod(q[i] for i in inds),sum(v*v for v in q)**2) for q in rays)/12
    i,j,k,l=inds
    assert val==fmpq((i==j and k==l)+(i==k and j==l)+(i==l and j==k),24)
from landau_quantum_advantage import marginal
limit=sum(marginal(p,m)**2 for p in (2,3) for m in (3,5,6))/32
print('Bell return ordered quadratic coefficient',limit)
