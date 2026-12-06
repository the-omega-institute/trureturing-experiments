"""Identify bilateral gate moments in real quaternion process tomography."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

labels=tuple(product((-1,1),repeat=3))
def sign(s,mask):
    return prod(x for i,x in enumerate(s) if (1<<i)&mask)
def mul(q,p):
    t,x,y,z=q;u,a,b,c=p
    return t*u-x*a-y*b-z*c,t*a+x*u+y*c-z*b,t*b-x*c+y*u+z*a,t*c+x*b-y*a+z*u
def conj(q):
    return (q[0],-q[1],-q[2],-q[3])
basis=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
def rot(s):
    a=(1,*s)
    cols=[mul(mul(a,e),conj(a)) for e in basis[1:]]
    return [[F(col[i],4) for col in cols] for i in range(1,4)]
def rot_coeff(i,j,mask):
    return sum(rot(s)[i][j]*sign(s,mask) for s in labels)/8
for i,j in product(range(3),repeat=2):
    coeff={m:rot_coeff(i,j,m) for m in range(8) if rot_coeff(i,j,m)}
    if i==j:
        assert coeff=={}
    else:
        even=(1<<i)^(1<<j);odd=7^even
        assert set(coeff)=={even,odd}
        assert coeff[even]==F(1,2) and abs(coeff[odd])==F(1,2)
        assert coeff[odd]==-rot_coeff(j,i,odd)
# The nine traceless symmetric matrices are normalized independent directions.
def bilateral(i,j):
    cols=[mul(mul(basis[i],e),conj(basis[j])) for e in basis]
    return tuple(col[k] for k in range(4) for col in cols)
matrices=[bilateral(i,j) for i,j in product(range(1,4),repeat=2)]
for k,v in enumerate(matrices):
    assert sum(v[5*j] for j in range(4))==0
    assert all(v[4*i+j]==v[4*j+i] for i,j in product(range(4),repeat=2))
    for l,w in enumerate(matrices):assert sum(x*y for x,y in zip(v,w))==4*(k==l)
print('real-signal process rank',1+6**2,'complex-signal process rank',7**2)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        from hashlib import sha256
        from pathlib import Path
        from flint import arb,ctx
        raw=Path(sys.argv[1]).read_bytes()
        assert sha256(raw).hexdigest()=='3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632'
        ctx.prec=128;rates=[4*arb(p).log()/arb.pi() for p in (2,3)]
        counts=Counter()
        for row in raw.splitlines()[:10000]:
            g=arb(row.strip().decode(),'0.000000003')
            xs=[(g*r).floor() for r in rates];assert all(x.is_exact() for x in xs)
            counts[tuple(labels[int(x.unique_fmpz())%8] for x in xs)]+=1
        moment={(a,b):F(sum(c*sign(s,a)*sign(t,b) for (s,t),c in counts.items()),10000)
                for a,b in product(range(8),repeat=2)}
        for title,entries in [('joint',[(a,b) for a,b in product(range(1,7), repeat=2)]),
                              ('marginal',[(0,a) for a in range(1,7)]+[(a,0) for a in range(1,7)])]:
            peak=max(abs(moment[k]) for k in entries)
            print(title,'nonzero',sum(bool(moment[k]) for k in entries),
                  'largest',[(k,moment[k]) for k in entries if abs(moment[k])==peak])
