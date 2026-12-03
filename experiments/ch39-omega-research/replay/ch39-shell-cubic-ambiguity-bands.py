"""Certify all propagation intervals with indistinguishable cubic clock returns up to t=20."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from flint import arb,arb_mat,ctx
import json

native = run_path(str(Path(__file__).with_name("ch39-shell-clock-transfer-map.py")))
SIGNS = tuple(product((-1,1),repeat=2))
# Decimal endpoints are exact rationals; each bracket is 10^-8 wide.
ROOTS = ((636683833,1), (649935630,3), (1275266971,0), (1319328637,2))
SITES = (11,14,6,0,9)


def ball(t):
    return arb(t.numerator)/t.denominator


def forms(C):
    p,q,r = [z.imag for z in C[0]]
    m,n,_ = [z.imag for z in C[9]]
    A,B,D = p*n-q*m, r*n, r*m
    return [A+s*B+h*D for s,h in SIGNS]


def data(lo,hi):
    left,right = ball(lo),ball(hi)
    C = native["coefficients"](left,right)
    rows = [[v.real for v in C[i]] for i in SITES]
    rank = any(not arb_mat([rows[i] for i in rr]).det().contains(0) for rr in combinations(range(5),3))
    return rank,forms(C)


def slopes(lo,hi):
    left,right=ball(lo),ball(hi)
    t=left.union(right)
    ratios,terms=native["triangle_table"]()
    weights,logs={},{}
    for d,r in ratios.items():
        v=t*r
        weights[d]=((left*r)/(left*r).sinh()).union((right*r)/(right*r).sinh())
        logs[d]=1/t-r*v.cosh()/v.sinh()
    table={i:[[arb(0),arb(0)] for _ in range(3)] for i in (0,9)}
    cache={}
    for (i,j,ds),z in terms.items():
        if i not in table:continue
        if ds not in cache:
            v=weights[ds[0]]*weights[ds[1]]*weights[ds[2]]
            cache[ds]=(v,v*sum(logs[k] for k in ds))
        v,w=cache[ds]
        table[i][j][0]+=z.imag*v
        table[i][j][1]+=z.imag*w
    (p,dp),(q,dq),(r,dr)=table[0]
    (m,dm),(n,dn),_=table[9]
    A=p*dn+dp*n-q*dm-dq*m
    B=r*dn+dr*n
    D=r*dm+dr*m
    return [A+s*B+h*D for s,h in SIGNS]


def signs(values):
    return tuple(1 if x>0 else -1 if x<0 else 0 for x in values)


def certificate():
    ctx.prec=128
    roots=[(Fraction(a,10**8),Fraction(a+1,10**8),j) for a,j in ROOTS]
    sections=[]
    left=Fraction(0)
    def cover(lo,hi,expected):
        rank,F=data(lo,hi)
        if rank and signs(F)==expected:return 1
        if rank and lo>0:
            mid=(lo+hi)/2
            _,center=data(mid,mid)
            slope=slopes(lo,hi)
            radius=ball((hi-lo)/2)
            if signs([x+arb(0,radius*abs(y)) for x,y in zip(center,slope)])==expected:
                return 1
        assert hi-lo>Fraction(1,2**48),(lo,hi,rank,signs(F),expected)
        mid=(lo+hi)/2
        return cover(lo,mid,expected)+cover(mid,hi,expected)
    def regular(lo,hi):
        mid=(lo+hi)/2
        _,values=data(mid,mid)
        expected=signs(values)
        assert 0 not in expected
        count=cover(lo,hi,expected)
        return dict(interval=[str(lo),str(hi)],factor_signs=expected,cells=count,
                    distinct_conjugate_pair=expected.count(-1)%2==1)
    for a,b,index in roots:
        sections.append(regular(left,a))
        rank,F=data(a,b)
        endpoint_left=signs(data(a,a)[1])
        endpoint_right=signs(data(b,b)[1])
        assert rank and all(not x.contains(0) for i,x in enumerate(F) if i!=index)
        assert endpoint_left[index]*endpoint_right[index]==-1
        assert not slopes(a,b)[index].contains(0)
        left=b
    sections.append(regular(left,Fraction(20)))
    assert [s["distinct_conjugate_pair"] for s in sections]==[False,True,False,True,False]
    return dict(domain=[0,20],roots=[dict(lo=str(a),hi=str(b),signs=SIGNS[i]) for a,b,i in roots],
                regions=sections,odd_sites=[0,9],mirror_even_representatives=SITES)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
