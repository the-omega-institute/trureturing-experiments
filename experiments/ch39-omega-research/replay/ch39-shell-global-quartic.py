"""Certify that one labelled fourth return resolves both cubic ambiguity bands."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path
from flint import arb,ctx
import json

HERE=Path(__file__).resolve().parent
cubic=run_path(str(HERE/"ch39-shell-cubic-ambiguity-bands.py"))
native=cubic["native"]
geometry=native["shell"]


@cache
def quartic_terms():
    coords,edges,_=geometry["build"]()
    terms=defaultdict(lambda:arb(0))
    lengths={(i,j): 2*(867-geometry["dot"](coords[i],coords[j])) for i,j in edges}
    neighbors=[[j for j in range(len(coords)) if (i,j) in edges] for i in range(len(coords))]
    for j in neighbors[0]:
        for k in neighbors[j]:
            for l in neighbors[k]:
                if (l,0) not in edges:continue
                path=(0,j,k,l,0)
                charge,(x,y)=geometry["transport"](path,edges)
                if charge<=(0,0) or y==0:continue
                assert all(abs(v)<=2 for v in charge)
                ds=tuple(sorted(lengths[edge] for edge in zip(path,path[1:])))
                terms[charge,ds]+=arb(3).sqrt()*y/arb(x*x+3*y*y).sqrt()
    angle=lambda d:(1-arb(d)/1734).acos()
    ratios={d:(angle(d)/angle(804)).sqrt() for _,ds in terms for d in ds}
    return terms,ratios


def parts(n,x):
    if n==0:return 1,0
    sign=1 if n>0 else -1
    if abs(n)==1:return x,sign
    return 2*x*x-1,sign*2*x


def multiplier(lo,hi):
    left,right=cubic["ball"](lo),cubic["ball"](hi)
    C=native["coefficients"](left,right)
    p,q,r=(z.imag for z in C[0])
    m,n,_=(z.imag for z in C[9])
    A,B,D=p*n-q*m,r*n,r*m
    if any(z.contains(0) for z in (A,B,D)):return None
    X=(B*B-A*A-D*D)/(2*A*D)
    Y=(D*D-A*A-B*B)/(2*A*B)
    ratio=-D/B
    terms,ratios=quartic_terms()
    w={d:((left*r)/(left*r).sinh()).union((right*r)/(right*r).sinh()) for d,r in ratios.items()}
    harmonics={};products={}
    z=arb(0)
    for (charge,ds),value in terms.items():
        if charge not in harmonics:
            i,j=charge
            u,v=parts(i,X);h,k=parts(j,Y)
            harmonics[charge]=v*h+u*k*ratio
        if ds not in products:
            i,j,k,l=ds
            products[ds]=w[i]*w[j]*w[k]*w[l]
        z+=value*products[ds]*harmonics[charge]
    return -4*z


def inspect(lo,hi):
    v=multiplier(lo,hi)
    if v is not None and not v.contains(0):
        return (1,1 if v>0 else -1,abs(v).lower())
    assert hi-lo>Fraction(1,2**48),(lo,hi)
    mid=(lo+hi)/2
    a,sa,va=inspect(lo,mid)
    b,sb,vb=inspect(mid,hi)
    assert sa==sb
    return a+b,sa,min(va,vb)


def certificate():
    ctx.prec=128
    prior=json.loads((HERE/"ch39-shell-cubic-ambiguity-bands.json").read_bytes())
    roots=prior["roots"]
    bounds=[]
    for i in (0,2):
        lo=Fraction(roots[i]["lo"]);hi=Fraction(roots[i+1]["hi"])
        count,sign,lower=inspect(lo,hi)
        bounds.append(dict(enclosing_interval=[str(lo),str(hi)],cells=count,sign=sign,
                           absolute_quartic_gap_per_abs_sin_x_lower=lower.str(10)))
    return dict(propagation_range=[0,20],additional_quartic_site=0,ambiguous_bands=bounds,
                scale_readout="second moment at site zero")


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
