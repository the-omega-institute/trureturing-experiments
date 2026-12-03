"""Seventeen intensities recover the static modulus on the nineteen simple poles."""
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path
import json
from flint import acb, arb, ctx


def lagrange_at_zero(nodes):
    return [prod(-x/(node-x) for j,x in enumerate(nodes) if j!=i)
            for i,node in enumerate(nodes)]


def rational_control():
    poles=[Fraction(x) for x in (1,3,8,10,13)]
    nodes=[Fraction(x) for x in (2,5,9)]
    re=[1,3,0,-2,4]
    im=[2,-1,3,1,0]
    alpha=[a*a+b*b for a,b in zip(re,im)]
    leading=sum(re)**2+sum(im)**2-sum(alpha)
    def squared(x):
        return sum(a/(x+p) for p,a in zip(poles,re))**2+sum(b/(x+p) for p,b in zip(poles,im))**2
    def diagonal(x):
        return sum(a/(x+p)**2 for p,a in zip(poles,alpha))
    def denominator(x):
        return prod(x+p for p in poles)
    values=[denominator(x)*(squared(x)-diagonal(x))-leading*x**(len(poles)-2) for x in nodes]
    inferred=diagonal(0)+sum(v*w for v,w in zip(values,lagrange_at_zero(nodes)))/denominator(0)
    assert inferred==squared(0)
    return str(inferred)


def certificate():
    previous=run_path(str(Path(__file__).with_name("ch39-proton-mixed-samples.py")))
    shell=previous["shell_namespace"]()
    ctx.prec=512
    z=acb.zeta_zero(previous["INDEX"])
    assert z.real==arb(1)/2
    h=shell["matrix"](0,shell["phases"](z.imag))
    eigen=h.eig(algorithm="rump")
    assert len(eigen)==19 and all(v.imag.contains(0) for v in eigen)
    poles=sorted((v.real for v in eigen),key=lambda x:x.mid())
    assert poles[0]>0 and all(a<b for a,b in zip(poles,poles[1:]))
    def frequency(k):
        return 32*(1-(arb.pi()*k/32).cos())
    old=[frequency(2*k) for k in range(1,17)]
    results=[]
    for k in range(1,32,2):
        nodes=[*old,frequency(k)]
        weights=[w*prod(1+x/p for p in poles) for x,w in zip(nodes,lagrange_at_zero(nodes))]
        results.append(sum(abs(w) for w in weights))
    assert all(results[0]<later for later in results[1:])
    return dict(ordinal=previous["INDEX"],recovered="squared static mixed modulus", number_of_intensities=17,
                rational_control=rational_control(), fixed_32_layer_samples=16,
                best_added_64_layer_index=1, best_added_momentum_squared=frequency(1).str(18),
                error_norms={str(k):value.str(18) for k,value in zip(range(1,32,2),results)})


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
