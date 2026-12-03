"""Determine shell difference-clock accuracy when the propagation scale is also measured."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
import json
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
finite=run_path(str(HERE/"ch39-shell-local-clock-resolution.py"))
precision=run_path(str(HERE/"ch39-shell-readout-top-precision.py"))


def certificate():
    ctx.prec=160
    shell=finite["native"]["shell"]
    points,edges,_=shell["build"]()
    lengths={(i,j):2*(867-shell["dot"](points[i],points[j])) for i,j in edges}
    lengths2=Counter(d for (i,_),d in lengths.items() if i==0)
    paths={}
    for i in finite["sites"]:
        paths[i]=Counter(tuple(sorted((lengths[i,j],lengths[j,k],lengths[k,i])))
                         for j,k in product(range(len(points)),repeat=2)
                         if (i,j) in edges and (j,k) in edges and (k,i) in edges)
    angle=lambda j:(1-arb(j)/1734).acos()
    ratios={d:(angle(d)/angle(804)).sqrt() for d in set(lengths.values())}
    def bound(start,end):
        lo,hi=finite["ball"](start),finite["ball"](end)
        wlo,whi,flow,fhi={},{},{},{}
        for d,r in ratios.items():
            a,b=r*lo,r*hi
            wlo[d]=b/b.sinh()
            whi[d]=a/a.sinh() if start else arb(1)
            if start:
                flow[d]=a*a.cosh()/a.sinh()-1
                fhi[d]=b*b.cosh()/b.sinh()-1
            else:
                # Bound (v coth(v)-1)/t^2 at zero and away from zero.
                flow[d]=r*r/(3*b.cosh())
                fhi[d]=r*r*b.cosh()/3
        den=2*sum(n*wlo[d]**2*flow[d] for d,n in lengths2.items())
        assert den>0
        terms={}
        for seq in set().union(*[set(p) for p in paths.values()]):
            a,b,c=seq
            terms[seq]=whi[a]*whi[b]*whi[c]*(fhi[a]+fhi[b]+fhi[c])
        return max((sum(n*terms[seq] for seq,n in counts.items())/den).upper()
                   for counts in paths.values())
    data=json.loads((HERE/"ch39-shell-local-clock-resolution.json").read_bytes())
    top=json.loads((HERE/"ch39-shell-readout-top-precision.json").read_bytes())
    out=[]
    for i in range(4):
        lower,upper=5*i,5*i+5
        coeff=max(bound(Fraction(k,40),Fraction(k+1,40)) for k in range(40*lower,40*upper))
        scale_term=coeff*arb(top["groups"][i]["moment_error_coefficient_upper"])
        out.append(dict(scale_interval=[lower,upper],two_step_to_cubic_upper=precision["ceil_six"](coeff),
                        two_step_to_top_error_upper=precision["ceil_six"](scale_term),
                        difference_clock_lower=data["groups"][i]["lower_moment_change_per_difference_turn"]))
    return dict(calibration_site=0,cubic_sites=finite["sites"],subinterval_width="1/40",groups=out)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
