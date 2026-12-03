"""Bound finite-precision angular-force sublevel measures uniformly in the outer gauge band."""
import json
from itertools import groupby
from flint import arb, acb, ctx

GRID=8192


def certify():
    ctx.prec=144
    pi=arb.pi()
    t=2*pi
    d=arb('93.405e-9').union(arb('93.423e-9'))
    lam=arb(1)/20000000
    arm=acb(-2*(pi*d).sin()**2,(t*d).sin())/(arb(29)/21*lam)
    rotate=acb(0,t*d).exp()
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    a=arb(1)/2
    b=arb(5)
    labels=[]
    for i in range(GRID):
        interval=(arb(i)/GRID).union(arb(i+1)/GRID)
        phase=acb(0,t*interval).exp()
        Zs=[phase*w for w in (1,omega,omega.conjugate())]
        k=[(arm*z).real for z in Zs]
        kd=[-t*(arm*z).imag for z in Zs]
        v=[(acb(0,1)*rotate*z).real for z in Zs]
        vd=[-t*(acb(0,1)*rotate*z).imag for z in Zs]
        weights=[m*x.exp() for m,x in zip((7,6,6),k)]
        Z=sum(weights)
        prob=[w/Z for w in weights]
        def mean(x):return sum(p*y for p,y in zip(prob,x))
        def cov(x,y):
            return sum(prob[i]*prob[j]*(x[i]-x[j])*(y[i]-y[j])
                       for i,j in ((0,1),(0,2),(1,2)))
        mv=mean(v)
        slope=mean(vd)+cov(v,kd)
        if slope>a:labels.append('rising');continue
        if slope< -a:labels.append('falling');continue
        mp=mean(kd)
        cumul=mean([(x-mv)*(y-mp)**2 for x,y in zip(v,kd)])
        curvature=-t**2*mv+2*cov(vd,kd)-t**2*cov(v,k)+cumul
        if curvature>b:labels.append('convex');continue
        if curvature< -b:labels.append('concave');continue
        raise ArithmeticError(('unclassified derivatives',i,slope,curvature))
    arcs=[]
    for label,group in groupby(enumerate(labels),key=lambda item:item[1]):
        ids=[i for i,_ in group]
        arcs.append(dict(start=ids[0],stop=ids[-1]+1,kind=label))
    n1=sum(r['kind'] in ('rising','falling') for r in arcs)
    n2=len(arcs)-n1
    # Two monotone sides of a convex or concave interval each have sublevel
    # length at most 2 sqrt(h/b), as follows by integrating the slope.
    np=sum(all(p%q for q in range(2,int(p**.5)+1)) for p in range(2,164))
    eps=arb('1e-18')
    h=eps/(t*lam)
    phase=2*n1*h/a+4*n2*(h/b).sqrt()
    hit_bound=phase*np
    if not phase<1 or not hit_bound<1:
        raise ValueError('finite-precision bound too weak')
    return dict(grid=GRID,arcs=arcs,monotone_pieces=n1,curvature_pieces=n2,
                normalized_slope_lower='1/2',normalized_curvature_lower='5',
                eligible_prime_count_cap=np,force_tolerance='1e-18',
                single_prime_conditional_fraction_upper=phase.upper().str(17),
                any_prime_conditional_fraction_upper=hit_bound.upper().str(17),
                actual_zero_density_upper=(hit_bound*arb('3.528e-11')).upper().str(17))

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
