"""Compare prime-label budget energies on a uniform fixed-background curvature enclosure."""
import json
from math import isqrt
from flint import arb,acb,ctx


def energy(n,weights,denom=21):
    ctx.prec,ctx.threads=160,1
    pi=arb.pi()
    gamma=acb.zeta_zero(n).imag
    T=arb(29)/denom
    lam=arb(1)/20_000_000
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    atoms=[(w*m,o*ph) for p,w in weights.items() for ph in (acb(0,gamma*arb(p).log()).exp(),) for o,m in zip((1,omega,omega.conjugate()),(7,6,6))]
    C=arb('18.2125915802').union(arb('18.2125936297'))
    A=sum(w for w,z in atoms)
    def at(tick):
        d=arb(tick)/10**16
        h=pi*d
        arg=acb(2*h.sin()**2,-(2*h).sin())/(T*lam)
        v=acb(0,-1)*acb(0,2*h).exp()
        W=[w*(-(arg*z).real).exp() for w,z in atoms]
        Z=sum(W)
        return C*d*d/2-T*lam**2*(Z/A).log(),C*d+2*pi*lam*sum(w*(v*z).real for w,(_,z) in zip(W,atoms))/Z
    a,b=-934900000,934900000
    while b-a>1:
        m=(a+b)//2
        if at(m)[1].mid()>0:b=m
        else:a=m
    E,D=at(a)
    return min(arb(0),(E-D**2/arb('2.6914')).lower()).union(E.upper()),a


def w(x,m):
    return {q:isqrt(m*m*x//q) for q in range(2,x+1) if all(q%j for j in range(2,isqrt(q)+1))}


def scan():
    ctx.prec=160
    results=[]
    for n,x,m in [(4677296508,3,1),(5172506638,5,1),(2006067121,19,3),(2671734878,25,4)]:
        v,d=energy(n,w(x,m))
        matches=[]
        for y in (2,3,5,7,11,13,17,19,23,29,31):
            val,t=energy(n,w(y,1))
            if val<v:
                matches.append(dict(cutoff=y,energy_upper=val.upper().str(18),trial_angle_tick=t))
        results.append(dict(ordinal=n,cutoff=x,blocklength=m,angular_minimum_energy=[v.lower().str(18),v.upper().str(18)],lower_competitors=matches))
    return results


if __name__=='__main__':
    print(json.dumps(scan(),indent=2))
