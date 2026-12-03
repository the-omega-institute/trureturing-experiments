"""Certify the finite-prime ground state and the RH bound for full prime cutoffs."""
import json
from pathlib import Path
from runpy import run_path
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
MODEL=run_path(str(HERE/'ch39-critical-prime-share.py'))
require=MODEL['BASE']['require']


def energy_bracket(z):
    pi=arb.pi()
    T=arb(29)/15
    lam=arb(1)/20_000_000
    tau=T*lam**2
    lower,upper=arb("18.2125915802"),arb("18.2125936297")
    curvature=lower.union(upper)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    def local(d):
        h=pi*d
        arm=acb(2*h.sin()**2,-(2*h).sin())*z/(T*lam)
        velocity=acb(0,-1)*acb(0,2*h).exp()*z
        dirs=(1,omega,omega.conjugate())
        weights=[m*(-(o*arm).real).exp() for m,o in zip((7,6,6),dirs)]
        total=sum(weights)
        H=curvature*d*d/2-tau*(total/19).log()
        deriv=curvature*d+2*pi*lam*sum(w*(o*velocity).real for w,o in zip(weights,dirs))/total
        return H,deriv
    a,b=-93_490_000,93_490_000
    while b-a>1:
        m=(a+b)//2
        if local(arb(m)/10**15)[1].mid()>0:b=m
        else:a=m
    d=arb(a)/10**15
    value,derivative=local(d)
    # All outer angles cost positive energy. The near arc is strongly convex.
    floor=min(arb(0),(value-abs(derivative)**2/(2*arb('2.89'))).lower())
    return floor,value.upper()


def exclude_stationary_energies(challenger):
    # A global minimizer of the weight simplex must be a pure phase.
    # Conjugation folds both signed angle boxes onto this positive one.
    pi=arb.pi();temp=arb(29)/15;lam=arb(1)/20_000_000
    curv=arb("18.2125915802").union(arb("18.2125936297"))
    ends=[arb("2.230e-9"),arb("2.241e-9"),arb("2.2355e-9")]
    pars=[MODEL["parameters"](v) for v in ends]
    def local(j,z):
        d=ends[j]
        h=MODEL["linear_data"](z,pars[j])
        weights=[m*y.exp() for m,y in zip(MODEL["MULT"],h[:3])]
        mass=sum(weights)
        force=curv*d-2*pi*lam*(pi*d).cos()*sum(w*g for w,g in zip(weights,h[3:]))/mass
        energy=curv*d*d/2-temp*lam**2*(mass/19).log()
        return force,energy
    stack=[(i,i+1,6) for i in range(64)];counts=[0,0];maxdepth=0
    while stack:
        a,b,depth=stack.pop();unit=2**depth
        phase=acb(0,2*pi*(arb(a)/unit).union(arb(b)/unit)).exp()
        maxdepth=max(maxdepth,depth)
        if local(0,phase)[0]>0 or local(1,phase)[0]<0:
            counts[0]+=1;continue
        force,value=local(2,phase)
        if value-abs(force)**2/(2*arb("2.89"))>challenger:
            counts[1]+=1;continue
        require(depth<24,"energy comparison unresolved")
        m=a+b
        stack.extend(((2*a,m,depth+1),(m,2*b,depth+1)))
    return dict(nonstationary_leaves=counts[0],higher_energy_leaves=counts[1],maxdepth=maxdepth)


def competitor_arc(challenger_energy):
    # At trial angle d, rotate the phase away from the direction maximizing
    # the first of the three Gibbs terms, while keeping its modulus one.
    T=arb(29)/15;lam=arb(1)/20_000_000;d=arb("2.270e-9")
    amplitude=2*(arb.pi()*d).sin()/(T*lam)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    worst=arb(-1)
    for j in range(-256,256):
        displacement=(arb(j)/2560).union(arb(j+1)/2560)
        rotated=amplitude*acb(0,displacement).exp()
        partition=sum(m*(o*rotated).real.exp() for m,o in zip((7,6,6),(1,omega,omega.conjugate())))
        energy=arb("18.2125936297")*d*d/2-T*lam**2*(partition/19).log()
        worst=max(worst,energy.upper())
    require(worst<challenger_energy,"competitor arc no longer beats all stationary channels")
    P=arb(10)**31
    height=2*arb.pi()*arb("0.1")*P.sqrt()/P.log()**2
    require(height>arb(3)*10**11 and (2*arb.pi()/10).exp()*arb("1.01")<2,"RH scaling constants")
    return dict(angular_half_width="0.1",energy_upper=worst.str(16),height_at_cutoff_ten_to_31=height.lower().str(16))


def certify():
    ctx.prec,ctx.threads=192,1
    pi=arb.pi();T=arb(29)/15;lam=arb(1)/20_000_000
    low=arb('18.2125915802')
    require(low-4*pi**2*lam-3*pi**2/T>arb('2.89'),'single-phase curvature')
    require(low-(9* pi**2)/(4*T)>arb('6.7'),'curvature of optimum positive-radius phase')
    d=arb('2.270e-9')
    x=2*(pi*d).sin()/(T*lam)
    avg=(7*x.exp()-6*(-x/2).exp())/(7*x.exp()+12*(-x/2).exp())
    slope_hi=arb('18.2125936297')*d-2*pi*lam*(pi*d).cos()*avg
    require(slope_hi<-arb('7e-11'),'phase-free slope at competitor')
    gap=(-slope_hi)*(d-arb('2.241e-9'))-2*lam*(pi*d).sin()*arb('1e-6')
    require(gap>arb('1e-21'),'rational competitor gap')
    # Choose aligned x between X and exp(2*pi/gamma)*X, then [x,x*(1+delta)].
    X=arb(10)**44;H=arb(3)*10**11;delta=arb('1e-6')/H
    xmax=X*(2*pi/10).exp()*(1+delta)
    require(xmax<2*X and H*(1+delta).log()<arb('1e-6'),'phase tube width')
    err=(2*X).sqrt()*(2*X).log()**2/(8*pi)
    require(X*delta>2*err,'Schoenfeld prime interval')
    n=11_896_671_922;gamma=acb.zeta_zero(n).imag
    primes=(2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97)
    rec=[];first=None
    for p in primes:
        z=acb(0,gamma*arb(p).log()).exp()
        lo,hi=energy_bracket(z)
        if p==2:prime_lo,prime_hi=lo,hi
        elif lo>prime_hi:pass
        elif hi<prime_lo:first=p
        else:raise ArithmeticError(f'inconclusive comparison for {p}')
        rec.append(dict(prime=p,minimum_lower=lo.str(16),minimum_upper=hi.str(16)))
        if first:break
    require(first==83,"unexpected earliest defeating prime")
    arc_certificate=exclude_stationary_energies(hi)
    wide_arc=competitor_arc(hi)
    # A tail result applies to every contiguous full-prime support, independent of this table.
    return dict(ordinal=n,first_challenger_in_table=first,energy_bounds=rec,stationary_circle_cover=arc_certificate,competitor_arc=wide_arc,
                force_at_competitor_upper=slope_hi.upper().str(16),
                energy_gap_after_prime_approximation=gap.lower().str(16),
                prime_interval_length_over_twice_error=(X*delta/(2*err)).lower().str(16))


if __name__=='__main__':print(json.dumps(certify(),indent=2))
