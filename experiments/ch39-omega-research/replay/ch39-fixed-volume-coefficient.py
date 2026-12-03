"""Pigeonhole a finite table of common radial actions over a certified phase box."""
from fractions import Fraction
from math import ceil
import json
from flint import acb,arb,ctx


def certificate():
    ctx.prec=160
    turn=2*arb.pi()
    T=arb(29)/21
    lam=arb(1)/20000000
    tau=T*lam**2
    h=arb('6e-5')
    x=arb(0).union(h)
    d=arb('93.405e-9').union(arb('93.417e-9'))
    arm0=acb(-2*(arb.pi()*d).sin()**2,(turn*d).sin())/(T*lam)
    rot=acb(0,turn*d).exp()
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    J=arb(12)
    S=arb('43.31648126').union(arb('43.31648128'))
    tail=80/J**2+20/J**4
    scale=(12*x).exp()
    coef=6*turn**2/(16*arb(5).sqrt()*arb.pi()**8)
    attenuation=1-lam**2*arb.pi()**2*arb('172.8')/3
    hmin=scale*coef*((60+1194*attenuation)*(1-(turn*6*J*d)**2/2)*S-1254*tail-960*(S+tail))/4
    hmax=scale*coef*2214*(S+tail)/4
    matter_cap=24*lam**2*153*(S+tail)/(16*arb(5).sqrt()*arb.pi()**6)
    # q >= j^2/2, N_j = 20j^3+10j, each of the two zeta sums is below 2.
    abs_matter=(168+8*15)*6*960/(16*arb(5).sqrt()*arb.pi()**8)
    spacing=arb('3e-19')
    fixed_a=arb('3e-15')
    f0=(-12*spacing*33/32).union(-12*spacing/32)
    rads=[]; angles=[]; gaps=[]; energies=[]; c_bounds=[]
    for i in range(128):
        phase=arb(73)/100+(arb(i).union(arb(i+1)))/3200
        z=acb(0,turn*phase).exp()
        atoms=[z*w for w in (1,omega,omega.conjugate())]
        amp=x.exp()*arm0
        k=[(amp*w).real for w in atoms]
        v=[(x.exp()*acb(0,turn)*rot*w/(T*lam)).real for w in atoms]
        acc=[(-x.exp()*turn**2*rot*w/(T*lam)).real for w in atoms]
        weights=[n*p.exp() for n,p in zip((7,6,6),k)]
        Z=sum(weights)/19
        s=abs(amp)
        peak=(7*s.exp()+12*(-s/2).exp())/19
        gaps.append((Z/2-peak/3).lower())
        def mean(a):
            return sum(i*j for i,j in zip(weights,a))/sum(weights)
        def variance(a):
            return sum(weights[k]*weights[j]*(a[k]-a[j])**2 for k,j in ((0,1),(0,2),(1,2)))/sum(weights)**2
        pref=tau*(10*x).exp()
        wd=-pref*mean(v)
        wdd=-pref*(mean(acc)+variance(v))
        coord=2*hmax*abs(d)+abs(wd)
        angles.append((hmin-abs(wdd)*arb(4)/5-4*coord**2).lower())
        pw=pref*(12*(Z/2).log()-5*mean(k)-variance(k))
        cap=matter_cap*(10*x).exp()
        C=pw+(-cap).union(cap)
        # At x=0 solve F=0 for a provisional c, then round down by a positive offset.
        k0=[(arm0*w).real for w in atoms]
        w0=[n*k.exp() for n,k in zip((7,6,6),k0)]
        log0=(sum(w0)/38).log()
        Kthermal=tau*(2*log0-sum(n*k for n,k in zip(w0,k0))/sum(w0))
        K=Kthermal+(-matter_cap/6).union(matter_cap/6)
        bare=(8*fixed_a-K)/12
        v0=bare+(-33*spacing/32).union(-spacing/32)
        energies.append(v0)
        c_bounds.append(abs_matter+tau*abs(log0)+(4*abs(fixed_a)+abs(K))/12)
        G=(144*(12*x).exp()-16*(4*x).exp())/8
        curvature=2*(4*x).exp()*(12*v0-f0)+18*(12*x).exp()*(f0-4*v0)+C+x*G*C
        rads.append(curvature)
    lower=min(v.lower() for v in rads)
    upper=max(v.upper() for v in rads)
    assert lower>arb('7e-14') and f0+h*lower>0 and min(angles)>0 and min(gaps)>0
    assert max(v.upper() for v in energies)+h*(abs(f0)+h*upper)<arb('1e-15')
    assert min(v.lower() for v in energies)-h*(abs(f0)+h*upper)>0
    assert max(c_bounds)<5
    assert d.upper()*10**9*h.exp()<arb('93.423')
    n_c=2*ceil(Fraction(5)/Fraction('3e-19'))+1
    haar=Fraction(98,100)*Fraction(12,10**12)*Fraction(4,100)
    density=haar/n_c
    return dict(stable_first_clock_length='0.98',positive_angle_nanoturns=['93.405','93.417'],
                prime_two_turns=['0.73','0.77'],log_scale_window=['0','6e-5'],
                fixed_a='3e-15',spacing='3e-19',coefficient_offset_in_steps='-1/32',
                c_count_upper=n_c,angular_lower=min(angles).str(15),radial_lower=lower.str(15),
                pole_gap_lower=min(gaps).str(15),f_at_h_lower=(f0+h*lower).lower().str(15),
                energy_at_zero=[min(v.lower() for v in energies).str(15),max(v.upper() for v in energies).str(15)],
                c_absolute_upper=max(c_bounds).upper().str(15),box_measure=str(haar),
                one_common_action_lower_density=str(density),approximate_lower=float(density))

if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
