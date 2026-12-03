"""Pigeonhole a finite table of common radial actions over a certified phase box."""
from fractions import Fraction
import json
from flint import acb,arb,ctx


def certificate():
    ctx.prec=160
    turn=2*arb.pi()
    T=arb(29)/21
    lam=arb(1)/20000000
    tau=T*lam**2
    h=arb('5e-7')
    x=arb(0).union(h)
    d=arb('93.41522e-9').union(arb('93.41524e-9'))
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
    spacing=arb('1e-22')
    vstar=arb('5e-16')
    v0=(vstar-3*spacing).union(vstar-spacing)
    f0=(-28*spacing).union(-12*spacing)
    rads=[]; angles=[]; gaps=[]
    for i in range(64):
        phase=arb(749)/1000+(arb(i).union(arb(i+1)))/(32000)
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
        G=(144*(12*x).exp()-16*(4*x).exp())/8
        curvature=2*(4*x).exp()*(12*v0-f0)+18*(12*x).exp()*(f0-4*v0)+C+x*G*C
        rads.append(curvature)
    lower=min(v.lower() for v in rads)
    upper=max(v.upper() for v in rads)
    assert lower>arb('7e-14') and f0+h*lower>0 and min(angles)>0 and min(gaps)>0
    assert v0+h*(abs(f0)+h*upper)<arb('1e-15') and v0-h*(abs(f0)+h*upper)>0
    # At M0, |(d/dx-12)U| <= matter_cap/6 from the massive winding kernel.
    s=abs(arm0)
    logcap=s+arb(2).log()
    a_bound=(matter_cap/6+tau*(2*logcap+s)+12*vstar)/8
    c_bound=vstar+abs_matter+tau*logcap+a_bound
    assert a_bound<arb('2e-14') and c_bound<10
    # k=floor(a/spacing) and l=floor(c/spacing)-1; shifting l does not increase its range.
    n_pairs=(4*10**8+1)*(2*10**23+1)
    haar=Fraction(98,100)*Fraction(2,10**14)*Fraction(2,1000)
    density=haar/n_pairs
    return dict(stable_first_clock_length='0.98',positive_angle_nanoturns=['93.41522','93.41524'],
                prime_two_turns=['0.749','0.751'],spacing='1e-22',fixed_coefficient_pair_count_upper=n_pairs,
                angular_lower=min(angles).str(15),radial_lower=lower.str(15),prime_gap_lower=min(gaps).str(15),
                exact_a_absolute_upper=a_bound.upper().str(15),exact_c_absolute_upper=c_bound.upper().str(15),
                box_measure=str(haar),one_common_action_lower_density=str(density),approximate_lower=float(density))

if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
