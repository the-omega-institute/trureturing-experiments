"""Bound both physical top-band endpoints using the sign of the massive radial kernel."""
from collections import Counter
from pathlib import Path
from runpy import run_path
from flint import arb,acb,ctx
import argparse,json

HERE=Path(__file__).resolve().parent


def signed_matter(d,x,source):
    fields=run_path(str(source/'ch39-periodic-scalars-arbitrary-prefix-minimum.py'))['FIELDS']
    heavy=sum(w*c*copies for _,w,c,copies,m in fields if m==10**9)
    assert heavy==153 and max(abs(q) for q,*_ in fields)<=6
    # A sorted 5-tuple beginning at 0 represents each winding modulo a
    # common translation and permutations. Count its labelled permutations.
    from itertools import combinations_with_replacement
    from math import factorial,prod
    diameter=64
    hist=Counter()
    for t in combinations_with_replacement(range(diameter+1),4):
        v=(0,*t)
        k=5*sum(z*z for z in v)-sum(v)**2
        if k:
            hist[k]+=120//prod(factorial(n) for n in Counter(v).values())
    assert sum(hist.values())==sum(20*j**3+10*j for j in range(1,diameter+1))
    pi=arb.pi()
    S=sum(c*arb(2)/(pi*pi*k/5)**3 for k,c in hist.items())
    U=sum(c/(pi*pi*k/5)**2 for k,c in hist.items())
    def tail(n):
        return 2*(arb(80)/n**2+arb(20)/n**4)/pi**6
    rho=arb(1)/20000000**2
    pref=12*heavy*rho/(16*arb(5).sqrt())
    remote=400000
    assert 2*pi*6*abs(d)*remote<pi/2
    low=(1-(2*pi*6*abs(d)*diameter)**2/2)*(S-rho*(-2*x).exp()*U)-tail(remote)
    high=S+tail(diameter)
    assert low>0
    return -pref*low.union(high)*(10*x).exp()


def certificate(source):
    ctx.prec=192
    read=lambda path:json.loads(path.read_bytes())
    data=read(HERE/'ch39-outer-four-form-stable-crossing.json')
    zero=data['ordinal']
    record=read(source/'ch39-outer-actual-zero-exact-gauge.json')['actual_zeros'][str(zero)]['arithmetic']
    lo,hi=[arb(str(m))*arb(2)**e for m,e in record['height_dyadics']]
    turn=2*arb.pi()
    z=acb(0,arb(2).log()*lo.union(hi)).exp()
    d=arb(data['angle_nanoturns'])/10**9
    tau=arb(29)/21/20000000**2
    amp=acb(-2*(arb.pi()*d).sin()**2,(turn*d).sin())/(arb(29)/21/20000000)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    h=arb("1e-5")
    x=(-h).union(h)
    lo_phi,hi_phi=arb("-1.7e-6"),arb("7e-7")
    delta=lo_phi.union(hi_phi)
    def thermal(x,phi):
        spin=acb(0,turn*phi).exp()*z
        arms=[x.exp()*amp*spin*y for y in (1,omega,omega.conjugate())]
        k=[v.real for v in arms]
        v=[(acb(0,turn)*a).real for a in arms]
        w=[n*b.exp() for n,b in zip((7,6,6),k)]
        def mean(a):
            return sum(u*b for u,b in zip(w,a))/sum(w)
        def covariance(a,b):
            return sum(w[i]*w[j]*(a[i]-a[j])*(b[i]-b[j]) for i,j in ((0,1),(0,2),(1,2)))/sum(w)**2
        pref=tau*(10*x).exp()
        s=abs(x.exp()*amp)
        peak=(7*s.exp()+12*(-s/2).exp())/19
        assert sum(w)/38>peak/3
        return (-pref*mean(v),-pref*(11*mean(v)+covariance(k,v)),
                pref*(12*(sum(w)/38).log()-5*mean(k)-covariance(k,k)))
    Wphi,Fphi0,_=thermal(arb(0),delta)
    _,Fphi,PW=thermal(x,delta)
    matter=signed_matter(d,x,source)
    C=PW+matter
    V0=arb('5e-16')+delta*Wphi
    F0=delta*Fphi0
    G=((144*(12*x).exp()-16*(4*x).exp())/8)
    Vxx=2*(4*x).exp()*(12*V0-F0)+18*(12*x).exp()*(F0-4*V0)+C+x*G*C
    response=-Fphi/Vxx
    left_force=F0-h*Vxx
    right_force=F0+h*Vxx
    assert left_force<0<right_force and Vxx>0 and response>0
    assert (d*10**9*(-h).exp())>arb("93.414") and (d*10**9*h.exp())<arb("93.417")
    gauge=read(HERE/"ch39-gauge-parameter-response.json")
    ref=read(HERE/"ch39-prime-two-top-uniqueness.json")
    root0=arb(ref["reference_top_lower"]).union(arb(ref["reference_top_upper"]))
    s=arb(gauge["matched_top_per_log_scale_lower"]).union(arb(gauge["matched_top_per_log_scale_upper"]))
    slope=s*response
    left=(arb("0.86198")-root0)/slope
    right=(arb("0.86213")-root0)/slope
    assert lo_phi<left<0<right<hi_phi
    def ends(interval):
        return [interval.lower().str(16),interval.upper().str(16)]
    return dict(signed_matter_operator=ends(matter),ordinal=zero,clock_slice="both arcs fixed at the reference zero",
                initial_top_band=["0.86198","0.86213"],phase_offsets_turns=["-1.7e-6","7e-7"],
                local_log_scale_bounds=["-1e-5","1e-5"],radial_second=ends(Vxx),
                radial_response=ends(response),top_response_per_prime_turn=ends(slope),
                lower_exit_nanoturns=ends(left*10**9),upper_exit_nanoturns=ends(right*10**9),
                width_nanoturns=ends((right-left)*10**9))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path,default=HERE)
    print(json.dumps(certificate(cli.parse_args().source),indent=2))
