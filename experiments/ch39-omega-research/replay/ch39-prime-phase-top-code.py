"""Certify a finite prime-two phase segment and a bound on top-input codebooks."""
from pathlib import Path
import argparse
import json
from flint import arb,acb,ctx

HERE=Path(__file__).resolve().parent


def certify(source):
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
    h=arb('5e-7')
    x=arb(0).union(h)
    delta=arb(0).union(arb('7e-8'))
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
    matter=arb(data['scalar_radial_cost_upper'])*(10*x).exp()
    C=PW+(-matter).union(matter)
    V0=arb('5e-16')+delta*Wphi
    F0=delta*Fphi0
    G=((144*(12*x).exp()-16*(4*x).exp())/8)
    Vxx=2*(4*x).exp()*(12*V0-F0)+18*(12*x).exp()*(F0-4*V0)+C+x*G*C
    response=-Fphi/Vxx
    initial=arb('1e-8').union(arb('7e-8'))*Fphi0
    end=initial+h*Vxx
    assert initial<0<end and Vxx>0 and response>arb('4.38')
    constant=2/(arb('0.00426374')*arb('93.41522')*arb('4.38'))
    def code(epsilon):
        diameter=constant*(arb(epsilon)+arb('3.01e-84'))
        bound=(arb('6e-8')/diameter).lower().ceil().unique_fmpz()
        count=int(bound)
        return dict(residual_tolerance=epsilon,phase_diameter_upper=diameter.upper().str(15),
                    minimum_number=count,minimum_bits=(count-1).bit_length())
    return dict(ordinal=zero,phase_offset_interval=['1e-8','7e-8'],log_scale_window=['0','5e-7'],
                radial_second_lower=Vxx.lower().str(16),radial_second_upper=Vxx.upper().str(16),
                response_lower=response.lower().str(16),left_force_upper=initial.upper().str(16),
                right_force_lower=end.lower().str(16),codebooks=[code(e) for e in ('1e-9','1e-12','1e-18')])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path,default=HERE)
    print(json.dumps(certify(cli.parse_args().source),indent=2))
