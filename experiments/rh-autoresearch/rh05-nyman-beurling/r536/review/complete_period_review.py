"""Complete-source and saved-box checks using the independent scalar jet."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil
import hashlib
import json
import sys
from flint import arb,ctx
from scalar_jet_review import ScalarJet,aa,bern,schedule

sys.set_int_max_str_digits(50000)
HERE=Path(__file__).resolve().parent
checks=0


def ck(v):
    global checks
    assert v
    checks+=1


def complete_reference(phase,N):
    s=phase.denominator
    return sum((aa(bern((N+j)*phase))*arb(2).zeta(aa(F(N+j,s)))
                for j in range(1,s+1)),arb(0))/(s*s)


def fixture(N,a,q):
    delta=F(1,2*N)
    phases=[F(a,q)-delta/2,F(a,q)+delta/2]
    engines=[ScalarJet(phase.denominator,N+1,phase) for phase in phases]
    # Direct q-term correction is independent of the mixed floor-moment code.
    A=N*delta
    J=delta/(A*A)*sum(((F(1,2)-F(j,q))*(bern(F(a*(N+j),q)+A/2)
                           -bern(F(a*(N+j),q)-A/2)) for j in range(1,q+1)),F(0))
    ell,M,R,E,parts=schedule()
    integral=arb(0)
    max_point_ratio=arb(0)
    for j in range(-M,R+1):
        rho=(aa(ell)*j).exp()
        t=rho/N
        tails=[(-(N+1)*t).exp()*ev.evaluate(t)/(-(-phase.denominator*t).expm1())
               for ev,phase in zip(engines,phases)]
        raw=rho*rho*(tails[1]-tails[0])/aa(delta*N*N)
        residual=raw-rho*rho*(-rho).exp()*aa(J)
        envelope=aa((q*delta)**2)*(-rho).exp()*(rho/8+5*rho*rho/4+rho**3/4)
        ck(abs(residual)<envelope or (a==0 and residual.contains(0)))
        integral+=residual
    center=aa(J)+aa(ell)*integral
    error=aa((q*delta)**2)*E
    ref=(complete_reference(phases[1],N)-complete_reference(phases[0],N))/aa(delta)
    ck(abs(center-ref)+center.rad()<error)
    return {'N':N,'a':a,'q':q,'Euler_center':str(J),'nodes':M+R+1,
            'complete_center':center.str(50),'analytic_radius':error.str(30),
            'Hurwitz_reference':ref.str(50),'rounding_radius':center.rad().str(30)}


def main():
    ctx.prec=512
    rows=[fixture(N,a,q) for N,a,q in [(99,1,3),(100,1,3),(101,1,3),(47,2,5),(17,0,1)]]
    source=HERE.parent.parent/'r529/review/scale_review.json'
    d=json.loads(source.read_text());a,q=map(int,d['minimum_fraction'])
    W=F(*map(int,d['physical_phase_width']))
    lo,hi=[F(*map(int,p)) for p in d['physical_phase_box']]
    ck(hi-lo==W);ck(lo<F(a,q)<hi)
    pos=(F(a,q)-lo)/W
    ck(0<pos<F(1,2));ck(F(a,q)-W/2<lo);ck(lo<F(a,q)+W/2<hi)
    out={'supporting_assertions':checks,'fixtures':rows,
         'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
         'center_relative_to_box':aa(pos).str(60),
         'symmetric_left_relative_to_box':aa(pos-F(1,2)).str(60),
         'symmetric_right_relative_to_box':aa(pos+F(1,2)).str(60),
         'symmetric_left_is_outside_box':True,
         'scope':'Literal complete rational tail checks; symmetric huge fixture fails left box containment and supplies no roots.'}
    out['program_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    HERE.joinpath('complete_period_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2),flush=True)


if __name__=='__main__':
    main()
