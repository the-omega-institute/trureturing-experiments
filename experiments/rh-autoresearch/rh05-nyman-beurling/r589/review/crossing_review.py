"""Independent signed phase-four crossing controls; no Lean acceptance."""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
import sympy as sp
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];counts=Counter()
def check(x,k):
    assert x,k
    counts[k]+=1
def ar(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def out(x):return x.str(90,more=True)
def plog(x):return arb(0) if x==0 else x*x.log()
def entropy(x):return arb(0) if x==0 else -x*x.log()
def boundE(x,M):return x*x/2+8*M*x*x*x/3

def main():
    ctx.prec=22000
    source=ROOT/'r588/native_child.json';prior=json.loads(source.read_text());center=prior['centers'][-1]
    alpha=Q(int(center['qprev']),int(center['q']));rq=1/(4+alpha);r=ar(rq)
    S=ar(Q(1925573,10**7));T=ar(Q(2325078,10**7));dm=T-S
    M=arb.pi()**2/36;C=(2*arb.pi()).log()-arb.const_euler()-1;e=arb(1).exp()
    Omega=lambda u:u*(550-521*u.log())
    nuMax=1/S-1/T
    error=Omega(T)+1+3*M*T*T+C*T*T/S+2*T*T/(e*S)+T*dm/(2*r*r)+(8*M/3)*dm*dm/(r**3)
    Sg=arb(3)/16;Tg=arb(1)/4;dg=Tg-Sg
    general_error=Omega(Tg)+1+3*M*Tg*Tg+C*Tg*Tg/Sg+2*Tg*Tg/(e*Sg)+Tg*dg/(2*Sg*Sg)+(8*M/3)*dg*dg/(Sg**3)
    general_geom=(2+dg/Sg)*Tg*Tg/e
    check(general_error<322 and general_error+general_geom<323,'general_chord_constants')
    height_positive_error=Omega(Tg)+1+C*Tg*Tg/Sg+Tg*dg/(2*Sg*Sg)+(8*M/3)*dg*dg/(Sg**3)
    height_absolute_error=Omega(Tg)+1+3*M*Tg*Tg+Tg/e+Tg*dg/(2*Sg*Sg)+(8*M/3)*dg*dg/(Sg**3)
    check(height_positive_error<322 and height_absolute_error<322,'general_center_height_constants')
    geometric=(2+dm/r)*T*T/e
    check(S<r<T and nuMax<1,'original_crossing_domain')
    check(error<307,'uniform_complete_chord_error')
    check(error+geometric<307,'geometric_asymmetry_error')
    # Symbolic geometry, with no source values or independently fit errors.
    aa,bb,rr=sp.symbols('a b r',positive=True);ss=rr-aa;tt=rr+bb;dd=aa+bb
    ww=(tt**2*bb-ss**2*aa)/(rr*dd);kk=(bb-aa)/dd
    diff=2*(aa**2+bb**2)/dd+(bb**3-aa**3)/(rr*dd)
    check(sp.cancel(ww-rr*kk-diff)==0,'exact_geometric_difference')
    xx=aa/(rr*ss);yy=bb/(rr*tt)
    check(sp.cancel(xx+yy-dd/(ss*tt))==0,'exact_reciprocal_width')
    th=xx/(xx+yy)
    check(sp.cancel(ww-tt**2/ss*(1-th)+ss**2/tt*th)==0,'exact_source_weight')
    # Actual inherited D box allows the crossing comparison centre level.
    Dlo=arb(center['D'][0]);Dhi=arb(center['D'][1]);A=-arb(center['p'][0]).union(arb(center['p'][1]))
    Dbase=A*r+r*r.log()+M*r**3
    check(Dlo.upper()<Dbase.lower() and Dbase.upper()<Dhi.lower(),'current_D_box_does_not_exclude_tuned_crossing')
    q=arb(int(center['q']));barrier=(A-307)/r+2*q.log()-2*T.log()
    check(barrier>ar(498)/100*A,'conditional_crossing_gap_strengthening')
    # Exact rational geometry fixtures, including both integer ties.
    # These test identities and bounds, not universal source/physical suppliers.
    for den in (20,100,1000):
        for ia in range(0,9):
            for ib in range(0,9):
                if ia+ib==0:continue
                aq=(rq-Q(1925573,10**7))*Q(ia,den)
                bq=(Q(2325078,10**7)-rq)*Q(ib,den)
                sq,tq=rq-aq,rq+bq;dq=tq-sq
                s,t,d=map(ar,(sq,tq,dq));a,b=map(ar,(aq,bq))
                x,y=a/(r*s),b/(r*t);nu=x+y;lam=-nu.log()
                theta=ar(aq*tq/(rq*dq))
                W=(t*t*b-s*s*a)/(r*d)
                H=t*t/s*entropy(1-theta)-s*s/t*entropy(theta)
                logdiff=(t**3*(-plog(y))-s**3*(-plog(x)))/d
                check((logdiff-W*lam-H).contains(0),'signed_log_chord_identity')
                k=(b-a)/d
                check(abs(W-r*k)<=(2+dm/r)*d,'geometric_replacement_bound')
                check(d*lam<T*T/e,'width_times_log_bound')
                R=(t**3*boundE(y,M)+s**3*boundE(x,M))/d
                Rmajor=T*dm/(2*r*r)+(8*M/3)*dm*dm/(r**3)
                check(R<Rmajor,'joint_pointwise_remainder_bound')
                check(abs(H)<2*T*T/(e*S),'entropy_charge')
    # Literal-Phi supplier countermodel, NOT the original fixed-T0 graph.
    # Phi(h) uses the complete inherited cusp envelope, including every tail.
    # Affine J and D are deliberately synthetic and only refute supplier sufficiency.
    controls=[]
    for Aq in (16,32,64,128,256):
        A0=arb(Aq);r0=arb(1)/5
        b0=(-4*A0/r0).exp();eps=A0*b0/4
        check(b0<r0/100,'comparison_crossing_small_domain')
        def normalized(u):
            h=abs(1/u-1/r0)
            P=M+plog(h)+C*h+arb(0,boundE(h,M).upper())
            # D=A*r+r*log(r)+M*r^3-eps, but cancel affine parts first.
            return -eps-A0*(u-r0)-(u*u.log()-r0*r0.log())-u**3*P+M*r0**3
        fl=normalized(r0-b0);fr=normalized(r0+b0)
        check(fl>0 and fr>0 and eps>0,'literal_complete_source_crossing_signs')
        controls.append({'A':Aq,'left_over_A_b':out(fl/(A0*b0)),
                         'right_over_A_b':out(fr/(A0*b0)),
                         'center_over_A_b':'-1/4','synthetic_affine_J':True})
    report={'scope':'independent written-math/finite controls; no Lean or original-T0 counterexample',
       'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       'r588_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
       'r':out(r),'nu_max':out(nuMax),'Omega_T':out(Omega(T)),
       'uniform_chord_error':out(error),'asymmetry_extra':out(geometric),
       'general_chord_error':out(general_error),'general_geometry_error':out(general_geom),
       'general_height_sign_error':out(height_positive_error),'general_height_absolute_error':out(height_absolute_error),
       'conditional_crossing_gap_barrier':out(barrier),
       'current_box_allows_comparison_D':True,'comparison_controls':controls,
       'exact_symbolic_claims':3,'counts':dict(counts),'total_assertions':sum(counts.values())}
    (HERE/'crossing_review.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
