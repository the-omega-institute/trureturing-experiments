"""Enclose both parameter derivatives of the full moving-root crossing residual."""
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import argparse,json,sys
from flint import arb,ctx


def response(source, parameter):
    ctx.prec,ctx.threads=144,1
    api=run_path(str(source/"ch39-outer-zeros-shared-low-energy-inputs.py"))
    outer=api["load"](api["OUTER"])
    fixed_flow=run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow,fixed=fixed_flow["setup"]()
    ball,box=api["ball"],api["box"]
    tail,metadata=api["tail_bounds"](flow,fixed)
    y=box("0.86198","0.86213")
    color=box("1.0583","1.058303")
    theta=box("93.414","93.417")
    # Vary x at fixed physical d; its zero-layer derivative is theta times
    # the precomputed effective-angle derivative of each squared mass.
    scale_derivative = parameter=="log_scale"
    masses=[(m,md*theta if scale_derivative else arb(0)) for m,md in api["mass_data"](flow,theta)]
    initial=api["initial_state"](fixed["ROWS"],color,y)
    state=initial+(arb(0),)*5+((arb(0) if scale_derivative else 2/y),)
    center=api["CENTER"]
    half=api["HALF_WIDTH"]
    end=center+half
    assert end<Fraction(27)
    heat=(arb(2*10**13)*(-(ball(end)+ball(".001"))).exp())**2
    tiny=(-ball(".99")*heat).exp()
    scalar=8*tiny*(1+tiny*tiny)/(1-tiny)**4
    dirac=ball("4.1")*(-ball(".11999")*(heat-5)).exp()
    assert (ball(".12").sqrt()-6*arb(2).sqrt()*ball("94e-9"))**2>ball(".11999")
    assert (1-6*arb(2).sqrt()*ball("94e-9"))**2>ball(".99")
    assert theta.upper()*ball(".001").exp()<94
    assert max(metadata["gauge_row_heat_coefficient_norm_upper"])<=1000
    eps=1000*(scalar+dirac)
    assert eps<ball("1e-78")
    # The omitted f and Jacobian are bounded by eps on A_i>10,z<0.
    # The base Jacobian and its state-Lipschitz norm are <= 1/4.
    L=ball(".251")
    state_err=27*eps*(L*27).exp()
    scalar_coeff = max(sum(abs(beta)+sum(abs(z) for z in matrix)/10
                           for beta,matrix in row[1:]) for row in flow.coeffs)
    assert scalar_coeff<1000
    tail_x=arb(0)
    direct_state_lip=arb(0)
    wmax=(2/y).upper()*(L*27).exp()
    if scale_derivative:
        # |d_x exp(-s)| <= 2s exp(-s) <= 2 exp(-s/2) for the omitted masses.
        halfheat=heat/2
        small=(-ball(".99")*halfheat).exp()
        scalar_x=8*small*(1+small*small)/(1-small)**4
        dirac_x=ball("4.1")*(-ball(".11999")*(halfheat-5)).exp()
        tail_x=2000*(scalar_x+dirac_x)
        direct_state_lip=arb(1000)
        wmax=27*(scalar_coeff+tail_x)*(L*27).exp()
    werr=27*((state_err+eps)*wmax+direct_state_lip*state_err+tail_x)*(L*27).exp()
    assert max(state_err,werr)<ball("1e-33")
    pad=(ball(".25"),)*5+(ball(".10"),)+((ball("2") if scale_derivative else ball(".12")),)*6
    def sym(x):
        return arb(0,x.abs_upper())
    def rhs(t,state,order):
        return api["jets"](flow,t,state,masses,order,True)
    def tube_at(t,h,st):
        span=t.union(t+h)
        tube=tuple(x+sym(v) for x,v in zip(st,pad))
        assert api["physical"](tube)
        assert min(v.lower() for v in tube[:3])>10+state_err and tube[5].upper() < -state_err
        return span,tube
    step=Fraction(1,16);degree=5
    time=Fraction(0)
    while time<center:
        dt=min(step,center-time);t,h=ball(time),ball(dt)
        span,tube=tube_at(t,h,state)
        rem=rhs(span,tube,degree+1)
        assert all(h*abs(row[1])<v for row,v in zip(rem,pad))
        jets=rhs(t,state,degree)
        state=tuple(api["evaluate"](v,tail[-1],h) for v,tail in zip(jets,rem))
        time+=dt
    t=ball(center);h=ball(half)
    span=(t-h).union(t+h)
    tube=tuple(x+sym(v) for x,v in zip(state,pad))
    assert api["physical"](tube)
    speed=[r[1] for r in rhs(span,tube,1)]
    assert all(h*abs(f)+state_err+werr<v for f,v in zip(speed,pad))
    full_rate=speed[3]+sym(eps+L*state_err)
    assert full_rate<0
    assert state[3]-h*full_rate>state_err and state[3]+h*full_rate < -state_err
    root=t-(state[3]+sym(state_err))/full_rate
    assert span.contains(root)
    # Truncated flow evaluated at the FULL root time, then compare full sensitivities there.
    for _ in range(3):
        dt=(root-t).union(arb(0))
        local=tuple(x+dt*v for x,v in zip(state,speed))
        assert api["physical"](local)
        speed=[f.intersection(row[1]) for f,row in zip(speed,rhs(t.union(root),local,1))]
        full_rate=speed[3]+sym(eps+L*state_err)
        root=root.intersection(t-(state[3]+sym(state_err))/full_rate)
    slopes=[s+sym(eps+L*state_err) for s in speed[3:5]]
    w=[local[k]+sym(werr) for k in (9,10)]
    derivative=w[1]-(slopes[1]/slopes[0])*w[0]
    assert (derivative>0 if scale_derivative else derivative<0),derivative
    return dict(derivative_lo=derivative.lower().str(16),derivative_hi=derivative.upper().str(16),
                full_variation_error=werr.upper().str(10),root_time=root.str(15))
def certificate(source):
    dy=response(source,"initial_top")
    dx=response(source,"log_scale")
    y=arb(dy["derivative_lo"]).union(arb(dy["derivative_hi"]))
    x=arb(dx["derivative_lo"]).union(arb(dx["derivative_hi"]))
    top_per_x=-x/y
    return dict(d_top=dy,d_log_scale=dx,effective_nanoturns=["93.414","93.417"],
                log_scale_abs_limit=".001",matched_top_per_log_scale_lower=top_per_x.lower().str(16),
                matched_top_per_log_scale_upper=top_per_x.upper().str(16))

if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent)
    print(json.dumps(certificate(parser.parse_args().source),indent=2))
