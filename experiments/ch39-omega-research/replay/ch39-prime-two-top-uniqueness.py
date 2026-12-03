"""Enclose the full-flow derivative with respect to the initial top Yukawa coupling."""
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import argparse,json,sys
from flint import arb,ctx


def certificate(source):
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
    theta=box("93.405","93.4153")
    masses=[(mass,arb(0)) for mass,_ in api["mass_data"](flow,theta)]
    initial=api["initial_state"](fixed["ROWS"],color,y)
    state=initial+(arb(0),)*5+(2/y,)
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
    wmax=(2/y).upper()*(L*27).exp()
    werr=27*(state_err+eps)*wmax*(L*27).exp()
    assert max(state_err,werr)<ball("1e-64")
    pad=(ball(".25"),)*5+(ball(".10"),)+(ball(".12"),)*6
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
    assert derivative < 0,derivative
    ref=json.loads((source/"ch39-outer-actual-zero-exact-gauge.json").read_bytes())
    record=ref["actual_zeros"]["2852211511"]["arithmetic"]
    assert record["strip_counts"]==[2852211510,2852211511]
    h=tuple(arb(str(m))*arb(2)**e for m,e in record["height_dyadics"])
    delta=((1-arb(724)/1734).acos()-(1-arb(804)/1734).acos())*h[0].union(h[1])/(2*arb.pi())
    D=(delta-(delta+arb(1)/2).floor())*10**9
    reference_masses=api["mass_data"](flow,D)
    root_top=y
    # A smaller exact-time step sharpens the reference point without changing its flow.
    refsolver=api["evolve"]
    refsolver.__globals__["STEP"]=Fraction(1,64)
    refsolver.__globals__["ORDER"]=7
    for _ in range(3):
        at=root_top.mid()
        low_state=api["initial_state"](fixed["ROWS"],ball("1.0583"),at)
        _,gap=api["evolve"](flow,reference_masses,low_state,tail,False)
        root_top=root_top.intersection(at-gap/derivative)
    return dict(ordinal=2852211511,reference_top=root_top.str(17),
                reference_top_lower=root_top.lower().str(17),reference_top_upper=root_top.upper().str(17),
                g3_closed=["1.0583","1.058303"],top_closed=["0.86198","0.86213"],
                effective_abs_angle_nanoturns=["93.405","93.4153"],log_scale_abs_max=".001",
                root_time=root.str(12),full_root_residual_d_top=derivative.str(14),
                derivative_lower=derivative.lower().str(14),derivative_upper=derivative.upper().str(14),
                direct_heat_error_upper=eps.upper().str(8),sensitivity_error_upper=werr.upper().str(8),
                time_step="1/16",taylor_degree=degree)


if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent)
    print(json.dumps(certificate(parser.parse_args().source),indent=2))
