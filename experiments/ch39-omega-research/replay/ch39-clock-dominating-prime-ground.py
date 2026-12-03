"""Check the unconstrained monotone-weight ground state at the clock-dominating zero and its exact gauge crossing."""
import argparse
from contextlib import redirect_stdout
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
ORDINAL = 3485129958


def certify(sources):
    select = run_path(str(HERE/"ch39-monotone-label-energy-selection.py"))
    ground = select["certify_one"](ORDINAL,[2])
    ctx.prec, ctx.threads = 160,1
    clock = run_path(str(HERE/"ch39-common-clock-height-two-billion.py"))
    prev = json.loads((HERE/"ch39-clock-pareto-ordinal-test.json").read_bytes())
    if prev["ordinal"] != ORDINAL:
        raise ValueError("arithmetic witness")
    g = acb.zeta_zero(ORDINAL).imag
    phase = acb(0,g*arb(2).log()).exp()
    pi,lam,T = arb.pi(),arb(1)/20000000,arb(29)/21
    o = acb(-arb(1)/2,arb(3).sqrt()/2)
    atoms=[(m,phase*w) for m,w in zip((7,6,6),(acb(1),o,o.conjugate()))]
    def slope(tick):
        signed = -arb(tick)/10**14
        h = pi*signed
        arm=acb(2*h.sin()**2,-(2*h).sin())/(T*lam)
        tangent=acb(0,-1)*acb(0,2*h).exp()
        weights=[m*(-(arm*z).real).exp() for m,z in atoms]
        return (arb("18.2125915802").union(arb("18.2125936297"))*signed
                +2*pi*lam*sum(w*(tangent*z).real for w,(_,z) in zip(weights,atoms))/sum(weights))
    ticks=(488215,488245)
    if not slope(ticks[1])<0<slope(ticks[0]):
        raise ArithmeticError("negative angular well")
    ang=arb(ticks[0]).union(arb(ticks[1]))/10**5
    if not ang < arb(prev["absolute_angle_bound_turns"])*10**9:
        raise ArithmeticError("dominating clock region")
    v,q=clock["clocks"]()
    k=prev["winding"]
    first=abs(q*(k+ang/10**9)-clock["integer"]((q*k+arb(1)/2).floor()))
    detune=abs((k+ang/10**9)/g-v)
    if not(first<arb(1)/1024 and detune<arb(2)**-48):
        raise ArithmeticError("double-clock tolerance")
    m=run_path(str(sources/"ch39-outer-zeros-shared-low-energy-inputs.py"))
    outer=m["load"](m["OUTER"]);base=run_path(str(outer["source"](outer["FLOW"])))
    with redirect_stdout(sys.stderr):
        flow,fixed=base["setup"]()
    m["evolve"].__globals__.update(CENTER=Fraction("26.615"),HALF_WIDTH=Fraction(1,24),ANGLE=("4.88215","4.88245"))
    eps,_=m["tail_bounds"](flow,fixed)
    window=m["box"](*m["TOP"])
    def integrate(g3,varied):
        initial=m["initial_state"](fixed["ROWS"],g3,window)
        return m["evolve"](flow,m["mass_data"](flow,ang),initial,eps,varied)
    whole,_,_=integrate(m["box"](*m["COLOR"]),True)
    def endpoints(band):
        values=[integrate(m["ball"](g3),False)[1] for g3 in band]
        if not values[0]<0<values[1]:
            raise ArithmeticError(("strong-input root bracket",band,values))
        return [m["ticks"](x) for x in values]
    faces=endpoints(m["COLOR"])
    narrow=("1.05696","1.05704")
    narrow_faces=endpoints(narrow)
    return dict(ordinal=ORDINAL,ground=ground,absolute_angle_ticks=ticks,ticks_per_turn=10**14,sign=-1,
                first_clock_error_upper=first.upper().str(18),rate_error_upper=detune.upper().str(18),
                initial_g1_g2=m["GAUGE"],g3_bracket=m["COLOR"],top_band=m["TOP"],
                physical_window_gev=m["MU"],root_time_ticks=whole["full_root_time_ticks"],
                residual_tick_denominator=m["TICKS"],g3_face_residual_ticks=faces,
                narrow_g3_bracket=narrow,narrow_g3_face_residual_ticks=narrow_faces)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources",type=Path,default=HERE)
    print(json.dumps(certify(parser.parse_args().sources),indent=2))
