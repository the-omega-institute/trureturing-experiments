"""Enclose the angular vacua and Einstein radial curvature for every finite prime-label prior."""
from pathlib import Path
from runpy import run_path
import json
from flint import arb, acb, ctx

HERE=Path(__file__).resolve().parent
TICKS=679100
DEN=10**14


def certify():
    ctx.prec,ctx.threads=160,1
    pi=arb.pi()
    lam=arb(1)/20000000
    t=arb(TICKS)/DEN
    minimum_temp=arb(29)/21
    a=2*(pi*t).sin()/(minimum_temp*lam)
    threshold=arb("18.2125915802")*t/(2*pi*lam)-pi*t
    def signed_sum(lo,hi,denominator):
        phase=arb(lo).union(arb(hi))/denominator
        u=[(2*pi*(phase+arb(k)/3)).cos() for k in range(3)]
        return sum(m*(a*x).exp()*(threshold-x) for m,x in zip((7,6,6),u))
    minimum=None
    depths={}
    for i in range(720):
        stack=[(i,0)]
        while stack:
            j,depth=stack.pop()
            s=signed_sum(j,j+1,720*2**depth)
            if s>0:
                minimum=s.lower() if minimum is None else min(minimum,s.lower())
                depths[depth]=depths.get(depth,0)+1
            else:
                if depth>=22:
                    raise ArithmeticError("unresolved universal force")
                stack.extend(((2*j,depth+1),(2*j+1,depth+1)))
    mass=sum(n*2**(max(depths)-k) for k,n in depths.items())
    if mass!=720*2**max(depths):
        raise ArithmeticError("angular subdivisions")
    radial=run_path(str(HERE/"ch39-prime-cost-radius.py"))["bound"](t)
    gap=arb(radial["gap"])
    if not gap>0:
        raise ArithmeticError("radial instability")
    # Demonstrate sharpness for an actual zero and an allowed pure prime label.
    lower_tick=678900
    d=arb(lower_tick)/DEN
    z=acb(0,arb(2).log()*acb.zeta_zero(412).imag).exp()
    o=acb(-arb(1)/2,arb(3).sqrt()/2)
    h=pi*d
    arm=acb(2*h.sin()**2,-(2*h).sin())/(minimum_temp*lam)
    tangent=acb(0,-1)*acb(0,2*h).exp()
    atoms=[(m,z*w) for m,w in zip((7,6,6),(acb(1),o,o.conjugate()))]
    weights=[m*(-(arm*ph).real).exp() for m,ph in atoms]
    upper=(arb("18.2125936297")*d+2*pi*lam
           *sum(w*(tangent*ph).real for w,(_,ph) in zip(weights,atoms))/sum(weights))
    if not upper<0:
        raise ArithmeticError("numbered lower witness")
    return dict(bound_ticks=TICKS,ticks_per_turn=DEN,minimum_temperature="29/21",
                witness_ordinal=412,witness_prime=2,witness_positive_angle_lower_ticks=lower_tick,
                witness_slope_upper=upper.upper().str(18),
                phase_cells_by_depth=depths,force_numerator_lower=minimum.str(18),
                normalized_radial_gap_lower=gap.lower().str(18),
                minkowski_ads_necessary_depth_GeV4=radial["ads_depth_GeV4"],
                BF_necessary_depth_GeV4=radial["bf_depth_GeV4"])


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
