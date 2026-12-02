"""Certified phase neighborhoods for signed angular minima at a smooth Serre wall."""
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

CLOCK = run_path(str(Path(__file__).with_name("ch39-common-clock-height-two-billion.py")))


def certify():
    ctx.prec, ctx.threads = 224, 1
    pi = arb.pi()
    lam = arb(1)/20_000_000
    near = arb("93.49e-9")
    low = arb("18.2125926048") - arb("0.0000010246")
    high = arb("18.2125926051") + arb("0.0000010246")
    eps = arb(1)/10**10
    error = (-eps).union(eps)
    z = acb(error, -1+error)
    omega = acb(-arb(1)/2, arb(3).sqrt()/2)
    rotations = (1, omega, omega.conjugate())
    require = CLOCK["require"]
    require(low*near/2>2*pi*lam and arb("0.0081858")*arb("0.00004")>2*pi*lam,
            "exterior comparison failed")
    v,ratio=CLOCK["clocks"]()
    require(0<v<1 and 0<ratio<8, "clock speed or slope ratio")
    rows={}
    for window, den in ((2,15),(3,21)):
        temp=arb(29)/den
        def data(d):
            h=pi*d
            arm=acb(2*h.sin()**2,-(2*h).sin())*z/(temp*lam)
            rot=acb(0,-1)*acb(0,2*h).exp()*z
            w=[m*(-(o*arm).real).exp() for o,m in zip(rotations,(7,6,6))]
            values=[-(o*rot).real for o in rotations]
            return w,values
        a,b=(arb(i)/CLOCK["D"] for i in CLOCK["WINDOWS"][window])
        slopes=[]
        for d,curv in ((a,high),(b,low)):
            w,vals=data(d)
            mean=sum(m*v for m,v in zip(w,vals))/sum(w)
            slopes.append((curv*d/(2*pi*lam)-mean)/(pi*d).cos())
        require(slopes[0]<0<slopes[1],"endpoint signs at common coherent phase")
        min_curvature=low
        for j in range(-512,512):
            d=(j*near/512).union((j+1)*near/512)
            w,vals=data(d)
            center=(sum(m.mid()*x.mid() for m,x in zip(w,vals))/sum(m.mid() for m in w)).mid()
            second=sum(m*(x-center)**2 for m,x in zip(w,vals))/sum(w)
            floor=(low-4*pi*pi*lam-4*pi*pi*second/temp).lower()
            min_curvature=min(min_curvature,floor)
        require(min_curvature>1,"near-circle strict convexity failed")
        require(b-a<arb(1)/10**14 and b<arb(7)/10**9,"clock detuning bound")
        rows[f"29/{den}"]={"left_upper":slopes[0].upper().str(18),"right_lower":slopes[1].lower().str(18),
                            "near_arc_curvature_floor":min_curvature.str(18)}
    shell = run_path(str(Path(__file__).with_name("ch39-critical-prime-share.py")))
    gaps = []
    for lo, hi in CLOCK["WINDOWS"]:
        d = (arb(lo)/CLOCK["D"]).union(arb(hi)/CLOCK["D"])
        sign = 1 if lo>0 else -1
        thermal = shell["parameters"](d)
        def response(phase):
            terms = shell["linear_data"](phase, thermal)
            weights = [m*h.exp() for m,h in zip(shell["MULT"],terms[:3])]
            return sum(w*v for w,v in zip(weights,terms[3:]))/sum(weights)
        difference = response(acb(0,-sign))-response(acb(1))
        require(difference>arb("0.06"), "fixed clock response could be constant")
        gaps.append(difference.str(12))
    return {"phase_box_coordinate_radius":"1/10000000000","positive_phase_center":"-i",
            "negative_phase_center":"+i","temperatures":rows,"response_differences":gaps}


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
