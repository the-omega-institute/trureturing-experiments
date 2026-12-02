"""A fixed four-prime thermal shell with a stable Wilson-angle minimum in the 29/15 window."""
import json
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx


def certify():
    ctx.prec,ctx.threads=224,1
    kernel=run_path(str(Path(__file__).with_name("ch39-common-clock-height-two-billion.py")))
    check=kernel["require"]
    v,ratio=kernel["clocks"]()
    k,n=14_916_169,4_931_142_254
    gamma=acb.zeta_zero(n).imag
    lam=arb(1)/20_000_000
    temperature=arb(29)/15
    low,high=(arb(i)/kernel["D"] for i in kernel["WINDOWS"][2])
    d=low.union(high)
    frequencies=(k-d)/gamma
    detuning=frequencies-v
    wall_integer=kernel["integer"]((ratio*k+arb(1)/2).floor())
    wall_distance=abs(ratio*(k-d)-wall_integer)
    check(abs(detuning)<arb(2)**-48 and wall_distance<arb(1)/1024,"outside either clock cut")
    imaginary=acb(0,1)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    primes=[2,3,5,67]
    denominator=1<<28
    weights=[1,1,1,denominator-3]
    z=sum(w*acb(0,gamma*arb(p).log()).exp() for w,p in zip(weights,primes,strict=True))/denominator
    pi=arb.pi()
    curvature_error=arb("0.0000010246")
    curvature_low=arb("18.2125926048")-curvature_error
    curvature_high=arb("18.2125926051")+curvature_error
    def slope(u,matter):
        h=pi*u
        B=acb(2*h.sin()**2,-(2*h).sin())*z/(temperature*lam)
        normalized_derivative=-imaginary*acb(0,2*h).exp()*z/h.cos()
        pairs=[(m*(-(o*B).real).exp(),-(o*normalized_derivative).real)
               for m,o in ((7,1),(6,omega),(6,omega.conjugate()))]
        return matter*u/(2*pi*lam*h.cos())-sum(a*b for a,b in pairs)/sum(a for a,_ in pairs)
    upper_at_left=slope(low,curvature_high)
    lower_at_right=slope(high,curvature_low)
    check(upper_at_left < -arb(1)/100_000_000 and lower_at_right > arb(1)/100_000_000,
          "strictly inward endpoint slopes not certified")
    curvature_floor=curvature_low-4*pi*pi*lam-3*pi*pi/temperature
    check(curvature_floor>arb("2.89"),"no uniform near-angle convexity")
    inner=arb("93.49e-9")
    outer=arb("0.00004")
    check(curvature_low*inner/2 > 2*pi*lam and arb("0.0081858")*outer>2*pi*lam,
          "nonpositive outer comparison")
    return {"ordinal":n, "winding":k,"prime_weights":{"primes":primes,"numerators":weights,"denominator":denominator},
            "temperature":"29/15","angle_window_numerators":[2281899,2281901],"angle_denominator":kernel["D"],
            "height":gamma.str(25),"detuning":detuning.str(18),"wall_integer":wall_integer,
            "wall_distance":wall_distance.str(17),"upper_normalized_slope_at_left":upper_at_left.str(20),
            "lower_normalized_slope_at_right":lower_at_right.str(20),"inner_curvature_floor":curvature_floor.str(20)}


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
